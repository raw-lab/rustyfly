//! Pileup consensus polishing.
//!
//! Every read (including reads that were contained, and therefore absent from
//! the layout) is placed on the draft contigs through shared minimizers: votes
//! on the alignment diagonal pick the contig, strand and offset (modulo the
//! contig length for circular contigs, so reads spanning the origin are used).
//! Consecutive anchors are exact k-mer matches, so the read is aligned segment
//! by segment: identical segments are taken verbatim and only differing ones go
//! through a banded alignment. Indels are left-normalized before voting so that
//! homopolymer length votes from different reads land on the same column. The
//! per-column majority (bases, deletions, insertions) gives the new sequence.
//!
//! The older single-contig anchored aligner ([`align_read_with_index`]) is kept
//! because the strain phaser lays reads with it.

use crate::align::{banded_align, Op};
use crate::config::Params;
use crate::graph::Assembly;
use crate::minimizer::{sketch, MinMap, Minimizer};
use crate::seq::{base_to_code, code_to_base, revcomp, Record};
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::atomic::{AtomicU16, Ordering};

// ===========================================================================
// Contig-level polishing engine
// ===========================================================================

/// Minimizer occurrences over all contigs (hash-sorted).
pub(crate) struct ContigIndex {
    keys: MinMap<u32>,
    offs: Vec<u32>,
    /// `contig << 32 | pos << 1 | strand`
    posts: Vec<u64>,
}

impl ContigIndex {
    pub(crate) fn build(seqs: &[&[u8]], k: usize, w: usize) -> Self {
        let mut ent: Vec<(u64, u64)> = seqs
            .par_iter()
            .enumerate()
            .flat_map_iter(|(ci, s)| {
                sketch(s, k, w).into_iter().map(move |m| {
                    (
                        m.hash,
                        ((ci as u64) << 32) | ((m.pos as u64) << 1) | m.strand as u64,
                    )
                })
            })
            .collect();
        ent.par_sort_unstable_by_key(|e| e.0);
        let mut keys: MinMap<u32> = MinMap::default();
        let mut offs = vec![0u32];
        let mut posts = Vec::with_capacity(ent.len());
        let mut i = 0usize;
        while i < ent.len() {
            let mut j = i + 1;
            while j < ent.len() && ent[j].0 == ent[i].0 {
                j += 1;
            }
            keys.insert(ent[i].0, (offs.len() - 1) as u32);
            posts.extend(ent[i..j].iter().map(|e| e.1));
            offs.push(posts.len() as u32);
            i = j;
        }
        ContigIndex { keys, offs, posts }
    }

    #[inline]
    pub(crate) fn get(&self, h: u64) -> &[u64] {
        match self.keys.get(&h) {
            Some(&i) => {
                let i = i as usize;
                &self.posts[self.offs[i] as usize..self.offs[i + 1] as usize]
            }
            None => &[],
        }
    }
}

/// Quality cap (Phred) for vote weights: beyond Q40 the base-caller's estimate
/// no longer separates good calls from each other.
const QCAP: u32 = 40;
/// Weight used for every base when the input carries no qualities (FASTA).
const DEFAULT_Q: u8 = 20;
/// Absence votes (deletions, "no insertion") are discounted: in HiFi data a
/// read drops a base about twice as often as it adds one (measured on E. coli
/// HiFi: 16.1k read deletions vs 8.4k insertions), so with equal evidence the
/// longer allele is the likelier truth. 0.85 is ~3 Phred units at Q20.
const ABSENT_PCT: u64 = 85;

/// Vote weight of a base with Phred quality `q`.
#[inline]
fn qw(q: u8) -> u32 {
    (q as u32).clamp(1, QCAP)
}

/// Replace each base quality by the lowest quality in its homopolymer run.
/// CCS expresses uncertainty about a run's *length* by lowering the quality of
/// one base somewhere in the run, so every vote that depends on the run
/// (matches, deletions, insertions inside it) should carry that confidence.
fn run_min_quals(seq: &[u8], mut q: Vec<u8>) -> Vec<u8> {
    if q.len() != seq.len() {
        return q;
    }
    let mut i = 0usize;
    while i < seq.len() {
        let mut j = i + 1;
        while j < seq.len() && seq[j] == seq[i] {
            j += 1;
        }
        if j - i > 1 {
            let m = *q[i..j].iter().min().unwrap();
            for x in &mut q[i..j] {
                *x = m;
            }
        }
        i = j;
    }
    q
}

/// Per-contig quality-weighted vote tallies shared across worker threads.
struct Tally {
    /// Summed weights for A C G T DEL per column (saturating).
    counts: Vec<[AtomicU16; 5]>,
}

impl Tally {
    fn new(len: usize) -> Self {
        Tally {
            counts: (0..len).map(|_| Default::default()).collect(),
        }
    }
    #[inline]
    fn add(&self, pos: usize, sym: usize, w: u32) {
        let c = &self.counts[pos][sym];
        let cur = c.load(Ordering::Relaxed) as u32;
        if cur + w <= u16::MAX as u32 {
            c.fetch_add(w as u16, Ordering::Relaxed);
        }
    }
    #[inline]
    fn get(&self, pos: usize) -> [u32; 5] {
        let c = &self.counts[pos];
        [
            c[0].load(Ordering::Relaxed) as u32,
            c[1].load(Ordering::Relaxed) as u32,
            c[2].load(Ordering::Relaxed) as u32,
            c[3].load(Ordering::Relaxed) as u32,
            c[4].load(Ordering::Relaxed) as u32,
        ]
    }
}

/// One read's insertion relative to the draft, inserted before column `col`.
struct InsEvent {
    col: u32,
    seq: Vec<u8>,
    /// Weight of the inserted bases (their lowest quality).
    w_ins: u32,
    /// Weight this read contributed to column `col` itself (so the evidence of
    /// reads *without* the insertion can be separated out).
    w_col: u32,
}

/// A read laid on a contig.
struct Placed {
    contig: u32,
    /// Insertion events.
    ins: Vec<InsEvent>,
    /// Bases aligned (for coverage bookkeeping).
    aligned: u64,
}

/// Maximum segment length between anchors that we will align.
const MAX_SEG: usize = 3000;
/// Ignore minimizers this repetitive inside the contigs.
const MAX_OCC: usize = 32;

/// Circular-aware base access.
#[inline]
fn at(seq: &[u8], x: i64, circular: bool) -> Option<u8> {
    let l = seq.len() as i64;
    if circular {
        Some(seq[x.rem_euclid(l) as usize])
    } else if x >= 0 && x < l {
        Some(seq[x as usize])
    } else {
        None
    }
}

/// Copy `[from, to)` of a (possibly circular) contig.
fn slice_ref(seq: &[u8], from: i64, to: i64, circular: bool) -> Option<Vec<u8>> {
    if !circular && (from < 0 || to > seq.len() as i64) {
        return None;
    }
    Some((from..to).map(|x| at(seq, x, circular).unwrap()).collect())
}

/// Shift every indel as far left as the sequence allows, so equivalent
/// placements (e.g. inside homopolymers) are reported identically by all reads.
fn left_align(ops: &mut [Op], r: &[u8], q: &[u8]) {
    let (mut x, mut y) = (0usize, 0usize);
    let mut i = 0usize;
    while i < ops.len() {
        match ops[i] {
            Op::Match => {
                x += 1;
                y += 1;
                i += 1;
            }
            kind => {
                let mut j = i;
                while j < ops.len() && ops[j] == kind {
                    j += 1;
                }
                let len = j - i;
                let (mut s, mut gx, mut gy) = (i, x, y);
                while s > 0 && ops[s - 1] == Op::Match && gx > 0 && gy > 0 {
                    let (px, py) = (gx - 1, gy - 1);
                    if r[px] != q[py] {
                        break;
                    }
                    let last = if kind == Op::Del {
                        r[gx + len - 1]
                    } else {
                        q[gy + len - 1]
                    };
                    if r[px] != last {
                        break;
                    }
                    ops[s - 1] = kind;
                    ops[s - 1 + len] = Op::Match;
                    s -= 1;
                    gx -= 1;
                    gy -= 1;
                }
                if kind == Op::Del {
                    x += len;
                } else {
                    y += len;
                }
                i = j;
            }
        }
    }
}

/// Place one read: choose contig/strand/diagonal and return the colinear
/// anchors `(read_pos, contig_pos_unwrapped)` on the oriented read.
fn place_read(
    read: &[u8],
    idx: &ContigIndex,
    seqs: &[&[u8]],
    circ: &[bool],
    k: usize,
    w: usize,
    eps: i64,
) -> Option<(u32, bool, Vec<(u32, i64)>)> {
    let sk: Vec<Minimizer> = sketch(read, k, w);
    if sk.is_empty() {
        return None;
    }
    let rl = read.len() as i64;
    // (contig<<1|rev, diag, rpos, unique)
    let mut hits: Vec<(u64, i64, u32, bool)> = Vec::with_capacity(sk.len());
    for m in &sk {
        let occ = idx.get(m.hash);
        if occ.is_empty() || occ.len() > MAX_OCC {
            continue;
        }
        let unique = occ.len() == 1;
        for &e in occ {
            let c = (e >> 32) as u32;
            let cpos = ((e >> 1) & 0x7fff_ffff) as i64;
            let rev = m.strand != (e & 1 == 1);
            let rpos = if rev { rl - m.pos as i64 - k as i64 } else { m.pos as i64 };
            if rpos < 0 {
                continue;
            }
            let l = seqs[c as usize].len() as i64;
            let mut diag = cpos - rpos;
            if circ[c as usize] {
                diag = diag.rem_euclid(l);
            }
            hits.push((((c as u64) << 1) | rev as u64, diag, rpos as u32, unique));
            if circ[c as usize] && diag < eps {
                // Mirror near the origin so windows can straddle it.
                hits.push((((c as u64) << 1) | rev as u64, diag + l, rpos as u32, unique));
            }
        }
    }
    if hits.is_empty() {
        return None;
    }
    hits.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
    // Densest diagonal window per (contig, strand), scored by unique hits.
    let mut best: Option<(u32, usize, usize)> = None; // (score, lo, hi)
    let mut g = 0usize;
    while g < hits.len() {
        let mut ge = g + 1;
        while ge < hits.len() && hits[ge].0 == hits[g].0 {
            ge += 1;
        }
        let mut lo = g;
        let mut score = 0u32;
        for hi in g..ge {
            if hits[hi].3 {
                score += 1;
            }
            while hits[hi].1 - hits[lo].1 > eps {
                if hits[lo].3 {
                    score -= 1;
                }
                lo += 1;
            }
            if best.map_or(true, |b| score > b.0) {
                best = Some((score, lo, hi));
            }
        }
        g = ge;
    }
    let (score, lo, hi) = best?;
    if score < 3 {
        return None;
    }
    let key = hits[lo].0;
    let contig = (key >> 1) as u32;
    let rev = key & 1 == 1;
    let mut pairs: Vec<(u32, u32)> = hits[lo..=hi]
        .iter()
        .map(|h| (h.2, (h.1 + h.2 as i64) as u32))
        .collect();
    pairs.sort_unstable();
    pairs.dedup();
    let chain = crate::overlap::chain_anchors(&pairs, eps, MAX_SEG as u32);
    if chain.len() < 3 {
        return None;
    }
    Some((
        contig,
        rev,
        chain.into_iter().map(|(r, c)| (r, c as i64)).collect(),
    ))
}

/// Align a placed read segment-by-segment, left-normalize and vote.
#[allow(clippy::too_many_arguments)]
fn align_and_vote(
    oriented: &[u8],
    anchors: &[(u32, i64)],
    seq: &[u8],
    circular: bool,
    k: usize,
    qual: &[u8],
    wdiv: u32,
    tally: &Tally,
    ins_out: &mut Vec<InsEvent>,
) -> u64 {
    let l = seq.len() as i64;
    let mut aligned = 0u64;
    // Vote weight, scaled down on very deep contigs so u16 tallies never saturate.
    let qw = |q: u8| -> u32 { (qw(q) / wdiv).max(1) };
    // Quality of oriented read base `i` (uniform when the input has none).
    let q_at = |i: usize| -> u8 {
        if qual.is_empty() {
            DEFAULT_Q
        } else {
            qual[i.min(qual.len() - 1)]
        }
    };
    // Build blocks of consecutive alignable segments.
    let mut block_start = 0usize;
    let mut ops: Vec<Op> = Vec::new();
    let flush = |ops: &mut Vec<Op>, a0: (u32, i64), a1: (u32, i64), extra: usize, ins_out: &mut Vec<InsEvent>| -> u64 {
        // Region covers anchors a0..a1 plus the last anchor's k-mer (extra).
        let (r0, c0) = (a0.0 as usize, a0.1);
        let r1 = a1.0 as usize + extra;
        let c1 = a1.1 + extra as i64;
        if r1 > oriented.len() || ops.is_empty() {
            ops.clear();
            return 0;
        }
        let refseg = match slice_ref(seq, c0, c1, circular) {
            Some(s) => s,
            None => {
                ops.clear();
                return 0;
            }
        };
        let qseg = &oriented[r0..r1];
        left_align(ops, &refseg, qseg);
        let (mut x, mut y) = (0usize, 0usize);
        let mut pend: Vec<u8> = Vec::new();
        let mut pend_w = u32::MAX;
        let mut n = 0u64;
        for op in ops.iter() {
            match op {
                Op::Match => {
                    let w = qw(q_at(r0 + y));
                    if !pend.is_empty() {
                        let col = (c0 + x as i64).rem_euclid(l) as u32;
                        ins_out.push(InsEvent {
                            col,
                            seq: std::mem::take(&mut pend),
                            w_ins: pend_w,
                            w_col: w,
                        });
                        pend_w = u32::MAX;
                    }
                    if let Some(code) = base_to_code(qseg[y]) {
                        let col = (c0 + x as i64).rem_euclid(l) as usize;
                        tally.add(col, code as usize, w);
                        n += 1;
                    }
                    x += 1;
                    y += 1;
                }
                Op::Del => {
                    // A missing base: trust it as much as the read bases
                    // flanking the gap.
                    let a = q_at((r0 + y).saturating_sub(1));
                    let b = q_at(r0 + y);
                    let w = qw(a.min(b));
                    if !pend.is_empty() {
                        let col = (c0 + x as i64).rem_euclid(l) as u32;
                        ins_out.push(InsEvent {
                            col,
                            seq: std::mem::take(&mut pend),
                            w_ins: pend_w,
                            w_col: w,
                        });
                        pend_w = u32::MAX;
                    }
                    let col = (c0 + x as i64).rem_euclid(l) as usize;
                    tally.add(col, 4, w);
                    x += 1;
                }
                Op::Ins => {
                    pend.push(qseg[y]);
                    pend_w = pend_w.min(qw(q_at(r0 + y)));
                    y += 1;
                }
            }
        }
        ops.clear();
        n
    };

    for i in 0..anchors.len() {
        if i + 1 == anchors.len() {
            // Close with the final anchor's k-mer (identical in both).
            for _ in 0..k {
                ops.push(Op::Match);
            }
            aligned += flush(&mut ops, anchors[block_start], anchors[i], k, ins_out);
            break;
        }
        let (ra, ca) = anchors[i];
        let (rb, cb) = anchors[i + 1];
        let qa = ra as usize;
        let qb = rb as usize;
        let rlen = (cb - ca) as usize;
        let qlen = qb - qa;
        let ok_bounds = qb <= oriented.len() && (circular || (ca >= 0 && cb <= l));
        let mut done = false;
        if ok_bounds && rlen <= MAX_SEG && qlen <= MAX_SEG {
            // Borrow the reference segment unless it wraps the origin.
            let owned;
            let rs_opt: Option<&[u8]> = if ca >= 0 && cb <= l {
                Some(&seq[ca as usize..cb as usize])
            } else {
                owned = slice_ref(seq, ca, cb, circular);
                owned.as_deref()
            };
            if let Some(rs) = rs_opt {
                let qs = &oriented[qa..qb];
                if rs.len() == qs.len() && rs == qs {
                    ops.extend(std::iter::repeat(Op::Match).take(rlen));
                    done = true;
                } else if rs.len().abs_diff(qs.len()) <= MAX_SEG / 4 {
                    let band = rs.len().abs_diff(qs.len()) + 16;
                    let al = banded_align(rs, qs, band);
                    ops.extend_from_slice(&al.ops);
                    done = true;
                }
            }
        }
        if !done {
            // Unalignable gap: close the current block at anchor i.
            for _ in 0..k {
                ops.push(Op::Match);
            }
            aligned += flush(&mut ops, anchors[block_start], anchors[i], k, ins_out);
            block_start = i + 1;
        }
    }
    aligned
}

/// Result of one polishing / placement pass.
struct PassResult {
    new_seqs: Vec<Vec<u8>>,
    depth: Vec<f64>,
    members: Vec<Vec<u32>>,
}

fn polish_pass(
    seqs: &[Vec<u8>],
    circ: &[bool],
    reads: &[Record],
    p: &Params,
    update: bool,
) -> PassResult {
    let (k, w) = (p.polish_k, p.polish_w);
    let eps = p.diag_eps as i64;
    let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
    let idx = ContigIndex::build(&refs, k, w);
    let tallies: Vec<Tally> = seqs.iter().map(|s| Tally::new(s.len())).collect();
    // Expected depth -> weight divisor keeping per-column sums inside u16
    // (4x headroom for local depth spikes).
    let read_bp: u64 = reads.iter().map(|r| r.seq.len() as u64).sum();
    let asm_bp: u64 = seqs.iter().map(|s| s.len() as u64).sum::<u64>().max(1);
    let exp_depth = read_bp / asm_bp + 1;
    let wdiv = ((exp_depth * QCAP as u64 * 4).div_ceil(u16::MAX as u64)).max(1) as u32;

    let placed: Vec<Option<Placed>> = reads
        .par_iter()
        .map(|r| {
            let (contig, rev, anchors) = place_read(&r.seq, &idx, &refs, circ, k, w, eps)?;
            if !update {
                // Placement only: depth from the anchored span.
                let span = anchors.last().unwrap().0 as u64 + k as u64 - anchors[0].0 as u64;
                return Some(Placed {
                    contig,
                    ins: Vec::new(),
                    aligned: span,
                });
            }
            let oriented: Vec<u8> = if rev { revcomp(&r.seq) } else { r.seq.clone() };
            let oq: Vec<u8> = if rev {
                r.qual.iter().rev().copied().collect()
            } else {
                r.qual.clone()
            };
            let oq = run_min_quals(&oriented, oq);
            let mut ins = Vec::new();
            let aligned = align_and_vote(
                &oriented,
                &anchors,
                &seqs[contig as usize],
                circ[contig as usize],
                k,
                &oq,
                wdiv,
                &tallies[contig as usize],
                &mut ins,
            );
            if aligned == 0 {
                return None;
            }
            Some(Placed {
                contig,
                ins,
                aligned,
            })
        })
        .collect();

    // Gather insertions (summed weights per inserted string, plus the column
    // weight of the reads carrying them) and membership.
    let n = seqs.len();
    type InsMap = HashMap<u32, HashMap<Vec<u8>, (u64, u64)>>;
    let mut ins_maps: Vec<InsMap> = (0..n).map(|_| HashMap::new()).collect();
    let mut members: Vec<Vec<u32>> = vec![Vec::new(); n];
    let mut aligned_bases = vec![0u64; n];
    for (ri, pl) in placed.into_iter().enumerate() {
        if let Some(pl) = pl {
            let c = pl.contig as usize;
            members[c].push(ri as u32);
            aligned_bases[c] += pl.aligned;
            for ev in pl.ins {
                let e = ins_maps[c].entry(ev.col).or_default().entry(ev.seq).or_default();
                e.0 += ev.w_ins as u64;
                e.1 += ev.w_col as u64;
            }
        }
    }

    let mut new_seqs = Vec::with_capacity(n);
    let mut depth = Vec::with_capacity(n);
    for ci in 0..n {
        let seq = &seqs[ci];
        let t = &tallies[ci];
        let len = seq.len();
        depth.push(if len == 0 {
            0.0
        } else {
            aligned_bases[ci] as f64 / len as f64
        });
        if !update {
            new_seqs.push(seq.clone());
            continue;
        }
        let mut out = Vec::with_capacity(len + len / 100);
        for i in 0..len {
            let c = t.get(i);
            let total: u64 = c.iter().map(|&x| x as u64).sum();
            if let Some(im) = ins_maps[ci].get(&(i as u32)) {
                // Evidence for "no insertion here" = column weight of reads
                // that carry no insertion before this column.
                let carried: u64 = im.values().map(|v| v.1).sum();
                let w_none = total.saturating_sub(carried);
                if let Some((s, &(w_ins, _))) =
                    im.iter().max_by(|a, b| a.1 .0.cmp(&b.1 .0).then(b.0.cmp(a.0)))
                {
                    if total > 0 && w_ins * 100 > w_none * ABSENT_PCT {
                        out.extend_from_slice(s);
                    }
                }
            }
            if total == 0 {
                out.push(seq[i]);
                continue;
            }
            // Best base by summed quality; ties go to the draft base (itself
            // one read's call). A deletion must out-weigh the best base after
            // the absence discount.
            let draft = base_to_code(seq[i]).map(|x| x as usize);
            let mut bi = draft.unwrap_or(0);
            for j in 0..4 {
                if c[j] > c[bi] {
                    bi = j;
                }
            }
            if (c[4] as u64) * ABSENT_PCT > (c[bi] as u64) * 100 {
                continue; // deletion wins
            }
            out.push(code_to_base(bi as u8));
        }
        if out.is_empty() {
            out = seq.clone();
        }
        new_seqs.push(out);
    }
    PassResult {
        new_seqs,
        depth,
        members,
    }
}

/// Polish every contig in place for `p.polish_iters` rounds using all reads,
/// then record per-contig depth and read membership. With zero rounds a single
/// placement pass still runs so coverage is known.
pub fn polish(asm: &mut Assembly, reads: &[Record], p: &Params) {
    if asm.contigs.is_empty() {
        return;
    }
    let circ: Vec<bool> = asm.contigs.iter().map(|c| c.circular).collect();
    let mut seqs: Vec<Vec<u8>> = asm.contigs.iter().map(|c| c.seq.clone()).collect();
    // Depth / membership come from the last voting round (the final correction
    // changes a handful of bases, not where reads land).
    let mut info: Option<(Vec<f64>, Vec<Vec<u32>>)> = None;
    for _ in 0..p.polish_iters {
        let res = polish_pass(&seqs, &circ, reads, p, true);
        let changed = res.new_seqs != seqs;
        seqs = res.new_seqs;
        info = Some((res.depth, res.members));
        if !changed {
            break;
        }
    }
    let (depth, members) = match info {
        Some(x) => x,
        None => {
            let res = polish_pass(&seqs, &circ, reads, p, false);
            (res.depth, res.members)
        }
    };
    for (i, c) in asm.contigs.iter_mut().enumerate() {
        c.seq = std::mem::take(&mut seqs[i]);
        c.coverage = depth[i];
        if !members[i].is_empty() {
            c.reads = members[i].clone();
        }
    }
}

// ===========================================================================
// Single-contig anchored aligner (used by the strain phaser)
// ===========================================================================

/// Read laid against a reference: the bases it contributes per reference column.
pub struct ReadAln {
    /// `(reference_position, read_base_code)` for aligned columns (code 0..=3).
    pub matches: Vec<(u32, u8)>,
    /// Reference positions where the read carries a deletion.
    pub dels: Vec<u32>,
    /// `(reference_position_before, inserted_bases)` for read insertions.
    pub inserts: Vec<(u32, Vec<u8>)>,
}

/// Build a minimizer position index over a reference sequence.
fn ref_index(seq: &[u8], k: usize, w: usize) -> HashMap<u64, Vec<u32>> {
    let mut idx: HashMap<u64, Vec<u32>> = HashMap::new();
    for m in sketch(seq, k, w) {
        idx.entry(m.hash).or_default().push(m.pos);
    }
    idx
}

/// Orient a read against the reference and return a colinear chain of
/// `(ref_pos, read_pos)` anchors built from reference-unique minimizers.
fn anchor_chain(
    ref_idx: &HashMap<u64, Vec<u32>>,
    read: &[u8],
    k: usize,
    w: usize,
) -> Option<(Vec<u8>, Vec<(u32, u32)>)> {
    let mut best: Option<(usize, bool, Vec<(u32, u32)>)> = None;
    for fwd in [true, false] {
        let oriented = if fwd { read.to_vec() } else { revcomp(read) };
        let sk: Vec<Minimizer> = sketch(&oriented, k, w);
        if sk.is_empty() {
            continue;
        }
        let mut anchors: Vec<(u32, u32)> = Vec::new();
        let mut diag_votes: HashMap<i64, usize> = HashMap::new();
        for m in &sk {
            if let Some(pos) = ref_idx.get(&m.hash) {
                if pos.len() == 1 {
                    let rp = pos[0];
                    anchors.push((rp, m.pos));
                    let diag = rp as i64 - m.pos as i64;
                    *diag_votes.entry(diag.div_euclid(32)).or_default() += 1;
                }
            }
        }
        if anchors.is_empty() {
            continue;
        }
        let dom = diag_votes
            .iter()
            .max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0)))
            .map(|(d, _)| *d * 32)
            .unwrap_or(0);
        let tol = (read.len() as i64 / 4).max(256);
        anchors.retain(|&(rp, qp)| ((rp as i64 - qp as i64) - dom).abs() <= tol);
        anchors.sort_unstable_by_key(|&(_, qp)| qp);
        let mut chain: Vec<(u32, u32)> = Vec::new();
        let (mut lr, mut lq) = (-1i64, -1i64);
        for &(rp, qp) in &anchors {
            if (rp as i64) > lr && (qp as i64) > lq {
                chain.push((rp, qp));
                lr = rp as i64;
                lq = qp as i64;
            }
        }
        let support = chain.len();
        if support >= 2 && best.as_ref().map_or(true, |(b, _, _)| support > *b) {
            best = Some((support, fwd, chain));
        }
    }
    best.map(|(_, fwd, chain)| {
        let oriented = if fwd { read.to_vec() } else { revcomp(read) };
        (oriented, chain)
    })
}

/// Maximum span (bp) of a single inter-anchor segment for the legacy aligner.
const LEGACY_MAX_SEG: usize = 4000;

/// Align one read to a reference, returning the per-column contributions.
pub fn align_read(reference: &[u8], read: &[u8], k: usize, w: usize) -> Option<ReadAln> {
    let ref_idx = ref_index(reference, k, w);
    align_read_with_index(reference, &ref_idx, read, k, w)
}

/// Same as [`align_read`] but reuses a prebuilt reference index.
pub fn align_read_with_index(
    reference: &[u8],
    ref_idx: &HashMap<u64, Vec<u32>>,
    read: &[u8],
    k: usize,
    w: usize,
) -> Option<ReadAln> {
    let (oriented, chain) = anchor_chain(ref_idx, read, k, w)?;
    let mut aln = ReadAln {
        matches: Vec::new(),
        dels: Vec::new(),
        inserts: Vec::new(),
    };
    let n = chain.len();
    for idx in 0..=n {
        let (r0, q0, r1, q1) = if idx == 0 {
            let (ar, aq) = chain[0];
            let lead = aq.min(ar) as usize;
            if lead == 0 || lead > 2000 {
                continue;
            }
            (ar as usize - lead, aq as usize - lead, ar as usize, aq as usize)
        } else if idx == n {
            let (ar, aq) = chain[n - 1];
            let ref_rem = reference.len().saturating_sub(ar as usize);
            let read_rem = oriented.len().saturating_sub(aq as usize);
            let tail = ref_rem.min(read_rem);
            if tail == 0 || tail > 2000 {
                continue;
            }
            (ar as usize, aq as usize, ar as usize + tail, aq as usize + tail)
        } else {
            let (ar0, aq0) = chain[idx - 1];
            let (ar1, aq1) = chain[idx];
            (ar0 as usize, aq0 as usize, ar1 as usize, aq1 as usize)
        };
        if r1 <= r0 && q1 <= q0 {
            continue;
        }
        let ref_seg = &reference[r0..r1.min(reference.len())];
        let read_seg = &oriented[q0..q1.min(oriented.len())];
        if ref_seg.len() > LEGACY_MAX_SEG || read_seg.len() > LEGACY_MAX_SEG {
            continue;
        }
        let band = (ref_seg.len().abs_diff(read_seg.len())) + 8;
        let al = banded_align(ref_seg, read_seg, band);
        let mut ri = r0;
        let mut qi = q0;
        let mut pending: Vec<u8> = Vec::new();
        for op in &al.ops {
            match op {
                Op::Match => {
                    if !pending.is_empty() {
                        aln.inserts.push((ri as u32, std::mem::take(&mut pending)));
                    }
                    if qi < oriented.len() {
                        if let Some(code) = base_to_code(oriented[qi]) {
                            aln.matches.push((ri as u32, code));
                        }
                    }
                    ri += 1;
                    qi += 1;
                }
                Op::Del => {
                    if !pending.is_empty() {
                        aln.inserts.push((ri as u32, std::mem::take(&mut pending)));
                    }
                    aln.dels.push(ri as u32);
                    ri += 1;
                }
                Op::Ins => {
                    if qi < oriented.len() {
                        pending.push(oriented[qi]);
                    }
                    qi += 1;
                }
            }
        }
        if !pending.is_empty() {
            aln.inserts.push((ri as u32, pending));
        }
    }
    if aln.matches.is_empty() {
        None
    } else {
        Some(aln)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::ReadType;
    use crate::graph::{Assembly, Contig};

    fn rand_seq(n: usize, mut s: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                code_to_base((s & 3) as u8)
            })
            .collect()
    }

    #[test]
    fn left_align_homopolymer_deletion() {
        // ref AAAAT vs read AAAT: deletion must move to the first A.
        let r = b"CAAAAT";
        let q = b"CAAAT";
        let mut ops = vec![Op::Match, Op::Match, Op::Match, Op::Del, Op::Match, Op::Match];
        left_align(&mut ops, r, q);
        assert_eq!(ops, vec![Op::Match, Op::Del, Op::Match, Op::Match, Op::Match, Op::Match]);
    }

    #[test]
    fn polish_fixes_errors_on_circular_contig() {
        let truth = rand_seq(6000, 0x1234_5678_9abc_def0);
        // Draft with substitutions, an insertion and a deletion.
        let mut draft = truth.clone();
        for &pos in &[500usize, 1500, 3100, 4700] {
            draft[pos] = if draft[pos] == b'A' { b'C' } else { b'A' };
        }
        draft.remove(2500);
        draft.insert(5200, b'G');
        // Reads tile the circle, several spanning the origin.
        let mut reads = Vec::new();
        let mut id = 0;
        for start in (0..6000).step_by(250) {
            for rep in 0..3 {
                let s: Vec<u8> = (0..1800).map(|i| truth[(start + i + rep * 7) % 6000]).collect();
                reads.push(Record {
                    id: format!("r{id}"),
                    seq: if id % 2 == 0 { s } else { revcomp(&s) },
                    qual: Vec::new(),
                });
                id += 1;
            }
        }
        let mut asm = Assembly {
            contigs: vec![Contig {
                name: "c".into(),
                seq: draft,
                reads: vec![],
                circular: true,
                coverage: 0.0,
                multiplicity: 1,
                is_repeat: false,
                path: vec![],
            }],
            links: vec![],
        };
        let p = Params::for_read_type(ReadType::PacbioHifi);
        polish(&mut asm, &reads, &p);
        let got = &asm.contigs[0].seq;
        assert_eq!(got.len(), truth.len());
        // Compare up to rotation (polishing keeps the draft's origin).
        assert_eq!(got, &truth, "polished circle should equal the truth");
        assert!(asm.contigs[0].coverage > 10.0);
    }
}
