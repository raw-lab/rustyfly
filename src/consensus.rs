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
use crate::index::{seq_index, Keep, MinIndex};
use crate::minimizer::{sketch, Minimizer};
use crate::seq::{base_to_code, code_to_base, revcomp};
use crate::store::ReadStore;
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::atomic::{AtomicU16, Ordering};

// ===========================================================================
// Contig-level polishing engine
// ===========================================================================

/// Minimizer index over contigs (or contig ends); payload
/// `contig << 32 | pos << 1 | strand`. Every occurrence is kept: callers skip
/// over-represented minimizers themselves.
pub(crate) fn contig_index(seqs: &[&[u8]], k: usize, w: usize) -> MinIndex {
    seq_index(
        seqs,
        k,
        w,
        Keep {
            min_count: 1,
            max_count: usize::MAX,
        },
    )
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

/// Relative weighting of presence vs absence evidence (percent). Most
/// platforms drop bases more often than they add them, so absence is
/// discounted; PacBio CLR adds bases far more often, so there presence is.
#[derive(Clone, Copy)]
struct Odds {
    /// Insertion decision: inserted weight x `present` vs none x `absent`.
    present: u64,
    absent: u64,
    /// Deletion decision: deletion weight x `del` vs best base x 100.
    del: u64,
    /// Pooled insertions: strings within `pool_len` of the best one's length
    /// count, and the best must carry at least 1/`pool_share` of the column.
    pool_len: usize,
    pool_share: u64,
    /// Absence weight for pooled insertions (percent).
    pool_absent: u64,
}

impl Odds {
    /// `first`: the draft is still a layout of raw read segments, which lack
    /// bases that the reads then report at slightly different places.
    fn for_params(p: &Params, first: bool) -> Odds {
        // One insertion reported by raw reads varies by a few bases; by
        // accurate reads by at most one. (On simulated CLR the shared
        // presence/absence odds measured best too.)
        let raw = matches!(
            p.read_type,
            crate::config::ReadType::NanoRaw | crate::config::ReadType::PacbioRaw
        );
        // Once the draft is a consensus, accurate reads that scatter small
        // insertions around a homopolymer are noise: pooled, those insertions
        // must hold a third of the column and beat the reads without one
        // outright.
        let strict = !raw && !first;
        Odds {
            present: 100,
            absent: ABSENT_PCT,
            del: ABSENT_PCT,
            pool_len: if raw { 3 } else { 1 },
            pool_share: if raw {
                u64::MAX
            } else if strict {
                3
            } else {
                8
            },
            pool_absent: if strict { 100 } else { ABSENT_PCT },
        }
    }
}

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

/// Draft runs shorter than `run_min` are called column by column and, below
/// two bases, take no run-length votes (shifted run boundaries and the
/// 2-base error profile still need them).
fn len_vote_min(run_min: u16) -> u16 {
    run_min.min(2)
}

/// Per-contig quality-weighted vote tallies shared across worker threads.
struct Tally {
    /// Summed weights for A C G T DEL per column (saturating).
    counts: Vec<[AtomicU16; 5]>,
    /// Per draft run of at least `LEN_VOTE_MIN` bases: summed weights of the
    /// read run lengths observed there, as offsets from the draft length
    /// (`LBINS` bins).
    lens: Vec<[AtomicU16; LBINS]>,
    /// Per block of 64 runs: runs with length votes before the block, and
    /// which runs of the block have them.
    rank: Vec<(u32, u64)>,
}

impl Tally {
    fn new(len: usize, runs: &Rle, run_min: u16) -> Self {
        let vote_min = len_vote_min(run_min);
        let mut rank = Vec::with_capacity(runs.n().div_ceil(64));
        let mut n = 0u32;
        for block in runs.len.chunks(64) {
            let mut mask = 0u64;
            for (i, &l) in block.iter().enumerate() {
                if l >= vote_min {
                    mask |= 1 << i;
                }
            }
            rank.push((n, mask));
            n += mask.count_ones();
        }
        Tally {
            counts: (0..len).map(|_| Default::default()).collect(),
            lens: (0..n).map(|_| Default::default()).collect(),
            rank,
        }
    }
    /// Slot of run `run` in `lens`, if it takes length votes.
    #[inline]
    fn slot(&self, run: usize) -> Option<usize> {
        let (base, mask) = *self.rank.get(run >> 6)?;
        let bit = 1u64 << (run & 63);
        (mask & bit != 0).then(|| base as usize + (mask & (bit - 1)).count_ones() as usize)
    }
    #[inline]
    fn add_len(&self, run: usize, bin: usize, w: u32) {
        if let Some(sl) = self.slot(run) {
            let c = &self.lens[sl][bin];
            let cur = c.load(Ordering::Relaxed) as u32;
            if cur + w <= u16::MAX as u32 {
                c.fetch_add(w as u16, Ordering::Relaxed);
            }
        }
    }
    #[inline]
    fn get_lens(&self, run: usize) -> [u32; LBINS] {
        let mut out = [0u32; LBINS];
        if let Some(sl) = self.slot(run) {
            let c = &self.lens[sl];
            for i in 0..LBINS {
                out[i] = c[i].load(Ordering::Relaxed) as u32;
            }
        }
        out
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
    /// Inserted bases ([`pack_ins`]; long ones index the read's own list).
    key: u64,
    /// Weight of the inserted bases (their lowest quality).
    w_ins: u32,
    /// Weight this read contributed to column `col` itself (so the evidence of
    /// reads *without* the insertion can be separated out).
    w_col: u32,
}

/// Inserted strings are stored as one `u64`: the length in the top byte and
/// two bits per base for up to `INS_PACK_MAX` A/C/G/T bases. Anything else
/// (longer, or holding an `N`) is `INS_LONG | index` into a table.
const INS_LONG: u64 = 1 << 63;
const INS_PACK_MAX: usize = 28;

fn pack_ins(s: &[u8]) -> Option<u64> {
    if s.len() > INS_PACK_MAX {
        return None;
    }
    let mut k = 0u64;
    for (i, &b) in s.iter().enumerate() {
        k |= (base_to_code(b)? as u64) << (2 * i);
    }
    Some((s.len() as u64) << 56 | k)
}

/// Length of a stored insertion.
fn ins_len(key: u64, long: &[Vec<u8>]) -> usize {
    if key & INS_LONG != 0 {
        long[(key & 0xffff_ffff) as usize].len()
    } else {
        (key >> 56) as usize
    }
}

/// Bases of a stored insertion.
fn unpack_ins(key: u64, long: &[Vec<u8>]) -> Vec<u8> {
    if key & INS_LONG != 0 {
        return long[(key & 0xffff_ffff) as usize].clone();
    }
    (0..(key >> 56) as usize)
        .map(|i| code_to_base((key >> (2 * i) & 3) as u8))
        .collect()
}

/// Whether a stored insertion is made only of base `b`.
fn ins_all(key: u64, b: u8, long: &[Vec<u8>]) -> bool {
    let n = ins_len(key, long);
    n > 0 && unpack_ins(key, long).iter().all(|&x| x == b)
}

/// A read laid on a contig.
struct Placed {
    contig: u32,
    /// Insertion events.
    ins: Vec<InsEvent>,
    /// Insertions too long to pack, indexed by their events' keys.
    long: Vec<Vec<u8>>,
    /// Bases aligned (for coverage bookkeeping).
    aligned: u64,
}

/// Columns a targeted round may change, and the regions they form.
struct Active {
    /// Per contig: bitset of columns open to change.
    cols: Vec<Vec<u64>>,
    /// Per contig: sorted, disjoint regions `[start, end)`.
    regions: Vec<Vec<(u32, u32)>>,
}

impl Active {
    #[inline]
    fn has(&self, c: usize, col: usize) -> bool {
        self.cols[c]
            .get(col >> 6)
            .is_some_and(|w| w >> (col & 63) & 1 == 1)
    }
    /// Whether any column of `[a, b)` (wrapped into a contig of length `l`)
    /// is open.
    fn any(&self, c: usize, a: i64, b: i64, l: i64) -> bool {
        if b - a >= l {
            return !self.regions[c].is_empty();
        }
        let (a, b) = (a.rem_euclid(l), a.rem_euclid(l) + (b - a));
        let hit = |x: i64, y: i64| {
            let r = &self.regions[c];
            let i = r.partition_point(|w| (w.1 as i64) <= x);
            i < r.len() && (r[i].0 as i64) < y
        };
        if b <= l {
            hit(a, b)
        } else {
            hit(a, l) || hit(0, b - l)
        }
    }
    /// Regions around the columns of the previous pass that changed.
    fn around(maps: &[Vec<u32>], olds: &[Vec<u8>], news: &[Vec<u8>], margin: u32) -> Active {
        let mut cols = Vec::with_capacity(news.len());
        let mut regions = Vec::with_capacity(news.len());
        for ((pm, old), new) in maps.iter().zip(olds).zip(news) {
            let nl = new.len() as u32;
            let mut reg: Vec<(u32, u32)> = Vec::new();
            for i in 0..old.len() {
                let (a, b) = (pm[i] as usize, pm[i + 1] as usize);
                if b == a + 1 && new.get(a) == Some(&old[i]) {
                    continue;
                }
                let (s, e) = (
                    (a as u32).saturating_sub(margin),
                    (b as u32 + margin).min(nl),
                );
                match reg.last_mut() {
                    Some(l) if s <= l.1 => l.1 = l.1.max(e),
                    _ => reg.push((s, e)),
                }
            }
            let mut bits = vec![0u64; new.len().div_ceil(64)];
            for &(s, e) in &reg {
                for col in s..e {
                    bits[col as usize >> 6] |= 1 << (col & 63);
                }
            }
            cols.push(bits);
            regions.push(reg);
        }
        Active { cols, regions }
    }
    fn covered(&self) -> u64 {
        self.regions
            .iter()
            .flatten()
            .map(|r| (r.1 - r.0) as u64)
            .sum()
    }
}

/// Maximum segment length between anchors that we will align.
const MAX_SEG: usize = 3000;
/// Largest alignment matrix (cells) spent on one inter-anchor segment.
const MAX_CELLS: usize = 1 << 22;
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

/// A read placement: contig, strand, and colinear anchors
/// `(read_pos, contig_pos_unwrapped)` on the oriented read.
pub(crate) type Placement = (u32, bool, Vec<(u32, i64)>);

/// Place one read: choose contig/strand/diagonal and return the colinear
/// anchors `(read_pos, contig_pos_unwrapped)` on the oriented read, best
/// placement first; with `ends`, also the secondary placements of a read
/// that runs off the end of another linear contig. Where two contig
/// ends overlap (a fork left by the two haplotypes, a repeat the graph could
/// not cross), each read is otherwise counted only on the contig it shares
/// most sequence with, and the last read-length of each contig is polished
/// from a dwindling share of the reads.
#[allow(clippy::too_many_arguments)]
pub(crate) fn place_read_ends(
    read: &[u8],
    idx: &MinIndex,
    seqs: &[&[u8]],
    circ: &[bool],
    k: usize,
    w: usize,
    eps: i64,
    seed: u64,
    ends: bool,
) -> Vec<Placement> {
    let sk: Vec<Minimizer> = sketch(read, k, w);
    if sk.is_empty() {
        return Vec::new();
    }
    let rl = read.len() as i64;
    // (contig<<1|rev, diag, rpos, weight): a hit weighs 1/occurrence, so a
    // read inside a duplicated stretch (two haplotigs, a doubled element)
    // still places on one of its copies instead of on none.
    let mut hits: Vec<(u64, i64, u32, u32)> = Vec::with_capacity(sk.len());
    for m in &sk {
        let occ = idx.get(m.hash);
        if occ.is_empty() || occ.len() > MAX_OCC {
            continue;
        }
        let unique = (1000 / occ.len()) as u32;
        for e in occ.iter() {
            let c = (e >> 32) as u32;
            let cpos = ((e >> 1) & 0x7fff_ffff) as i64;
            let rev = m.strand != (e & 1 == 1);
            let rpos = if rev {
                rl - m.pos as i64 - k as i64
            } else {
                m.pos as i64
            };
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
                hits.push((
                    ((c as u64) << 1) | rev as u64,
                    diag + l,
                    rpos as u32,
                    unique,
                ));
            }
        }
    }
    if hits.is_empty() {
        return Vec::new();
    }
    hits.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
    // Densest diagonal window per (contig, strand), scored by hit weight;
    // equal scores (exact copies) are split between copies by a hash of the
    // read so each copy gets a share of the reads.
    let tie = |key: u64| -> u64 {
        (seed ^ key.wrapping_mul(0x9E37_79B9_7F4A_7C15)).wrapping_mul(0xD6E8_FEB8_6659_FD93) >> 32
    };
    let mut windows: Vec<(u32, u64, usize, usize)> = Vec::new(); // (score, tie, lo, hi)
    let mut g = 0usize;
    while g < hits.len() {
        let mut ge = g + 1;
        while ge < hits.len() && hits[ge].0 == hits[g].0 {
            ge += 1;
        }
        let tk = tie(hits[g].0);
        let mut lo = g;
        let mut score = 0u32;
        let mut gbest: Option<(u32, usize, usize)> = None;
        for hi in g..ge {
            score += hits[hi].3;
            while hits[hi].1 - hits[lo].1 > eps {
                score -= hits[lo].3;
                lo += 1;
            }
            if gbest.is_none_or(|b| score > b.0) {
                gbest = Some((score, lo, hi));
            }
        }
        if let Some((sc, l, h)) = gbest {
            windows.push((sc, tk, l, h));
        }
        g = ge;
    }
    let bi = match (0..windows.len()).max_by_key(|&i| (windows[i].0, windows[i].1)) {
        Some(i) => i,
        None => return Vec::new(),
    };
    if windows[bi].0 < 3000 {
        return Vec::new();
    }
    let chain_at = |lo: usize, hi: usize| -> Option<Placement> {
        let key = hits[lo].0;
        let contig = (key >> 1) as u32;
        let rev = key & 1 == 1;
        // Widen the diagonal window by the drift a long noisy read can show
        // against the contig (a few percent of its length); the chaining DP
        // follows the drift.
        let clen = seqs[contig as usize].len() as i64;
        let mut drift = (rl / 16).max(eps);
        if circ[contig as usize] {
            drift = drift.min(clen / 4);
        }
        let (d_lo, d_hi) = (hits[lo].1 - drift, hits[hi].1 + drift);
        let g0 = hits.partition_point(|h| h.0 < key);
        let g1 = hits.partition_point(|h| h.0 <= key);
        let mut pairs: Vec<(u32, u32)> = hits[g0..g1]
            .iter()
            .filter(|h| h.1 >= d_lo && h.1 <= d_hi)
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
    };
    let mut out: Vec<Placement> = Vec::new();
    let (_, _, blo, bhi) = windows[bi];
    match chain_at(blo, bhi) {
        Some(pl) => out.push(pl),
        None => return out,
    }
    if ends {
        let primary = out[0].0;
        let mut sec: Vec<(u32, usize, usize)> = windows
            .iter()
            .enumerate()
            .filter(|&(i, wd)| {
                let c = (hits[wd.2].0 >> 1) as usize;
                if i == bi
                    || c as u32 == primary
                    || circ[c]
                    || wd.0 < 3000
                    || 4 * wd.0 < windows[bi].0
                {
                    return false;
                }
                // The read must run off one of the contig's ends.
                let diag = hits[(wd.2 + wd.3) / 2].1;
                diag < -1000 || diag + rl > seqs[c].len() as i64 + 1000
            })
            .map(|(_, wd)| (wd.0, wd.2, wd.3))
            .collect();
        sec.sort_unstable_by_key(|s| std::cmp::Reverse(s.0));
        for &(_, lo, hi) in sec.iter().take(2) {
            if let Some(pl) = chain_at(lo, hi) {
                out.push(pl);
            }
        }
    }
    out
}

/// Align a placed read segment-by-segment, left-normalize and vote.
#[allow(clippy::too_many_arguments)]
fn align_and_vote(
    oriented: &[u8],
    anchors: &[(u32, i64)],
    seq: &[u8],
    runs: &Rle,
    circular: bool,
    k: usize,
    qual: &[u8],
    wdiv: u32,
    tally: &Tally,
    ins_out: &mut Vec<InsEvent>,
    long_out: &mut Vec<Vec<u8>>,
    active: Option<(&Active, usize)>,
) -> u64 {
    let l = seq.len() as i64;
    // Targeted rounds: only columns open to change take votes.
    let open = |col: usize| active.is_none_or(|(a, c)| a.has(c, col));
    let mut aligned = 0u64;
    // Homopolymer runs of the read: each draft run it covers gets one vote
    // for the length of the read run found there (whatever the base-level
    // alignment did at the run's edges).
    let rr = Rle::new(oriented);
    let n_rr = rr.n();
    // (read run, draft run) pairs sharing a matched base, in alignment order.
    let mut pairs: Vec<(u32, u32)> = Vec::new();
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
    let flush = |ops: &mut Vec<Op>,
                 a0: (u32, i64),
                 a1: (u32, i64),
                 extra: usize,
                 ins_out: &mut Vec<InsEvent>,
                 long_out: &mut Vec<Vec<u8>>,
                 pairs: &mut Vec<(u32, u32)>|
     -> u64 {
        let mut key_of = |pend: &mut Vec<u8>| -> u64 {
            match pack_ins(pend) {
                Some(k) => {
                    pend.clear();
                    k
                }
                None => {
                    long_out.push(std::mem::take(pend));
                    INS_LONG | (long_out.len() - 1) as u64
                }
            }
        };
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
        let mut drun = runs.run_at(c0.rem_euclid(l) as u32);
        let mut qrun = rr.run_at(r0 as u32);
        for op in ops.iter() {
            match op {
                Op::Match => {
                    let w = qw(q_at(r0 + y));
                    // Run bookkeeping (both sides advance monotonically).
                    let colu = (c0 + x as i64).rem_euclid(l) as u32;
                    if colu < runs.start[drun] {
                        drun = 0; // wrapped past the origin
                    }
                    while runs.start[drun + 1] <= colu {
                        drun += 1;
                    }
                    let qp = (r0 + y) as u32;
                    while rr.start[qrun + 1] <= qp {
                        qrun += 1;
                    }
                    if qseg[y] == runs.base[drun] && qrun > 0 && qrun + 1 < n_rr {
                        let pr = (qrun as u32, drun as u32);
                        if pairs.last() != Some(&pr) {
                            pairs.push(pr);
                        }
                    }
                    let col = (c0 + x as i64).rem_euclid(l) as usize;
                    let take = open(col);
                    if !pend.is_empty() {
                        if take {
                            let key = key_of(&mut pend);
                            ins_out.push(InsEvent {
                                col: col as u32,
                                key,
                                w_ins: pend_w,
                                w_col: w,
                            });
                        } else {
                            pend.clear();
                        }
                        pend_w = u32::MAX;
                    }
                    if let Some(code) = base_to_code(qseg[y]) {
                        if take {
                            tally.add(col, code as usize, w);
                        }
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
                    let col = (c0 + x as i64).rem_euclid(l) as usize;
                    let take = open(col);
                    if !pend.is_empty() {
                        if take {
                            let key = key_of(&mut pend);
                            ins_out.push(InsEvent {
                                col: col as u32,
                                key,
                                w_ins: pend_w,
                                w_col: w,
                            });
                        } else {
                            pend.clear();
                        }
                        pend_w = u32::MAX;
                    }
                    if take {
                        tally.add(col, 4, w);
                    }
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
            aligned += flush(
                &mut ops,
                anchors[block_start],
                anchors[i],
                k,
                ins_out,
                long_out,
                &mut pairs,
            );
            break;
        }
        let (ra, ca) = anchors[i];
        let (rb, cb) = anchors[i + 1];
        let qa = ra as usize;
        let qb = rb as usize;
        let rlen = (cb - ca) as usize;
        let qlen = qb - qa;
        let ok_bounds = qb <= oriented.len() && (circular || (ca >= 0 && cb <= l));
        let wanted = active.is_none_or(|(a, c)| a.any(c, ca, cb + k as i64, l));
        let mut done = false;
        if ok_bounds && wanted && rlen <= MAX_SEG && qlen <= MAX_SEG {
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
                    ops.extend(std::iter::repeat_n(Op::Match, rlen));
                    done = true;
                } else {
                    // Band: the length difference plus slack for noise (the
                    // aligner widens it by the difference again). Segments
                    // whose matrix would be huge (a structural difference
                    // between haplotypes, a repeat-masked stretch) are left
                    // out of the vote rather than aligned at great cost.
                    let diff = rs.len().abs_diff(qs.len());
                    let band = diff + 16;
                    let cells = rs.len().max(qs.len()) * (2 * (band + diff) + 1);
                    if diff <= MAX_SEG / 4 && cells <= MAX_CELLS {
                        let al = banded_align(rs, qs, band);
                        ops.extend_from_slice(&al.ops);
                        done = true;
                    }
                }
            }
        }
        if !done {
            // Unalignable gap: close the current block at anchor i.
            for _ in 0..k {
                ops.push(Op::Match);
            }
            aligned += flush(
                &mut ops,
                anchors[block_start],
                anchors[i],
                k,
                ins_out,
                long_out,
                &mut pairs,
            );
            block_start = i + 1;
        }
    }
    // A run length vote needs a one-to-one read run <-> draft run match: a
    // read run spread over two draft runs (draft split by an error) or two
    // read runs inside one draft run say nothing reliable about lengths.
    for (i, &(q, d)) in pairs.iter().enumerate() {
        let clash = |o: &(u32, u32)| o.0 == q || o.1 == d;
        if (i > 0 && clash(&pairs[i - 1])) || (i + 1 < pairs.len() && clash(&pairs[i + 1])) {
            continue;
        }
        let (q, d) = (q as usize, d as usize);
        if !(runs.start[d]..runs.start[d + 1]).all(|col| open(col as usize)) {
            continue;
        }
        let w = qw(q_at(rr.start[q] as usize));
        let off = (rr.len[q] as i32 - runs.len[d] as i32).clamp(-LOFF, LBINS as i32 - 1 - LOFF);
        tally.add_len(d, (off + LOFF) as usize, w);
    }
    aligned
}

// ===========================================================================
// Run-length (homopolymer-compressed) voting
// ===========================================================================
//
// Long-read errors are dominated by homopolymer *length* errors, and a read
// with a correct run next to a mis-called one is often aligned base-by-base
// as a substitution (e.g. draft TGCCCC vs read TGGCCC), so per-base votes
// smear one length error over neighbouring columns. Here draft and reads are
// run-length encoded: alignment happens between runs (whose bases rarely
// disagree), every matched run votes for its exact length, and the consensus
// takes the best-supported base per run and the best-supported length per
// run independently.

/// Run-length encoding of a sequence.
struct Rle {
    base: Vec<u8>,
    len: Vec<u16>,
    /// Raw start of each run, then the raw length.
    start: Vec<u32>,
}

impl Rle {
    fn new(seq: &[u8]) -> Rle {
        let cap = if seq.is_empty() {
            0
        } else {
            1 + seq.windows(2).filter(|w| w[0] != w[1]).count()
        };
        let (mut base, mut len, mut start) = (
            Vec::with_capacity(cap),
            Vec::with_capacity(cap),
            Vec::with_capacity(cap + 1),
        );
        let mut i = 0usize;
        while i < seq.len() {
            let b = seq[i];
            let mut j = i + 1;
            while j < seq.len() && seq[j] == b && j - i < u16::MAX as usize {
                j += 1;
            }
            base.push(b);
            len.push((j - i) as u16);
            start.push(i as u32);
            i = j;
        }
        start.push(seq.len() as u32);
        Rle { base, len, start }
    }
    #[inline]
    fn n(&self) -> usize {
        self.base.len()
    }
    /// Run containing raw position `p`.
    #[inline]
    fn run_at(&self, p: u32) -> usize {
        self.start.partition_point(|&s| s <= p).saturating_sub(1)
    }
}

/// Length-vote bins: draft length + (-LOFF ..= LBINS-1-LOFF).
const LBINS: usize = 8;
const LOFF: i32 = 3;

/// Longest run length with its own error profile (longer runs share it).
const MODEL_MAXL: usize = 24;

/// Homopolymer length-error model learned from the data in each pass:
/// `P(observed = true + d | true length)` from the votes of all draft runs of
/// each length (the draft is right at nearly every run, so the pooled votes
/// are the platform's error profile: ONT under-calls long runs, CLR over-calls,
/// HiFi rarely errs). Each run then gets its maximum-likelihood true length
/// given its own votes, rather than the plain majority, so a systematic bias
/// is corrected instead of reproduced.
#[derive(Clone)]
pub(crate) struct RunModel {
    /// `ln P(d | L)` for L in 1..=MODEL_MAXL, d in bins.
    logp: Vec<[f64; LBINS]>,
    /// Log-likelihood margin (weight units x nats) required to change a run.
    penalty: f64,
}

impl RunModel {
    fn learn(runs: &[Rle], tallies: &[Tally], wdiv: u32) -> RunModel {
        let mut h = vec![[0f64; LBINS]; MODEL_MAXL + 1];
        for (r, t) in runs.iter().zip(tallies) {
            for j in 0..r.n() {
                let l = (r.len[j] as usize).min(MODEL_MAXL);
                let v = t.get_lens(j);
                for (d, &x) in v.iter().enumerate() {
                    h[l][d] += x as f64;
                }
            }
        }
        // Single bases take no length votes: give them the 2-base profile.
        let t1: f64 = h[1].iter().sum();
        let t2: f64 = h[2].iter().sum();
        if t1 < 1000.0 && t2 > 0.0 {
            let row = h[2];
            for d in 0..LBINS {
                h[1][d] += row[d] / t2 * (1000.0 - t1);
            }
        }
        // Lengths with little data borrow from the nearest shorter length.
        for l in 2..=MODEL_MAXL {
            let tot: f64 = h[l].iter().sum();
            if tot < 1000.0 {
                let prev = h[l - 1];
                let ptot: f64 = prev.iter().sum();
                if ptot > 0.0 {
                    for d in 0..LBINS {
                        h[l][d] += prev[d] / ptot * (1000.0 - tot);
                    }
                }
            }
        }
        let logp = h
            .iter()
            .map(|row| {
                let tot: f64 = row.iter().sum::<f64>() + LBINS as f64 * 0.5;
                let mut out = [0f64; LBINS];
                for d in 0..LBINS {
                    out[d] = ((row[d] + 0.5) / tot).ln();
                }
                out
            })
            .collect();
        RunModel {
            logp,
            penalty: 2.0 * (DEFAULT_Q as f64 / wdiv as f64).max(1.0),
        }
    }

    /// `ln P(observed - true = obs_minus_true | true length)`.
    #[inline]
    pub(crate) fn lp(&self, true_len: i32, obs_minus_true: i32) -> f64 {
        let l = (true_len.max(1) as usize).min(MODEL_MAXL);
        let k = obs_minus_true + LOFF;
        if k < 0 || k >= LBINS as i32 {
            (1e-4f64).ln()
        } else {
            self.logp[l][k as usize]
        }
    }

    /// Offset from the draft length `dl` of the most likely true length,
    /// given vote weights `v` over observed offsets from `dl`.
    fn best_length(&self, dl: i32, v: &[u32; LBINS]) -> i32 {
        let ll = |t: i32| -> f64 {
            let tl = dl + t;
            v.iter()
                .enumerate()
                .filter(|(_, &x)| x > 0)
                .map(|(k, &x)| x as f64 * self.lp(tl, k as i32 - LOFF - t))
                .sum()
        };
        // Only ambiguous runs are re-decided: the draft length must lack a
        // clear majority and the alternative must itself be well observed.
        // (The model is learned from these very drafts and the votes are not
        // independent, so a confident majority is never overruled.)
        let total: u64 = v.iter().map(|&x| x as u64).sum();
        if total == 0 || v[LOFF as usize] as u64 * 100 >= total * 65 {
            return 0;
        }
        let base = ll(0);
        let mut best = (0i32, base);
        for t in -LOFF..(LBINS as i32 - LOFF) {
            if t == 0 || dl + t < 1 || (v[(t + LOFF) as usize] as u64) * 100 < total * 25 {
                continue;
            }
            let x = ll(t);
            if x > best.1 && x - base > self.penalty {
                best = (t, x);
            }
        }
        best.0
    }
}

/// Insertion evidence of one column dropped by pruning: summed insertion
/// weight by inserted length (1..=8, longer in the last bin) and the
/// carrying reads' column weight, still evidence that *an* insertion of
/// about that size is present.
#[derive(Clone, Copy, Default)]
struct Pruned {
    ins: [u32; 8],
    col: u32,
}

/// Insertions observed before the columns of one draft, as flat arrays
/// sorted by column (~16 bytes per column and per string): per column the
/// summed column weight of every read carrying *some* insertion there, and
/// per inserted string `(bases (packed), summed insertion weight, summed
/// column weight)`.
struct InsTable {
    cols: Vec<u32>,
    carried: Vec<u32>,
    /// Start of each column's strings in `strings`, plus the end.
    first: Vec<u32>,
    strings: Vec<(u64, u32, u32)>,
    /// Per column: index into `pruned`, `u32::MAX` if nothing was pruned.
    pruned_ix: Vec<u32>,
    pruned: Vec<Pruned>,
}

/// One column of an [`InsTable`].
#[derive(Clone, Copy)]
struct InsCol<'a> {
    carried: u32,
    strings: &'a [(u64, u32, u32)],
    pruned: Pruned,
}

impl InsCol<'_> {
    /// Pruned insertion weight for inserted lengths within `tol` of `len`
    /// (all lengths when `len == 0`).
    fn pruned_near(&self, len: usize, tol: usize) -> u64 {
        self.pruned
            .ins
            .iter()
            .enumerate()
            .filter(|(i, _)| len == 0 || (i + 1).abs_diff(len.min(8)) <= tol)
            .map(|(_, &w)| w as u64)
            .sum()
    }
}

/// One read's insertion as gathered for merging: `(column, key, insertion
/// weight, column weight)`.
type InsVote = (u32, u64, u32, u32);

impl InsTable {
    fn new() -> InsTable {
        InsTable {
            cols: Vec::new(),
            carried: Vec::new(),
            first: vec![0],
            strings: Vec::new(),
            pruned_ix: Vec::new(),
            pruned: Vec::new(),
        }
    }
    #[inline]
    fn len(&self) -> usize {
        self.cols.len()
    }
    #[inline]
    fn at(&self, i: usize) -> InsCol<'_> {
        InsCol {
            carried: self.carried[i],
            strings: &self.strings[self.first[i] as usize..self.first[i + 1] as usize],
            pruned: match self.pruned_ix[i] {
                u32::MAX => Pruned::default(),
                x => self.pruned[x as usize],
            },
        }
    }
    fn get(&self, col: u32) -> Option<InsCol<'_>> {
        self.cols.binary_search(&col).ok().map(|i| self.at(i))
    }
    /// Add a batch of insertion votes (any order).
    fn merge(&mut self, votes: &mut [InsVote]) {
        if votes.is_empty() {
            return;
        }
        votes.sort_unstable_by_key(|v| (v.0, v.1));
        let (mut new_cols, mut new_strings) = (0usize, 0usize);
        for (i, v) in votes.iter().enumerate() {
            if i == 0 || v.0 != votes[i - 1].0 {
                new_cols += 1;
            }
            if i == 0 || (v.0, v.1) != (votes[i - 1].0, votes[i - 1].1) {
                new_strings += 1;
            }
        }
        let n_old = self.cols.len();
        let mut out = InsTable {
            cols: Vec::with_capacity(n_old + new_cols),
            carried: Vec::with_capacity(n_old + new_cols),
            first: Vec::with_capacity(n_old + new_cols + 1),
            strings: Vec::with_capacity(self.strings.len() + new_strings),
            pruned_ix: Vec::with_capacity(n_old + new_cols),
            pruned: Vec::with_capacity(self.pruned.len()),
        };
        out.first.push(0);
        let (mut i, mut j) = (0usize, 0usize);
        while i < n_old || j < votes.len() {
            let c_old = self.cols.get(i).copied();
            let c_new = votes.get(j).map(|v| v.0);
            let col = match (c_old, c_new) {
                (Some(a), Some(b)) => a.min(b),
                (Some(a), None) => a,
                (None, Some(b)) => b,
                (None, None) => break,
            };
            let s0 = out.strings.len();
            let mut carried = 0u32;
            let mut pr = u32::MAX;
            if c_old == Some(col) {
                let e = self.at(i);
                carried = e.carried;
                out.strings.extend_from_slice(e.strings);
                if self.pruned_ix[i] != u32::MAX {
                    out.pruned.push(e.pruned);
                    pr = (out.pruned.len() - 1) as u32;
                }
                i += 1;
            }
            let old_end = out.strings.len();
            while j < votes.len() && votes[j].0 == col {
                let key = votes[j].1;
                let (mut wi, mut wc) = (0u32, 0u32);
                while j < votes.len() && votes[j].0 == col && votes[j].1 == key {
                    wi = wi.saturating_add(votes[j].2);
                    wc = wc.saturating_add(votes[j].3);
                    j += 1;
                }
                carried = carried.saturating_add(wc);
                match out.strings[s0..old_end].iter_mut().find(|x| x.0 == key) {
                    Some(x) => {
                        x.1 = x.1.saturating_add(wi);
                        x.2 = x.2.saturating_add(wc);
                    }
                    None => out.strings.push((key, wi, wc)),
                }
            }
            out.cols.push(col);
            out.carried.push(carried);
            out.first.push(out.strings.len() as u32);
            out.pruned_ix.push(pr);
        }
        *self = out;
    }
    /// Drop inserted strings that can no longer win: below a sixth of their
    /// column's weight once the column holds at least `min_tot`. A real
    /// insertion is carried by about half the reads or more at any point of
    /// the read stream, so only sequencing noise is removed. Their weight is
    /// kept by length in [`Pruned`], so the "no insertion" evidence is
    /// unchanged. Returns the strings left.
    fn prune(&mut self, total_at: &dyn Fn(u32) -> u64, min_tot: u64, long: &[Vec<u8>]) -> usize {
        let mut strings = Vec::with_capacity(self.strings.len());
        let mut first = Vec::with_capacity(self.first.len());
        first.push(0u32);
        for i in 0..self.cols.len() {
            let (a, b) = (self.first[i] as usize, self.first[i + 1] as usize);
            let tot = total_at(self.cols[i]);
            let weak = |st: &(u64, u32, u32)| (st.1 as u64) * 6 < tot;
            if tot >= min_tot && self.strings[a..b].iter().any(weak) {
                let mut pr = match self.pruned_ix[i] {
                    u32::MAX => Pruned::default(),
                    x => self.pruned[x as usize],
                };
                for st in &self.strings[a..b] {
                    if weak(st) {
                        let bin = ins_len(st.0, long).clamp(1, 8) - 1;
                        pr.ins[bin] = pr.ins[bin].saturating_add(st.1);
                        pr.col = pr.col.saturating_add(st.2);
                    } else {
                        strings.push(*st);
                    }
                }
                match self.pruned_ix[i] {
                    u32::MAX => {
                        self.pruned.push(pr);
                        self.pruned_ix[i] = (self.pruned.len() - 1) as u32;
                    }
                    x => self.pruned[x as usize] = pr,
                }
            } else {
                strings.extend_from_slice(&self.strings[a..b]);
            }
            first.push(strings.len() as u32);
        }
        self.strings = strings;
        self.first = first;
        self.strings.len()
    }
}

/// The string inserted before a column, if insertions there outweigh their
/// absence. Presence is judged on *all* carried insertions (noisy reads
/// report one true insertion as many slightly different strings), the
/// string itself is the best-supported one. Strings made only of `skip`
/// (extensions of the following homopolymer run, voted on as run lengths)
/// are left out.
fn insertion_call(
    im: InsCol<'_>,
    total: u64,
    skip: Option<u8>,
    odds: Odds,
    long: &[Vec<u8>],
) -> Option<u64> {
    let pure = |k: u64| skip.is_some_and(|b| ins_all(k, b, long));
    let (mut w_ins, mut w_col) = (0u64, 0u64);
    let mut best: Option<&(u64, u32, u32)> = None;
    for st in im.strings {
        if pure(st.0) {
            continue;
        }
        w_ins += st.1 as u64;
        w_col += st.2 as u64;
        if best.is_none_or(|b| {
            st.1 > b.1 || (st.1 == b.1 && unpack_ins(st.0, long) < unpack_ins(b.0, long))
        }) {
            best = Some(st);
        }
    }
    w_ins += im.pruned_near(0, 0);
    w_col += im.pruned.col as u64;
    let w_none = total.saturating_sub(w_col);
    if total > 0 && w_ins * odds.present > w_none * odds.absent {
        best.map(|b| b.0)
    } else {
        None
    }
}

/// A read's placement kept between rounds: contig, strand, and exact anchors
/// `(oriented read position, contig position)` about `TRACK_STEP` contig
/// bases apart (contig positions unwrapped on circles, so they increase).
/// Later rounds and the re-scoring map the anchors through each round's
/// column map and check them against the new draft, instead of placing the
/// read again (sketching, index lookups and chaining).
#[derive(Clone)]
pub(crate) struct Track {
    pub(crate) contig: u32,
    pub(crate) rev: bool,
    pub(crate) anchors: Vec<(u32, i32)>,
}

/// Contig bases between kept anchors of a [`Track`].
const TRACK_STEP: i64 = 100;
/// Contigs at least this long are polished without tracks (positions must
/// fit an `i32` when unwrapped).
const TRACK_MAX_LEN: usize = 1 << 30;

/// Every `TRACK_STEP`-th anchor of a chain, plus its two ends.
fn sparse_anchors(anchors: &[(u32, i64)]) -> Vec<(u32, i32)> {
    let mut out = Vec::with_capacity(anchors.len() / 8 + 2);
    let mut last = i64::MIN;
    for (i, &(r, c)) in anchors.iter().enumerate() {
        if i == 0 || i + 1 == anchors.len() || c - last >= TRACK_STEP {
            out.push((r, c as i32));
            last = c;
        }
    }
    out
}

/// Move tracks from the drafts of one round (lengths `old_lens`) to the next,
/// through the round's column maps. Anchors whose column was deleted or no
/// longer increase are dropped.
fn remap_tracks(tracks: &mut [Vec<Track>], maps: &[Vec<u32>], old_lens: &[usize], circ: &[bool]) {
    tracks.par_iter_mut().for_each(|ts| {
        for t in ts.iter_mut() {
            let c = t.contig as usize;
            let pm = &maps[c];
            let lo = old_lens[c] as i64;
            if pm.len() != old_lens[c] + 1 || lo == 0 {
                t.anchors.clear();
                continue;
            }
            let ln = *pm.last().unwrap() as i64;
            let mut last = i64::MIN;
            t.anchors.retain_mut(|a| {
                let cpos = a.1 as i64;
                let (q, rem) = (cpos.div_euclid(lo), cpos.rem_euclid(lo) as usize);
                if q != 0 && !circ[c] {
                    return false;
                }
                // A deleted column maps onto its successor: keep only
                // columns that survived.
                if pm[rem + 1] == pm[rem] {
                    return false;
                }
                let np = pm[rem] as i64 + q * ln;
                if np <= last || np >= i32::MAX as i64 {
                    return false;
                }
                last = np;
                a.1 = np as i32;
                true
            });
        }
        ts.retain(|t| t.anchors.len() >= 2);
    });
}

/// The anchors of a track that are still exact `k`-mer matches between the
/// oriented read and the draft.
pub(crate) fn verified_anchors(
    anchors: &[(u32, i32)],
    oriented: &[u8],
    draft: &[u8],
    circular: bool,
    k: usize,
) -> Vec<(u32, i64)> {
    let l = draft.len();
    anchors
        .iter()
        .filter(|&&(r, c)| {
            let r = r as usize;
            if r + k > oriented.len() || l == 0 {
                return false;
            }
            let c = c as i64;
            if !circular && (c < 0 || c as usize + k > l) {
                return false;
            }
            let c0 = c.rem_euclid(l as i64) as usize;
            (0..k).all(|i| draft[(c0 + i) % l] == oriented[r + i])
        })
        .map(|&(r, c)| (r, c as i64))
        .collect()
}

/// How a voting pass finds its reads on the drafts.
#[derive(Clone, Copy)]
struct Reuse<'a> {
    /// Tracks of every read of the pass (in order) from earlier rounds.
    tracks: &'a [Vec<Track>],
    /// Targeted round: vote only in these regions, with this error model.
    target: Option<(&'a Active, &'a RunModel)>,
}

/// Result of one polishing / placement pass over a group of contigs.
struct PassResult {
    new_seqs: Vec<Vec<u8>>,
    depth: Vec<f64>,
    members: Vec<Vec<u32>>,
    /// Uncertain windows of each new sequence (for [`crate::rescore`]).
    windows: Vec<Vec<(u32, u32)>>,
    /// Homopolymer length-error model learned in this pass.
    model: Option<RunModel>,
    /// Draft columns whose call changed.
    edits: usize,
    /// Per contig: output position of each draft column (length + 1).
    pos_maps: Vec<Vec<u32>>,
    /// Per read of the pass (in order), from a full voting pass: its
    /// placements as tracks (empty otherwise).
    tracks: Vec<Vec<Track>>,
}

/// Read bases aligned per parallel chunk (bounds the per-read insertion
/// events held before they are merged).
const CHUNK_BASES: usize = 48 << 20;

/// Consecutive ranges of `reads` holding about `CHUNK_BASES` bases each.
fn read_chunks(reads: &[u32], store: &ReadStore) -> Vec<std::ops::Range<usize>> {
    let mut out = Vec::new();
    let (mut s, mut acc) = (0usize, 0usize);
    for (i, &r) in reads.iter().enumerate() {
        acc += store.read_len((r & !GUEST) as usize);
        if acc >= CHUNK_BASES {
            out.push(s..i + 1);
            s = i + 1;
            acc = 0;
        }
    }
    if s < reads.len() {
        out.push(s..reads.len());
    }
    out
}
/// Read-id flag: a guest read, placed primarily in another contig group.
const GUEST: u32 = 1 << 31;
/// Stored insertion strings (per 16 contig bases) before weak ones are
/// pruned; each costs ~100 bytes.
const INS_PRUNE_PER_16_BASES: usize = 1;

#[allow(clippy::too_many_arguments)]
fn polish_pass(
    seqs: &[Vec<u8>],
    circ: &[bool],
    store: &ReadStore,
    reads: &[u32],
    p: &Params,
    update: bool,
    first: bool,
    wdiv: u32,
    reuse: Option<Reuse<'_>>,
) -> PassResult {
    let (k, w) = (p.polish_k, p.polish_w);
    let target = reuse.and_then(|r| r.target);
    let active = target.map(|t| t.0);
    let eps = p.diag_eps as i64;
    let use_runs = p.polish_rle && std::env::var_os("RUSTYFLY_RAW_POLISH").is_none();
    let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
    // Targeted rounds reuse the tracks of earlier rounds: no index needed.
    let idx = if reuse.is_none() {
        contig_index(&refs, k, w)
    } else {
        contig_index(&[], k, w)
    };
    let keep_tracks = update && reuse.is_none() && seqs.iter().all(|s| s.len() < TRACK_MAX_LEN);
    let runs: Vec<Rle> = if update {
        seqs.par_iter().map(|s| Rle::new(s)).collect()
    } else {
        Vec::new()
    };
    let tallies: Vec<Tally> = if update {
        seqs.iter()
            .zip(&runs)
            .map(|(s, r)| Tally::new(s.len(), r, p.polish_run_min))
            .collect()
    } else {
        Vec::new()
    };
    let col_total =
        |ci: usize, col: usize| -> u64 { tallies[ci].get(col).iter().map(|&x| x as u64).sum() };

    // Overlapping contig ends share the reads that span them. Not across
    // strains (metagenomes) or isoforms (transcripts), whose ends differ.
    let end_votes = update && !p.meta && !p.rna;
    let n = seqs.len();
    let mut ins_maps: Vec<InsTable> = (0..n).map(|_| InsTable::new()).collect();
    let mut prune_at =
        (seqs.iter().map(|s| s.len()).sum::<usize>() / 16 * INS_PRUNE_PER_16_BASES).max(1 << 20);
    let mut members: Vec<Vec<u32>> = vec![Vec::new(); n];
    let mut aligned_bases = vec![0u64; n];
    let mut tracks: Vec<Vec<Track>> = if keep_tracks {
        vec![Vec::new(); reads.len()]
    } else {
        Vec::new()
    };

    // Long insertions of the pass, deduplicated.
    let mut long: Vec<Vec<u8>> = Vec::new();
    let mut long_ix: HashMap<Vec<u8>, u32> = HashMap::new();
    for range in read_chunks(reads, store) {
        let base = range.start;
        let chunk = &reads[range];
        let placed: Vec<(Vec<Placed>, Vec<Track>)> = chunk
            .par_iter()
            .enumerate()
            .map(|(j, &rr)| {
                let none = || (Vec::new(), Vec::new());
                // A guest read (top bit) belongs to another contig group and
                // is here only for the contig ends it runs off: it votes but
                // counts towards no depth or membership.
                let (r, guest) = (rr & !GUEST, rr & GUEST != 0);
                // Targeted round: only reads whose tracks lie over an open
                // region, aligned along their tracks.
                let (pls, seq): (Vec<Placement>, Vec<u8>) = if let Some(ru) = reuse {
                    let ts = &ru.tracks[base + j];
                    let open = |act: &Active| {
                        ts.iter().any(|t| {
                            let c = t.contig as usize;
                            let (lo, hi) = (
                                t.anchors[0].1 as i64,
                                t.anchors[t.anchors.len() - 1].1 as i64,
                            );
                            act.any(c, lo, hi + k as i64, seqs[c].len() as i64)
                        })
                    };
                    if ts.is_empty() || ru.target.is_some_and(|(act, _)| !open(act)) {
                        return none();
                    }
                    let pls = ts.iter().map(|t| (t.contig, t.rev, Vec::new())).collect();
                    (pls, store.seq(r as usize))
                } else {
                    let seq = store.seq(r as usize);
                    let pls =
                        place_read_ends(&seq, &idx, &refs, circ, k, w, eps, r as u64, end_votes);
                    (pls, seq)
                };
                if pls.is_empty() {
                    return none();
                }
                if !update {
                    if guest {
                        return none();
                    }
                    // Placement only: depth from the anchored span.
                    let (contig, _, anchors) = &pls[0];
                    let span = anchors.last().unwrap().0 as u64 + k as u64 - anchors[0].0 as u64;
                    return (
                        vec![Placed {
                            contig: *contig,
                            ins: Vec::new(),
                            long: Vec::new(),
                            aligned: span,
                        }],
                        Vec::new(),
                    );
                }
                let mut q = Vec::new();
                store.qual_into(r as usize, &mut q);
                let mut fwd: Option<(Vec<u8>, Vec<u8>)> = None;
                let mut bwd: Option<(Vec<u8>, Vec<u8>)> = None;
                let mut out = Vec::with_capacity(pls.len());
                let mut trs = Vec::new();
                for (i, (contig, rev, anchors)) in pls.iter().enumerate() {
                    let slot = if *rev { &mut bwd } else { &mut fwd };
                    let (oriented, oq) = slot.get_or_insert_with(|| {
                        if *rev {
                            let mut rq = q.clone();
                            rq.reverse();
                            let o = revcomp(&seq);
                            let oq = run_min_quals(&o, rq);
                            (o, oq)
                        } else {
                            let oq = run_min_quals(&seq, q.clone());
                            (seq.clone(), oq)
                        }
                    });
                    let mut ins = Vec::new();
                    let mut long = Vec::new();
                    let c = *contig as usize;
                    let checked;
                    let anchors: &[(u32, i64)] = match reuse {
                        Some(ru) => {
                            checked = verified_anchors(
                                &ru.tracks[base + j][i].anchors,
                                oriented,
                                &seqs[c],
                                circ[c],
                                k,
                            );
                            &checked
                        }
                        None => anchors,
                    };
                    if anchors.len() < 2 {
                        if i == 0 {
                            return none();
                        }
                        continue;
                    }
                    let aligned = align_and_vote(
                        oriented,
                        anchors,
                        &seqs[c],
                        &runs[c],
                        circ[c],
                        k,
                        oq,
                        wdiv,
                        &tallies[c],
                        &mut ins,
                        &mut long,
                        active.map(|a| (a, c)),
                    );
                    if aligned == 0 {
                        if i == 0 {
                            return none();
                        }
                        continue;
                    }
                    if keep_tracks {
                        trs.push(Track {
                            contig: *contig,
                            rev: *rev,
                            anchors: sparse_anchors(anchors),
                        });
                    }
                    // Secondary (end) placements vote but do not count
                    // towards depth or membership.
                    out.push(Placed {
                        contig: *contig,
                        ins,
                        long,
                        aligned: if i == 0 && !guest { aligned } else { 0 },
                    });
                }
                (out, trs)
            })
            .collect();
        // Gather insertions and membership (in read order).
        let mut votes: Vec<Vec<InsVote>> = vec![Vec::new(); n];
        for (j, (pls, trs)) in placed.into_iter().enumerate() {
            if keep_tracks {
                tracks[base + j] = trs;
            }
            for (i, pl) in pls.into_iter().enumerate() {
                let c = pl.contig as usize;
                if i == 0 && chunk[j] & GUEST == 0 {
                    members[c].push(chunk[j]);
                }
                aligned_bases[c] += pl.aligned;
                let mut pl_long = pl.long;
                for ev in pl.ins {
                    let key = if ev.key & INS_LONG != 0 {
                        let sq = std::mem::take(&mut pl_long[(ev.key & 0xffff_ffff) as usize]);
                        let ix = *long_ix.entry(sq).or_insert_with_key(|sq| {
                            long.push(sq.clone());
                            (long.len() - 1) as u32
                        });
                        INS_LONG | ix as u64
                    } else {
                        ev.key
                    };
                    votes[c].push((ev.col, key, ev.w_ins, ev.w_col));
                }
            }
        }
        ins_maps
            .par_iter_mut()
            .zip(votes.par_iter_mut())
            .for_each(|(m, v)| m.merge(v));
        drop(votes);
        let n_strings: usize = ins_maps.iter().map(|m| m.strings.len()).sum();
        if n_strings > prune_at {
            let min_tot = (8 * DEFAULT_Q as u64 / wdiv as u64).max(8);
            let left: usize = ins_maps
                .par_iter_mut()
                .enumerate()
                .map(|(mi, m)| m.prune(&|col| col_total(mi, col as usize), min_tot, &long))
                .sum();
            // Columns not yet deep enough keep their strings; avoid pruning
            // again on every chunk.
            prune_at = prune_at.max(left * 2);
        }
    }

    let dbg: Option<(usize, usize)> = std::env::var("RUSTYFLY_DEBUG_COL").ok().and_then(|v| {
        let mut it = v.split(':');
        Some((it.next()?.parse().ok()?, it.next()?.parse().ok()?))
    });
    let odds = Odds::for_params(p, first);
    // A targeted round keeps the error model of the last full round: its own
    // votes cover only the open regions.
    let model = if update && use_runs {
        Some(match target {
            Some((_, m)) => m.clone(),
            None => RunModel::learn(&runs, &tallies, wdiv),
        })
    } else {
        None
    };
    let mut new_seqs = Vec::with_capacity(n);
    let mut depth = Vec::with_capacity(n);
    let mut windows = Vec::with_capacity(n);
    let mut edits = 0usize;
    let mut pos_maps = Vec::with_capacity(n);
    for ci in 0..n {
        let seq = &seqs[ci];
        let len = seq.len();
        depth.push(if len == 0 {
            0.0
        } else {
            aligned_bases[ci] as f64 / len as f64
        });
        if !update {
            new_seqs.push(seq.clone());
            windows.push(Vec::new());
            pos_maps.push(Vec::new());
            continue;
        }
        if let Some((dc, dcol)) = dbg {
            if dc == ci && dcol < len {
                debug_columns(seq, &runs[ci], &tallies[ci], &ins_maps[ci], dcol, &long);
            }
        }
        let (out, pos_map) = call_consensus(
            seq,
            &runs[ci],
            &tallies[ci],
            &ins_maps[ci],
            model.as_ref(),
            p.polish_run_min,
            odds,
            &long,
        );
        windows.push(uncertain_windows(
            seq,
            &out,
            &pos_map,
            &runs[ci],
            &tallies[ci],
            &ins_maps[ci],
        ));
        edits += (0..len)
            .filter(|&i| {
                let (a, b) = (pos_map[i] as usize, pos_map[i + 1] as usize);
                !(b == a + 1 && out.get(a) == Some(&seq[i]))
            })
            .count();
        new_seqs.push(out);
        pos_maps.push(pos_map);
    }
    PassResult {
        new_seqs,
        depth,
        members,
        windows,
        model,
        edits,
        pos_maps,
        tracks,
    }
}

/// Windows carried through one pass: each mapped to the new coordinates.
fn map_windows(wins: &[Vec<(u32, u32)>], maps: &[Vec<u32>]) -> Vec<Vec<(u32, u32)>> {
    wins.iter()
        .zip(maps)
        .map(|(ws, pm)| {
            if pm.is_empty() {
                return ws.clone();
            }
            let last = pm.len() - 1;
            ws.iter()
                .map(|&(a, b)| (pm[(a as usize).min(last)], pm[(b as usize).min(last)]))
                .filter(|w| w.1 > w.0)
                .collect()
        })
        .collect()
}

/// Union of two sorted window lists (overlaps merged, over-long ones dropped).
fn merge_windows(a: &[Vec<(u32, u32)>], b: &[Vec<(u32, u32)>]) -> Vec<Vec<(u32, u32)>> {
    a.iter()
        .zip(b)
        .map(|(x, y)| {
            let mut all: Vec<(u32, u32)> = x.iter().chain(y).copied().collect();
            all.sort_unstable();
            let mut out: Vec<(u32, u32)> = Vec::with_capacity(all.len());
            for w in all {
                match out.last_mut() {
                    Some(l) if w.0 <= l.1 => l.1 = l.1.max(w.1),
                    _ => out.push(w),
                }
            }
            out.retain(|w| w.1 - w.0 <= WIN_MAX);
            out
        })
        .collect()
}

/// Margin (bp) around the previous round's edits re-voted by a targeted round.
const ACTIVE_MARGIN: u32 = 60;

/// Merge distance between uncertain columns of one window.
const WIN_GAP: usize = 12;
/// Columns added on each side of an uncertain stretch.
const WIN_PAD: usize = 3;
/// Longest window re-scored.
const WIN_MAX: u32 = 150;

/// Windows of the new sequence `out` worth re-deciding from the reads: the
/// columns this pass changed, columns whose best base holds less than three
/// quarters of the votes or where a quarter of the reads carry an insertion,
/// and runs whose length votes are split the same way. Stretches closer than
/// `WIN_GAP` merge; windows end on homopolymer run boundaries.
fn uncertain_windows(
    seq: &[u8],
    out: &[u8],
    pos_map: &[u32],
    runs: &Rle,
    t: &Tally,
    ins: &InsTable,
) -> Vec<(u32, u32)> {
    let len = seq.len();
    if len == 0 || pos_map.len() != len + 1 {
        return Vec::new();
    }
    let mut flag = vec![false; len];
    let mut cur = 0usize; // next insertion column at or after `i`
    for i in 0..len {
        while cur < ins.len() && (ins.cols[cur] as usize) < i {
            cur += 1;
        }
        let (a, b) = (pos_map[i] as usize, pos_map[i + 1] as usize);
        if !(b == a + 1 && out.get(a) == Some(&seq[i])) {
            flag[i] = true;
            continue;
        }
        let c = t.get(i);
        let tot: u32 = c.iter().sum();
        if tot == 0 {
            continue;
        }
        let best = *c[..4].iter().max().unwrap();
        let carried = if cur < ins.len() && ins.cols[cur] as usize == i {
            ins.carried[cur] as u64
        } else {
            0
        };
        if best * 4 < tot * 3 || carried * 4 >= tot as u64 {
            flag[i] = true;
        }
    }
    for j in 0..runs.n() {
        let lv = t.get_lens(j);
        let tot: u32 = lv.iter().sum();
        if tot > 0 && *lv.iter().max().unwrap() * 4 < tot * 3 {
            for col in runs.start[j]..runs.start[j + 1] {
                flag[col as usize] = true;
            }
        }
    }
    let mut wins: Vec<(u32, u32)> = Vec::new();
    let mut i = 0usize;
    while i < len {
        if !flag[i] {
            i += 1;
            continue;
        }
        let mut last = i;
        let mut j = i + 1;
        while j < len && j <= last + WIN_GAP {
            if flag[j] {
                last = j;
            }
            j += 1;
        }
        let ws = runs.start[runs.run_at(i.saturating_sub(WIN_PAD) as u32)] as usize;
        let we_col = (last + WIN_PAD).min(len - 1);
        let we = runs.start[runs.run_at(we_col as u32) + 1] as usize;
        let (nws, nwe) = (pos_map[ws], pos_map[we]);
        match wins.last_mut() {
            Some(l) if nws <= l.1 => l.1 = l.1.max(nwe),
            _ => wins.push((nws, nwe)),
        }
        i = we.max(last + 1);
    }
    wins.retain(|w| w.1 > w.0 && w.1 - w.0 <= WIN_MAX);
    wins
}

/// Print the votes around raw column `col` (RUSTYFLY_DEBUG_COL=contig:col).
fn debug_columns(seq: &[u8], runs: &Rle, t: &Tally, ins: &InsTable, col: usize, long: &[Vec<u8>]) {
    for i in col.saturating_sub(4)..(col + 5).min(seq.len()) {
        let c = t.get(i);
        let r = runs.run_at(i as u32);
        let ins: Vec<String> = ins
            .get(i as u32)
            .map(|im| {
                let mut v: Vec<String> = im
                    .strings
                    .iter()
                    .map(|(s, w, _)| {
                        format!("{}:{}", String::from_utf8_lossy(&unpack_ins(*s, long)), w)
                    })
                    .collect();
                v.push(format!("carried={}", im.carried));
                v
            })
            .unwrap_or_default();
        eprintln!(
            "DBG col {i} draft {} A{} C{} G{} T{} D{} run {r}({}x{}) lens {:?} ins {:?}",
            seq[i] as char,
            c[0],
            c[1],
            c[2],
            c[3],
            c[4],
            runs.base[r] as char,
            runs.len[r],
            t.get_lens(r),
            ins
        );
    }
}

/// Per-column call: the planned insertion (if any), then the best base or a
/// deletion.
fn call_column(
    seq: &[u8],
    t: &Tally,
    plan: &HashMap<u32, Vec<u8>>,
    i: usize,
    odds: Odds,
    out: &mut Vec<u8>,
) {
    let c = t.get(i);
    let total: u64 = c.iter().map(|&x| x as u64).sum();
    if let Some(s) = plan.get(&(i as u32)) {
        out.extend_from_slice(s);
    }
    if total == 0 {
        out.push(seq[i]);
        return;
    }
    // Best base by summed quality; ties go to the draft base (itself one
    // read's call). A deletion must out-weigh the best base after the
    // absence discount.
    let draft = base_to_code(seq[i]).map(|x| x as usize);
    let mut bi = draft.unwrap_or(0);
    for j in 0..4 {
        if c[j] > c[bi] {
            bi = j;
        }
    }
    if (c[4] as u64) * odds.del > (c[bi] as u64) * 100 {
        return; // deletion wins
    }
    out.push(code_to_base(bi as u8));
}

/// Length-vote bin with the most weight (ties go to the bin nearest the
/// draft length).
fn top_bin(lv: &[u32; LBINS]) -> usize {
    (0..LBINS)
        .max_by_key(|&k| (lv[k], std::cmp::Reverse(k.abs_diff(LOFF as usize))))
        .unwrap()
}

/// A draft run whose first `head` / last `tail` columns the reads give to the
/// neighbouring run (the draft has `AAAATT` where reads have `AAATTT`): every
/// other column confirms the run's base, its length votes say it is `head +
/// tail` shorter, and each neighbour concerned is callable on its own with
/// length votes for exactly that much more. Returns `(head, tail)`.
fn shifted_boundary(runs: &Rle, t: &Tally, j: usize, ok0: &[bool]) -> Option<(u16, u16)> {
    let (s, e) = (runs.start[j] as usize, runs.start[j + 1] as usize);
    let bc = base_to_code(runs.base[j])? as usize;
    let lv = t.get_lens(j);
    if !lv.iter().any(|&x| x > 0) {
        return None;
    }
    // The base winning column `col`, when it is not the run's own.
    let rival = |col: usize| -> Option<usize> {
        let c = t.get(col);
        let best = (0..4).max_by_key(|&x| (c[x], x == bc))?;
        (c[best] > c[bc]).then_some(best)
    };
    let code_of = |r: usize| base_to_code(runs.base[r]).map(|x| x as usize);
    let prev = if j > 0 && ok0[j - 1] {
        code_of(j - 1)
    } else {
        None
    };
    let next = if j + 1 < runs.n() && ok0[j + 1] {
        code_of(j + 1)
    } else {
        None
    };
    let mut head = 0usize;
    while prev.is_some() && s + head < e && rival(s + head) == prev {
        head += 1;
    }
    let mut tail = 0usize;
    while next.is_some() && e - tail > s + head && rival(e - 1 - tail) == next {
        tail += 1;
    }
    if head + tail == 0 || head + tail >= e - s {
        return None;
    }
    for col in s + head..e - tail {
        let c = t.get(col);
        if c.iter().all(|&x| x == 0) || rival(col).is_some() {
            return None;
        }
    }
    let shift = |lv: &[u32; LBINS]| top_bin(lv) as i32 - LOFF;
    if shift(&lv) != -((head + tail) as i32) {
        return None;
    }
    if head > 0 && shift(&t.get_lens(j - 1)) != head as i32 {
        return None;
    }
    if tail > 0 && shift(&t.get_lens(j + 1)) != tail as i32 {
        return None;
    }
    Some((head as u16, tail as u16))
}

/// Whether draft run `j` is decided as a whole (base confirmed in every
/// column, length votes present and inside the bins).
fn run_callable(runs: &Rle, t: &Tally, j: usize) -> bool {
    let (s, e) = (runs.start[j] as usize, runs.start[j + 1] as usize);
    let bc = match base_to_code(runs.base[j]) {
        Some(c) => c as usize,
        None => return false,
    };
    let lv = t.get_lens(j);
    if !lv.iter().any(|&x| x > 0) {
        return false;
    }
    // Lengths beyond the bins pile up at the edges: let the per-column calls
    // remove or add the whole difference at once.
    let top = (0..LBINS)
        .max_by_key(|&k| (lv[k], std::cmp::Reverse(k.abs_diff(LOFF as usize))))
        .unwrap();
    if top == 0 || top == LBINS - 1 {
        return false;
    }
    (s..e).all(|col| {
        let c = t.get(col);
        let total: u64 = c.iter().map(|&x| x as u64).sum();
        total > 0 && !(0..4).any(|x| c[x] > c[bc])
    })
}

/// Decide every insertion of one draft: a column's own evidence first; then
/// candidates within two columns of each other are pooled, because a noisy
/// read reports one true insertion at slightly different places (e.g. `CT`
/// before one column, `T` before the next) and each part alone loses to the
/// reads without it. The pooled insertion goes where its best string was
/// seen. Run starts handled by the run model skip pure extensions of the run.
fn plan_insertions(
    t: &Tally,
    ins: &InsTable,
    skip_at: &dyn Fn(u32) -> Option<u8>,
    odds: Odds,
    long: &[Vec<u8>],
) -> HashMap<u32, Vec<u8>> {
    let mut plan: HashMap<u32, Vec<u8>> = HashMap::new();
    let total_at = |c: u32| -> u64 { t.get(c as usize).iter().map(|&x| x as u64).sum() };
    let pure = |k: u64, skip: Option<u8>| skip.is_some_and(|b| ins_all(k, b, long));
    // Table indices of the columns not decided on their own evidence.
    let mut pending: Vec<usize> = Vec::new();
    for x in 0..ins.len() {
        let c = ins.cols[x];
        match insertion_call(ins.at(x), total_at(c), skip_at(c), odds, long) {
            Some(key) => {
                plan.insert(c, unpack_ins(key, long));
            }
            None => pending.push(x),
        }
    }
    let col = |x: usize| ins.cols[x];
    let mut i = 0usize;
    while i < pending.len() {
        let mut j = i + 1;
        while j < pending.len()
            && col(pending[j]) - col(pending[j - 1]) <= 2
            && col(pending[j]) - col(pending[i]) <= 4
        {
            j += 1;
        }
        if j - i >= 2 && !(col(pending[i])..=col(pending[j - 1])).any(|c| plan.contains_key(&c)) {
            let mut total = 0u64;
            let mut best: Option<(u32, u64, u64)> = None;
            for &x in &pending[i..j] {
                let c = col(x);
                let skip = skip_at(c);
                total = total.max(total_at(c));
                for st in ins.at(x).strings {
                    if pure(st.0, skip) {
                        continue;
                    }
                    if best.is_none_or(|b| st.1 as u64 > b.2) {
                        best = Some((c, st.0, st.1 as u64));
                    }
                }
            }
            // Pool only reports compatible with the best string (same length
            // +-1): one insertion seen at shifted places, not unrelated noise.
            // The best string itself must be a sizeable share of the reads.
            if let Some((bc, bs, bw)) = best {
                let bl = ins_len(bs, long);
                let (mut w_ins, mut w_col) = (0u64, 0u64);
                for &x in &pending[i..j] {
                    let skip = skip_at(col(x));
                    let im = ins.at(x);
                    for st in im.strings {
                        if pure(st.0, skip) {
                            continue;
                        }
                        if ins_len(st.0, long).abs_diff(bl) <= odds.pool_len {
                            w_ins += st.1 as u64;
                            w_col += st.2 as u64;
                        }
                    }
                    w_ins += im.pruned_near(bl, odds.pool_len);
                    w_col += im.pruned.col as u64;
                }
                let w_none = total.saturating_sub(w_col);
                if total > 0
                    && bw.saturating_mul(odds.pool_share) >= total
                    && w_ins * odds.present > w_none * odds.pool_absent
                {
                    plan.insert(bc, unpack_ins(bs, long));
                }
            }
        }
        i = j;
    }
    plan
}

/// Consensus of one draft. Each homopolymer run whose base is confirmed in
/// every column is emitted at its most likely read length; anything else
/// falls back to per-column calls.
#[allow(clippy::too_many_arguments)]
fn call_consensus(
    seq: &[u8],
    runs: &Rle,
    t: &Tally,
    ins: &InsTable,
    model: Option<&RunModel>,
    run_min: u16,
    odds: Odds,
    long: &[Vec<u8>],
) -> (Vec<u8>, Vec<u32>) {
    let len = seq.len();
    let mut ok: Vec<bool> = (0..runs.n())
        .map(|j| model.is_some() && runs.len[j] >= run_min && run_callable(runs, t, j))
        .collect();
    // Columns at a run's edge that the reads give to the neighbouring run (a
    // boundary the draft misplaced) are left to the two runs' length calls.
    let mut trim = vec![(0u16, 0u16); 0];
    if model.is_some() {
        let ok0 = ok.clone();
        trim = vec![(0u16, 0u16); runs.n()];
        for j in 0..runs.n() {
            if !ok0[j] {
                if let Some(ht) = shifted_boundary(runs, t, j, &ok0) {
                    ok[j] = true;
                    trim[j] = ht;
                }
            }
        }
    }
    let skip_at = |c: u32| -> Option<u8> {
        let j = runs.run_at(c);
        if ok[j] && runs.start[j] == c {
            Some(runs.base[j])
        } else {
            None
        }
    };
    let plan = plan_insertions(t, ins, &skip_at, odds, long);
    let mut out = Vec::with_capacity(len + len / 100);
    // Output position where each draft column's call starts.
    let mut pos_map = vec![0u32; len + 1];
    for j in 0..runs.n() {
        let (s, e) = (runs.start[j] as usize, runs.start[j + 1] as usize);
        let b = runs.base[j];
        // An insertion planned inside the run splits it: decide per column.
        if !ok[j] || (s + 1..e).any(|c| plan.contains_key(&(c as u32))) {
            for col in s..e {
                pos_map[col] = out.len() as u32;
                call_column(seq, t, &plan, col, odds, &mut out);
            }
            continue;
        }
        let start = out.len();
        let fill = |pos_map: &mut [u32], end: usize| {
            for col in s..e {
                pos_map[col] = (start + (col - s)).min(end) as u32;
            }
        };
        let bc = base_to_code(b).unwrap() as usize;
        if let Some(st) = plan.get(&(s as u32)) {
            out.extend_from_slice(st);
        }
        // Whole run absent: reads lacking it vote a deletion in every column,
        // shorter runs only in the first ones (deletions are left-aligned).
        let tail = trim.get(j).map_or(0, |x| x.1 as usize);
        let cl = t.get(e - 1 - tail);
        if (cl[4] as u64) * odds.del > (cl[bc] as u64) * 100 {
            fill(&mut pos_map, out.len());
            continue;
        }
        let dl = (e - s) as i32;
        let lv = t.get_lens(j);
        // Next to a column whose reads split between two bases (a
        // heterozygous SNP in a collapsed diploid, or a strain variant) the
        // run-length votes mix two alleles; there the learned error model
        // does not apply and only a clear plurality changes the length.
        let split_flank = [s.wrapping_sub(1), e].iter().any(|&col| {
            if col >= len {
                return false;
            }
            let c = t.get(col);
            let tot: u32 = c[..4].iter().sum();
            let top = *c[..4].iter().max().unwrap();
            tot > 0 && (tot - top) * 4 >= tot
        });
        let best_t = if split_flank {
            let (kb, &v) = lv
                .iter()
                .enumerate()
                .max_by_key(|(k, &v)| (v, std::cmp::Reverse(k.abs_diff(LOFF as usize))))
                .unwrap();
            if kb != LOFF as usize && v as u64 * 2 > lv[LOFF as usize] as u64 * 3 {
                kb as i32 - LOFF
            } else {
                0
            }
        } else {
            model.unwrap().best_length(dl, &lv)
        };
        let l = (dl + best_t).max(1) as usize;
        out.extend(std::iter::repeat_n(b, l));
        fill(&mut pos_map, out.len());
    }
    pos_map[len] = out.len() as u32;
    if out.is_empty() {
        out = seq.to_vec();
        for (i, x) in pos_map.iter_mut().enumerate() {
            *x = i as u32;
        }
    }
    (out, pos_map)
}

/// Contig groups polished together: contiguous id ranges whose total length
/// stays within `limit` bases (a contig longer than the limit is alone).
fn plan_groups(seqs: &[Vec<u8>], limit: u64) -> Vec<std::ops::Range<usize>> {
    let mut out = Vec::new();
    let (mut s, mut acc) = (0usize, 0u64);
    for (i, x) in seqs.iter().enumerate() {
        let l = x.len() as u64;
        if acc > 0 && acc + l > limit {
            out.push(s..i);
            s = i;
            acc = 0;
        }
        acc += l;
    }
    if s < seqs.len() {
        out.push(s..seqs.len());
    }
    out
}

/// Bytes per contig base while polishing a group (tallies, run-length
/// votes, dense index, insertion table, per-chunk read events, read tracks),
/// as measured: ~21 B/base on a 4x-average metagenome, ~36 B/base on 30x
/// nanopore reads of a diploid genome; with headroom.
const POLISH_BYTES_PER_BASE: u64 = 60;

/// Assign every read to the contig it places on best, and to up to two
/// further linear contigs whose ends it runs off, with a sparse index over
/// all contigs (used when contigs are polished in several groups).
fn assign_reads(seqs: &[Vec<u8>], circ: &[bool], store: &ReadStore, p: &Params) -> Vec<[u32; 3]> {
    let k = p.polish_k;
    let total: u64 = seqs.iter().map(|s| s.len() as u64).sum();
    let w = crate::index::fit_w(total, (3 * p.polish_w + 1).max(10), p.mem_limit() / 4);
    let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
    let idx = contig_index(&refs, k, w);
    let eps = p.diag_eps as i64;
    (0..store.len())
        .into_par_iter()
        .map(|r| {
            let seq = store.seq(r);
            let ends = !p.meta && !p.rna;
            let mut out = [u32::MAX; 3];
            for (slot, pl) in out.iter_mut().zip(place_read_ends(
                &seq, &idx, &refs, circ, k, w, eps, r as u64, ends,
            )) {
                *slot = pl.0;
            }
            out
        })
        .collect()
}

/// Polish every contig in place for `p.polish_iters` rounds using all reads,
/// then record per-contig depth and read membership. With zero rounds a single
/// placement pass still runs so coverage is known.
///
/// Large assemblies are processed in groups of contigs sized to the memory
/// limit: reads are first assigned to contigs with a sparse index, then each
/// group is indexed, voted on and called with only its own reads.
pub fn polish(asm: &mut Assembly, store: &ReadStore, p: &Params, log: &dyn Fn(&str)) {
    if asm.contigs.is_empty() {
        return;
    }
    let circ: Vec<bool> = asm.contigs.iter().map(|c| c.circular).collect();
    let mut seqs: Vec<Vec<u8>> = asm
        .contigs
        .iter_mut()
        .map(|c| std::mem::take(&mut c.seq))
        .collect();
    let asm_bp: u64 = seqs.iter().map(|s| s.len() as u64).sum::<u64>().max(1);
    let limit = if p.polish_group_bases > 0 {
        p.polish_group_bases
    } else {
        let free = p.mem_limit().saturating_sub(store.heap_bytes() as u64);
        (free / 5 * 4 / POLISH_BYTES_PER_BASE).max(4 << 20)
    };
    let groups = plan_groups(&seqs, limit);
    // Expected depth -> weight divisor keeping per-column sums inside u16
    // (4x headroom for local depth spikes).
    let read_bp = store.total_bases();
    let exp_depth = read_bp / asm_bp + 1;
    let wdiv = ((exp_depth * QCAP as u64 * 4).div_ceil(u16::MAX as u64)).max(1) as u32;

    let lists: Vec<Vec<u32>> = if groups.len() == 1 {
        vec![(0..store.len() as u32).collect()]
    } else {
        let assign = assign_reads(&seqs, &circ, store, p);
        let mut group_of = vec![0u32; seqs.len()];
        for (gi, g) in groups.iter().enumerate() {
            for c in g.clone() {
                group_of[c] = gi as u32;
            }
        }
        // Each read polishes in the group of the contig it places on best,
        // and as a guest in groups holding a contig end it runs off.
        let mut lists = vec![Vec::new(); groups.len()];
        for (r, cs) in assign.iter().enumerate() {
            let home = match cs[0] {
                u32::MAX => continue,
                c => group_of[c as usize],
            };
            lists[home as usize].push(r as u32);
            for &c in &cs[1..] {
                if c != u32::MAX {
                    let g = group_of[c as usize];
                    if g != home && lists[g as usize].last() != Some(&(r as u32 | GUEST)) {
                        lists[g as usize].push(r as u32 | GUEST);
                    }
                }
            }
        }
        lists
    };

    let mut depth = vec![0.0f64; seqs.len()];
    let mut members: Vec<Vec<u32>> = vec![Vec::new(); seqs.len()];
    for (gi, g) in groups.iter().enumerate() {
        let mut gseqs: Vec<Vec<u8>> = g.clone().map(|c| std::mem::take(&mut seqs[c])).collect();
        let gcirc = &circ[g.clone()];
        // Run-length voting needs the origin of a circle between two runs.
        let shifts: Vec<usize> = gseqs
            .iter_mut()
            .zip(gcirc)
            .map(|(s, &c)| {
                if !c || s.len() < 2 || s[0] != s[s.len() - 1] {
                    return 0;
                }
                match s.iter().position(|&b| b != s[0]) {
                    Some(i) => {
                        s.rotate_left(i);
                        i
                    }
                    None => 0,
                }
            })
            .collect();
        // Depth / membership come from the last voting round (the final
        // correction changes a handful of bases, not where reads land).
        let mut info: Option<(Vec<f64>, Vec<Vec<u32>>)> = None;
        let mut last_windows: Vec<Vec<(u32, u32)>> = Vec::new();
        let mut last_model: Option<RunModel> = None;
        // Read tracks (from the last full round, moved along every round
        // since), and the regions the previous round changed (found as soon
        // as it ends, so that its column map and draft need not be kept).
        let mut tracks: Vec<Vec<Track>> = Vec::new();
        let mut next_active: Option<Active> = None;
        let group_bp: u64 = gseqs.iter().map(|x| x.len() as u64).sum();
        for round in 0..p.polish_iters {
            let t0 = std::time::Instant::now();
            // From the third round on only the neighbourhood of the previous
            // round's edits can still change: re-vote just there.
            let active = next_active.take();
            let target = match (&active, &last_model) {
                (Some(a), Some(m)) if !tracks.is_empty() => Some((a, m)),
                _ => None,
            };
            // Targeted rounds follow the reads' tracks instead of placing
            // them again. (Full rounds place afresh: aligning everything
            // between sparse anchors costs more than the placement saves.)
            let reuse = target.map(|t| Reuse {
                tracks: &tracks,
                target: Some(t),
            });
            let res = polish_pass(
                &gseqs,
                gcirc,
                store,
                &lists[gi],
                p,
                true,
                round == 0,
                wdiv,
                reuse,
            );
            let (targeted, reused) = (target.is_some(), reuse.is_some());
            let n_changed = res
                .new_seqs
                .iter()
                .zip(&gseqs)
                .filter(|(a, b)| a != b)
                .count();
            let changed = n_changed > 0;
            let (l0, l1): (usize, usize) = (
                gseqs.iter().map(|x| x.len()).sum(),
                res.new_seqs.iter().map(|x| x.len()).sum(),
            );
            log(&format!(
                "polish round {}/{}{}{}: {} of {} contig(s) changed, {} column(s) edited, length {:+} bp ({:.1}s)",
                round + 1,
                p.polish_iters,
                match &active {
                    Some(a) => format!(" (targeted, {} bp open)", a.covered()),
                    None => String::new(),
                },
                if groups.len() > 1 {
                    format!(" (group {}/{})", gi + 1, groups.len())
                } else {
                    String::new()
                },
                n_changed,
                gseqs.len(),
                res.edits,
                l1 as i64 - l0 as i64,
                t0.elapsed().as_secs_f64()
            ));
            let old = std::mem::replace(&mut gseqs, res.new_seqs);
            if let Ok(dir) = std::env::var("RUSTYFLY_POLISH_DUMP") {
                let mut f = String::new();
                for (j, s) in gseqs.iter().enumerate() {
                    f.push_str(&format!(">g{gi}_c{j}\n{}\n", String::from_utf8_lossy(s)));
                }
                let _ = std::fs::write(format!("{dir}/round{}_g{gi}.fa", round + 1), f);
            }
            if !targeted {
                info = Some((res.depth, res.members));
                last_windows = res.windows;
                last_model = res.model;
                if !reused {
                    tracks = res.tracks;
                }
            } else if let Some(a) = &active {
                // Windows of regions this round re-voted come from its own
                // votes; the others are carried over.
                let kept: Vec<Vec<(u32, u32)>> = last_windows
                    .iter()
                    .enumerate()
                    .map(|(c, ws)| {
                        let l = old[c].len().max(1) as i64;
                        ws.iter()
                            .copied()
                            .filter(|w| !a.any(c, w.0 as i64, w.1 as i64, l))
                            .collect()
                    })
                    .collect();
                last_windows = merge_windows(&map_windows(&kept, &res.pos_maps), &res.windows);
            }
            let old_lens: Vec<usize> = old.iter().map(|x| x.len()).collect();
            remap_tracks(&mut tracks, &res.pos_maps, &old_lens, gcirc);
            if changed
                && round + 1 >= 2
                && round + 1 < p.polish_iters
                && last_model.is_some()
                && !tracks.is_empty()
                && p.polish_targeted
            {
                let a = Active::around(&res.pos_maps, &old, &gseqs, ACTIVE_MARGIN);
                next_active = (a.covered() * 2 < group_bp).then_some(a);
            }
            drop((res.pos_maps, old));
            if !changed {
                break;
            }
        }
        if p.polish_rescore && last_windows.iter().any(|w| !w.is_empty()) {
            let t0 = std::time::Instant::now();
            let ends = !p.meta && !p.rna;
            let (ns, n_win, n_changed) = crate::rescore::rescore(
                &gseqs,
                gcirc,
                store,
                &lists[gi],
                p,
                &last_windows,
                last_model.as_ref(),
                ends,
                GUEST,
                &tracks,
            );
            log(&format!(
                "re-scored {} uncertain window(s) against the reads{}: {} changed ({:.1}s)",
                n_win,
                if groups.len() > 1 {
                    format!(" (group {}/{})", gi + 1, groups.len())
                } else {
                    String::new()
                },
                n_changed,
                t0.elapsed().as_secs_f64()
            ));
            gseqs = ns;
        }
        let (gd, gm) = match info {
            Some(x) => x,
            None => {
                let res = polish_pass(
                    &gseqs, gcirc, store, &lists[gi], p, false, false, wdiv, None,
                );
                (res.depth, res.members)
            }
        };
        for (j, c) in g.clone().enumerate() {
            let sh = shifts[j].min(gseqs[j].len());
            gseqs[j].rotate_right(sh);
            seqs[c] = std::mem::take(&mut gseqs[j]);
            depth[c] = gd[j];
            members[c] = gm[j].clone();
        }
    }
    for (i, c) in asm.contigs.iter_mut().enumerate() {
        c.seq = std::mem::take(&mut seqs[i]);
        c.coverage = depth[i];
        if !members[i].is_empty() {
            c.reads = std::mem::take(&mut members[i]);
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

/// `(ref_pos, read_pos)` anchor pairs.
type AnchorPairs = Vec<(u32, u32)>;

/// Orient a read against the reference and return a colinear chain of
/// `(ref_pos, read_pos)` anchors built from reference-unique minimizers.
fn anchor_chain(
    ref_idx: &HashMap<u64, Vec<u32>>,
    read: &[u8],
    k: usize,
    w: usize,
) -> Option<(Vec<u8>, AnchorPairs)> {
    let mut best: Option<(usize, bool, AnchorPairs)> = None;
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
        if support >= 2 && best.as_ref().is_none_or(|(b, _, _)| support > *b) {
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
            (
                ar as usize - lead,
                aq as usize - lead,
                ar as usize,
                aq as usize,
            )
        } else if idx == n {
            let (ar, aq) = chain[n - 1];
            let ref_rem = reference.len().saturating_sub(ar as usize);
            let read_rem = oriented.len().saturating_sub(aq as usize);
            let tail = ref_rem.min(read_rem);
            if tail == 0 || tail > 2000 {
                continue;
            }
            (
                ar as usize,
                aq as usize,
                ar as usize + tail,
                aq as usize + tail,
            )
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
    use crate::seq::Record;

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
        let mut ops = vec![
            Op::Match,
            Op::Match,
            Op::Match,
            Op::Del,
            Op::Match,
            Op::Match,
        ];
        left_align(&mut ops, r, q);
        assert_eq!(
            ops,
            vec![
                Op::Match,
                Op::Del,
                Op::Match,
                Op::Match,
                Op::Match,
                Op::Match
            ]
        );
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
                let s: Vec<u8> = (0..1800)
                    .map(|i| truth[(start + i + rep * 7) % 6000])
                    .collect();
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
            alt: vec![],
        };
        let p = Params::for_read_type(ReadType::PacbioHifi);
        polish(&mut asm, &ReadStore::from_records(&reads), &p, &|_| {});
        let got = &asm.contigs[0].seq;
        if got.len() != truth.len() {
            let i = got
                .iter()
                .zip(&truth)
                .position(|(a, b)| a != b)
                .unwrap_or(0);
            eprintln!(
                "first diff at {i}: got {} truth {}",
                String::from_utf8_lossy(&got[i.saturating_sub(8)..(i + 8).min(got.len())]),
                String::from_utf8_lossy(&truth[i.saturating_sub(8)..(i + 8).min(truth.len())])
            );
            let j = got
                .iter()
                .rev()
                .zip(truth.iter().rev())
                .position(|(a, b)| a != b)
                .unwrap_or(0);
            eprintln!("last diff from end {j}");
        }
        assert_eq!(got.len(), truth.len());
        // Compare up to rotation (polishing keeps the draft's origin).
        assert_eq!(got, &truth, "polished circle should equal the truth");
        assert!(asm.contigs[0].coverage > 10.0);
    }
}
