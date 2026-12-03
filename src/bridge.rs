//! Joining contig ends: read bridging (gap closing, circularization) and
//! sequence overlaps between contig ends.
//!
//! The string graph breaks where too few reads span a repeat (e.g. a 5 kb rRNA
//! operon at low depth). The reads that *do* span it are still in the input:
//! a read that aligns up to the end of one contig and then continues into the
//! end of another is direct physical evidence that the two ends are adjacent.
//! Every contig end is indexed (oriented outward), each read is anchored on the
//! ends, and two ends are joined when at least [`MIN_SUPPORT`] reads with
//! consistent gap lengths bridge them and each end is the other's best-supported
//! partner. The gap is filled with the sequence of the median bridging read
//! (polishing corrects it afterwards). A contig whose own two ends are bridged
//! is closed into a circle.
//!
//! In diploid genomes the graph also stops where the two haplotypes stop
//! overlapping (structural variants): one haplotype's path dead-ends, the
//! fork is ambiguous, and the contigs on either side share tens of kilobases
//! of sequence. Once the duplicated haplotype contigs are purged,
//! [`join_overlapping_ends`] joins two contigs whose ends overlap in sequence
//! found nowhere else in the assembly.

use crate::config::Params;
use crate::consensus::contig_index;
use crate::graph::{Assembly, Contig};
use crate::index::MinIndex;
use crate::minimizer::sketch;
use crate::overlap::chain_anchors;
use crate::seq::revcomp;
use crate::store::ReadStore;
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap};

/// Length of contig end indexed for bridging.
const END_LEN: usize = 30_000;
/// Reads required to accept a join.
const MIN_SUPPORT: usize = 2;
/// Largest overlap between two contig ends that a join may resolve.
const MAX_OVERLAP: i64 = 20_000;
/// Unique sequence (bp) a bridging read must align into on each contig,
/// beyond any stretch the two ends share.
const MIN_UNIQUE: i64 = 1000;

/// A read that reaches a contig end and continues past it.
#[derive(Clone, Copy, Debug)]
struct EndHit {
    /// End id: `2*contig` = head (left end), `2*contig+1` = tail (right end).
    end: u32,
    /// Read-forward coordinate of the contig terminus (a boundary).
    term: i64,
    /// `+1`: read continues past the terminus toward higher coordinates.
    dir: i8,
    /// How far into the contig (from its terminus) the read's alignment reaches.
    depth_in: i64,
    anchors: u32,
}

/// One bridging read observation between two ends, oriented `from -> to`
/// (the read covers `from` on `[.., t1)` and `to` on `[t2, ..)`).
#[derive(Clone, Copy, Debug)]
struct Obs {
    from: u32,
    to: u32,
    read: u32,
    t1: i64,
    t2: i64,
}

/// Leaving an end: drop `cut` bases from the end of the current contig,
/// insert `seq`, then skip `trim` bases of the next contig (negative gap =
/// the ends overlap).
#[derive(Clone, Debug)]
struct Join {
    to: u32,
    seq: Vec<u8>,
    cut: usize,
    trim: usize,
}

/// Contig lengths and linearity, for locating minimizer hits in end regions.
struct Ends {
    len: Vec<usize>,
    linear: Vec<bool>,
}

impl Ends {
    /// Length of the end region of contig `c`.
    fn elen(&self, c: usize) -> i64 {
        self.len[c].min(END_LEN) as i64
    }
}

/// Index minimizer density for the whole assembly: the requested `w`, made
/// sparser until the index fits in an eighth of the memory budget.
pub(crate) fn index_w(asm: &Assembly, w: usize, p: &Params) -> usize {
    let total: u64 = asm.contigs.iter().map(|c| c.seq.len() as u64).sum();
    crate::index::fit_w(total, w, (p.mem_limit() / 8).max(64 << 20))
}

fn end_hits(read: &[u8], idx: &MinIndex, ends: &Ends, k: usize, w: usize, eps: i64) -> Vec<EndHit> {
    let sk = sketch(read, k, w);
    let rl = read.len() as i64;
    let kk = k as i64;
    let mut hits: Vec<(u64, i64, u32, u32)> = Vec::new();
    for m in &sk {
        // The index covers the whole assembly, so a k-mer that also occurs
        // in a repeat copy anywhere else (IS element, transposon, rRNA
        // operon, segmental duplication) is no evidence that two ends are
        // adjacent: the alignment must reach past it on both sides.
        let occ = idx.get(m.hash);
        if occ.len() != 1 {
            continue;
        }
        let e = occ.at(0);
        let c = (e >> 32) as usize;
        if !ends.linear[c] {
            continue;
        }
        let cpos = ((e >> 1) & 0x7fff_ffff) as i64;
        let cstrand = e & 1 == 1;
        let (len, el) = (ends.len[c] as i64, ends.elen(c));
        // End sequences are oriented outward: the tail as is, the head
        // reverse-complemented (terminus = last base of the end sequence).
        let mut push = |end: u32, epos: i64, rev: bool| {
            let rpos = if rev {
                rl - m.pos as i64 - kk
            } else {
                m.pos as i64
            };
            if rpos >= 0 {
                hits.push((
                    ((end as u64) << 1) | rev as u64,
                    epos - rpos,
                    rpos as u32,
                    epos as u32,
                ));
            }
        };
        if cpos >= len - el {
            push((2 * c + 1) as u32, cpos - (len - el), m.strand != cstrand);
        }
        if cpos + kk <= el {
            push((2 * c) as u32, el - cpos - kk, m.strand == cstrand);
        }
    }
    hits.sort_unstable();
    // Every chain of the read on an end region, in read-forward and contig
    // coordinates, so that an end hit can be checked against competing
    // placements of the same read segment.
    struct Cand {
        hit: Option<EndHit>,
        contig: u32,
        c_lo: i64,
        c_hi: i64,
        r_lo: i64,
        r_hi: i64,
        anchors: u32,
    }
    let mut cands: Vec<Cand> = Vec::new();
    let mut g = 0usize;
    while g < hits.len() {
        let mut ge = g + 1;
        while ge < hits.len() && hits[ge].0 == hits[g].0 {
            ge += 1;
        }
        let key = hits[g].0;
        let end = (key >> 1) as u32;
        let rev = key & 1 == 1;
        let mut pairs: Vec<(u32, u32)> = hits[g..ge].iter().map(|h| (h.2, h.3)).collect();
        pairs.sort_unstable();
        pairs.dedup();
        let chain = chain_anchors(&pairs, eps, 3000);
        g = ge;
        if chain.len() < 8 {
            continue;
        }
        let c = (end / 2) as usize;
        let e_len = ends.elen(c);
        let (r_first, e_first) = chain[0];
        let (r_last, e_last) = *chain.last().unwrap();
        // Contig coordinates of the chain (end-local -> forward contig).
        let to_contig = |x: i64| {
            if end % 2 == 1 {
                ends.len[c] as i64 - e_len + x
            } else {
                e_len - x - kk
            }
        };
        let (ca, cb) = (to_contig(e_first as i64), to_contig(e_last as i64));
        // Read-forward coordinates of the chain.
        let to_read = |x: i64| if rev { rl - x - kk } else { x };
        let (ra, rb) = (to_read(r_first as i64), to_read(r_last as i64));
        let mut cand = Cand {
            hit: None,
            contig: c as u32,
            c_lo: ca.min(cb),
            c_hi: ca.max(cb) + kk,
            r_lo: ra.min(rb),
            r_hi: ra.max(rb) + kk,
            anchors: chain.len() as u32,
        };
        let depth_in = e_len - e_first as i64;
        // The alignment must run (nearly) to the contig terminus, and the
        // read must continue past it.
        let tr = r_last as i64 + (e_len - e_last as i64);
        if e_len - (e_last as i64 + kk) <= 1500 && tr < rl - 50 {
            let (term, dir) = if !rev { (tr, 1i8) } else { (rl - tr, -1i8) };
            cand.hit = Some(EndHit {
                end,
                term,
                dir,
                depth_in,
                anchors: chain.len() as u32,
            });
        }
        cands.push(cand);
    }
    // An end hit whose read segment also aligns comparably well somewhere
    // else is a repeat placement (e.g. a segmental-duplication copy whose
    // shared k-mers look unique because the other copy's layout read has
    // errors there): ambiguous, so it is not used.
    let mut best: HashMap<u32, EndHit> = HashMap::new();
    for (i, a) in cands.iter().enumerate() {
        let h = match a.hit {
            Some(h) => h,
            None => continue,
        };
        let r_len = (a.r_hi - a.r_lo).max(1);
        let rival = cands
            .iter()
            .enumerate()
            .filter(|&(j, b)| {
                // The same placement seen through both end regions of a short
                // contig is not a competitor.
                j != i
                    && !(b.contig == a.contig && b.c_lo < a.c_hi && a.c_lo < b.c_hi)
                    && 2 * (a.r_hi.min(b.r_hi) - a.r_lo.max(b.r_lo)) >= r_len
            })
            .map(|(_, b)| b.anchors)
            .max()
            .unwrap_or(0);
        if 2 * rival >= a.anchors {
            continue;
        }
        let slot = best.entry(h.end).or_insert(h);
        if h.anchors > slot.anchors {
            *slot = h;
        }
    }
    let mut v: Vec<EndHit> = best.into_values().collect();
    v.sort_unstable_by_key(|h| h.end);
    v
}

/// Join contigs whose ends are bridged by reads. Returns the number of joins.
pub fn bridge_contigs(asm: &mut Assembly, reads: &ReadStore, p: &Params) -> usize {
    let n = asm.contigs.len();
    let lin: Vec<usize> = (0..n).filter(|&i| !asm.contigs[i].circular).collect();
    if lin.is_empty() {
        return 0;
    }
    let ends = Ends {
        len: asm.contigs.iter().map(|c| c.seq.len()).collect(),
        linear: asm.contigs.iter().map(|c| !c.circular).collect(),
    };
    let (k, w) = (p.polish_k, index_w(asm, p.polish_w, p));
    let refs: Vec<&[u8]> = asm.contigs.iter().map(|c| c.seq.as_slice()).collect();
    let idx = contig_index(&refs, k, w);
    let eps = p.diag_eps as i64;

    let clen: Vec<i64> = asm.contigs.iter().map(|c| c.seq.len() as i64).collect();
    // Bridging observations from every read.
    let obs: Vec<Obs> = (0..reads.len())
        .into_par_iter()
        .flat_map_iter(|ri| {
            let seq = reads.seq(ri);
            let hits = end_hits(&seq, &idx, &ends, k, w, eps);
            let mut out = Vec::new();
            for a in &hits {
                for b in &hits {
                    if a.end == b.end || a.dir != 1 || b.dir != -1 {
                        continue;
                    }
                    // Overlapping ends are allowed, but a read that merely
                    // contains a short contig (overlap = whole contig) is not
                    // evidence of adjacency.
                    let ovl = a.term - b.term;
                    let shorter = clen[(a.end / 2) as usize].min(clen[(b.end / 2) as usize]);
                    if ovl > MAX_OVERLAP || ovl * 2 >= shorter {
                        continue;
                    }
                    // The read must align past the shared stretch into unique
                    // sequence of *both* contigs; a read that only matches a
                    // repeat at the two ends (e.g. two rRNA copies) is not a
                    // bridge.
                    let need = ovl.max(0) + MIN_UNIQUE;
                    if a.depth_in < need || b.depth_in < need {
                        continue;
                    }
                    out.push(Obs {
                        from: a.end,
                        to: b.end,
                        read: ri as u32,
                        t1: a.term,
                        t2: b.term,
                    });
                }
            }
            out
        })
        .collect();
    if obs.is_empty() {
        return 0;
    }

    // Group by unordered end pair.
    let mut by_pair: BTreeMap<(u32, u32), Vec<Obs>> = BTreeMap::new();
    for o in obs {
        let key = (o.from.min(o.to), o.from.max(o.to));
        by_pair.entry(key).or_default().push(o);
    }
    // Keep only gap-consistent support.
    let mut support: BTreeMap<(u32, u32), (usize, Obs)> = BTreeMap::new();
    for (key, mut v) in by_pair {
        v.sort_by_key(|o| o.t2 - o.t1);
        let med = v[v.len() / 2];
        let mg = med.t2 - med.t1;
        let tol = (mg.abs() / 10).max(500);
        let n_ok = v
            .iter()
            .filter(|o| ((o.t2 - o.t1) - mg).abs() <= tol)
            .count();
        if n_ok >= MIN_SUPPORT {
            support.insert(key, (n_ok, med));
        }
    }
    // Mutual-best partner per end.
    let n_ends = 2 * n;
    // An end with two equally supported partners is ambiguous.
    let mut best: Vec<Option<(u32, usize)>> = vec![None; n_ends];
    let mut tied = vec![false; n_ends];
    for (&(a, b), &(cnt, _)) in &support {
        for (x, y) in [(a, b), (b, a)] {
            let slot = &mut best[x as usize];
            match *slot {
                Some((_, c)) if c > cnt => {}
                Some((_, c)) if c == cnt => tied[x as usize] = true,
                _ => {
                    *slot = Some((y, cnt));
                    tied[x as usize] = false;
                }
            }
        }
    }
    let mut joins: Vec<Option<Join>> = vec![None; n_ends];
    let debug = std::env::var_os("RUSTYFLY_DEBUG").is_some();
    for (&(a, b), &(cnt, o)) in &support {
        let mutual = best[a as usize].map(|x| x.0) == Some(b)
            && best[b as usize].map(|x| x.0) == Some(a)
            && !tied[a as usize]
            && !tied[b as usize];
        if debug {
            eprintln!(
                "BRIDGE {}{} <-> {}{} reads={} gap={} mutual={} median_read={}",
                asm.contigs[(a / 2) as usize].name,
                if a % 2 == 0 { "/head" } else { "/tail" },
                asm.contigs[(b / 2) as usize].name,
                if b % 2 == 0 { "/head" } else { "/tail" },
                cnt,
                o.t2 - o.t1,
                mutual,
                reads.name(o.read as usize)
            );
        }
        if !mutual {
            continue;
        }
        let read = &reads.seq(o.read as usize);
        let (gap_seq, trim) = if o.t2 >= o.t1 {
            (read[o.t1 as usize..o.t2 as usize].to_vec(), 0usize)
        } else {
            (Vec::new(), (o.t1 - o.t2) as usize)
        };
        // Leaving `from` the read is read forward; leaving `to`, reverse-complemented.
        joins[o.from as usize] = Some(Join {
            to: o.to,
            seq: gap_seq.clone(),
            cut: 0,
            trim,
        });
        joins[o.to as usize] = Some(Join {
            to: o.from,
            seq: revcomp(&gap_seq),
            cut: 0,
            trim,
        });
    }
    apply_joins(asm, &joins)
}

/// Merge contigs along `joins` (indexed by end id). Returns the number of
/// joins applied; contigs are renamed and sorted by length if any.
fn apply_joins(asm: &mut Assembly, joins: &[Option<Join>]) -> usize {
    let n = asm.contigs.len();
    if joins.iter().all(|j| j.is_none()) {
        return 0;
    }
    // Walk chains of oriented contigs. Left end of (c, fwd) is the head if fwd;
    // right end is the tail if fwd.
    let oriented = |c: usize, fwd: bool| -> Vec<u8> {
        if fwd {
            asm.contigs[c].seq.clone()
        } else {
            revcomp(&asm.contigs[c].seq)
        }
    };
    let left_end = |c: usize, fwd: bool| -> usize {
        if fwd {
            2 * c
        } else {
            2 * c + 1
        }
    };
    let right_end = |c: usize, fwd: bool| -> usize {
        if fwd {
            2 * c + 1
        } else {
            2 * c
        }
    };
    let mut used = vec![false; n];
    let mut out: Vec<Contig> = Vec::new();
    let mut n_joins = 0usize;
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| asm.contigs[b].seq.len().cmp(&asm.contigs[a].seq.len()));
    for &c in &order {
        if used[c] {
            continue;
        }
        if asm.contigs[c].circular {
            used[c] = true;
            out.push(asm.contigs[c].clone());
            continue;
        }
        // Find the chain start by walking left.
        let (mut cur, mut fwd) = (c, true);
        let mut cyclic = false;
        for _ in 0..n {
            let le = left_end(cur, fwd);
            let j = match &joins[le] {
                Some(j) => j,
                None => break,
            };
            let pc = (j.to / 2) as usize;
            let pf = j.to % 2 == 1; // j.to is the right end of the previous contig
            if used[pc] || asm.contigs[pc].circular {
                break;
            }
            if (pc, pf) == (c, true) {
                cyclic = true;
                break;
            }
            if pc == c {
                break; // hairpin
            }
            cur = pc;
            fwd = pf;
        }
        let start = if cyclic { (c, true) } else { (cur, fwd) };
        let mut seq = oriented(start.0, start.1);
        // Bases of the last contig still in `seq` (a join may cut into it).
        let mut last_len = seq.len();
        let mut cov_bp = asm.contigs[start.0].coverage * seq.len() as f64;
        let mut members = asm.contigs[start.0].reads.clone();
        let mut path = asm.contigs[start.0].path.clone();
        used[start.0] = true;
        let (mut x, mut xf) = start;
        let mut circular = false;
        let mut front_trim = 0usize;
        for _ in 0..n {
            let j = match &joins[right_end(x, xf)] {
                Some(j) => j,
                None => break,
            };
            let nc = (j.to / 2) as usize;
            let nf = j.to % 2 == 0; // j.to is the left end of the next contig
            if j.cut >= last_len {
                break;
            }
            if (nc, nf) == start {
                if j.trim + j.cut >= seq.len() {
                    break;
                }
                seq.truncate(seq.len() - j.cut);
                seq.extend_from_slice(&j.seq);
                front_trim = j.trim;
                circular = true;
                n_joins += 1;
                break;
            }
            if used[nc] || asm.contigs[nc].circular {
                break;
            }
            let nseq = oriented(nc, nf);
            if j.trim >= nseq.len() {
                break;
            }
            seq.truncate(seq.len() - j.cut);
            seq.extend_from_slice(&j.seq);
            seq.extend_from_slice(&nseq[j.trim..]);
            last_len = nseq.len() - j.trim;
            cov_bp += asm.contigs[nc].coverage * last_len as f64;
            members.extend_from_slice(&asm.contigs[nc].reads);
            path.extend_from_slice(&asm.contigs[nc].path);
            used[nc] = true;
            n_joins += 1;
            x = nc;
            xf = nf;
        }
        if circular && front_trim > 0 && front_trim < seq.len() {
            seq.drain(..front_trim);
        }
        let coverage = if seq.is_empty() {
            0.0
        } else {
            cov_bp / seq.len() as f64
        };
        out.push(Contig {
            name: String::new(),
            seq,
            reads: members,
            circular,
            coverage,
            multiplicity: 1,
            is_repeat: false,
            path,
        });
    }
    if n_joins > 0 {
        out.sort_by_key(|c| std::cmp::Reverse(c.seq.len()));
        for (i, c) in out.iter_mut().enumerate() {
            c.name = format!("contig_{}", i + 1);
        }
        asm.contigs = out;
        asm.links.clear(); // read-graph links no longer describe the joined contigs
    }
    n_joins
}

/// Contig end region searched for overlaps with other contig ends.
const OVL_END: usize = 250_000;
/// Shortest contig considered for end-overlap joining.
const OVL_MIN_CONTIG: usize = 5_000;
/// Minimizer k for end overlaps (polished contigs, haplotype divergence).
const OVL_K: usize = 19;

/// The best overlap of one contig end (oriented outward) with the start of
/// another contig end (oriented inward).
#[derive(Clone, Copy, Debug)]
struct EndOvl {
    partner: u32,
    score: u32,
    second: u32,
    /// Splice anchor: position in this end's outward region (length `elen`)
    /// and in the partner's inward region.
    xs: u32,
    ys: u32,
    elen: u32,
}

/// Outward-oriented end region of contig `c`: the tail as is, the head
/// reverse-complemented, so the terminus is the last base either way.
fn end_region(seq: &[u8], tail: bool) -> Vec<u8> {
    let e = seq.len().min(OVL_END);
    if tail {
        seq[seq.len() - e..].to_vec()
    } else {
        revcomp(&seq[..e])
    }
}

/// Inward-oriented end region (the head as is, the tail reverse-complemented),
/// so an overlap entering this end starts at its first base.
fn inward_region(seq: &[u8], head: bool) -> Vec<u8> {
    let e = seq.len().min(OVL_END);
    if head {
        seq[..e].to_vec()
    } else {
        revcomp(&seq[seq.len() - e..])
    }
}

/// Fraction of the minimizers of `xsk` inside the chain that recur in `ysk`
/// at the chained offset, counted over colinear stretches of the chain (the
/// inside of an indel or structural variant is skipped), and the fraction of
/// the chain's span those stretches cover.
fn overlap_identity(
    xsk: &[crate::minimizer::Minimizer],
    ysk: &[crate::minimizer::Minimizer],
    ch: &[(u32, u32)],
) -> (f64, f64) {
    let mut ypos: HashMap<u64, Vec<u32>> = HashMap::with_capacity(ysk.len());
    for m in ysk {
        ypos.entry(m.hash).or_default().push(m.pos);
    }
    let (mut tot, mut hit, mut colinear) = (0u64, 0u64, 0u64);
    for pair in ch.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        let (da, db) = (a.0 as i64 - a.1 as i64, b.0 as i64 - b.1 as i64);
        let drift = (db - da).abs();
        if drift > 50 {
            continue;
        }
        colinear += (b.0 - a.0) as u64;
        let lo = xsk.partition_point(|m| m.pos < a.0);
        let hi = xsk.partition_point(|m| m.pos < b.0);
        for m in &xsk[lo..hi] {
            tot += 1;
            let want = m.pos as i64 - da;
            if let Some(v) = ypos.get(&m.hash) {
                if v.iter().any(|&y| (y as i64 - want).abs() <= drift + 20) {
                    hit += 1;
                }
            }
        }
    }
    let span = match (ch.first(), ch.last()) {
        (Some(a), Some(b)) if b.0 > a.0 => (b.0 - a.0) as f64,
        _ => return (0.0, 0.0),
    };
    let ident = if tot == 0 {
        0.0
    } else {
        hit as f64 / tot as f64
    };
    (ident, colinear as f64 / span)
}

fn best_end_overlap(
    asm: &Assembly,
    idx: &MinIndex,
    e: u32,
    w: usize,
    min_ovl: u32,
) -> Option<EndOvl> {
    let k = OVL_K;
    let c = (e / 2) as usize;
    let tail = e % 2 == 1;
    let seq = &asm.contigs[c].seq;
    let len = seq.len();
    let region = end_region(seq, tail);
    let elen = region.len();
    let sk = sketch(&region, k, w);
    // (partner end, x, y) anchors from minimizers present exactly twice in
    // the assembly: here and in the partner's end region.
    let mut hits: Vec<(u32, u32, u32)> = Vec::new();
    for m in &sk {
        let occ = idx.get(m.hash);
        if occ.len() != 2 {
            continue;
        }
        let self_pos = if tail {
            (len - elen + m.pos as usize) as u64
        } else {
            (elen - m.pos as usize - k) as u64
        };
        for v in occ.iter() {
            let o = (v >> 32) as usize;
            let po = (v >> 1) & 0x7fff_ffff;
            if o == c && po == self_pos {
                continue;
            }
            let oc = &asm.contigs[o];
            if oc.circular || oc.seq.len() < OVL_MIN_CONTIG {
                continue;
            }
            let olen = oc.seq.len() as u64;
            let oe = (olen as usize).min(OVL_END) as u64;
            // The region's strand is relative to its own (outward) orientation;
            // the partner continues it forward if the strands agree.
            let same = m.strand == (v & 1 == 1);
            let (pend, y) = if same {
                ((2 * o) as u32, po)
            } else {
                ((2 * o + 1) as u32, olen - po - k as u64)
            };
            // An end overlap of length L has x - y = elen - L >= 0, give or
            // take a structural variant.
            if pend == e || y >= oe || y > m.pos as u64 + 15_000 {
                continue;
            }
            hits.push((pend, m.pos, y as u32));
        }
    }
    hits.sort_unstable();
    let mut best: Option<EndOvl> = None;
    let mut second = 0u32;
    let mut i = 0;
    let mut pairs: Vec<(u32, u32)> = Vec::new();
    while i < hits.len() {
        let mut j = i + 1;
        while j < hits.len() && hits[j].0 == hits[i].0 {
            j += 1;
        }
        let pend = hits[i].0;
        pairs.clear();
        pairs.extend(hits[i..j].iter().map(|h| (h.1, h.2)));
        i = j;
        // Haplotypes differ by kilobase indels: let the chain jump that far.
        let ch = chain_anchors(&pairs, 15_000, 30_000);
        if ch.len() < 20 {
            continue;
        }
        let (x0, y0) = ch[0];
        let (x1, y1) = *ch.last().unwrap();
        let span = (x1 + k as u32 - x0).min(y1 + k as u32 - y0);
        if span < min_ovl {
            continue;
        }
        // The overlap must run to this end's terminus and start at the
        // partner's (up to a structural variant's worth of haplotype-specific
        // sequence), and must not swallow either contig.
        let tol = (span / 5).clamp(500, 15_000);
        let olen = asm.contigs[(pend / 2) as usize].seq.len() as u32;
        if elen as u32 - (x1 + k as u32) > tol
            || y0 > tol
            || span + 1000 >= len as u32
            || span + 1000 >= olen
        {
            continue;
        }
        // A handful of unique k-mers inside a repeat is not an overlap. In a
        // satellite or rDNA array only unit-specific variants are unique, so
        // the bar is low; the chain must then be colinear.
        let lo = sk.partition_point(|m| m.pos < x0);
        let hi = sk.partition_point(|m| m.pos <= x1);
        if (ch.len() as f64) < 0.02 * (hi - lo).max(1) as f64 {
            continue;
        }
        // Same locus (or its other haplotype), not a paralogous copy: nearly
        // all k-mers of the overlap, repeats included, recur in the partner
        // at the chained offset. Copies of a repeat family differ by 1% or
        // more; allelic sequence by a few tenths of a percent.
        let o = (pend / 2) as usize;
        let ysk = sketch(
            &inward_region(&asm.contigs[o].seq, pend.is_multiple_of(2)),
            k,
            w,
        );
        let (ident, colinear) = overlap_identity(&sk, &ysk, &ch);
        if ident < 0.85 || colinear < 0.8 {
            continue;
        }
        let score = ch.len() as u32;
        // Splice at the anchor nearest the middle of the overlap.
        let mid = (x0 + x1) / 2;
        let &(xs, ys) = ch
            .iter()
            .min_by_key(|a| (a.0 as i64 - mid as i64).abs())
            .unwrap();
        let cand = EndOvl {
            partner: pend,
            score,
            second: 0,
            xs,
            ys,
            elen: elen as u32,
        };
        match best {
            Some(b) if b.score >= score => second = second.max(score),
            Some(b) => {
                second = second.max(b.score);
                best = Some(cand);
            }
            None => best = Some(cand),
        }
    }
    best.map(|mut b| {
        b.second = second;
        b
    })
}

/// Join linear contigs whose ends overlap: the end of one runs, in sequence
/// found nowhere else in the assembly, into the start of another. Each end
/// must be the other's clear best partner. The joined contig switches from
/// one to the other at a shared k-mer in the middle of the overlap, so no
/// unpolished sequence is introduced. Returns the number of joins.
pub fn join_overlapping_ends(asm: &mut Assembly, p: &Params) -> usize {
    if p.meta || p.rna {
        return 0;
    }
    let n = asm.contigs.len();
    let ends: Vec<u32> = (0..n)
        .filter(|&c| !asm.contigs[c].circular && asm.contigs[c].seq.len() >= OVL_MIN_CONTIG)
        .flat_map(|c| [(2 * c) as u32, (2 * c + 1) as u32])
        .collect();
    if ends.is_empty() {
        return 0;
    }
    // Whole-assembly index (repeat copies anywhere disqualify an anchor),
    // sparse enough to stay within an eighth of the memory budget.
    let w = index_w(asm, 10, p);
    // As short as an overlap the read graph would accept.
    let min_ovl = p.min_overlap.max(1000) as u32;
    let refs: Vec<&[u8]> = asm.contigs.iter().map(|c| c.seq.as_slice()).collect();
    let idx = contig_index(&refs, OVL_K, w);
    let found: Vec<(u32, Option<EndOvl>)> = ends
        .par_iter()
        .map(|&e| (e, best_end_overlap(asm, &idx, e, w, min_ovl)))
        .collect();
    drop(idx);
    let mut by_end: Vec<Option<EndOvl>> = vec![None; 2 * n];
    for (e, f) in found {
        by_end[e as usize] = f;
    }
    let clear = |f: &EndOvl| f.second * 2 < f.score;
    let k = OVL_K;
    let mut joins: Vec<Option<Join>> = vec![None; 2 * n];
    for e in 0..2 * n {
        let f = match by_end[e] {
            Some(f) => f,
            None => continue,
        };
        let pe = f.partner as usize;
        if pe < e && pe != e {
            continue; // handled from the partner (lower id)
        }
        let g = match by_end[pe] {
            Some(g) => g,
            None => continue,
        };
        if std::env::var_os("RUSTYFLY_DEBUG").is_some() {
            let nm = |x: usize| {
                format!(
                    "{}{}",
                    asm.contigs[x / 2].name,
                    if x.is_multiple_of(2) {
                        "/head"
                    } else {
                        "/tail"
                    }
                )
            };
            eprintln!(
                "OVLJOIN {} <-> {} score={}/{} second={}/{} back={} splice={}/{}",
                nm(e),
                nm(pe),
                f.score,
                g.score,
                f.second,
                g.second,
                g.partner as usize == e,
                f.elen - f.xs,
                f.ys
            );
        }
        if g.partner as usize != e || !clear(&f) || !clear(&g) {
            continue;
        }
        let (xs, ys, elen) = (f.xs as usize, f.ys as usize, f.elen as usize);
        joins[e] = Some(Join {
            to: pe as u32,
            seq: Vec::new(),
            cut: elen - xs,
            trim: ys,
        });
        joins[pe] = Some(Join {
            to: e as u32,
            seq: Vec::new(),
            cut: ys + k,
            trim: elen - xs - k,
        });
    }
    apply_joins(asm, &joins)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::{Params, ReadType};
    use crate::graph::Contig;

    fn rand_seq(n: usize, mut s: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                b"ACGT"[(s % 4) as usize]
            })
            .collect()
    }

    fn contig(seq: Vec<u8>, cov: f64) -> Contig {
        Contig {
            name: String::new(),
            seq,
            reads: Vec::new(),
            circular: false,
            coverage: cov,
            multiplicity: 1,
            is_repeat: false,
            path: Vec::new(),
        }
    }

    /// Point substitutions every `step` bases (haplotype divergence).
    fn mutate(s: &[u8], step: usize) -> Vec<u8> {
        let mut t = s.to_vec();
        for i in (step / 2..t.len()).step_by(step) {
            t[i] = match t[i] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
        t
    }

    #[test]
    fn joins_overlapping_ends_in_any_orientation() {
        let g = rand_seq(300_000, 7);
        // a = g[0..130k], b = g[100k..300k] with the shared 30 kb diverged
        // like a second haplotype, given reverse-complemented.
        let a = g[..130_000].to_vec();
        let mut b = mutate(&g[100_000..130_000], 300);
        b.extend_from_slice(&g[130_000..]);
        let mut asm = Assembly {
            contigs: vec![contig(revcomp(&b), 30.0), contig(a, 28.0)],
            links: Vec::new(),
            alt: Vec::new(),
        };
        let p = Params::for_read_type(ReadType::NanoHq);
        assert_eq!(join_overlapping_ends(&mut asm, &p), 1);
        assert_eq!(asm.contigs.len(), 1);
        let s = &asm.contigs[0].seq;
        assert_eq!(s.len(), 300_000);
        // Identical to the genome outside the diverged overlap.
        let fw = if s[..1000] == g[..1000] {
            s.clone()
        } else {
            revcomp(s)
        };
        assert_eq!(&fw[..100_000], &g[..100_000]);
        assert_eq!(&fw[130_000..], &g[130_000..]);
    }

    #[test]
    fn paralogous_ends_are_not_joined() {
        // Two loci ending in copies of one 30 kb repeat that differ by 2%:
        // the shared k-mers occur only in these two ends, but the copies are
        // too divergent to be one locus.
        let r = rand_seq(30_000, 21);
        let mut a = rand_seq(120_000, 22);
        a.extend_from_slice(&r);
        let mut b = mutate(&r, 50);
        b.extend_from_slice(&rand_seq(120_000, 23));
        let mut asm = Assembly {
            contigs: vec![contig(a, 25.0), contig(b, 25.0)],
            links: Vec::new(),
            alt: Vec::new(),
        };
        let p = Params::for_read_type(ReadType::NanoHq);
        assert_eq!(join_overlapping_ends(&mut asm, &p), 0);
        assert_eq!(asm.contigs.len(), 2);
    }

    #[test]
    fn closes_a_circle_and_ignores_repeats() {
        let g = rand_seq(200_000, 11);
        // Circular molecule assembled linearly with 20 kb of redundant ends.
        let mut lin = g.clone();
        lin.extend_from_slice(&g[..20_000]);
        let mut asm = Assembly {
            contigs: vec![contig(lin, 20.0)],
            links: Vec::new(),
            alt: Vec::new(),
        };
        let p = Params::for_read_type(ReadType::NanoHq);
        assert_eq!(join_overlapping_ends(&mut asm, &p), 1);
        assert!(asm.contigs[0].circular);
        assert_eq!(asm.contigs[0].seq.len(), 200_000);

        // Two contigs ending in copies of one 20 kb repeat whose third copy
        // sits inside another contig: no join.
        let r = rand_seq(20_000, 3);
        let mut a = rand_seq(100_000, 5);
        a.extend_from_slice(&r);
        let mut b = r.clone();
        b.extend_from_slice(&rand_seq(100_000, 6));
        let mut c = rand_seq(60_000, 8);
        c.extend_from_slice(&r);
        c.extend_from_slice(&rand_seq(60_000, 9));
        let mut asm = Assembly {
            contigs: vec![contig(a, 20.0), contig(b, 20.0), contig(c, 20.0)],
            links: Vec::new(),
            alt: Vec::new(),
        };
        assert_eq!(join_overlapping_ends(&mut asm, &p), 0);
        assert_eq!(asm.contigs.len(), 3);
    }
}
