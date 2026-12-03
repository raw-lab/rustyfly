//! All-vs-all read overlap detection.
//!
//! 1. Every read is sketched with canonical `(k, w)` minimizers and the sketches
//!    are packed into one hash-sorted posting array (no per-read copies kept).
//!    Singletons (useless for overlaps) and over-represented repeat minimizers
//!    are dropped.
//! 2. Each read queries the index; shared minimizers become *anchors* keyed by
//!    (target, relative strand). Reverse-strand target coordinates are flipped
//!    so every anchor chain increases in both reads.
//! 3. Per target, anchors are clustered on the alignment diagonal (densest
//!    window of width `diag_eps`) and a strictly colinear longest-increasing
//!    chain is extracted, split at gaps longer than `max_jump`.
//! 4. The chain's first and last anchors are kept: they are exact k-mer matches,
//!    so the assembly layout can splice consecutive reads at base-precise
//!    offsets instead of approximate overlap spans.

use crate::config::Params;
use crate::minimizer::{sketch, MinMap};
use crate::seq::Record;
use rayon::prelude::*;

/// A confirmed overlap between two reads, stored once with `q < t`.
///
/// `q` is always in its forward orientation. `t` coordinates are in the
/// *oriented* frame of `t`: reverse-complemented when `rev` is true, so the
/// overlap reads left-to-right in both sequences.
#[derive(Clone, Copy, Debug)]
pub struct Overlap {
    /// Query read index.
    pub q: u32,
    /// Target read index.
    pub t: u32,
    /// `true` if the target is reverse-complemented relative to the query.
    pub rev: bool,
    /// Query length.
    pub q_len: u32,
    /// Target length.
    pub t_len: u32,
    /// Half-open chained interval on the query.
    pub q_start: u32,
    pub q_end: u32,
    /// Half-open chained interval on the oriented target.
    pub t_start: u32,
    pub t_end: u32,
    /// First chained anchor `(q_pos, t_pos)` (exact shared k-mer starts).
    pub first: (u32, u32),
    /// Last chained anchor `(q_pos, t_pos)`.
    pub last: (u32, u32),
    /// Number of anchors in the chain.
    pub n_anchors: u32,
    /// Estimated per-base divergence in `[0, 1)`.
    pub divergence: f32,
}

impl Overlap {
    /// Mapped length on the query.
    #[inline]
    pub fn q_span(&self) -> u32 {
        self.q_end - self.q_start
    }
    /// Mapped length on the target.
    #[inline]
    pub fn t_span(&self) -> u32 {
        self.t_end - self.t_start
    }
    /// Mean mapped length across the two reads.
    #[inline]
    pub fn mean_span(&self) -> u32 {
        (self.q_span() + self.t_span()) / 2
    }
}

/// Hash-sorted minimizer index over all reads.
pub struct Index {
    /// Minimizer hash -> slot in `offs`.
    keys: MinMap<u32>,
    /// `offs[i]..offs[i+1]` indexes the postings of `keys[i]`.
    offs: Vec<u32>,
    /// Packed postings: `read << 32 | pos << 1 | strand`.
    posts: Vec<u64>,
    /// Occurrence cutoff that was applied (for reporting).
    pub cutoff: usize,
}

#[inline]
fn pack(read: u32, pos: u32, strand: bool) -> u64 {
    ((read as u64) << 32) | ((pos as u64) << 1) | strand as u64
}

impl Index {
    /// Build the index, dropping singleton and over-represented minimizers.
    ///
    /// Two passes keep the memory peak low: the first collects only hashes
    /// (8 bytes each) to find which minimizers to keep and how many postings
    /// each has; the second re-sketches the reads and drops every posting
    /// straight into its pre-sized slot.
    pub fn build(reads: &[Record], p: &Params) -> Self {
        let (k, w) = (p.k, p.w);
        let mut hashes: Vec<u64> = reads
            .par_iter()
            .flat_map_iter(|r| sketch(&r.seq, k, w).into_iter().map(|m| m.hash))
            .collect();
        hashes.par_sort_unstable();

        // Occurrence of each distinct hash (only multi-copy ones matter).
        let mut runs: Vec<(u64, usize)> = Vec::new(); // (hash, count)
        let mut i = 0usize;
        while i < hashes.len() {
            let mut j = i + 1;
            while j < hashes.len() && hashes[j] == hashes[i] {
                j += 1;
            }
            if j - i >= 2 {
                runs.push((hashes[i], j - i));
            }
            i = j;
        }
        drop(hashes);
        // Repeat cutoff scales with coverage: a single-copy minimizer occurs
        // about once per covering read, so `median` tracks read depth. Keeping
        // anything up to ~20 copies retains anchors inside IS elements and
        // rRNA operons (dropping them leaves anchor-free gaps that split true
        // overlaps); only very high-copy, short repeats are discarded.
        let cutoff = if runs.is_empty() {
            usize::MAX
        } else {
            let mut occ: Vec<usize> = runs.iter().map(|r| r.1).collect();
            occ.sort_unstable();
            let idx = ((occ.len() as f64) * 0.999) as usize;
            let median = occ[occ.len() / 2];
            occ[idx.min(occ.len() - 1)]
                .max(p.max_minimizer_occ)
                .max(median.saturating_mul(20))
        };

        let kept = runs.iter().filter(|r| r.1 <= cutoff).count();
        let mut keys: MinMap<u32> = MinMap::default();
        keys.reserve(kept);
        let mut offs = Vec::with_capacity(kept + 1);
        offs.push(0u32);
        for &(h, len) in &runs {
            if len > cutoff {
                continue;
            }
            keys.insert(h, (offs.len() - 1) as u32);
            offs.push(offs.last().unwrap() + len as u32);
        }
        drop(runs);

        // Second pass: fill postings into their slots (read order within a key).
        let n_posts = *offs.last().unwrap() as usize;
        let mut posts = vec![0u64; n_posts];
        let mut fill: Vec<u32> = offs[..offs.len() - 1].to_vec();
        const CHUNK: usize = 1024;
        for (ci, chunk) in reads.chunks(CHUNK).enumerate() {
            // Sketch + key lookup in parallel; slot assignment stays sequential
            // so the posting order (and hence the result) is deterministic.
            let found: Vec<Vec<(u32, u64)>> = chunk
                .par_iter()
                .enumerate()
                .map(|(j, r)| {
                    let rid = (ci * CHUNK + j) as u32;
                    sketch(&r.seq, k, w)
                        .into_iter()
                        .filter_map(|m| {
                            keys.get(&m.hash)
                                .map(|&ki| (ki, pack(rid, m.pos, m.strand)))
                        })
                        .collect()
                })
                .collect();
            for v in found {
                for (ki, post) in v {
                    let slot = fill[ki as usize] as usize;
                    posts[slot] = post;
                    fill[ki as usize] += 1;
                }
            }
        }
        Index {
            keys,
            offs,
            posts,
            cutoff,
        }
    }

    /// Postings for a minimizer hash (empty if absent or filtered).
    #[inline]
    pub fn get(&self, h: u64) -> &[u64] {
        match self.keys.get(&h) {
            Some(&i) => {
                let i = i as usize;
                &self.posts[self.offs[i] as usize..self.offs[i + 1] as usize]
            }
            None => &[],
        }
    }

    /// Number of postings retained.
    pub fn n_postings(&self) -> usize {
        self.posts.len()
    }
}

/// One shared minimizer between a query and a target.
#[derive(Clone, Copy)]
struct Anchor {
    key: u64, // target << 1 | rev
    q: u32,
    t: u32, // oriented target coordinate
}

/// Strictly increasing (in both coordinates) longest chain over anchors that
/// are sorted by `q` ascending.
fn lis_strict(v: &[(u32, u32)]) -> Vec<(u32, u32)> {
    if v.is_empty() {
        return Vec::new();
    }
    // Process equal-q groups in descending t so two anchors sharing a q can
    // never both enter the chain.
    let mut order: Vec<usize> = (0..v.len()).collect();
    order.sort_unstable_by(|&a, &b| v[a].0.cmp(&v[b].0).then(v[b].1.cmp(&v[a].1)));
    let mut tails: Vec<usize> = Vec::new();
    let mut prev = vec![usize::MAX; v.len()];
    for &i in &order {
        let t = v[i].1;
        let pos = tails.partition_point(|&j| v[j].1 < t);
        if pos > 0 {
            prev[i] = tails[pos - 1];
        }
        if pos == tails.len() {
            tails.push(i);
        } else {
            tails[pos] = i;
        }
    }
    let mut out = Vec::with_capacity(tails.len());
    let mut cur = *tails.last().unwrap();
    loop {
        out.push(v[cur]);
        if prev[cur] == usize::MAX {
            break;
        }
        cur = prev[cur];
    }
    out.reverse();
    out
}

/// Best colinear chain for one (target, strand) anchor group.
///
/// Anchors are clustered on the diagonal `q - t` (densest window of width
/// `eps`), reduced to a strictly increasing chain, then split at gaps larger
/// than `max_gap`; the segment with the most anchors is returned.
pub fn chain_anchors(pairs: &[(u32, u32)], eps: i64, max_gap: u32) -> Vec<(u32, u32)> {
    if pairs.is_empty() {
        return Vec::new();
    }
    let mut d: Vec<(i64, u32, u32)> = pairs
        .iter()
        .map(|&(q, t)| (q as i64 - t as i64, q, t))
        .collect();
    d.sort_unstable();
    let (mut best_lo, mut best_hi, mut lo) = (0usize, 0usize, 0usize);
    for hi in 0..d.len() {
        while d[hi].0 - d[lo].0 > eps {
            lo += 1;
        }
        if hi - lo > best_hi - best_lo {
            best_lo = lo;
            best_hi = hi;
        }
    }
    let mut sel: Vec<(u32, u32)> = d[best_lo..=best_hi].iter().map(|x| (x.1, x.2)).collect();
    sel.sort_unstable();
    let chain = lis_strict(&sel);
    // Split at large gaps; keep the segment with the most anchors.
    let mut best = (0usize, 0usize);
    let mut s = 0usize;
    for i in 1..=chain.len() {
        let split = i == chain.len()
            || chain[i].0 - chain[i - 1].0 > max_gap
            || chain[i].1 - chain[i - 1].1 > max_gap;
        if split {
            if i - s > best.1 - best.0 {
                best = (s, i);
            }
            s = i;
        }
    }
    chain[best.0..best.1].to_vec()
}

/// Where an otherwise good alignment stops in the middle of both reads
/// (`read`, position in read-forward coordinates). Clusters of these on one
/// read, with no proper overlap spanning the point, mark a chimeric junction.
#[derive(Clone, Copy, Debug)]
pub struct Breakpoint {
    pub read: u32,
    pub pos: u32,
}

/// Detect all pairwise overlaps passing the configured filters.
pub fn all_vs_all(reads: &[Record], index: &Index, p: &Params) -> Vec<Overlap> {
    all_vs_all_with_breaks(reads, index, p).0
}

/// [`all_vs_all`] that also reports internal-alignment breakpoints.
pub fn all_vs_all_with_breaks(
    reads: &[Record],
    index: &Index,
    p: &Params,
) -> (Vec<Overlap>, Vec<Breakpoint>) {
    let k = p.k as u32;
    let eps = p.diag_eps as i64;
    let per_read: Vec<(Vec<Overlap>, Vec<Breakpoint>)> = (0..reads.len())
        .into_par_iter()
        .map(|qi| overlaps_for_read(qi, reads, index, p, k, eps))
        .collect();
    let mut ovl = Vec::new();
    let mut brk = Vec::new();
    for (o, b) in per_read {
        ovl.extend(o);
        brk.extend(b);
    }
    (ovl, brk)
}

fn overlaps_for_read(
    qi: usize,
    reads: &[Record],
    index: &Index,
    p: &Params,
    k: u32,
    eps: i64,
) -> (Vec<Overlap>, Vec<Breakpoint>) {
    let qid = qi as u32;
    let q_len = reads[qi].seq.len() as u32;
    let sk = sketch(&reads[qi].seq, p.k, p.w);
    if sk.is_empty() {
        return (Vec::new(), Vec::new());
    }
    let mut anchors: Vec<Anchor> = Vec::new();
    for m in &sk {
        for &post in index.get(m.hash) {
            let t = (post >> 32) as u32;
            if t <= qid {
                continue; // each unordered pair once
            }
            let tpos = ((post >> 1) & 0x7fff_ffff) as u32;
            let tstrand = post & 1 == 1;
            let rev = m.strand != tstrand;
            let t_len = reads[t as usize].seq.len() as u32;
            let t_eff = if rev {
                t_len.saturating_sub(tpos + k)
            } else {
                tpos
            };
            anchors.push(Anchor {
                key: ((t as u64) << 1) | rev as u64,
                q: m.pos,
                t: t_eff,
            });
        }
    }
    anchors.sort_unstable_by_key(|a| a.key);

    let mut out = Vec::new();
    let mut brk = Vec::new();
    let mut pairs: Vec<(u32, u32)> = Vec::new();
    let mut i = 0usize;
    while i < anchors.len() {
        let key = anchors[i].key;
        let mut j = i + 1;
        while j < anchors.len() && anchors[j].key == key {
            j += 1;
        }
        if (j - i) as u32 >= p.min_anchors {
            pairs.clear();
            pairs.extend(anchors[i..j].iter().map(|a| (a.q, a.t)));
            let chain = chain_anchors(&pairs, eps, p.max_jump);
            if chain.len() as u32 >= p.min_anchors {
                let t = (key >> 1) as u32;
                let rev = key & 1 == 1;
                let t_len = reads[t as usize].seq.len() as u32;
                match make_overlap(qid, t, rev, q_len, t_len, &chain, &sk, k, p) {
                    Verdict::Overlap(o) => out.push(o),
                    Verdict::Internal(b) => brk.extend(b),
                    Verdict::Reject => {}
                }
            }
        }
        i = j;
    }
    (out, brk)
}

/// Outcome of evaluating one chain.
enum Verdict {
    Overlap(Overlap),
    /// Good alignment that stops inside both reads: breakpoints on each.
    Internal(Vec<Breakpoint>),
    Reject,
}

/// Turn a chain into an [`Overlap`], applying the length/divergence/hang filters.
#[allow(clippy::too_many_arguments)]
fn make_overlap(
    q: u32,
    t: u32,
    rev: bool,
    q_len: u32,
    t_len: u32,
    chain: &[(u32, u32)],
    sk: &[crate::minimizer::Minimizer],
    k: u32,
    p: &Params,
) -> Verdict {
    let (fq, ft) = chain[0];
    let (lq, lt) = *chain.last().unwrap();
    let q_start = fq;
    let q_end = (lq + k).min(q_len);
    let t_start = ft;
    let t_end = (lt + k).min(t_len);
    if q_end <= q_start || t_end <= t_start {
        return Verdict::Reject;
    }
    let span = ((q_end - q_start) + (t_end - t_start)) / 2;
    if (span as usize) < p.min_overlap {
        return Verdict::Reject;
    }
    // Divergence from the fraction of query minimizers that were chained.
    let lo = sk.partition_point(|m| m.pos < fq);
    let hi = sk.partition_point(|m| m.pos <= lq);
    let n_q = (hi - lo).max(1) as f64;
    let ratio = (chain.len() as f64 / n_q).clamp(1e-6, 1.0);
    let divergence = (1.0 - ratio.powf(1.0 / k as f64)) as f32;
    if divergence > p.max_divergence {
        return Verdict::Reject;
    }
    // Overhangs: unaligned sequence on the side where both reads continue.
    let left_hang = q_start.min(t_start);
    let right_hang = (q_len - q_end).min(t_len - t_end);
    let extended = span + left_hang + right_hang;
    if left_hang > p.max_overhang
        || right_hang > p.max_overhang
        || (span as f32) < (extended as f32) * p.overhang_ratio
    {
        // Internal match: record where it stops on each read (forward
        // coordinates) for chimera detection.
        let fwd_t = |x: u32| if rev { t_len - x } else { x };
        let mut b = Vec::with_capacity(4);
        if left_hang > p.max_overhang {
            b.push(Breakpoint { read: q, pos: q_start });
            b.push(Breakpoint { read: t, pos: fwd_t(t_start) });
        }
        if right_hang > p.max_overhang {
            b.push(Breakpoint { read: q, pos: q_end });
            b.push(Breakpoint { read: t, pos: fwd_t(t_end) });
        }
        return Verdict::Internal(b);
    }
    Verdict::Overlap(Overlap {
        q,
        t,
        rev,
        q_len,
        t_len,
        q_start,
        q_end,
        t_start,
        t_end,
        first: (fq, ft),
        last: (lq, lt),
        n_anchors: chain.len() as u32,
        divergence,
    })
}

/// Flag chimeric reads. A read is chimeric (two unrelated molecules joined
/// during library preparation) when, at some interior point,
///  * no proper overlap spans the point, and
///  * several *internal* alignments stop exactly there: reads from either
///    source locus align up to the junction and then diverge.
/// A legitimate read that is merely the only one bridging a thin stretch has
/// no such breakpoint cluster, so it is kept (removing it would break the
/// layout). Chimeric reads stay out of the layout graph but are still used for
/// polishing, where only their dominant segment aligns.
pub fn detect_chimeras(
    reads: &[Record],
    overlaps: &[Overlap],
    breaks: &[Breakpoint],
    p: &Params,
) -> Vec<bool> {
    let n = reads.len();
    let mut iv: Vec<Vec<(u32, u32)>> = vec![Vec::new(); n];
    for o in overlaps {
        iv[o.q as usize].push((o.q_start, o.q_end));
        let (s, e) = if o.rev {
            (o.t_len - o.t_end, o.t_len - o.t_start)
        } else {
            (o.t_start, o.t_end)
        };
        iv[o.t as usize].push((s, e));
    }
    let mut bp: Vec<Vec<u32>> = vec![Vec::new(); n];
    for b in breaks {
        bp[b.read as usize].push(b.pos);
    }
    // Slack around a junction: chain ends sit within a few anchor spacings of
    // the true alignment end.
    let delta = (2 * (p.k + p.w) as u32).max(50);
    let margin = (p.min_overlap as u32 / 2).max(500);
    (0..n)
        .into_par_iter()
        .map(|r| {
            let b = &bp[r];
            if b.len() < 2 {
                return false;
            }
            let len = reads[r].seq.len() as u32;
            if len < 2 * margin {
                return false;
            }
            let v = &iv[r];
            let mut starts: Vec<u32> = v.iter().map(|x| x.0).collect();
            let mut ends: Vec<u32> = v.iter().map(|x| x.1).collect();
            starts.sort_unstable();
            ends.sort_unstable();
            let mut bs = b.clone();
            bs.sort_unstable();
            for (i, &j) in bs.iter().enumerate() {
                if j < margin || j + margin > len {
                    continue;
                }
                // Breakpoints clustered at j.
                let hi_idx = bs.partition_point(|&x| x <= j + delta);
                if hi_idx - i < 2 {
                    continue;
                }
                let lo = j.saturating_sub(delta);
                let hi = j + delta;
                // Proper overlaps spanning [lo, hi]: start <= lo and end >= hi.
                let n_start = starts.partition_point(|&s| s <= lo);
                let n_end_before = ends.partition_point(|&e| e < hi);
                if n_start as i64 - n_end_before as i64 > 0 {
                    continue;
                }
                return true;
            }
            false
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lis_is_strict_in_both_coordinates() {
        let v = vec![(1, 10), (2, 5), (2, 11), (3, 12), (4, 12), (5, 13)];
        let c = lis_strict(&v);
        for w in c.windows(2) {
            assert!(w[1].0 > w[0].0 && w[1].1 > w[0].1);
        }
        assert_eq!(c.len(), 4); // (1,10),(2,11),(3,12),(5,13)
    }

    #[test]
    fn chain_prefers_dense_diagonal() {
        let mut pairs: Vec<(u32, u32)> = (0..50).map(|i| (100 + i * 10, i * 10)).collect();
        pairs.push((300, 5000)); // off-diagonal repeat hit
        pairs.sort_unstable();
        let c = chain_anchors(&pairs, 50, 1000);
        assert_eq!(c.len(), 50);
        assert!(c.iter().all(|&(q, t)| q - t == 100));
    }
}
