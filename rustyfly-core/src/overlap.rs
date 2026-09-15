//! All-vs-all read overlap detection.
//!
//! Pipeline per the long-read mapping literature:
//! 1. Index minimizers across every read (dropping repetitive ones).
//! 2. For each read, gather *anchors* (shared minimizers) grouped by target read
//!    and relative strand.
//! 3. Find the best colinear chain of anchors with a gap-penalised dynamic
//!    program (the minimap2 chaining recurrence, simplified).
//! 4. Estimate sequence divergence over the chained region with the Mash
//!    distance estimator and emit an [`Overlap`].

use crate::config::Params;
use crate::minimizer::{sketch, Minimizer};
use crate::seq::Record;
use rayon::prelude::*;
use std::collections::HashMap;

/// A confirmed overlap between two reads, stored once with `q < t`.
#[derive(Clone, Debug)]
pub struct Overlap {
    /// Query read index.
    pub q: u32,
    /// Target read index.
    pub t: u32,
    /// Query length.
    pub q_len: u32,
    /// Target length.
    pub t_len: u32,
    /// Half-open query interval `[q_start, q_end)`.
    pub q_start: u32,
    pub q_end: u32,
    /// Half-open target interval `[t_start, t_end)` in **target forward** coords.
    pub t_start: u32,
    pub t_end: u32,
    /// `true` = same strand, `false` = reverse complement.
    pub same_strand: bool,
    /// Number of anchors supporting the chain.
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

/// Minimizer posting: which read, where, on which strand.
#[derive(Clone, Copy)]
struct Posting {
    read: u32,
    pos: u32,
    strand: bool,
}

/// Inverted index from minimizer hash to its postings, plus per-read sketches.
pub struct Index {
    map: HashMap<u64, Vec<Posting>>,
    /// Sketch for each read (kept for region minimizer counting in divergence).
    pub sketches: Vec<Vec<Minimizer>>,
}

impl Index {
    /// Build the index, computing sketches in parallel and dropping minimizers
    /// whose occurrence exceeds an adaptive repeat cutoff.
    pub fn build(reads: &[Record], p: &Params) -> Self {
        let sketches: Vec<Vec<Minimizer>> = reads
            .par_iter()
            .map(|r| sketch(&r.seq, p.k, p.w))
            .collect();

        let mut map: HashMap<u64, Vec<Posting>> = HashMap::new();
        for (rid, sk) in sketches.iter().enumerate() {
            for m in sk {
                map.entry(m.hash).or_default().push(Posting {
                    read: rid as u32,
                    pos: m.pos,
                    strand: m.strand,
                });
            }
        }

        // Adaptive repeat filter: drop the most frequent minimizers. We keep a
        // minimizer unless its occurrence is both large in absolute terms and in
        // the upper tail of the frequency distribution.
        let mut occ: Vec<usize> = map.values().map(|v| v.len()).collect();
        occ.sort_unstable();
        let cutoff = if occ.is_empty() {
            usize::MAX
        } else {
            // 99.9th percentile, but never below an absolute floor.
            let idx = ((occ.len() as f64) * 0.999) as usize;
            occ.get(idx.min(occ.len() - 1))
                .copied()
                .unwrap_or(usize::MAX)
                .max(p.max_minimizer_occ)
        };
        map.retain(|_, v| v.len() <= cutoff);

        Index { map, sketches }
    }

    /// Count minimizers of read `rid` falling in `[lo, hi)`.
    fn region_count(&self, rid: u32, lo: u32, hi: u32) -> u32 {
        let sk = &self.sketches[rid as usize];
        // Sketches are position-sorted; binary search both ends.
        let start = sk.partition_point(|m| m.pos < lo);
        let end = sk.partition_point(|m| m.pos < hi);
        (end - start) as u32
    }
}

/// One shared minimizer between a query and a target.
#[derive(Clone, Copy)]
struct Anchor {
    q: u32,
    t: u32, // effective target coordinate (flipped for reverse strand)
}

/// Linear gap penalty used by the chaining DP.
#[inline]
fn gap_cost(gap: i64) -> i64 {
    if gap <= 0 {
        0
    } else {
        // Linear plus a tiny log term keeps long gaps expensive without
        // exploding for moderate indels.
        (gap as f64 * 0.5 + (gap as f64).log2()).round() as i64
    }
}

/// Chain anchors (already sorted by `q`) and return
/// `(score, q_lo, q_hi, t_lo, t_hi, count)` for the best colinear chain, where
/// the t coordinates are in the *effective* (possibly flipped) frame.
fn chain(anchors: &[Anchor], k: i64, max_jump: i64) -> Option<(i64, u32, u32, u32, u32, u32)> {
    let n = anchors.len();
    if n == 0 {
        return None;
    }
    let mut f = vec![k; n]; // each anchor seeds with weight ~k
    let mut prev = vec![usize::MAX; n];
    let mut best_i = 0usize;
    let mut best_f = f[0];

    for i in 1..n {
        let ai = anchors[i];
        // Look back over a bounded window for the best predecessor.
        let mut lower = 0usize;
        if i > 64 {
            lower = i - 64;
        }
        for j in (lower..i).rev() {
            let aj = anchors[j];
            let dq = ai.q as i64 - aj.q as i64;
            let dt = ai.t as i64 - aj.t as i64;
            if dq <= 0 || dt <= 0 {
                continue; // must be strictly colinear and increasing
            }
            if dq > max_jump || dt > max_jump {
                if dq > max_jump {
                    break; // anchors are q-sorted; no closer predecessors remain useful
                }
                continue;
            }
            let matched = dq.min(dt).min(k);
            let gap = (dq - dt).abs();
            let score = f[j] + matched - gap_cost(gap);
            if score > f[i] {
                f[i] = score;
                prev[i] = j;
            }
        }
        if f[i] > best_f {
            best_f = f[i];
            best_i = i;
        }
    }

    // Backtrack.
    let (mut q_lo, mut q_hi) = (u32::MAX, 0u32);
    let (mut t_lo, mut t_hi) = (u32::MAX, 0u32);
    let mut count = 0u32;
    let mut cur = best_i;
    while cur != usize::MAX {
        let a = anchors[cur];
        q_lo = q_lo.min(a.q);
        q_hi = q_hi.max(a.q);
        t_lo = t_lo.min(a.t);
        t_hi = t_hi.max(a.t);
        count += 1;
        cur = prev[cur];
    }
    // Extend ends by k so intervals cover the full final k-mer.
    Some((
        best_f,
        q_lo,
        q_hi + k as u32,
        t_lo,
        t_hi + k as u32,
        count,
    ))
}

/// Mash-distance divergence estimate from shared vs total region minimizers.
///
/// `j` is the Jaccard estimate `shared / (a + b - shared)`; the Mash distance
/// is `D = -ln(2j/(1+j)) / k`. Returns `D` clamped to `[0, 1)`.
#[inline]
fn mash_divergence(shared: u32, count_q: u32, count_t: u32, k: usize) -> f32 {
    let s = shared as f64;
    let denom = (count_q + count_t).saturating_sub(shared) as f64;
    if denom <= 0.0 || s <= 0.0 {
        return 0.5;
    }
    let j = (s / denom).clamp(1e-9, 1.0);
    let inner = (2.0 * j) / (1.0 + j);
    let d = -inner.ln() / (k as f64);
    (d.max(0.0).min(0.999)) as f32
}

/// Detect all pairwise overlaps passing the configured filters.
pub fn all_vs_all(reads: &[Record], index: &Index, p: &Params) -> Vec<Overlap> {
    let k = p.k as i64;
    let max_jump = p.max_jump as i64;

    // Each query produces a batch of overlaps; collect in parallel then flatten.
    let per_read: Vec<Vec<Overlap>> = (0..reads.len())
        .into_par_iter()
        .map(|qi| {
            let qid = qi as u32;
            let q_len = reads[qi].seq.len() as u32;
            let sk = &index.sketches[qi];
            if sk.is_empty() {
                return Vec::new();
            }
            // Bucket anchors by (target, relative strand).
            let mut buckets: HashMap<(u32, bool), Vec<Anchor>> = HashMap::new();
            for m in sk {
                if let Some(postings) = index.map.get(&m.hash) {
                    for pst in postings {
                        if pst.read <= qid {
                            continue; // record each unordered pair once (q < t)
                        }
                        let t_len = reads[pst.read as usize].seq.len() as u32;
                        let same = m.strand == pst.strand;
                        let t_eff = if same {
                            pst.pos
                        } else {
                            // Flip target coordinate for reverse-strand chaining.
                            t_len.saturating_sub(pst.pos + p.k as u32)
                        };
                        buckets
                            .entry((pst.read, same))
                            .or_default()
                            .push(Anchor { q: m.pos, t: t_eff });
                    }
                }
            }

            let mut out = Vec::new();
            for ((tid, same), mut anchors) in buckets {
                if (anchors.len() as u32) < p.min_anchors {
                    continue;
                }
                anchors.sort_unstable_by(|a, b| a.q.cmp(&b.q).then(a.t.cmp(&b.t)));
                let t_len = reads[tid as usize].seq.len() as u32;
                if let Some((_score, q_lo, q_hi, te_lo, te_hi, count)) =
                    chain(&anchors, k, max_jump)
                {
                    if count < p.min_anchors {
                        continue;
                    }
                    let q_start = q_lo;
                    let q_end = q_hi.min(q_len);
                    // Convert effective target coords back to forward coords.
                    let (t_start, t_end) = if same {
                        (te_lo, te_hi.min(t_len))
                    } else {
                        let s = t_len.saturating_sub(te_hi.min(t_len));
                        let e = t_len.saturating_sub(te_lo);
                        (s, e.min(t_len))
                    };
                    if q_end <= q_start || t_end <= t_start {
                        continue;
                    }
                    let span = ((q_end - q_start) + (t_end - t_start)) / 2;
                    if span < p.min_overlap as u32 {
                        continue;
                    }
                    let cq = index.region_count(qid, q_start, q_end);
                    let ct = index.region_count(tid, t_start, t_end);
                    let div = mash_divergence(count, cq, ct, p.k);
                    if div > p.max_divergence {
                        continue;
                    }
                    out.push(Overlap {
                        q: qid,
                        t: tid,
                        q_len,
                        t_len,
                        q_start,
                        q_end,
                        t_start,
                        t_end,
                        same_strand: same,
                        n_anchors: count,
                        divergence: div,
                    });
                }
            }
            out
        })
        .collect();

    per_read.into_iter().flatten().collect()
}
