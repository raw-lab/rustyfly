//! All-vs-all read overlap detection with bounded memory.
//!
//! 1. Reads shorter than the minimum overlap cannot overlap anything and are
//!    skipped. The rest are split into *batches* (contiguous read-id ranges)
//!    sized to a memory budget, so a 100+ Gb read set is indexed a few Gb at a
//!    time instead of all at once (the 1.1 single index overflowed `u32`
//!    offsets past ~4.29 G postings, i.e. ~24 Gb of reads).
//! 2. For each batch a bucketed minimizer index ([`crate::index`]) is built
//!    over its reads; every read with a smaller id queries it, so each pair is
//!    examined exactly once (`q < t`) and the result does not depend on the
//!    batching.
//! 3. Minimizer frequency: a minimizer seen more than the *soft* cutoff `C`
//!    (about 20 single-copy depths) is too repetitive to anchor freely, but is
//!    still kept up to a *hard* cutoff `H = 32 C`. A query uses such a
//!    minimizer only where a window of the read has no ordinary minimizer
//!    ("rescue"), so reads from repeats, organelles, plasmids, phages or very
//!    abundant community members (whose every minimizer is frequent) still get
//!    sparse, evenly spaced anchors instead of none. With several batches, `C`
//!    and `H` come from an exact count over a uniform 1/64 (or 1/256) sample of
//!    minimizer hashes across all reads and are scaled to each batch.
//! 4. Anchors are keyed by (target, relative strand), clustered on the
//!    alignment diagonal, reduced to a strictly colinear chain and split at
//!    long gaps; the chain's first/last anchors (exact shared k-mers) define the
//!    overlap so the layout can splice reads at base-precise offsets.
//! 5. Each query keeps at most `max_overlaps_per_read` overlaps (longest
//!    first), which bounds memory and time in extremely deep regions (rRNA in
//!    a metatranscriptome, organelles) without touching ordinary coverage.

use crate::config::Params;
use crate::index::{Hist, Keep, MinIndex, Postings, BUILD_BYTES_PER_ENTRY, BUILD_BYTES_PER_PACKED};
use crate::minimizer::{sketch, Minimizer};
use crate::store::ReadStore;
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

/// Where an otherwise good alignment stops in the middle of both reads
/// (`read`, position in read-forward coordinates), with the number `n` of
/// alignments stopping there. Clusters of these on one read, with no proper
/// overlap spanning the point, mark a chimeric junction.
#[derive(Clone, Copy, Debug)]
pub struct Breakpoint {
    pub read: u32,
    pub pos: u32,
    pub n: u32,
}

/// Containment of one read in the other: `(inner, outer)`, or `None` for a
/// dovetail. A strict order: equal extents (within `CONTAIN_FUZZ`, e.g. two
/// full-length reads of one transcript, whose noisy ends would otherwise let
/// each "contain" the other) resolve to the shorter read, then the higher id.
pub fn containment(o: &Overlap) -> Option<(u32, u32)> {
    const CONTAIN_FUZZ: i64 = 50;
    let (ql, tl) = (o.q_len as i64, o.t_len as i64);
    let (qs, qe, ts, te) = (
        o.q_start as i64,
        o.q_end as i64,
        o.t_start as i64,
        o.t_end as i64,
    );
    let (qh, th) = (ql - qe, tl - te);
    if (qs - ts).abs() <= CONTAIN_FUZZ && (qh - th).abs() <= CONTAIN_FUZZ {
        return if (ql, o.t) < (tl, o.q) {
            Some((o.q, o.t))
        } else {
            Some((o.t, o.q))
        };
    }
    if qs <= ts && qh <= th {
        return Some((o.q, o.t));
    }
    if qs >= ts && qh >= th {
        return Some((o.t, o.q));
    }
    None
}

/// What the overlap stage did (for the log).
#[derive(Clone, Debug, Default)]
pub struct OverlapReport {
    /// Reads long enough to overlap.
    pub eligible: usize,
    /// Index batches.
    pub n_batches: usize,
    /// Read bases per batch (target).
    pub batch_bases: u64,
    /// Estimated single-copy minimizer occurrence (≈ effective depth).
    pub depth: usize,
    /// Soft / hard occurrence cutoffs over all reads.
    pub cutoff: usize,
    pub hard_cutoff: usize,
    /// Largest batch index (postings).
    pub max_postings: usize,
    /// Overlap cap per query read.
    pub cap: usize,
    /// Overlaps dropped by the cap.
    pub capped: usize,
    /// Divergence threshold applied (calibrated unless set by the user).
    pub max_divergence: f32,
    /// `(inner, outer)` containments seen only in overlaps dropped by the cap.
    pub contained: Vec<(u32, u32)>,
}

#[inline]
fn pack(read: u32, pos: u32, strand: bool) -> u64 {
    ((read as u64) << 32) | ((pos as u64) << 1) | strand as u64
}

/// Soft/hard minimizer cutoffs from an occurrence histogram over all reads.
fn cutoffs(h: &Hist, p: &Params) -> (usize, usize, usize) {
    let depth = h.quantile(2, 0.5).max(1);
    // A single-copy minimizer occurs about once per covering read, so the
    // median multi-copy count tracks depth. Keeping up to ~20 copies retains
    // anchors inside IS elements and rRNA operons.
    let mut c = depth.saturating_mul(20).max(p.max_minimizer_occ);
    if p.meta {
        // Uneven coverage: the median is set by the many low-depth members;
        // let the tail of the distribution (abundant members) stay ordinary.
        c = c.max(h.quantile(2, 0.999));
    }
    (depth, c, c.saturating_mul(32))
}

/// Peak bytes of the overlap index per read base (all minimizers inserted).
fn index_bytes_per_base(w: usize, packed: bool) -> f64 {
    let per = if packed {
        BUILD_BYTES_PER_PACKED
    } else {
        BUILD_BYTES_PER_ENTRY
    };
    2.0 / (w as f64 + 1.0) * per as f64
}

/// Detect all pairwise overlaps passing the configured filters, plus internal
/// alignment breakpoints (sorted by read, clustered).
pub fn compute_overlaps(
    store: &ReadStore,
    lens: &[u32],
    p: &Params,
    log: &dyn Fn(&str),
) -> (Vec<Overlap>, Vec<Breakpoint>, OverlapReport) {
    let (o, b, mut r, c) = compute_overlaps_full(store, lens, p, log);
    r.contained = c;
    (o, b, r)
}

/// Overlaps, internal-alignment breakpoints, the report, and containments
/// `(inner, outer)` recorded for capped overlaps.
type FullOverlaps = (
    Vec<Overlap>,
    Vec<Breakpoint>,
    OverlapReport,
    Vec<(u32, u32)>,
);

/// [`compute_overlaps`] returning containments recorded for capped overlaps
/// separately.
fn compute_overlaps_full(
    store: &ReadStore,
    lens: &[u32],
    p: &Params,
    log: &dyn Fn(&str),
) -> FullOverlaps {
    let (k, w) = (p.k, p.w);
    let mut rep = OverlapReport::default();
    let min_len = p.min_overlap.max(k + w) as u32;
    let elig: Vec<u32> = (0..lens.len() as u32)
        .filter(|&i| lens[i as usize] >= min_len)
        .collect();
    rep.eligible = elig.len();
    if elig.is_empty() {
        return (Vec::new(), Vec::new(), rep, Vec::new());
    }
    let elig_bases: u64 = elig.iter().map(|&i| lens[i as usize] as u64).sum();

    // Batch plan.
    let max_len = elig
        .iter()
        .map(|&i| lens[i as usize] as u64)
        .max()
        .unwrap_or(0);
    let bounds = Some((lens.len() as u64, max_len));
    let packed = crate::index::packs(k, lens.len() as u64, max_len);
    let per_base = index_bytes_per_base(w, packed);
    let max_batch = if p.batch_bases > 0 {
        p.batch_bases
    } else {
        // What is left after the read store; the overlaps themselves grow
        // across batches, so the index gets a bit over half of it.
        let fixed = store.heap_bytes() as u64 + lens.len() as u64 * 16;
        let budget = p.mem_limit().saturating_sub(fixed) / 100 * 55;
        ((budget as f64 / per_base) as u64).max(64 << 20)
    };
    // Equal batches: the plan (and so the assembly) depends only on how
    // many batches are needed, not on the exact free memory, and no small
    // remainder batch gets noisy scaled cutoffs.
    let n_planned = elig_bases.div_ceil(max_batch.max(1)).max(1);
    let batch_bases = elig_bases.div_ceil(n_planned);
    let mut batches: Vec<(usize, usize)> = Vec::new(); // ranges into `elig`
    {
        let (mut s, mut acc) = (0usize, 0u64);
        for (i, &r) in elig.iter().enumerate() {
            acc += lens[r as usize] as u64;
            if acc >= batch_bases {
                batches.push((s, i + 1));
                s = i + 1;
                acc = 0;
            }
        }
        if s < elig.len() {
            batches.push((s, elig.len()));
        }
    }
    rep.n_batches = batches.len();
    rep.batch_bases = batch_bases.min(elig_bases);
    let hash_bits = 2 * k as u32;
    let emit_read = |r: u32, out: &mut Vec<(u64, u64)>| {
        let seq = store.seq(r as usize);
        for m in sketch(&seq, k, w) {
            out.push((m.hash, pack(r, m.pos, m.strand)));
        }
    };

    // Global cutoffs: exact from the single index, or from a hash sample.
    let multi = batches.len() > 1;
    let mut global: Option<(usize, usize, usize)> = None;
    if multi {
        let est_entries = elig_bases as f64 * 2.0 / (w as f64 + 1.0);
        let shift: u32 = if est_entries > 2e9 { 56 } else { 58 };
        log(&format!(
            "{} reads ({} bp) in {} index batches of <= {} bp; sampling 1/{} of minimizer hashes for global counts",
            elig.len(),
            elig_bases,
            batches.len(),
            batch_bases,
            1u64 << (64 - shift)
        ));
        let sample = MinIndex::build_bounded(
            elig.len(),
            hash_bits,
            Some((0, 0)),
            |i| lens[elig[i] as usize] as usize,
            |i, out| {
                let seq = store.seq(elig[i] as usize);
                for m in sketch(&seq, k, w) {
                    if m.hash.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> shift == 0 {
                        out.push((m.hash, 0));
                    }
                }
            },
            |_| Keep {
                min_count: usize::MAX,
                max_count: usize::MAX,
            },
        );
        global = Some(cutoffs(&sample.hist, p));
    }

    let mut overlaps: Vec<Overlap> = Vec::new();
    let mut breaks: Vec<Breakpoint> = Vec::new();
    let mut contained: Vec<(u32, u32)> = Vec::new();
    let eps = p.diag_eps as i64;
    let max_div = if p.auto_divergence {
        p.max_divergence_ceiling.max(p.max_divergence)
    } else {
        p.max_divergence
    };
    let mut cap = p.max_overlaps_per_read;
    for (bi, &(bs, be)) in batches.iter().enumerate() {
        let t_lo = elig[bs];
        let t_hi = elig[be - 1];
        let frac = (elig[bs..be]
            .iter()
            .map(|&r| lens[r as usize] as u64)
            .sum::<u64>() as f64
            / elig_bases as f64)
            .min(1.0);
        let mut soft_b = 0usize;
        let idx = MinIndex::build_bounded(
            be - bs,
            hash_bits,
            bounds,
            |i| lens[elig[bs + i] as usize] as usize,
            |i, out| emit_read(elig[bs + i], out),
            |h| match global {
                None => {
                    let (d, c, hc) = cutoffs(h, p);
                    global = Some((d, c, hc));
                    Keep {
                        min_count: 2,
                        max_count: hc,
                    }
                }
                Some((_, _, hc)) => Keep {
                    min_count: 1,
                    max_count: ((hc as f64 * frac).ceil() as usize).max(2),
                },
            },
        );
        let (depth, c_glob, h_glob) = global.unwrap();
        soft_b = soft_b.max(if multi {
            ((c_glob as f64 * frac).ceil() as usize).max(2)
        } else {
            c_glob
        });
        if bi == 0 {
            rep.depth = depth;
            rep.cutoff = c_glob;
            rep.hard_cutoff = h_glob;
            if cap == 0 {
                cap = depth.saturating_mul(16).clamp(256, 4096);
            }
            rep.cap = cap;
        }
        rep.max_postings = rep.max_postings.max(idx.n_postings());
        log(&format!(
            "batch {}/{}: {} reads indexed, {} postings ({} MB), occurrence cutoffs {}/{}",
            bi + 1,
            batches.len(),
            be - bs,
            idx.n_postings(),
            idx.heap_bytes() >> 20,
            soft_b,
            idx.keep.max_count
        ));

        // Queries: every eligible read with id < the batch's last target.
        let ctx = QueryCtx {
            idx: &idx,
            lens,
            p,
            max_div,
            k: k as u32,
            eps,
            soft: soft_b,
            t_lo,
            t_hi,
            cap,
        };
        const QCHUNK: usize = 1 << 12;
        let n_q = be; // elig[0..be]
        let mut s = 0usize;
        while s < n_q {
            let e = (s + QCHUNK).min(n_q);
            let res: Vec<QueryOut> = elig[s..e]
                .par_iter()
                .map(|&q| {
                    let seq = store.seq(q as usize);
                    ctx.query(q, &seq)
                })
                .collect();
            for r in res {
                overlaps.extend(r.overlaps);
                breaks.extend(r.breaks);
                contained.extend(r.contained);
            }
            s = e;
        }
        drop(idx);
        if breaks.len() > (1 << 24) {
            breaks = compress_breaks(breaks, p);
        }
    }

    // Global per-query cap across batches.
    if multi {
        let mut cnt = vec![0u32; lens.len()];
        for o in &overlaps {
            cnt[o.q as usize] += 1;
        }
        if cnt.iter().any(|&c| c as usize > cap) {
            let mut by_q: std::collections::HashMap<u32, Vec<(u32, u32, u32, usize)>> =
                std::collections::HashMap::new();
            for (i, o) in overlaps.iter().enumerate() {
                if cnt[o.q as usize] as usize > cap {
                    by_q.entry(o.q)
                        .or_default()
                        .push((o.mean_span(), o.n_anchors, o.t, i));
                }
            }
            let mut drop_ix = vec![false; overlaps.len()];
            for (_, mut v) in by_q {
                v.sort_unstable_by(|a, b| b.0.cmp(&a.0).then(b.1.cmp(&a.1)).then(a.2.cmp(&b.2)));
                for x in &v[cap..] {
                    drop_ix[x.3] = true;
                    if let Some(c) = containment(&overlaps[x.3]) {
                        contained.push(c);
                    }
                }
            }
            let before = overlaps.len();
            let mut i = 0usize;
            overlaps.retain(|_| {
                let keep = !drop_ix[i];
                i += 1;
                keep
            });
            rep.capped += before - overlaps.len();
        }
    }
    // Divergence threshold from the data: the bulk of overlaps are true, so
    // their upper tail (95th percentile of long overlaps, plus a margin)
    // marks where true overlaps end for this read set, whatever its quality.
    rep.max_divergence = max_div;
    if p.auto_divergence && max_div > p.max_divergence && !overlaps.is_empty() {
        // At most a few overlaps per query read, so a deep locus (an
        // organelle, a highly expressed transcript) does not set the
        // threshold for everything else.
        let long = 2 * p.min_overlap as u32;
        let sample = |min_span: u32| -> Vec<f32> {
            let (mut d, mut last, mut n) = (Vec::new(), u32::MAX, 0usize);
            for o in &overlaps {
                if o.q != last {
                    last = o.q;
                    n = 0;
                }
                if o.mean_span() >= min_span && n < 8 {
                    d.push(o.divergence);
                    n += 1;
                }
            }
            d
        };
        let mut d = sample(long);
        if d.len() < 100 {
            d = sample(0);
        }
        let i = ((d.len() as f64 * 0.95) as usize).min(d.len() - 1);
        let q95 = *d.select_nth_unstable_by(i, |a, b| a.total_cmp(b)).1;
        let thr = (q95 * 1.25 + 0.005).clamp(p.max_divergence, max_div);
        overlaps.retain(|o| o.divergence <= thr);
        rep.max_divergence = thr;
    }
    let breaks = compress_breaks(breaks, p);
    contained.sort_unstable();
    contained.dedup_by_key(|c| c.0);
    (overlaps, breaks, rep, contained)
}

struct QueryCtx<'a> {
    idx: &'a MinIndex,
    lens: &'a [u32],
    p: &'a Params,
    max_div: f32,
    k: u32,
    eps: i64,
    soft: usize,
    t_lo: u32,
    t_hi: u32,
    cap: usize,
}

/// One shared minimizer between a query and a target.
#[derive(Clone, Copy)]
struct Anchor {
    key: u64, // target << 1 | rev
    q: u32,
    t: u32, // oriented target coordinate
}

/// Query window (bp) within which a frequent minimizer is rescued when the
/// window has no ordinary one.
const RESCUE_WIN: u32 = 200;
/// Smallest rescue window, for short reads from a deep locus.
const RESCUE_WIN_DEEP: u32 = 50;
/// Breakpoints kept per query and batch.
const MAX_BREAKS: usize = 64;
/// Occurrence above this multiple of a read's median marks a repeat anchor.
const REPEAT_FOLD: u32 = 4;
/// Non-repeat anchors an overlap needs.
const MIN_UNIQUE_ANCHORS: u32 = 3;

impl QueryCtx<'_> {
    fn query(&self, qid: u32, seq: &[u8]) -> QueryOut {
        if qid >= self.t_hi {
            return QueryOut::default();
        }
        let p = self.p;
        let k = self.k;
        let q_len = seq.len() as u32;
        let sk = sketch(seq, p.k, p.w);
        if sk.is_empty() {
            return QueryOut::default();
        }
        let min_t = (qid + 1).max(self.t_lo);
        // Per minimizer: postings with t >= min_t, occurrence, and class:
        // 0 = absent (sequencing error; counts for divergence), 1 = ordinary,
        // 2 = frequent (rescue only), 3 = filtered repeat (ignored).
        let mut posts: Vec<Postings> = Vec::with_capacity(sk.len());
        let mut occ: Vec<u32> = Vec::with_capacity(sk.len());
        let mut class: Vec<u8> = Vec::with_capacity(sk.len());
        for m in &sk {
            let all = self.idx.get(m.hash);
            occ.push(all.len().min(u32::MAX as usize) as u32);
            if all.is_empty() {
                class.push(if self.idx.is_repetitive(m.hash) { 3 } else { 0 });
                posts.push(Postings::EMPTY);
                continue;
            }
            class.push(if all.len() <= self.soft { 1 } else { 2 });
            posts.push(all.from_id(min_t));
        }
        // Rescue: in each window without an ordinary minimizer, use the least
        // frequent frequent one. A read whose minimizers are frequent because
        // its locus is deep (organelle, abundant species, highly expressed
        // transcript) gets dense rescue; a normal-depth read only needs sparse
        // anchors across its repeats.
        let deep = {
            let mut o: Vec<u32> = occ.iter().copied().filter(|&x| x > 0).collect();
            !o.is_empty() && {
                let mid = o.len() / 2;
                (*o.select_nth_unstable(mid).1 as usize) > self.soft
            }
        };
        // Enough rescued anchors for an overlap of half the read.
        let win = if deep {
            (q_len / (4 * p.min_anchors.max(1))).clamp(RESCUE_WIN_DEEP, RESCUE_WIN)
        } else {
            RESCUE_WIN
        };
        let mut w0 = 0usize;
        while w0 < sk.len() {
            let wend = sk[w0].pos + win;
            let mut w1 = w0;
            let mut has_ord = false;
            let mut best: Option<usize> = None;
            while w1 < sk.len() && sk[w1].pos < wend {
                match class[w1] {
                    1 => has_ord = true,
                    2 if best.is_none_or(|b| occ[w1] < occ[b]) => {
                        best = Some(w1);
                    }
                    _ => {}
                }
                w1 += 1;
            }
            if !has_ord {
                if let Some(b) = best {
                    class[b] = 1;
                }
            }
            w0 = w1;
        }
        let mut anchors: Vec<Anchor> = Vec::new();
        for (i, m) in sk.iter().enumerate() {
            if class[i] != 1 {
                continue;
            }
            for post in posts[i].iter() {
                let t = (post >> 32) as u32;
                let tpos = ((post >> 1) & 0x7fff_ffff) as u32;
                let tstrand = post & 1 == 1;
                let rev = m.strand != tstrand;
                let t_len = self.lens[t as usize];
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
        if anchors.is_empty() {
            return QueryOut::default();
        }
        // Query minimizers that a perfect match would share: ordinary or
        // rescued ones, plus absent ones (sequencing errors).
        let mut elig_pre: Vec<u32> = Vec::with_capacity(sk.len() + 1);
        elig_pre.push(0);
        for &c in &class {
            let last = *elig_pre.last().unwrap();
            elig_pre.push(last + (c <= 1) as u32);
        }
        anchors.sort_unstable_by_key(|a| a.key);
        // Local depth of this read: median occurrence of its indexed
        // minimizers. Anchors far above it come from repeat copies; an
        // overlap supported by nothing else is repeat-induced (two reads
        // ending in different copies of an IS element, rRNA operon or
        // transposon) and is dropped. Reads of a deep locus (organelle,
        // abundant species) have a correspondingly high median, so their
        // overlaps stay.
        let rep_cut = {
            let mut o: Vec<u32> = occ.iter().copied().filter(|&x| x > 0).collect();
            if o.len() < 8 {
                u32::MAX
            } else {
                let mid = o.len() / 2;
                let m = *o.select_nth_unstable(mid).1;
                m.max(1).saturating_mul(REPEAT_FOLD)
            }
        };

        // Candidate targets (anchor groups). A read of an extremely deep
        // locus (a transcript expressed thousands of times) has thousands;
        // only the best-supported few times the per-read cap can survive
        // the cap, so only those are chained.
        let mut groups: Vec<(usize, usize)> = Vec::new();
        let mut i = 0usize;
        while i < anchors.len() {
            let key = anchors[i].key;
            let mut j = i + 1;
            while j < anchors.len() && anchors[j].key == key {
                j += 1;
            }
            if (j - i) as u32 >= p.min_anchors {
                groups.push((i, j));
            }
            i = j;
        }
        let max_groups = self.cap.saturating_mul(4).max(64);
        if groups.len() > max_groups {
            let mut n: Vec<usize> = groups.iter().map(|&(a, b)| b - a).collect();
            let at = n.len() - max_groups;
            let thr = *n.select_nth_unstable(at).1;
            groups.retain(|&(a, b)| b - a >= thr);
        }

        let mut out = Vec::new();
        let mut brk = Vec::new();
        let mut pairs: Vec<(u32, u32)> = Vec::new();
        for &(i, j) in &groups {
            let key = anchors[i].key;
            {
                pairs.clear();
                pairs.extend(anchors[i..j].iter().map(|a| (a.q, a.t)));
                let chain = chain_anchors(&pairs, self.eps, p.max_jump);
                let unique = || {
                    chain
                        .iter()
                        .filter(|&&(qp, _)| {
                            let ix = sk.partition_point(|m| m.pos < qp);
                            ix < occ.len() && occ[ix] <= rep_cut
                        })
                        .take(MIN_UNIQUE_ANCHORS as usize)
                        .count() as u32
                };
                if chain.len() as u32 >= p.min_anchors
                    && (rep_cut == u32::MAX || unique() >= MIN_UNIQUE_ANCHORS)
                {
                    let t = (key >> 1) as u32;
                    let rev = key & 1 == 1;
                    let t_len = self.lens[t as usize];
                    match make_overlap(
                        qid,
                        t,
                        rev,
                        q_len,
                        t_len,
                        &chain,
                        &sk,
                        &elig_pre,
                        k,
                        p,
                        self.max_div,
                    ) {
                        Verdict::Overlap(o) => out.push(o),
                        Verdict::Internal(b) => {
                            if brk.len() < MAX_BREAKS {
                                brk.extend(b)
                            }
                        }
                        Verdict::Reject => {}
                    }
                }
            }
        }
        let mut contained = Vec::new();
        if out.len() > self.cap {
            out.sort_unstable_by(|a, b| {
                b.mean_span()
                    .cmp(&a.mean_span())
                    .then(b.n_anchors.cmp(&a.n_anchors))
                    .then(a.t.cmp(&b.t))
            });
            // Dropped overlaps still tell which reads are contained (deep
            // loci: every read of a highly expressed transcript or organelle
            // is contained in another); keep that, one container each.
            let mut q_done = false;
            for o in &out[self.cap..] {
                if let Some((inner, outer)) = containment(o) {
                    if inner != qid || !q_done {
                        q_done |= inner == qid;
                        contained.push((inner, outer));
                    }
                }
            }
            out.truncate(self.cap);
            out.sort_unstable_by_key(|o| (o.t, o.rev));
        }
        QueryOut {
            overlaps: out,
            breaks: brk,
            contained,
        }
    }
}

/// Result of one query read against one batch.
#[derive(Default)]
struct QueryOut {
    overlaps: Vec<Overlap>,
    breaks: Vec<Breakpoint>,
    contained: Vec<(u32, u32)>,
}

/// Strictly increasing (in both coordinates) longest chain over anchors that
/// are sorted by `q` ascending.
#[cfg(test)]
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

/// Predecessors examined per anchor in the chaining DP.
const CHAIN_LOOKBACK: usize = 64;
/// Consecutive non-improving predecessors after which the scan stops.
const CHAIN_MAX_SKIP: usize = 16;
/// Score unit per anchor (about one k-mer of new sequence).
const CHAIN_SEED: i64 = 15;

/// Best colinear chain for one (target, strand) anchor group, by dynamic
/// programming (minimap2-style): consecutive anchors must increase in both
/// reads, be at most `max_gap` apart, and change the diagonal by at most
/// `eps` *per step*. Long noisy reads drift off their starting diagonal by
/// a few percent of the overlap (their net indel rates differ), so a fixed
/// diagonal window would truncate a 50 kb overlap to its first part; a
/// per-step bound follows the drift while still excluding repeat hits.
pub fn chain_anchors(pairs: &[(u32, u32)], eps: i64, max_gap: u32) -> Vec<(u32, u32)> {
    if pairs.is_empty() {
        return Vec::new();
    }
    // Callers often pass sorted, distinct anchors already.
    let owned: Vec<(u32, u32)>;
    let v: &[(u32, u32)] = if pairs.windows(2).all(|p| p[0] < p[1]) {
        pairs
    } else {
        let mut x = pairs.to_vec();
        x.sort_unstable();
        x.dedup();
        owned = x;
        &owned
    };
    let n = v.len();
    let mut f = vec![0i64; n];
    let mut prev = vec![usize::MAX; n];
    let max_gap = max_gap as i64;
    let (mut best_i, mut best_f) = (0usize, i64::MIN);
    for i in 0..n {
        let (qi, ti) = (v[i].0 as i64, v[i].1 as i64);
        let mut fi = CHAIN_SEED;
        let mut pi = usize::MAX;
        let mut skip = 0usize;
        let lo = i.saturating_sub(CHAIN_LOOKBACK);
        for j in (lo..i).rev() {
            let (qj, tj) = (v[j].0 as i64, v[j].1 as i64);
            let dq = qi - qj;
            if dq > max_gap {
                break;
            }
            let dt = ti - tj;
            if dq <= 0 || dt <= 0 || dt > max_gap {
                continue;
            }
            let g = (dq - dt).abs();
            if g > eps {
                continue;
            }
            let gain = dq.min(dt).min(CHAIN_SEED);
            // Linear plus logarithmic gap cost (in score units x 100).
            let cost = (g * CHAIN_SEED + 50 * (64 - (g as u64).leading_zeros() as i64)) / 100;
            let sc = f[j] + gain - cost;
            if sc > fi {
                fi = sc;
                pi = j;
                skip = 0;
            } else if pi != usize::MAX {
                // Once a good predecessor is found, ones further back rarely
                // do better (minimap2's max-skip heuristic): dense colinear
                // anchors (HiFi) would otherwise cost the full look-back.
                skip += 1;
                if skip >= CHAIN_MAX_SKIP {
                    break;
                }
            }
        }
        f[i] = fi;
        prev[i] = pi;
        if fi > best_f {
            best_f = fi;
            best_i = i;
        }
    }
    let mut out = Vec::new();
    let mut cur = best_i;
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
    sk: &[Minimizer],
    elig_pre: &[u32],
    k: u32,
    p: &Params,
    max_div: f32,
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
    // Divergence from the fraction of usable query minimizers that chained.
    let lo = sk.partition_point(|m| m.pos < fq);
    let hi = sk.partition_point(|m| m.pos <= lq);
    let n_q = (elig_pre[hi] - elig_pre[lo]).max(1) as f64;
    let ratio = (chain.len() as f64 / n_q).clamp(1e-6, 1.0);
    let divergence = (1.0 - ratio.powf(1.0 / k as f64)) as f32;
    if divergence > max_div {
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
            b.push(Breakpoint {
                read: q,
                pos: q_start,
                n: 1,
            });
            b.push(Breakpoint {
                read: t,
                pos: fwd_t(t_start),
                n: 1,
            });
        }
        if right_hang > p.max_overhang {
            b.push(Breakpoint {
                read: q,
                pos: q_end,
                n: 1,
            });
            b.push(Breakpoint {
                read: t,
                pos: fwd_t(t_end),
                n: 1,
            });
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

/// Slack around a junction: chain ends sit within a few anchor spacings of
/// the true alignment end.
fn junction_delta(p: &Params) -> u32 {
    (2 * (p.k + p.w) as u32).max(50)
}

/// Junction slack from the data: twice the mean spacing of chained anchors
/// (dense for HiFi, a hundred bases or more for raw reads, whose alignment
/// ends are correspondingly fuzzy).
fn junction_delta_from(overlaps: &[Overlap], p: &Params) -> u32 {
    let (mut span, mut n) = (0u64, 0u64);
    for o in overlaps.iter().step_by((overlaps.len() / 100_000).max(1)) {
        span += o.mean_span() as u64;
        n += o.n_anchors.saturating_sub(1).max(1) as u64;
    }
    let spacing = span.checked_div(n).unwrap_or(0) as u32;
    junction_delta(p).max(2 * spacing).min(1000)
}

/// Sort breakpoints by (read, pos) and merge those closer than a quarter of
/// the junction slack into one counted breakpoint.
fn compress_breaks(mut v: Vec<Breakpoint>, p: &Params) -> Vec<Breakpoint> {
    if v.is_empty() {
        return v;
    }
    v.par_chunks_mut(1 << 20)
        .for_each(|c| c.sort_unstable_by_key(|b| (b.read, b.pos)));
    // k-way merge of sorted chunks via a final sequential sort of the
    // (already locally ordered) data: sort_unstable is fast on runs.
    v.sort_unstable_by_key(|b| (b.read, b.pos));
    let tol = (junction_delta(p) / 4).max(1);
    let mut out: Vec<Breakpoint> = Vec::with_capacity(v.len() / 2 + 1);
    for b in v {
        if let Some(l) = out.last_mut() {
            if l.read == b.read && b.pos - l.pos <= tol {
                l.n += b.n;
                continue;
            }
        }
        out.push(b);
    }
    out.shrink_to_fit();
    out
}

/// Flag chimeric reads. A read is chimeric (two unrelated molecules joined
/// during library preparation) when, at some interior point,
/// * no proper overlap spans the point, and
/// * several *internal* alignments stop exactly there: reads from either
///   source locus align up to the junction and then diverge.
///
/// A legitimate read that is merely the only one bridging a thin stretch has
/// no such breakpoint cluster, so it is kept (removing it would break the
/// layout). Chimeric reads stay out of the layout graph but are still used for
/// polishing, where only their dominant segment aligns.
///
/// `breaks` must be sorted by `(read, pos)` (as returned by
/// [`compute_overlaps`]).
pub fn detect_chimeras(
    lens: &[u32],
    overlaps: &[Overlap],
    breaks: &[Breakpoint],
    p: &Params,
) -> Vec<bool> {
    let n = lens.len();
    let delta = junction_delta_from(overlaps, p);
    let margin = (p.min_overlap as u32 / 2).max(500).max(2 * delta);
    // Candidate junctions: >= 2 breakpoints within `delta`, away from the ends.
    let mut cand: Vec<(u32, u32)> = Vec::new(); // (read, pos)
    let mut i = 0usize;
    while i < breaks.len() {
        let r = breaks[i].read;
        let mut j = i;
        while j < breaks.len() && breaks[j].read == r {
            j += 1;
        }
        let len = lens[r as usize];
        if len >= 2 * margin {
            let b = &breaks[i..j];
            for (x, bx) in b.iter().enumerate() {
                if bx.pos < margin || bx.pos + margin > len {
                    continue;
                }
                let mut tot = 0u32;
                for by in &b[x..] {
                    if by.pos > bx.pos + delta {
                        break;
                    }
                    tot += by.n;
                }
                if tot >= 2 {
                    cand.push((r, bx.pos));
                }
            }
        }
        i = j;
    }
    let mut chim = vec![false; n];
    if cand.is_empty() {
        return chim;
    }
    // Proper-overlap intervals of candidate reads only.
    let mut slot = std::collections::HashMap::new();
    for &(r, _) in &cand {
        let l = slot.len();
        slot.entry(r).or_insert(l);
    }
    let mut iv: Vec<Vec<(u32, u32)>> = vec![Vec::new(); slot.len()];
    for o in overlaps {
        if let Some(&s) = slot.get(&o.q) {
            iv[s].push((o.q_start, o.q_end));
        }
        if let Some(&s) = slot.get(&o.t) {
            let (a, b) = if o.rev {
                (o.t_len - o.t_end, o.t_len - o.t_start)
            } else {
                (o.t_start, o.t_end)
            };
            iv[s].push((a, b));
        }
    }
    let spanned: Vec<bool> = cand
        .par_iter()
        .map(|&(r, j)| {
            let lo = j.saturating_sub(delta);
            let hi = j + delta;
            iv[slot[&r]].iter().any(|&(s, e)| s <= lo && e >= hi)
        })
        .collect();
    for (c, &sp) in cand.iter().zip(&spanned) {
        if !sp {
            chim[c.0 as usize] = true;
        }
    }
    chim
}

// ---------------------------------------------------------------------------
// Developer cache (RUSTYFLY_OVERLAP_CACHE=<file>): re-running the layout and
// later stages on the same reads skips the all-vs-all overlap stage.

const CACHE_MAGIC: &[u8; 8] = b"RFOVL002";

fn put_u32(out: &mut Vec<u8>, v: u32) {
    out.extend_from_slice(&v.to_le_bytes());
}

fn put_u64(out: &mut Vec<u8>, v: u64) {
    out.extend_from_slice(&v.to_le_bytes());
}

struct Cursor<'a> {
    b: &'a [u8],
    i: usize,
}

impl Cursor<'_> {
    fn u32(&mut self) -> Option<u32> {
        let v = self.b.get(self.i..self.i + 4)?;
        self.i += 4;
        Some(u32::from_le_bytes([v[0], v[1], v[2], v[3]]))
    }
    fn u64(&mut self) -> Option<u64> {
        let lo = self.u32()? as u64;
        let hi = self.u32()? as u64;
        Some(lo | (hi << 32))
    }
}

/// Write overlaps, breakpoints and the report to `path` (best effort).
pub(crate) fn save_cache(
    path: &str,
    key: (u64, u64),
    c: &(Vec<Overlap>, Vec<Breakpoint>, OverlapReport),
) {
    let (ovl, brk, rep) = c;
    let mut out = Vec::with_capacity(64 + ovl.len() * 60 + brk.len() * 12);
    out.extend_from_slice(CACHE_MAGIC);
    put_u64(&mut out, key.0);
    put_u64(&mut out, key.1);
    for v in [
        rep.eligible,
        rep.n_batches,
        rep.depth,
        rep.cutoff,
        rep.hard_cutoff,
        rep.max_postings,
        rep.cap,
        rep.capped,
    ] {
        put_u64(&mut out, v as u64);
    }
    put_u64(&mut out, rep.batch_bases);
    put_u32(&mut out, rep.max_divergence.to_bits());
    put_u64(&mut out, rep.contained.len() as u64);
    for &(a, b) in &rep.contained {
        put_u32(&mut out, a);
        put_u32(&mut out, b);
    }
    put_u64(&mut out, brk.len() as u64);
    for b in brk {
        put_u32(&mut out, b.read);
        put_u32(&mut out, b.pos);
        put_u32(&mut out, b.n);
    }
    put_u64(&mut out, ovl.len() as u64);
    for o in ovl {
        for v in [
            o.q,
            o.t,
            o.rev as u32,
            o.q_len,
            o.t_len,
            o.q_start,
            o.q_end,
            o.t_start,
            o.t_end,
            o.first.0,
            o.first.1,
            o.last.0,
            o.last.1,
            o.n_anchors,
            o.divergence.to_bits(),
        ] {
            put_u32(&mut out, v);
        }
    }
    let _ = std::fs::write(path, out);
}

/// Read a cache written by [`save_cache`] for the same input (`key`).
pub(crate) fn load_cache(
    path: &str,
    key: (u64, u64),
) -> Option<(Vec<Overlap>, Vec<Breakpoint>, OverlapReport)> {
    let b = std::fs::read(path).ok()?;
    if b.len() < 8 || &b[..8] != CACHE_MAGIC {
        return None;
    }
    let mut c = Cursor { b: &b, i: 8 };
    if (c.u64()?, c.u64()?) != key {
        return None;
    }
    let mut rep = OverlapReport::default();
    let mut f = [0usize; 8];
    for x in f.iter_mut() {
        *x = c.u64()? as usize;
    }
    [
        rep.eligible,
        rep.n_batches,
        rep.depth,
        rep.cutoff,
        rep.hard_cutoff,
        rep.max_postings,
        rep.cap,
        rep.capped,
    ] = f;
    rep.batch_bases = c.u64()?;
    rep.max_divergence = f32::from_bits(c.u32()?);
    let n = c.u64()? as usize;
    for _ in 0..n {
        rep.contained.push((c.u32()?, c.u32()?));
    }
    let n = c.u64()? as usize;
    let mut brk = Vec::with_capacity(n);
    for _ in 0..n {
        brk.push(Breakpoint {
            read: c.u32()?,
            pos: c.u32()?,
            n: c.u32()?,
        });
    }
    let n = c.u64()? as usize;
    let mut ovl = Vec::with_capacity(n);
    for _ in 0..n {
        let mut v = [0u32; 15];
        for x in v.iter_mut() {
            *x = c.u32()?;
        }
        ovl.push(Overlap {
            q: v[0],
            t: v[1],
            rev: v[2] != 0,
            q_len: v[3],
            t_len: v[4],
            q_start: v[5],
            q_end: v[6],
            t_start: v[7],
            t_end: v[8],
            first: (v[9], v[10]),
            last: (v[11], v[12]),
            n_anchors: v[13],
            divergence: f32::from_bits(v[14]),
        });
    }
    Some((ovl, brk, rep))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::ReadType;
    use crate::seq::Record;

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

    #[test]
    fn chain_follows_diagonal_drift() {
        // 60 kb overlap whose diagonal drifts by 3% (1.8 kb overall).
        let pairs: Vec<(u32, u32)> = (0..600u32).map(|i| (i * 100, i * 97)).collect();
        let c = chain_anchors(&pairs, 200, 3000);
        assert_eq!(c.len(), 600);
    }

    fn rand_seq(n: usize, mut s: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                b"ACGT"[(s & 3) as usize]
            })
            .collect()
    }

    fn tiled_reads(genome: &[u8], step: usize, len: usize) -> ReadStore {
        let mut recs = Vec::new();
        let mut st = 0usize;
        let mut i = 0usize;
        while st + len <= genome.len() {
            let s = genome[st..st + len].to_vec();
            let seq = if i % 2 == 1 {
                crate::seq::revcomp(&s)
            } else {
                s
            };
            recs.push(Record {
                id: format!("r{i}"),
                seq,
                qual: Vec::new(),
            });
            st += step;
            i += 1;
        }
        ReadStore::from_records(&recs)
    }

    fn key(o: &Overlap) -> (u32, u32, bool, u32, u32, u32, u32, u32) {
        (
            o.q,
            o.t,
            o.rev,
            o.first.0,
            o.first.1,
            o.last.0,
            o.last.1,
            o.n_anchors,
        )
    }

    /// Splitting the targets into many small batches must find exactly the
    /// same overlaps as one index over everything.
    #[test]
    fn batched_equals_single_index() {
        let g = rand_seq(60_000, 0xfeed);
        let st = tiled_reads(&g, 700, 5000);
        let lens = st.lengths();
        let mut p = Params::for_read_type(ReadType::PacbioHifi);
        p.max_overlaps_per_read = 10_000;
        let (mut a, _, ra) = compute_overlaps(&st, &lens, &p, &|_| {});
        assert_eq!(ra.n_batches, 1);
        p.batch_bases = 12_000; // ~2 reads per batch
        let (mut b, _, rb) = compute_overlaps(&st, &lens, &p, &|_| {});
        assert!(rb.n_batches > 20, "{}", rb.n_batches);
        assert!(!a.is_empty());
        let mut ka: Vec<_> = a.drain(..).map(|o| key(&o)).collect();
        let mut kb: Vec<_> = b.drain(..).map(|o| key(&o)).collect();
        ka.sort_unstable();
        kb.sort_unstable();
        assert_eq!(ka, kb);
    }

    /// A read set dominated by one very deep locus: frequent minimizers are
    /// rescued so overlaps are still found, and the per-read cap holds.
    #[test]
    fn deep_locus_is_rescued_and_capped() {
        let small = rand_seq(12_000, 0xabc); // "organelle" at very high depth
        let big = rand_seq(200_000, 0x123); // "nuclear" genome at low depth
        let mut recs = Vec::new();
        let mut id = 0;
        let mut st = 0usize;
        while st + 4000 <= big.len() {
            recs.push(Record {
                id: format!("n{id}"),
                seq: big[st..st + 4000].to_vec(),
                qual: vec![],
            });
            st += 1000;
            id += 1;
        }
        for rep in 0..600usize {
            let a = (rep * 37) % 8000;
            let s = small[a..a + 4000].to_vec();
            recs.push(Record {
                id: format!("m{id}"),
                seq: s,
                qual: vec![],
            });
            id += 1;
        }
        let store = ReadStore::from_records(&recs);
        let lens = store.lengths();
        let mut p = Params::for_read_type(ReadType::PacbioHifi);
        p.max_overlaps_per_read = 50;
        let (ov, _, rep) = compute_overlaps(&store, &lens, &p, &|_| {});
        // Deep reads are above the soft cutoff, yet overlap one another.
        assert!(rep.cutoff < 600, "cutoff {}", rep.cutoff);
        let deep_first = (big.len() - 4000) / 1000 + 1;
        let deep_pairs = ov.iter().filter(|o| o.q as usize >= deep_first).count();
        assert!(deep_pairs > 1000, "deep overlaps {deep_pairs}");
        let mut per_q = std::collections::HashMap::new();
        for o in &ov {
            *per_q.entry(o.q).or_insert(0usize) += 1;
        }
        assert!(per_q.values().all(|&c| c <= 50));
        // Shallow genome overlaps are intact.
        let shallow = ov.iter().filter(|o| (o.t as usize) < deep_first).count();
        assert!(shallow >= 2 * (deep_first - 4), "shallow {shallow}");
    }
}
