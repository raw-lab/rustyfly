//! Bucketed minimizer index, built without any whole-array sort.
//!
//! The index holds `(hash, posting)` pairs grouped by hash. Construction never
//! sorts one giant array (the 1.1 `par_sort_unstable` over every minimizer of
//! a 30+ Gb read set overflowed rayon's worker stacks): entries are scattered
//! by the top bits of their hash into a few thousand *parts*, each part is
//! sorted sequentially (bounded stack) in parallel with the others, then the
//! parts are compacted into the final arrays. All offsets are `u64`, so the
//! number of postings is limited only by memory.
//!
//! Layout: the sorted parts themselves are the index (compacted in place, no
//! second copy); a prefix table over the top `pbits` hash bits points into
//! them. Lookup is a table read plus a binary search inside a bucket of a few
//! entries. 16 bytes per posting plus ~2 for the table; the build peak is the
//! same, which is what lets batch sizes be planned exactly.
//!
//! Minimizer hashes are uniform over the low `2k` bits (see
//! [`crate::minimizer::hash64`]); every bit position used below is relative
//! to that width.

use rayon::prelude::*;

/// Occurrence histogram over distinct hashes: `counts[c]` = number of distinct
/// hashes seen exactly `c` times (`c < HIST_MAX`); larger counts are listed in
/// `big`.
#[derive(Clone, Debug, Default)]
pub struct Hist {
    pub counts: Vec<u64>,
    pub big: Vec<u64>,
}

const HIST_MAX: usize = 1 << 16;

impl Hist {
    fn new() -> Self {
        Hist {
            counts: vec![0; HIST_MAX],
            big: Vec::new(),
        }
    }

    #[inline]
    fn add(&mut self, c: usize) {
        if c < HIST_MAX {
            self.counts[c] += 1;
        } else {
            self.big.push(c as u64);
        }
    }

    fn merge(mut self, o: Hist) -> Hist {
        for (a, b) in self.counts.iter_mut().zip(o.counts) {
            *a += b;
        }
        self.big.extend(o.big);
        self
    }

    /// Distinct hashes with count `>= min_c`.
    pub fn distinct(&self, min_c: usize) -> u64 {
        self.counts.iter().skip(min_c).sum::<u64>() + self.big.len() as u64
    }

    /// Total occurrences of hashes with count `>= min_c`.
    pub fn occurrences(&self, min_c: usize) -> u64 {
        let a: u64 = self
            .counts
            .iter()
            .enumerate()
            .skip(min_c)
            .map(|(c, &n)| c as u64 * n)
            .sum();
        a + self.big.iter().sum::<u64>()
    }

    /// Count at quantile `q` (0..=1) of the distinct hashes with count `>= min_c`.
    pub fn quantile(&self, min_c: usize, q: f64) -> usize {
        let total = self.distinct(min_c);
        if total == 0 {
            return 0;
        }
        let target = ((total as f64 - 1.0) * q.clamp(0.0, 1.0)).round() as u64;
        let mut acc = 0u64;
        for (c, &n) in self.counts.iter().enumerate().skip(min_c) {
            acc += n;
            if acc > target {
                return c;
            }
        }
        let mut big = self.big.clone();
        big.sort_unstable();
        let i = (target - acc) as usize;
        big[i.min(big.len() - 1)] as usize
    }
}

/// Which occurrence counts the index keeps.
#[derive(Clone, Copy, Debug)]
pub struct Keep {
    /// Drop hashes occurring fewer times (2 drops singletons).
    pub min_count: usize,
    /// Drop hashes occurring more times; they are listed in [`MinIndex::is_repetitive`].
    pub max_count: usize,
}

/// Minimizer hash -> postings.
pub struct MinIndex {
    hash_bits: u32,
    sbits: u32,
    pbits: u32,
    /// Sorted, filtered `(hash, posting)` entries; part `i` holds a contiguous
    /// hash range starting at global offset `part_base[i]`.
    parts: Vec<Vec<(u64, u64)>>,
    part_base: Vec<u64>,
    part_of_fine: Vec<u32>,
    /// Global entry offset of each bucket (length `2^pbits + 1`).
    buckets: Vec<u64>,
    /// Sorted hashes dropped for exceeding `max_count`.
    rep: Vec<u64>,
    /// Occurrence histogram of everything that was inserted.
    pub hist: Hist,
    /// Limits that were applied.
    pub keep: Keep,
}

/// Bits of the part (scatter) key.
const PART_BITS: u32 = 12;

impl MinIndex {
    /// Build an index over `n_items` items. `emit(i, out)` appends the
    /// `(hash, posting)` pairs of item `i`; it is called twice per item (one
    /// counting pass, one filling pass) and must be deterministic. `weight(i)`
    /// is a size hint (e.g. bases) used to bound per-chunk scratch memory.
    /// `select` sees the occurrence histogram and returns what to keep.
    pub fn build<E, W, S>(n_items: usize, hash_bits: u32, weight: W, emit: E, select: S) -> MinIndex
    where
        E: Fn(usize, &mut Vec<(u64, u64)>) + Sync,
        W: Fn(usize) -> usize + Sync,
        S: FnOnce(&Hist) -> Keep,
    {
        let hash_bits = hash_bits.clamp(1, 64);
        let sbits = PART_BITS.min(hash_bits);
        let n_fine = 1usize << sbits;
        let fine_of = |h: u64| -> usize {
            if hash_bits >= 64 {
                (h >> (64 - sbits)) as usize
            } else {
                ((h >> (hash_bits - sbits)) as usize) & (n_fine - 1)
            }
        };

        // Chunk boundaries by weight so per-chunk scratch stays bounded.
        let mut chunks: Vec<(usize, usize)> = Vec::new();
        {
            const TARGET: usize = 32 << 20;
            let (mut s, mut acc) = (0usize, 0usize);
            for i in 0..n_items {
                acc += weight(i).max(1);
                if acc >= TARGET {
                    chunks.push((s, i + 1));
                    s = i + 1;
                    acc = 0;
                }
            }
            if s < n_items {
                chunks.push((s, n_items));
            }
        }

        // Pass 1: entries per fine part.
        let counts: Vec<u64> = (0..n_items)
            .into_par_iter()
            .fold(
                || (vec![0u64; n_fine], Vec::new()),
                |(mut acc, mut buf), i| {
                    buf.clear();
                    emit(i, &mut buf);
                    for &(h, _) in &buf {
                        acc[fine_of(h)] += 1;
                    }
                    (acc, buf)
                },
            )
            .map(|(acc, _)| acc)
            .reduce(
                || vec![0u64; n_fine],
                |mut a, b| {
                    for (x, y) in a.iter_mut().zip(b) {
                        *x += y;
                    }
                    a
                },
            );

        // Merge adjacent fine parts into scatter parts of a few MB: large
        // enough that the allocator maps each one separately (and returns it
        // to the OS when it is dropped during compaction), small enough to
        // spread over all threads.
        const PART_ENTRIES: u64 = 1 << 18;
        let mut part_of_fine = vec![0u32; n_fine];
        let mut part_fines: Vec<(usize, usize)> = Vec::new(); // fine range per part
        let mut part_cnt: Vec<u64> = Vec::new();
        {
            let (mut s, mut acc) = (0usize, 0u64);
            for f in 0..n_fine {
                part_of_fine[f] = part_fines.len() as u32;
                acc += counts[f];
                if acc >= PART_ENTRIES || f + 1 == n_fine {
                    part_fines.push((s, f + 1));
                    part_cnt.push(acc);
                    s = f + 1;
                    acc = 0;
                }
            }
        }
        let part_of = |h: u64| part_of_fine[fine_of(h)] as usize;

        // Pass 2: scatter into exactly sized parts.
        let mut parts: Vec<Vec<(u64, u64)>> = part_cnt
            .iter()
            .map(|&c| Vec::with_capacity(c as usize))
            .collect();
        for &(s, e) in &chunks {
            let bufs: Vec<Vec<(u64, u64)>> = (s..e)
                .into_par_iter()
                .map(|i| {
                    let mut v = Vec::new();
                    emit(i, &mut v);
                    v
                })
                .collect();
            for v in bufs {
                for ent in v {
                    parts[part_of(ent.0)].push(ent);
                }
            }
        }

        // Sort each part on its own (sequential sort: bounded stack depth).
        parts.par_iter_mut().for_each(|v| v.sort_unstable());

        // Occurrence histogram.
        let hist = parts
            .par_iter()
            .fold(Hist::new, |mut hs, v| {
                let mut i = 0usize;
                while i < v.len() {
                    let mut j = i + 1;
                    while j < v.len() && v[j].0 == v[i].0 {
                        j += 1;
                    }
                    hs.add(j - i);
                    i = j;
                }
                hs
            })
            .reduce(Hist::new, Hist::merge);
        let keep = select(&hist);
        let keep = Keep {
            min_count: keep.min_count.max(1),
            max_count: keep.max_count.max(keep.min_count.max(1)),
        };

        // Kept entries per part.
        let kept: Vec<(u64, Vec<u64>)> = parts
            .par_iter()
            .map(|v| {
                let (mut n, mut rep) = (0u64, Vec::new());
                let mut i = 0usize;
                while i < v.len() {
                    let mut j = i + 1;
                    while j < v.len() && v[j].0 == v[i].0 {
                        j += 1;
                    }
                    let c = j - i;
                    if c > keep.max_count {
                        rep.push(v[i].0);
                    } else if c >= keep.min_count {
                        n += c as u64;
                    }
                    i = j;
                }
                (n, rep)
            })
            .collect();
        let total: u64 = kept.iter().map(|k| k.0).sum();

        // Bucket table: ~4 postings per bucket, nested inside the fine parts.
        let mut pbits = sbits;
        while pbits < hash_bits.min(30) && (1u64 << pbits) * 4 < total {
            pbits += 1;
        }
        let sub = pbits - sbits;
        let n_buckets = 1usize << pbits;
        let mut buckets = vec![0u64; n_buckets + 1];
        buckets[n_buckets] = total;
        let mut part_base = Vec::with_capacity(parts.len());
        {
            let mut base = 0u64;
            for k in &kept {
                part_base.push(base);
                base += k.0;
            }
        }

        // Compact each part in place to its kept runs and fill its buckets.
        let shift_b = hash_bits - pbits;
        {
            let mut jobs = Vec::with_capacity(parts.len());
            let mut b_rest: &mut [u64] = &mut buckets[..n_buckets];
            for (pi, part) in parts.iter_mut().enumerate() {
                let (f0, f1) = part_fines[pi];
                let (b, br) = b_rest.split_at_mut((f1 - f0) << sub);
                b_rest = br;
                jobs.push((part, b, part_base[pi], f0 << sub));
            }
            jobs.into_par_iter().for_each(|(part, b, base, b0)| {
                let mut w = 0usize;
                let mut next_b = 0usize;
                let mut i = 0usize;
                while i < part.len() {
                    let h = part[i].0;
                    let mut j = i + 1;
                    while j < part.len() && part[j].0 == h {
                        j += 1;
                    }
                    let c = j - i;
                    if c >= keep.min_count && c <= keep.max_count {
                        let gb = if shift_b >= 64 {
                            0
                        } else {
                            (h >> shift_b) as usize
                        };
                        let lb = gb - b0;
                        while next_b <= lb {
                            b[next_b] = base + w as u64;
                            next_b += 1;
                        }
                        for x in i..j {
                            part[w] = part[x];
                            w += 1;
                        }
                    }
                    i = j;
                }
                while next_b < b.len() {
                    b[next_b] = base + w as u64;
                    next_b += 1;
                }
                part.truncate(w);
                part.shrink_to_fit();
            });
        }
        let rep: Vec<u64> = kept.into_iter().flat_map(|k| k.1).collect();
        MinIndex {
            hash_bits,
            sbits,
            pbits,
            parts,
            part_base,
            part_of_fine,
            buckets,
            rep,
            hist,
            keep,
        }
    }

    /// `(hash, posting)` entries of hash `h`, in posting order (empty if
    /// absent or filtered).
    #[inline]
    pub fn get(&self, h: u64) -> &[(u64, u64)] {
        let shift = self.hash_bits - self.pbits;
        let b = if shift >= 64 {
            0
        } else {
            (h >> shift) as usize
        };
        if b + 1 >= self.buckets.len() {
            return &[];
        }
        let (s, e) = (self.buckets[b], self.buckets[b + 1]);
        if s == e {
            return &[];
        }
        let fine = b >> (self.pbits - self.sbits);
        let pi = self.part_of_fine[fine] as usize;
        let base = self.part_base[pi];
        let v = &self.parts[pi][(s - base) as usize..(e - base) as usize];
        let a = v.partition_point(|x| x.0 < h);
        if a == v.len() || v[a].0 != h {
            return &[];
        }
        let z = a + v[a..].partition_point(|x| x.0 == h);
        &v[a..z]
    }

    /// Whether `h` was dropped for exceeding the occurrence limit.
    #[inline]
    pub fn is_repetitive(&self, h: u64) -> bool {
        !self.rep.is_empty() && self.rep.binary_search(&h).is_ok()
    }

    /// Postings retained.
    pub fn n_postings(&self) -> usize {
        self.parts.iter().map(|p| p.len()).sum()
    }

    /// Heap bytes held.
    pub fn heap_bytes(&self) -> usize {
        self.parts.iter().map(|p| p.capacity() * 16).sum::<usize>()
            + self.buckets.capacity() * 8
            + self.rep.capacity() * 8
    }
}

/// Approximate peak bytes per inserted entry while building (the scatter
/// parts are compacted in place and become the index).
pub const BUILD_BYTES_PER_ENTRY: u64 = 20;

/// Minimizer window for indexing `total` bases: `w`, doubled until the index
/// build fits in `budget` bytes (at most 160, ~1.2% density).
pub(crate) fn fit_w(total: u64, w: usize, budget: u64) -> usize {
    let mut w = w.max(1);
    while w < 160 && total * 2 / (w as u64 + 1) * BUILD_BYTES_PER_ENTRY > budget {
        w *= 2;
    }
    w
}

/// Index of minimizers over a set of sequences (contigs, contig ends), with
/// payload `seq << 32 | pos << 1 | strand`. Long sequences are sketched in
/// windows in parallel; the minimizer set equals that of whole-sequence
/// sketching.
pub fn seq_index(seqs: &[&[u8]], k: usize, w: usize, keep: Keep) -> MinIndex {
    const WIN: usize = 1 << 20;
    let mut items: Vec<(u32, usize, usize)> = Vec::new();
    for (si, s) in seqs.iter().enumerate() {
        let mut a = 0usize;
        while a < s.len() {
            let b = (a + WIN).min(s.len());
            items.push((si as u32, a, b));
            a = b;
        }
    }
    let margin = w + k;
    MinIndex::build(
        items.len(),
        2 * k as u32,
        |i| items[i].2 - items[i].1,
        |i, out| {
            let (si, a, b) = items[i];
            let s = seqs[si as usize];
            let from = a.saturating_sub(margin);
            let to = (b + margin).min(s.len());
            for m in crate::minimizer::sketch(&s[from..to], k, w) {
                let pos = from + m.pos as usize;
                if pos >= a && pos < b {
                    out.push((
                        m.hash,
                        ((si as u64) << 32) | ((pos as u64) << 1) | m.strand as u64,
                    ));
                }
            }
        },
        |_| keep,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::minimizer::sketch;
    use std::collections::HashMap;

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

    /// The bucketed index returns exactly the postings of a naive hash map,
    /// in posting order, honouring the count limits.
    #[test]
    fn matches_naive_map() {
        let base = rand_seq(20_000, 99);
        let mut seqs: Vec<Vec<u8>> = Vec::new();
        for i in 0..40usize {
            let a = (i * 397) % 15_000;
            seqs.push(base[a..a + 3000].to_vec());
        }
        seqs.push(rand_seq(5000, 7));
        let (k, w) = (15usize, 5usize);
        let emit = |i: usize, out: &mut Vec<(u64, u64)>| {
            for m in sketch(&seqs[i], k, w) {
                out.push((
                    m.hash,
                    ((i as u64) << 32) | ((m.pos as u64) << 1) | m.strand as u64,
                ));
            }
        };
        let mut naive: HashMap<u64, Vec<u64>> = HashMap::new();
        for i in 0..seqs.len() {
            let mut v = Vec::new();
            emit(i, &mut v);
            for (h, p) in v {
                naive.entry(h).or_default().push(p);
            }
        }
        let keep = Keep {
            min_count: 2,
            max_count: 30,
        };
        let idx = MinIndex::build(seqs.len(), 2 * k as u32, |i| seqs[i].len(), emit, |_| keep);
        let mut n = 0usize;
        for (h, mut v) in naive {
            v.sort_unstable();
            let got: Vec<u64> = idx.get(h).iter().map(|e| e.1).collect();
            if v.len() >= 2 && v.len() <= 30 {
                assert_eq!(got, v);
                n += got.len();
                assert!(!idx.is_repetitive(h));
            } else {
                assert!(got.is_empty());
                assert_eq!(idx.is_repetitive(h), v.len() > 30);
            }
        }
        assert_eq!(n, idx.n_postings());
        assert!(idx.get(0x1234_5678).is_empty() || idx.get(0x1234_5678).len() >= 2);
        assert_eq!(
            idx.hist.occurrences(1) as usize,
            seqs.iter().map(|s| sketch(s, k, w).len()).sum::<usize>()
        );
    }

    /// Windowed sequence sketching reproduces whole-sequence minimizers.
    #[test]
    fn windowed_seq_index_equals_whole() {
        let s = rand_seq(2_500_000, 3);
        let (k, w) = (15usize, 5usize);
        let idx = seq_index(
            &[&s],
            k,
            w,
            Keep {
                min_count: 1,
                max_count: usize::MAX,
            },
        );
        let whole = sketch(&s, k, w);
        assert_eq!(idx.n_postings(), whole.len());
        for m in whole.iter().step_by(97) {
            let want = ((m.pos as u64) << 1) | m.strand as u64;
            assert!(idx.get(m.hash).iter().any(|e| e.1 == want));
        }
    }

    #[test]
    fn hist_quantiles() {
        let mut h = Hist::new();
        for c in 1..=100usize {
            h.add(c);
        }
        h.add(100_000);
        assert_eq!(h.distinct(2), 100);
        assert_eq!(h.quantile(2, 0.5), 52);
        assert_eq!(h.quantile(2, 1.0), 100_000);
    }
}
