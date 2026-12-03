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
//! Layout: all parts live in one array, each sorted in place and then
//! compacted towards the front (no second copy); a prefix table over the top
//! `pbits` hash bits points into it. Lookup is a table read plus a binary
//! search inside a bucket of 8-16 entries. 8 or 16 bytes per posting plus
//! under 1 for the table; the build peak is the same, which is what lets
//! batch sizes be planned exactly. One array (rather than one per part) is mapped and
//! returned to the system as a whole: freed parts would otherwise stay with
//! the allocator, out of reach of the later stages' large buffers.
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
///
/// Postings are `id << 32 | pos << 1 | strand`. When the ids, positions and
/// the hash bits below the part key fit together in 64 bits (every bacterial,
/// metagenome or mid-size eukaryote read set), each entry is one packed `u64`
/// — 8 bytes per posting instead of 16 — and the parts are exactly the hash
/// prefixes, so the prefix need not be stored.
pub struct MinIndex {
    hash_bits: u32,
    sbits: u32,
    pbits: u32,
    /// Sorted, filtered entries (hash prefixes in order).
    store: Store,
    /// Entry offset of each bucket (length `2^pbits + 1`).
    buckets: Vec<u64>,
    /// Sorted hashes dropped for exceeding `max_count`.
    rep: Vec<u64>,
    /// Occurrence histogram of everything that was inserted.
    pub hist: Hist,
    /// Limits that were applied.
    pub keep: Keep,
}

/// Entry storage of a [`MinIndex`].
enum Store {
    /// `(hash, posting)` pairs.
    Wide(Vec<(u64, u64)>),
    /// `residual hash << shift | id << (pos_bits + 1) | pos << 1 | strand`.
    Packed(Vec<u64>, Layout),
}

/// Bit layout of packed entries.
#[derive(Clone, Copy, Debug)]
pub struct Layout {
    pos_bits: u32,
    id_bits: u32,
}

impl Layout {
    #[inline]
    fn shift(self) -> u32 {
        1 + self.pos_bits + self.id_bits
    }
    #[inline]
    fn pack(self, residual: u64, post: u64) -> u64 {
        let (id, pos, strand) = (post >> 32, (post >> 1) & 0x7fff_ffff, post & 1);
        residual << self.shift() | id << (1 + self.pos_bits) | pos << 1 | strand
    }
    #[inline]
    fn post(self, e: u64) -> u64 {
        let id = (e >> (1 + self.pos_bits)) & ((1u64 << self.id_bits) - 1);
        let pos = (e >> 1) & ((1u64 << self.pos_bits) - 1);
        id << 32 | pos << 1 | (e & 1)
    }
}

/// The postings of one hash, in posting order.
#[derive(Clone, Copy)]
pub enum Postings<'a> {
    Wide(&'a [(u64, u64)]),
    Packed(&'a [u64], Layout),
}

impl<'a> Postings<'a> {
    pub const EMPTY: Postings<'static> = Postings::Wide(&[]);

    #[inline]
    pub fn len(&self) -> usize {
        match self {
            Postings::Wide(v) => v.len(),
            Postings::Packed(v, _) => v.len(),
        }
    }
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
    /// Posting `i`.
    #[inline]
    pub fn at(&self, i: usize) -> u64 {
        match self {
            Postings::Wide(v) => v[i].1,
            Postings::Packed(v, l) => l.post(v[i]),
        }
    }
    /// Every posting, in order.
    pub fn iter(&self) -> impl Iterator<Item = u64> + 'a {
        let p = *self;
        (0..p.len()).map(move |i| p.at(i))
    }
    /// The postings whose id is at least `min_id`.
    pub fn from_id(&self, min_id: u32) -> Postings<'a> {
        let lo = {
            let (mut a, mut b) = (0usize, self.len());
            while a < b {
                let m = (a + b) / 2;
                if ((self.at(m) >> 32) as u32) < min_id {
                    a = m + 1;
                } else {
                    b = m;
                }
            }
            a
        };
        match self {
            Postings::Wide(v) => Postings::Wide(&v[lo..]),
            Postings::Packed(v, l) => Postings::Packed(&v[lo..], *l),
        }
    }
}

/// Bits of the part (scatter) key.
const PART_BITS: u32 = 12;

/// Bits needed to hold values up to `x`.
fn bits_for(x: u64) -> u32 {
    64 - x.leading_zeros()
}

/// What the generic build returns.
struct Built<T> {
    entries: Vec<T>,
    buckets: Vec<u64>,
    rep: Vec<u64>,
    hist: Hist,
    keep: Keep,
    pbits: u32,
}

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
        Self::build_bounded(n_items, hash_bits, None, weight, emit, select)
    }

    /// [`MinIndex::build`] for postings whose ids and positions are known to
    /// be at most `bounds = (max_id, max_pos)`: packed 8-byte entries when
    /// they fit.
    pub fn build_bounded<E, W, S>(
        n_items: usize,
        hash_bits: u32,
        bounds: Option<(u64, u64)>,
        weight: W,
        emit: E,
        select: S,
    ) -> MinIndex
    where
        E: Fn(usize, &mut Vec<(u64, u64)>) + Sync,
        W: Fn(usize) -> usize + Sync,
        S: FnOnce(&Hist) -> Keep,
    {
        let hash_bits = hash_bits.clamp(1, 64);
        let sbits = PART_BITS.min(hash_bits);
        let res_bits = hash_bits - sbits;
        let layout = bounds.and_then(|(max_id, max_pos)| {
            let l = Layout {
                pos_bits: bits_for(max_pos).max(1),
                id_bits: bits_for(max_id).max(1),
            };
            (l.pos_bits <= 31 && l.id_bits <= 32 && res_bits + l.shift() <= 64).then_some(l)
        });
        match layout {
            Some(lay) => {
                let res_mask = if res_bits >= 64 {
                    u64::MAX
                } else {
                    (1u64 << res_bits) - 1
                };
                let b = build_parts(
                    n_items,
                    hash_bits,
                    weight,
                    emit,
                    select,
                    false,
                    |h, post| lay.pack(h & res_mask, post),
                    |e: &u64| e >> lay.shift(),
                    |part, key| (part as u64) << res_bits | key,
                );
                MinIndex {
                    hash_bits,
                    sbits,
                    pbits: b.pbits,
                    store: Store::Packed(b.entries, lay),
                    buckets: b.buckets,
                    rep: b.rep,
                    hist: b.hist,
                    keep: b.keep,
                }
            }
            None => {
                let b = build_parts(
                    n_items,
                    hash_bits,
                    weight,
                    emit,
                    select,
                    true,
                    |h, post| (h, post),
                    |e: &(u64, u64)| e.0,
                    |_, key| key,
                );
                MinIndex {
                    hash_bits,
                    sbits,
                    pbits: b.pbits,
                    store: Store::Wide(b.entries),
                    buckets: b.buckets,
                    rep: b.rep,
                    hist: b.hist,
                    keep: b.keep,
                }
            }
        }
    }

    /// Entries of hash `h`, in posting order (empty if absent or filtered).
    #[inline]
    pub fn get(&self, h: u64) -> Postings<'_> {
        let shift = self.hash_bits - self.pbits;
        let b = if shift >= 64 {
            0
        } else {
            (h >> shift) as usize
        };
        if b + 1 >= self.buckets.len() {
            return Postings::EMPTY;
        }
        let (lo, hi) = (self.buckets[b] as usize, self.buckets[b + 1] as usize);
        if lo == hi {
            return Postings::EMPTY;
        }
        match &self.store {
            Store::Wide(entries) => {
                let v = &entries[lo..hi];
                let a = v.partition_point(|x| x.0 < h);
                if a == v.len() || v[a].0 != h {
                    return Postings::EMPTY;
                }
                let z = a + v[a..].partition_point(|x| x.0 == h);
                Postings::Wide(&v[a..z])
            }
            Store::Packed(entries, lay) => {
                let res_bits = self.hash_bits - self.sbits;
                let key = if res_bits >= 64 {
                    h
                } else {
                    h & ((1u64 << res_bits) - 1)
                };
                let v = &entries[lo..hi];
                let sh = lay.shift();
                let a = v.partition_point(|x| x >> sh < key);
                if a == v.len() || v[a] >> sh != key {
                    return Postings::EMPTY;
                }
                let z = a + v[a..].partition_point(|x| x >> sh == key);
                Postings::Packed(&v[a..z], *lay)
            }
        }
    }

    /// Whether `h` was dropped for exceeding the occurrence limit.
    #[inline]
    pub fn is_repetitive(&self, h: u64) -> bool {
        !self.rep.is_empty() && self.rep.binary_search(&h).is_ok()
    }

    /// Postings retained.
    pub fn n_postings(&self) -> usize {
        match &self.store {
            Store::Wide(p) => p.len(),
            Store::Packed(p, _) => p.len(),
        }
    }

    /// Whether entries are packed into 8 bytes.
    pub fn is_packed(&self) -> bool {
        matches!(self.store, Store::Packed(..))
    }

    /// Heap bytes held.
    pub fn heap_bytes(&self) -> usize {
        let entries = match &self.store {
            Store::Wide(p) => p.capacity() * 16,
            Store::Packed(p, _) => p.capacity() * 8,
        };
        entries + self.buckets.capacity() * 8 + self.rep.capacity() * 8
    }
}

/// The index build, generic over the entry type: `make(hash, posting)`
/// creates an entry, `key(entry)` is its hash as stored (sorting by entry
/// sorts by it, then by posting), `full(part, key)` restores the full hash.
/// Without `merge`, every hash prefix is its own part (packed entries rely
/// on that: the prefix is not stored).
#[allow(clippy::too_many_arguments)]
fn build_parts<T, E, W, S, M, K, F>(
    n_items: usize,
    hash_bits: u32,
    weight: W,
    emit: E,
    select: S,
    merge: bool,
    make: M,
    key: K,
    full: F,
) -> Built<T>
where
    T: Copy + Ord + Send + Sync + Default,
    E: Fn(usize, &mut Vec<(u64, u64)>) + Sync,
    W: Fn(usize) -> usize + Sync,
    S: FnOnce(&Hist) -> Keep,
    M: Fn(u64, u64) -> T + Sync,
    K: Fn(&T) -> u64 + Sync,
    F: Fn(usize, u64) -> u64 + Sync,
{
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

    // Merge adjacent fine parts into sort parts of a few MB: small enough to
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
            if !merge || acc >= PART_ENTRIES || f + 1 == n_fine {
                part_fines.push((s, f + 1));
                part_cnt.push(acc);
                s = f + 1;
                acc = 0;
            }
        }
    }
    let part_of = |h: u64| part_of_fine[fine_of(h)] as usize;

    // Pass 2: scatter into one array, each part in its own exactly sized
    // range.
    let mut pre_off: Vec<usize> = Vec::with_capacity(part_cnt.len() + 1);
    pre_off.push(0);
    for &c in &part_cnt {
        pre_off.push(pre_off.last().unwrap() + c as usize);
    }
    let n_total = *pre_off.last().unwrap();
    let mut entries: Vec<T> = vec![T::default(); n_total];
    {
        let mut cur: Vec<usize> = pre_off[..part_cnt.len()].to_vec();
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
                for (h, post) in v {
                    let p = part_of(h);
                    entries[cur[p]] = make(h, post);
                    cur[p] += 1;
                }
            }
        }
    }
    // Sort each part on its own (sequential sort: bounded stack depth).
    split_parts(&mut entries, &part_cnt)
        .into_par_iter()
        .for_each(|v| v.sort_unstable());
    let parts: Vec<&[T]> = {
        let mut out = Vec::with_capacity(part_cnt.len());
        for pi in 0..part_cnt.len() {
            out.push(&entries[pre_off[pi]..pre_off[pi + 1]]);
        }
        out
    };

    // Occurrence histogram.
    let hist = parts
        .par_iter()
        .fold(Hist::new, |mut hs, v| {
            let mut i = 0usize;
            while i < v.len() {
                let k = key(&v[i]);
                let mut j = i + 1;
                while j < v.len() && key(&v[j]) == k {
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
        .enumerate()
        .map(|(pi, v)| {
            let (mut n, mut rep) = (0u64, Vec::new());
            let mut i = 0usize;
            while i < v.len() {
                let k = key(&v[i]);
                let mut j = i + 1;
                while j < v.len() && key(&v[j]) == k {
                    j += 1;
                }
                let c = j - i;
                if c > keep.max_count {
                    rep.push(full(pi, k));
                } else if c >= keep.min_count {
                    n += c as u64;
                }
                i = j;
            }
            (n, rep)
        })
        .collect();
    let total: u64 = kept.iter().map(|k| k.0).sum();
    drop(parts);

    // Bucket table: 8-16 postings per bucket (a binary search of four
    // steps), nested inside the fine parts.
    let mut pbits = sbits;
    while pbits < hash_bits.min(30) && (1u64 << pbits) * 16 < total {
        pbits += 1;
    }
    let sub = pbits - sbits;
    let n_buckets = 1usize << pbits;
    let mut buckets = vec![0u64; n_buckets + 1];
    buckets[n_buckets] = total;
    let mut part_base = Vec::with_capacity(part_cnt.len());
    {
        let mut base = 0u64;
        for k in &kept {
            part_base.push(base);
            base += k.0;
        }
    }

    // Compact each part in place to its kept runs (at the start of its own
    // range) and fill its buckets.
    let shift_b = hash_bits - pbits;
    {
        let mut jobs = Vec::with_capacity(part_cnt.len());
        let mut b_rest: &mut [u64] = &mut buckets[..n_buckets];
        for (pi, part) in split_parts(&mut entries, &part_cnt).into_iter().enumerate() {
            let (f0, f1) = part_fines[pi];
            let (b, br) = b_rest.split_at_mut((f1 - f0) << sub);
            b_rest = br;
            jobs.push((pi, part, b, part_base[pi], f0 << sub));
        }
        jobs.into_par_iter().for_each(|(pi, part, b, base, b0)| {
            let mut w = 0usize;
            let mut next_b = 0usize;
            let mut i = 0usize;
            while i < part.len() {
                let k = key(&part[i]);
                let mut j = i + 1;
                while j < part.len() && key(&part[j]) == k {
                    j += 1;
                }
                let c = j - i;
                if c >= keep.min_count && c <= keep.max_count {
                    let h = full(pi, k);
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
        });
    }
    // Close the gaps: each part's kept prefix moves down to its final offset
    // (never above where it is, so in part order nothing is overwritten
    // before it is moved), then the tail is released.
    for pi in 0..part_cnt.len() {
        let (from, to, n) = (pre_off[pi], part_base[pi] as usize, kept[pi].0 as usize);
        if from != to && n > 0 {
            entries.copy_within(from..from + n, to);
        }
    }
    entries.truncate(total as usize);
    entries.shrink_to_fit();
    let mut rep: Vec<u64> = kept.into_iter().flat_map(|k| k.1).collect();
    rep.sort_unstable();
    Built {
        entries,
        buckets,
        rep,
        hist,
        keep,
        pbits,
    }
}

/// Disjoint mutable views of consecutive parts of `cnt[i]` entries each.
fn split_parts<'a, T>(entries: &'a mut [T], cnt: &[u64]) -> Vec<&'a mut [T]> {
    let mut out = Vec::with_capacity(cnt.len());
    let mut rest: &'a mut [T] = entries;
    for &c in cnt {
        let (a, b) = std::mem::take(&mut rest).split_at_mut(c as usize);
        out.push(a);
        rest = b;
    }
    out
}

/// Approximate peak bytes per inserted entry while building (the scatter
/// parts are compacted in place and become the index).
pub const BUILD_BYTES_PER_ENTRY: u64 = 20;
/// The same for packed 8-byte entries.
pub const BUILD_BYTES_PER_PACKED: u64 = 11;

/// Whether postings with ids up to `max_id` and positions up to `max_pos`
/// pack into 8 bytes for `k`-mers.
pub fn packs(k: usize, max_id: u64, max_pos: u64) -> bool {
    let res_bits = (2 * k as u32).saturating_sub(PART_BITS);
    let (p, i) = (bits_for(max_pos).max(1), bits_for(max_id).max(1));
    p <= 31 && i <= 32 && res_bits + 1 + p + i <= 64
}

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
    let max_len = seqs.iter().map(|s| s.len() as u64).max().unwrap_or(0);
    MinIndex::build_bounded(
        items.len(),
        2 * k as u32,
        Some((seqs.len() as u64, max_len)),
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
            let got: Vec<u64> = idx.get(h).iter().collect();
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

    /// Packed and wide entries give identical lookups and limits.
    #[test]
    fn packed_equals_wide() {
        let base = rand_seq(30_000, 5);
        let seqs: Vec<Vec<u8>> = (0..60usize)
            .map(|i| base[(i * 211) % 25_000..(i * 211) % 25_000 + 4000].to_vec())
            .collect();
        let (k, w) = (17usize, 5usize);
        let emit = |i: usize, out: &mut Vec<(u64, u64)>| {
            for m in sketch(&seqs[i], k, w) {
                out.push((
                    m.hash,
                    ((i as u64) << 32) | ((m.pos as u64) << 1) | m.strand as u64,
                ));
            }
        };
        let keep = |_: &Hist| Keep {
            min_count: 2,
            max_count: 40,
        };
        let wide = MinIndex::build(seqs.len(), 2 * k as u32, |i| seqs[i].len(), emit, keep);
        let packed = MinIndex::build_bounded(
            seqs.len(),
            2 * k as u32,
            Some((seqs.len() as u64, 4000)),
            |i| seqs[i].len(),
            emit,
            keep,
        );
        assert!(packed.is_packed() && !wide.is_packed());
        assert_eq!(packed.n_postings(), wide.n_postings());
        assert!(packed.heap_bytes() < wide.heap_bytes());
        for s in &seqs {
            for m in sketch(s, k, w) {
                let (a, b) = (wide.get(m.hash), packed.get(m.hash));
                assert_eq!(a.iter().collect::<Vec<_>>(), b.iter().collect::<Vec<_>>());
                assert_eq!(wide.is_repetitive(m.hash), packed.is_repetitive(m.hash));
                for t in [0u32, 7, 30] {
                    assert_eq!(
                        a.from_id(t).iter().collect::<Vec<_>>(),
                        b.from_id(t).iter().collect::<Vec<_>>()
                    );
                }
            }
        }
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
            assert!(idx.get(m.hash).iter().any(|e| e == want));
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
