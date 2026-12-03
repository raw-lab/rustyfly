//! Canonical `(k, w)` minimizers.
//!
//! For every window of `w` consecutive k-mers we keep the k-mer with the
//! smallest hash. Hashing uses a 64-bit invertible mixing function so the
//! ordering is uniform and not biased by lexicographic structure. Each k-mer is
//! reduced to its *canonical* form (the smaller of the forward and
//! reverse-complement 2-bit encodings) so a read and its reverse complement
//! produce the same minimizer set, with a recorded strand bit.

use crate::seq::base_to_code;
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

/// Hasher for keys that are already well-mixed minimizer hashes: one
/// multiply spreads the (masked, low-bit) value over all 64 bits so the hash
/// table's control bytes and bucket bits are both well distributed.
#[derive(Default, Clone, Copy)]
pub struct MinHasher(u64);

impl Hasher for MinHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.0.wrapping_mul(0x9E37_79B9_7F4A_7C15)
    }
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = (self.0 << 8) | b as u64;
        }
    }
    #[inline]
    fn write_u64(&mut self, n: u64) {
        self.0 = n;
    }
}

/// Hash map keyed by minimizer hash.
pub type MinMap<V> = HashMap<u64, V, BuildHasherDefault<MinHasher>>;

/// A single sampled minimizer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Minimizer {
    /// Mixed 64-bit hash of the canonical k-mer (used as the sort key).
    pub hash: u64,
    /// Start position of the k-mer on the read (0-based).
    pub pos: u32,
    /// `true` if the forward k-mer was canonical, `false` if reverse complement.
    pub strand: bool,
}

/// Thomas-Wang / minimap2-style 64-bit invertible hash restricted to `mask` bits.
#[inline]
pub fn hash64(mut key: u64, mask: u64) -> u64 {
    key = (!key).wrapping_add(key << 21) & mask;
    key ^= key >> 24;
    key = key.wrapping_add(key << 3).wrapping_add(key << 8) & mask;
    key ^= key >> 14;
    key = key.wrapping_add(key << 2).wrapping_add(key << 4) & mask;
    key ^= key >> 28;
    key = key.wrapping_add(key << 31) & mask;
    key
}

/// Compute the canonical minimizers of `seq` for parameters `k` and `w`.
///
/// `k` must be in `1..=31` (so a k-mer fits in 62 bits). Windows that contain an
/// ambiguous base (`N`) are skipped, exactly as real sketchers do. The window
/// minimum is maintained incrementally (rescanned only when it leaves the
/// window), so the cost is O(n) amortized. Ties keep the leftmost k-mer.
pub fn sketch(seq: &[u8], k: usize, w: usize) -> Vec<Minimizer> {
    let mut out = Vec::new();
    if k == 0 || k > 31 || seq.len() < k {
        return out;
    }
    let w = w.max(1);
    out.reserve(seq.len() * 2 / (w + 1) + 8);
    let shift = 2 * (k - 1);
    let mask = (1u64 << (2 * k)) - 1;
    const EMPTY: (u64, u32, bool) = (u64::MAX, u32::MAX, false);

    // Ring buffer of the last `w` k-mers (hash, pos, strand).
    let mut buf: Vec<(u64, u32, bool)> = vec![EMPTY; w];
    let mut buf_pos = 0usize;
    let mut min_slot = usize::MAX;
    let (mut fwd, mut rev) = (0u64, 0u64);
    let mut filled = 0usize; // valid bases currently in the rolling k-mer
    let mut last_emit = u32::MAX;

    #[inline]
    fn better(a: (u64, u32, bool), b: (u64, u32, bool)) -> bool {
        a.0 < b.0 || (a.0 == b.0 && a.1 < b.1)
    }

    for (i, &b) in seq.iter().enumerate() {
        match base_to_code(b) {
            None => {
                // Reset on ambiguous base.
                fwd = 0;
                rev = 0;
                filled = 0;
                for slot in buf.iter_mut() {
                    *slot = EMPTY;
                }
                buf_pos = 0;
                min_slot = usize::MAX;
                continue;
            }
            Some(c) => {
                let c = c as u64;
                fwd = ((fwd << 2) | c) & mask;
                rev = (rev >> 2) | ((3 - c) << shift);
                filled += 1;
            }
        }
        if filled < k {
            continue;
        }
        let pos = (i + 1 - k) as u32;
        let (canon, strand) = if fwd <= rev {
            (fwd, true)
        } else {
            (rev, false)
        };
        let cand = (hash64(canon, mask), pos, strand);
        let slot = buf_pos;
        buf[slot] = cand;
        buf_pos = if buf_pos + 1 == w { 0 } else { buf_pos + 1 };
        if min_slot == usize::MAX || slot == min_slot {
            // Minimum unknown or just evicted: rescan the window.
            let mut best = 0usize;
            for j in 1..w {
                if better(buf[j], buf[best]) {
                    best = j;
                }
            }
            min_slot = best;
        } else if better(cand, buf[min_slot]) {
            min_slot = slot;
        }
        if filled - k + 1 < w {
            continue; // window not yet full
        }
        let m = buf[min_slot];
        if m.1 != last_emit {
            out.push(Minimizer {
                hash: m.0,
                pos: m.1,
                strand: m.2,
            });
            last_emit = m.1;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn canonical_is_strand_symmetric() {
        let s = b"ACGTACGTTTGCAACGATCGATCGGCTAGCTAGC";
        let rc = crate::seq::revcomp(s);
        let mut a: Vec<u64> = sketch(s, 11, 5).into_iter().map(|m| m.hash).collect();
        let mut b: Vec<u64> = sketch(&rc, 11, 5).into_iter().map(|m| m.hash).collect();
        a.sort_unstable();
        b.sort_unstable();
        // Sets of minimizer hashes should match between strands.
        assert_eq!(a, b);
    }

    /// Straightforward O(n·w) reference implementation (the previous code).
    fn sketch_reference(seq: &[u8], k: usize, w: usize) -> Vec<Minimizer> {
        let mut out = Vec::new();
        if k == 0 || k > 31 || seq.len() < k {
            return out;
        }
        let shift = 2 * (k - 1);
        let mask = (1u64 << (2 * k)) - 1;
        let mut buf: Vec<(u64, u32, bool)> = vec![(u64::MAX, 0, false); w.max(1)];
        let mut buf_pos = 0usize;
        let (mut fwd, mut rev) = (0u64, 0u64);
        let mut filled = 0usize;
        let mut last_emit_pos = u64::MAX;
        for (i, &b) in seq.iter().enumerate() {
            match base_to_code(b) {
                None => {
                    fwd = 0;
                    rev = 0;
                    filled = 0;
                    for slot in buf.iter_mut() {
                        *slot = (u64::MAX, 0, false);
                    }
                    buf_pos = 0;
                    continue;
                }
                Some(c) => {
                    let c = c as u64;
                    fwd = ((fwd << 2) | c) & mask;
                    rev = (rev >> 2) | ((3 - c) << shift);
                    filled += 1;
                }
            }
            if filled < k {
                continue;
            }
            let pos = (i + 1 - k) as u32;
            let (canon, strand) = if fwd <= rev {
                (fwd, true)
            } else {
                (rev, false)
            };
            let h = hash64(canon, mask);
            let slot = buf_pos % buf.len();
            buf[slot] = (h, pos, strand);
            if filled - k + 1 < w {
                buf_pos += 1;
                continue;
            }
            let mut best = (u64::MAX, u32::MAX, false);
            for &cand in buf.iter() {
                if cand.0 < best.0 || (cand.0 == best.0 && cand.1 < best.1) {
                    best = cand;
                }
            }
            if best.1 as u64 != last_emit_pos {
                out.push(Minimizer {
                    hash: best.0,
                    pos: best.1,
                    strand: best.2,
                });
                last_emit_pos = best.1 as u64;
            }
            buf_pos += 1;
        }
        out
    }

    #[test]
    fn incremental_matches_reference() {
        let mut s = 0x2545_F491_4F6C_DD1Du64;
        for trial in 0..40 {
            let n = 200 + trial * 97;
            let seq: Vec<u8> = (0..n)
                .map(|i| {
                    s ^= s << 13;
                    s ^= s >> 7;
                    s ^= s << 17;
                    // low-complexity stretches and Ns stress ties and resets
                    if i % 211 == 7 {
                        b'N'
                    } else if (i / 50) % 5 == 3 {
                        b"AAAAAAAC"[(s % 8) as usize]
                    } else {
                        b"ACGT"[(s & 3) as usize]
                    }
                })
                .collect();
            for &(k, w) in &[(15usize, 5usize), (19, 15), (17, 8), (11, 1), (5, 3)] {
                assert_eq!(
                    sketch(&seq, k, w),
                    sketch_reference(&seq, k, w),
                    "k={k} w={w} trial={trial}"
                );
            }
        }
    }

    #[test]
    fn no_minimizers_for_short_seq() {
        assert!(sketch(b"AC", 11, 5).is_empty());
    }
}
