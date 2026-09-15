//! Canonical `(k, w)` minimizers.
//!
//! For every window of `w` consecutive k-mers we keep the k-mer with the
//! smallest hash. Hashing uses a 64-bit invertible mixing function so the
//! ordering is uniform and not biased by lexicographic structure. Each k-mer is
//! reduced to its *canonical* form (the smaller of the forward and
//! reverse-complement 2-bit encodings) so a read and its reverse complement
//! produce the same minimizer set, with a recorded strand bit.

use crate::seq::base_to_code;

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
/// ambiguous base (`N`) are skipped, exactly as real sketchers do.
pub fn sketch(seq: &[u8], k: usize, w: usize) -> Vec<Minimizer> {
    let mut out = Vec::new();
    if k == 0 || k > 31 || seq.len() < k {
        return out;
    }
    let shift = 2 * (k - 1);
    let mask = (1u64 << (2 * k)) - 1;

    // Ring buffer of the last `w` candidate k-mers (hash, pos, strand).
    let mut buf: Vec<(u64, u32, bool)> = vec![(u64::MAX, 0, false); w.max(1)];
    let mut buf_pos = 0usize;
    let mut min_idx = usize::MAX; // index into buf of current window minimum

    let (mut fwd, mut rev) = (0u64, 0u64);
    let mut filled = 0usize; // valid bases currently in the rolling k-mer
    let mut last_emit_pos = u64::MAX; // dedup consecutive identical emissions

    for (i, &b) in seq.iter().enumerate() {
        let code = base_to_code(b);
        match code {
            None => {
                // Reset on ambiguous base; flush nothing.
                fwd = 0;
                rev = 0;
                filled = 0;
                min_idx = usize::MAX;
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
        // Canonical k-mer and strand.
        let (canon, strand) = if fwd <= rev { (fwd, true) } else { (rev, false) };
        let h = hash64(canon, mask);

        // Insert into ring buffer.
        let slot = buf_pos % buf.len();
        buf[slot] = (h, pos, strand);

        // Recompute / maintain window minimum.
        let kmers_seen = filled - k + 1;
        if kmers_seen < w {
            // Window not yet full: only emit when a smaller value appears at the
            // very start, but to keep it simple we wait until the window fills.
            buf_pos += 1;
            continue;
        }

        // Full window: find the minimum across the buffer.
        // (w is small in practice — linear scan is cache-friendly and correct.)
        let mut best = (u64::MAX, u32::MAX, false);
        for &cand in buf.iter() {
            if cand.0 < best.0 || (cand.0 == best.0 && cand.1 < best.1) {
                best = cand;
            }
        }
        let _ = min_idx;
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

    #[test]
    fn no_minimizers_for_short_seq() {
        assert!(sketch(b"AC", 11, 5).is_empty());
    }
}
