//! Banded global alignment (Needleman–Wunsch restricted to a diagonal band).
//!
//! Used to (a) refine the divergence of candidate overlaps when a precise number
//! is needed and (b) lay reads against a draft contig so a per-column pileup can
//! be built for consensus. The band keeps the cost `O(n · band)` rather than the
//! quadratic full matrix, which matters for noisy multi-kilobase reads.

/// A single alignment column operation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    /// Consume one base from both sequences (match or substitution).
    Match,
    /// Insertion in the *query* relative to the reference (consumes query only).
    Ins,
    /// Deletion in the query relative to the reference (consumes reference only).
    Del,
}

const MATCH: i32 = 2;
const MISMATCH: i32 = -4;
const GAP: i32 = -4;
const NEG: i32 = i32::MIN / 4;

/// Result of a banded alignment.
pub struct Alignment {
    /// Alignment score.
    pub score: i32,
    /// Operations from start to end of both sequences.
    pub ops: Vec<Op>,
    /// Number of matched (identical) columns.
    pub matches: usize,
    /// Total alignment columns.
    pub length: usize,
}

impl Alignment {
    /// Fraction of identical columns in `[0, 1]`.
    pub fn identity(&self) -> f32 {
        if self.length == 0 {
            1.0
        } else {
            self.matches as f32 / self.length as f32
        }
    }
}

/// Align `query` (`b`) to `reference` (`a`) within a diagonal band of half-width
/// `band`. The band is widened automatically by the length difference so the
/// optimal path is always reachable.
pub fn banded_align(a: &[u8], b: &[u8], band: usize) -> Alignment {
    let la = a.len();
    let lb = b.len();
    if la == 0 || lb == 0 {
        // One side empty: pure indels.
        let ops = if la == 0 {
            vec![Op::Ins; lb]
        } else {
            vec![Op::Del; la]
        };
        return Alignment {
            score: GAP * (la + lb) as i32,
            ops,
            matches: 0,
            length: la + lb,
        };
    }

    let len_diff = (la as isize - lb as isize).unsigned_abs();
    let w = band + len_diff + 1; // effective half-width over j around i

    // For each row i (0..=la) we store cells for j in [jlo(i), jhi(i)].
    // Flattened score rows of width (2w+1) indexed by (j - center).
    let row_w = 2 * w + 1;
    let center = |i: usize| -> isize { i as isize }; // diagonal center j ≈ i

    // jlo/jhi for a row.
    let jbounds = |i: usize| -> (usize, usize) {
        let c = center(i);
        let lo = (c - w as isize).max(0) as usize;
        let hi = ((c + w as isize).min(lb as isize)) as usize;
        (lo, hi)
    };

    let idx = |i: usize, j: usize| -> usize {
        let c = center(i);
        let off = (j as isize - c + w as isize) as usize;
        off.min(row_w - 1)
    };

    // True only when column `j` of row `i` is a real (in-band) cell. Used to
    // reject predecessor look-ups that would otherwise alias onto the clamped
    // edge slot returned by `idx`.
    let in_band = |i: usize, j: isize| -> bool {
        if j < 0 {
            return false;
        }
        let (lo, hi) = jbounds(i);
        let j = j as usize;
        j >= lo && j <= hi
    };

    let mut prev = vec![NEG; row_w];
    let mut curr = vec![NEG; row_w];
    // Traceback directions: 0=diag(Match/Sub),1=up(Del),2=left(Ins).
    let mut tb = vec![0u8; (la + 1) * row_w];

    // Initialise row 0.
    {
        let (lo, hi) = jbounds(0);
        for j in lo..=hi {
            let off = idx(0, j);
            prev[off] = GAP * j as i32;
            tb[off] = 2; // row 0: came from left (insertions)
        }
    }

    for i in 1..=la {
        for c in curr.iter_mut() {
            *c = NEG;
        }
        let (lo, hi) = jbounds(i);
        for j in lo..=hi {
            let off = idx(i, j);
            let mut best = NEG;
            let mut dir = 0u8;

            // Diagonal (consume a[i-1], b[j-1]).
            if j >= 1 {
                if in_band(i - 1, j as isize - 1) {
                    let pv = prev[idx(i - 1, j - 1)];
                    if pv > NEG {
                        let s = if a[i - 1] == b[j - 1] {
                            MATCH
                        } else {
                            MISMATCH
                        };
                        let cand = pv + s;
                        if cand > best {
                            best = cand;
                            dir = 0;
                        }
                    }
                }
            } else {
                // j == 0: only deletions can reach here.
                if in_band(i - 1, 0) {
                    let pv = prev[idx(i - 1, 0)];
                    if pv > NEG {
                        let cand = pv + GAP;
                        if cand > best {
                            best = cand;
                            dir = 1;
                        }
                    }
                }
            }

            // Up (deletion: consume a[i-1] only).
            if in_band(i - 1, j as isize) {
                let pv = prev[idx(i - 1, j)];
                if pv > NEG {
                    let cand = pv + GAP;
                    if cand > best {
                        best = cand;
                        dir = 1;
                    }
                }
            }

            // Left (insertion: consume b[j-1] only).
            if j >= 1 && in_band(i, j as isize - 1) {
                let lv = curr[idx(i, j - 1)];
                if lv > NEG {
                    let cand = lv + GAP;
                    if cand > best {
                        best = cand;
                        dir = 2;
                    }
                }
            }

            curr[off] = best;
            tb[i * row_w + off] = dir;
        }
        std::mem::swap(&mut prev, &mut curr);
    }

    // Score sits at (la, lb).
    let final_off = idx(la, lb);
    let score = prev[final_off];

    // Traceback from (la, lb) to (0, 0).
    let mut ops = Vec::new();
    let (mut i, mut j) = (la, lb);
    while i > 0 || j > 0 {
        let off = idx(i, j);
        let dir = tb[i * row_w + off];
        if i > 0 && j > 0 && dir == 0 {
            ops.push(Op::Match);
            i -= 1;
            j -= 1;
        } else if i > 0 && dir == 1 {
            ops.push(Op::Del);
            i -= 1;
        } else if j > 0 {
            ops.push(Op::Ins);
            j -= 1;
        } else if i > 0 {
            ops.push(Op::Del);
            i -= 1;
        } else {
            break;
        }
    }
    ops.reverse();

    // Count matches by replaying.
    let (mut ri, mut qi) = (0usize, 0usize);
    let mut matches = 0usize;
    for op in &ops {
        match op {
            Op::Match => {
                if ri < la && qi < lb && a[ri] == b[qi] {
                    matches += 1;
                }
                ri += 1;
                qi += 1;
            }
            Op::Del => ri += 1,
            Op::Ins => qi += 1,
        }
    }

    Alignment {
        score,
        length: ops.len(),
        ops,
        matches,
    }
}

/// Convenience: identity of the banded alignment of two sequences.
pub fn identity(a: &[u8], b: &[u8], band: usize) -> f32 {
    banded_align(a, b, band).identity()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn identical_is_perfect() {
        let s = b"ACGTACGTACGTACGT";
        let al = banded_align(s, s, 5);
        assert_eq!(al.identity(), 1.0);
        assert!(al.ops.iter().all(|o| *o == Op::Match));
    }

    #[test]
    fn single_substitution() {
        let a = b"ACGTACGTAC";
        let b = b"ACGTAGGTAC";
        let al = banded_align(a, b, 4);
        assert_eq!(al.length, 10);
        assert_eq!(al.matches, 9);
    }

    #[test]
    fn single_deletion_in_query() {
        let a = b"ACGTACGTAC"; // reference
        let b = b"ACGTCGTAC"; // missing one base
        let al = banded_align(a, b, 4);
        assert!(al.ops.contains(&Op::Del));
    }
}
