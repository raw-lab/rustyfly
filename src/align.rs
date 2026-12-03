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
    let len_diff = la.abs_diff(lb);
    // Row `i` holds columns `j` in `[i - w, i + w]` (clipped to `0..=lb`) at
    // offset `j - i + w`; the diagonal predecessor sits at the same offset of
    // the previous row, the upper one at the next offset, the left one at the
    // previous offset of the same row. Cells outside a row's band stay `NEG`.
    let w = band + len_diff + 1;
    let row_w = 2 * w + 1;
    WORK.with(|cell| {
        let mut work = cell.borrow_mut();
        let Work { prev, curr, tb } = &mut *work;
        prev.clear();
        prev.resize(row_w, NEG);
        curr.clear();
        curr.resize(row_w, NEG);
        tb.clear();
        tb.resize((la + 1) * row_w, 0);
        // Row 0.
        for j in 0..=w.min(lb) {
            let off = j + w;
            prev[off] = GAP * j as i32;
            tb[off] = 2;
        }
        for i in 1..=la {
            curr.fill(NEG);
            let lo = i.saturating_sub(w);
            let hi = (i + w).min(lb);
            let ai = a[i - 1];
            let trow = &mut tb[i * row_w..(i + 1) * row_w];
            for j in lo..=hi {
                let off = j + w - i;
                let mut best = NEG;
                let mut dir = 0u8;
                if j >= 1 {
                    let pv = prev[off];
                    if pv > NEG {
                        best = pv + if ai == b[j - 1] { MATCH } else { MISMATCH };
                    }
                }
                if off + 1 < row_w {
                    let pv = prev[off + 1];
                    if pv > NEG && pv + GAP > best {
                        best = pv + GAP;
                        dir = 1;
                    }
                }
                if j >= 1 && off >= 1 {
                    let lv = curr[off - 1];
                    if lv > NEG && lv + GAP > best {
                        best = lv + GAP;
                        dir = 2;
                    }
                }
                curr[off] = best;
                trow[off] = dir;
            }
            std::mem::swap(prev, curr);
        }
        let score = prev[lb + w - la];
        // Traceback from (la, lb) to (0, 0).
        let mut ops = Vec::with_capacity(la.max(lb) + 8);
        let (mut i, mut j) = (la, lb);
        while i > 0 || j > 0 {
            let dir = if j + w >= i && j + w - i < row_w {
                tb[i * row_w + j + w - i]
            } else {
                2
            };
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
            } else {
                ops.push(Op::Del);
                i -= 1;
            }
        }
        ops.reverse();
        let (mut ri, mut qi, mut matches) = (0usize, 0usize, 0usize);
        for op in &ops {
            match op {
                Op::Match => {
                    if a[ri] == b[qi] {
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
    })
}

/// Per-thread scratch of [`banded_align`] (rows and traceback), reused so
/// that aligning millions of short segments does not allocate for each.
#[derive(Default)]
struct Work {
    prev: Vec<i32>,
    curr: Vec<i32>,
    tb: Vec<u8>,
}

thread_local! {
    static WORK: std::cell::RefCell<Work> = std::cell::RefCell::new(Work::default());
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
