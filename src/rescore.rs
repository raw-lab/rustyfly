//! Local re-scoring of uncertain consensus windows.
//!
//! Column voting decides each draft column from how the reads were aligned to
//! the draft, and next to a draft error several alignments of a read are
//! equally good: a run broken by one wrong base (`CTCCCCC` for `CCCCCCC`), or
//! one insertion that reads place at different spots around a homopolymer.
//! Which of the equivalent alignments each read happens to get then decides
//! the votes, and a wrong base can win even though most reads carry the right
//! sequence. Here each window whose votes were split (or that the last round
//! changed) is decided the way a read aligner would decide it: the reads' own
//! sequences over the window, plus the draft, are candidates, and the candidate
//! with the smallest summed edit distance to every read spanning the window
//! wins. Reads are cut at exact anchors outside the window, so only the window
//! differs between candidates.
//!
//! Long homopolymer lengths follow the run-length error model of
//! [`crate::consensus`] rather than the distance: reads under-call long runs
//! systematically, and a summed distance is minimised by the median read
//! length, which reproduces that bias. So when the best candidates differ only
//! in the length of one long run, that length is the model's most likely one
//! given every read's observed length.

use crate::align::{banded_align, Op};
use crate::config::Params;
use crate::consensus::{contig_index, place_read_ends, verified_anchors, RunModel, Track};
use crate::seq::revcomp;
use crate::store::ReadStore;
use rayon::prelude::*;
use std::collections::HashMap;

/// Exact-anchor margin required beyond each side of a window.
const MARGIN: i64 = 4;
/// Longest anchor-to-anchor read segment used.
const MAX_SEG: usize = 800;
/// Read-sequence candidates per window (most frequent first).
const MAX_CANDS: usize = 8;
/// Reads spanning a window before it is re-decided.
const MIN_READS: usize = 3;
/// Shortest homopolymer whose length is left to the run-length model.
const LONG_RUN: usize = 5;
/// Reads processed per parallel chunk.
const READ_CHUNK: usize = 1 << 14;
/// Exact matches that make a cut point when a read is cut from its
/// alignment rather than at index anchors.
const CUT_RUN: usize = 12;

/// Cut points of the alignment of `read` to `contig`: the last run of
/// `CUT_RUN` exact matches ending by contig offset `x_lo`, and the first one
/// starting from `x_hi`. Returns `((x0, y0), (x1, y1))`: the segment
/// `contig[x0..x1]` / `read[y0..y1]`, exact over its first and last
/// `CUT_RUN` bases.
fn cut_points(
    contig: &[u8],
    read: &[u8],
    x_lo: usize,
    x_hi: usize,
) -> Option<((usize, usize), (usize, usize))> {
    let band = contig.len().abs_diff(read.len()) + 16;
    let al = banded_align(contig, read, band);
    let (mut x, mut y) = (0usize, 0usize);
    let mut run = 0usize;
    let mut left: Option<(usize, usize)> = None;
    for op in &al.ops {
        match op {
            Op::Match => {
                if contig[x] == read[y] {
                    run += 1;
                } else {
                    run = 0;
                }
                x += 1;
                y += 1;
                if run >= CUT_RUN {
                    if x <= x_lo {
                        left = Some((x - CUT_RUN, y - CUT_RUN));
                    } else if x - CUT_RUN >= x_hi {
                        return left.map(|l| (l, (x, y)));
                    }
                }
            }
            Op::Del => {
                x += 1;
                run = 0;
            }
            Op::Ins => {
                y += 1;
                run = 0;
            }
        }
    }
    None
}

/// A read's placement for re-scoring: contig, strand, and either the index
/// of its polishing track or freshly found anchors.
type ReadPlacement = (u32, bool, Option<usize>, Vec<(u32, i64)>);

/// One read's sequence over a window: the read between two exact anchors and
/// the contig span `[c0, c1)` those anchors bound.
struct Segment {
    contig: u32,
    window: u32,
    seq: Vec<u8>,
    c0: u32,
    c1: u32,
}

/// Edit distance between `a` and `b` over the diagonal band of half-width
/// `band` around the corner-to-corner path (exact when the optimal alignment
/// stays inside it, an upper bound otherwise).
pub(crate) fn edit_distance(a: &[u8], b: &[u8], band: usize) -> u32 {
    let (n, m) = (a.len() as i64, b.len() as i64);
    let lo = (m - n).min(0) - band as i64;
    let hi = (m - n).max(0) + band as i64;
    let w = (hi - lo + 1) as usize;
    const INF: u32 = u32::MAX / 4;
    let mut prev = vec![INF; w];
    let mut cur = vec![INF; w];
    for d in lo..=hi {
        if (0..=m).contains(&d) {
            prev[(d - lo) as usize] = d as u32;
        }
    }
    for i in 1..=n {
        for k in 0..w {
            let d = lo + k as i64;
            let j = i + d;
            cur[k] = if j < 0 || j > m {
                INF
            } else if j == 0 {
                i as u32
            } else {
                let mut best = prev[k] + u32::from(a[(i - 1) as usize] != b[(j - 1) as usize]);
                if k + 1 < w {
                    best = best.min(prev[k + 1] + 1);
                }
                if k > 0 {
                    best = best.min(cur[k - 1] + 1);
                }
                best
            };
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[(m - n - lo) as usize]
}

/// Read offsets matching contig offsets `x0` and `x1` of an alignment of
/// `read` to `contig` (insertions at either boundary fall inside).
fn project(contig: &[u8], read: &[u8], x0: usize, x1: usize) -> Option<(usize, usize)> {
    let band = contig.len().abs_diff(read.len()) + 16;
    let al = banded_align(contig, read, band);
    let (mut x, mut y) = (0usize, 0usize);
    let (mut y0, mut y1) = (None, None);
    if x0 == 0 {
        y0 = Some(0);
    }
    if x1 == 0 {
        y1 = Some(0);
    }
    for op in &al.ops {
        match op {
            Op::Match => {
                x += 1;
                y += 1;
            }
            Op::Del => x += 1,
            Op::Ins => y += 1,
        }
        if x == x0 && y0.is_none() {
            y0 = Some(y);
        }
        if x == x1 {
            y1 = Some(y);
        }
    }
    match (y0, y1) {
        (Some(a), Some(b)) if a <= b => Some((a, b)),
        _ => None,
    }
}

/// Homopolymer runs `(base, length)` of a sequence.
fn runs_of(s: &[u8]) -> Vec<(u8, usize)> {
    let mut out: Vec<(u8, usize)> = Vec::new();
    for &b in s {
        match out.last_mut() {
            Some(r) if r.0 == b => r.1 += 1,
            _ => out.push((b, 1)),
        }
    }
    out
}

/// Whether `a` and `b` differ only in the length of one homopolymer that is
/// long in `a`.
fn long_run_length_only(a: &[u8], b: &[u8]) -> bool {
    let (ra, rb) = (runs_of(a), runs_of(b));
    if ra.len() != rb.len() {
        return false;
    }
    let mut diff = 0;
    for (x, y) in ra.iter().zip(&rb) {
        if x.0 != y.0 {
            return false;
        }
        if x.1 != y.1 {
            if x.1 < LONG_RUN {
                return false;
            }
            diff += 1;
        }
    }
    diff == 1
}

/// Most likely length of run `ri` of `bases` given the read strings that carry
/// the same runs (`counts`), under the run-length model.
fn ml_run_length(
    model: &RunModel,
    bases: &[(u8, usize)],
    ri: usize,
    counts: &HashMap<&[u8], u32>,
) -> Option<usize> {
    let mut obs: Vec<(usize, u32)> = Vec::new();
    for (s, &n) in counts {
        let r = runs_of(s);
        if r.len() == bases.len() && r.iter().zip(bases).all(|(a, b)| a.0 == b.0) {
            obs.push((r[ri].1, n));
        }
    }
    let lo = obs.iter().map(|o| o.0).min()?;
    let hi = obs.iter().map(|o| o.0).max()? + 1;
    let ll = |l: usize| -> f64 {
        obs.iter()
            .map(|&(o, n)| n as f64 * model.lp(l as i32, o as i32 - l as i32))
            .sum()
    };
    (lo.max(1)..=hi).max_by(|&a, &b| ll(a).total_cmp(&ll(b)).then(b.cmp(&a)))
}

/// Decide one window: the replacement for `seq[ws..we]`, if a candidate fits
/// the reads strictly better than the draft does.
fn decide(
    seq: &[u8],
    ws: usize,
    we: usize,
    segs: &[&Segment],
    model: Option<&RunModel>,
) -> Option<Vec<u8>> {
    if segs.len() < MIN_READS {
        return None;
    }
    let draft = &seq[ws..we];
    // Candidates: what the reads carry over the window.
    let mut counts: HashMap<&[u8], u32> = HashMap::new();
    for sg in segs {
        let (c0, c1) = (sg.c0 as usize, sg.c1 as usize);
        if let Some((a, b)) = project(&seq[c0..c1], &sg.seq, ws - c0, we - c0) {
            *counts.entry(&sg.seq[a..b]).or_default() += 1;
        }
    }
    let mut cands: Vec<(&[u8], u32)> = counts.iter().map(|(&s, &n)| (s, n)).collect();
    cands.sort_unstable_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(b.0)));
    cands.truncate(MAX_CANDS);
    if !cands.iter().any(|c| c.0 == draft) {
        cands.push((draft, 0));
    }
    if cands.len() < 2 {
        return None;
    }
    // Summed distance of each candidate to every read.
    let cost = |cand: &[u8]| -> u64 {
        let mut total = 0u64;
        let mut full = Vec::new();
        for sg in segs {
            let (c0, c1) = (sg.c0 as usize, sg.c1 as usize);
            full.clear();
            full.extend_from_slice(&seq[c0..ws]);
            full.extend_from_slice(cand);
            full.extend_from_slice(&seq[we..c1]);
            let band = full.len().abs_diff(sg.seq.len()) + 8;
            total += edit_distance(&full, &sg.seq, band) as u64;
        }
        total
    };
    let draft_cost = cost(draft);
    if std::env::var_os("RUSTYFLY_RESCORE_DEBUG").is_some() {
        let show: Vec<String> = cands
            .iter()
            .map(|(c, n)| format!("{}x{}={}", String::from_utf8_lossy(c), n, cost(c)))
            .collect();
        eprintln!(
            "RESCORE {}-{} reads {} draft {} cost {} | {}",
            ws,
            we,
            segs.len(),
            String::from_utf8_lossy(draft),
            draft_cost,
            show.join(" ")
        );
    }
    let mut best: Option<(u64, u32, &[u8])> = None;
    for &(c, n) in &cands {
        if c == draft {
            continue;
        }
        let x = cost(c);
        let better = match best {
            None => true,
            Some((bx, bn, bc)) => x < bx || (x == bx && (n > bn || (n == bn && c < bc))),
        };
        if better {
            best = Some((x, n, c));
        }
    }
    let (bx, _, bc) = best?;
    if bx >= draft_cost || long_run_length_only(draft, bc) {
        return None;
    }
    // Candidates that differ from the best only in the length of one long
    // run: take that length from the run-length model.
    let br = runs_of(bc);
    let family: Vec<Vec<(u8, usize)>> = cands
        .iter()
        .map(|c| runs_of(c.0))
        .filter(|r| r.len() == br.len() && r.iter().zip(&br).all(|(a, b)| a.0 == b.0))
        .collect();
    let varying: Vec<usize> = (0..br.len())
        .filter(|&i| family.iter().any(|r| r[i].1 != br[i].1))
        .collect();
    if let (Some(m), [ri]) = (model, varying.as_slice()) {
        let ri = *ri;
        if family.iter().map(|r| r[ri].1).max().unwrap_or(0) >= LONG_RUN {
            if let Some(l) = ml_run_length(m, &br, ri, &counts) {
                let mut out = Vec::with_capacity(bc.len() + 2);
                for (i, &(b, n)) in br.iter().enumerate() {
                    let n = if i == ri { l } else { n };
                    out.extend(std::iter::repeat_n(b, n));
                }
                if out != draft {
                    return Some(out);
                }
                return None;
            }
        }
    }
    Some(bc.to_vec())
}

/// Re-decide the uncertain windows (per contig, sorted, disjoint, in contig
/// coordinates) from the reads `reads`. Returns the new sequences and the
/// number of windows changed.
#[allow(clippy::too_many_arguments)]
pub(crate) fn rescore(
    seqs: &[Vec<u8>],
    circ: &[bool],
    store: &ReadStore,
    reads: &[u32],
    p: &Params,
    windows: &[Vec<(u32, u32)>],
    model: Option<&RunModel>,
    ends: bool,
    guest_bit: u32,
    tracks: &[Vec<Track>],
) -> (Vec<Vec<u8>>, usize, usize) {
    let n_win: usize = windows.iter().map(|w| w.len()).sum();
    if n_win == 0 {
        return (seqs.to_vec(), 0, 0);
    }
    let (k, w) = (p.polish_k, p.polish_w);
    let eps = p.diag_eps as i64;
    let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
    // Reads come with their polishing tracks (sparse anchors, cut again from
    // a local alignment); without them they are placed afresh.
    let tracked = tracks.len() == reads.len();
    let idx = if tracked {
        contig_index(&[], k, w)
    } else {
        contig_index(&refs, k, w)
    };
    let mut segs: Vec<Segment> = Vec::new();
    for (ci, chunk) in reads.chunks(READ_CHUNK).enumerate() {
        let part: Vec<Vec<Segment>> = chunk
            .par_iter()
            .enumerate()
            .map(|(j, &rr)| {
                let r = rr & !guest_bit;
                let ri = ci * READ_CHUNK + j;
                if tracked
                    && !tracks[ri].iter().any(|t| {
                        let wins = &windows[t.contig as usize];
                        let (lo, hi) = (
                            t.anchors[0].1 as i64,
                            t.anchors[t.anchors.len() - 1].1 as i64,
                        );
                        let len = seqs[t.contig as usize].len() as i64;
                        let first = wins.partition_point(|x| (x.1 as i64) <= lo);
                        hi >= len || (first < wins.len() && (wins[first].0 as i64) < hi + k as i64)
                    })
                {
                    return Vec::new();
                }
                let read = store.seq(r as usize);
                let pls: Vec<ReadPlacement> = if tracked {
                    tracks[ri]
                        .iter()
                        .enumerate()
                        .map(|(ti, t)| (t.contig, t.rev, Some(ti), Vec::new()))
                        .collect()
                } else {
                    place_read_ends(&read, &idx, &refs, circ, k, w, eps, r as u64, ends)
                        .into_iter()
                        .map(|(c, rev, a)| (c, rev, None, a))
                        .collect()
                };
                let mut out = Vec::new();
                let mut rc: Option<Vec<u8>> = None;
                for (contig, rev, ti, placed) in &pls {
                    let c = *contig as usize;
                    let wins = &windows[c];
                    if wins.is_empty() {
                        continue;
                    }
                    let len = seqs[c].len() as i64;
                    let oriented: &[u8] = if *rev {
                        rc.get_or_insert_with(|| revcomp(&read))
                    } else {
                        &read
                    };
                    let checked;
                    let anchors: &[(u32, i64)] = match ti {
                        Some(ti) => {
                            checked = verified_anchors(
                                &tracks[ri][*ti].anchors,
                                oriented,
                                &seqs[c],
                                circ[c],
                                k,
                            );
                            &checked
                        }
                        None => placed,
                    };
                    if anchors.len() < 2 {
                        continue;
                    }
                    let (lo, hi) = (anchors[0].1, anchors[anchors.len() - 1].1 + k as i64);
                    let first = wins.partition_point(|x| (x.1 as i64) <= lo);
                    for (wi, &(ws, we)) in wins.iter().enumerate().skip(first) {
                        let (ws, we) = (ws as i64, we as i64);
                        if ws >= hi {
                            break;
                        }
                        // Last anchor ending before the window, first one after it.
                        let a = anchors.partition_point(|x| x.1 + k as i64 <= ws - MARGIN);
                        let b = anchors.partition_point(|x| x.1 < we + MARGIN);
                        if a == 0 || b >= anchors.len() {
                            continue;
                        }
                        let (ra, ca) = anchors[a - 1];
                        let (rb, cb) = anchors[b];
                        let (c0, c1) = (ca, cb + k as i64);
                        let (r0, r1) = (ra as usize, rb as usize + k);
                        if c0 < 0 || c1 > len || r1 > oriented.len() || r0 >= r1 {
                            continue;
                        }
                        let (sl, cl) = (r1 - r0, (c1 - c0) as usize);
                        if sl > MAX_SEG || cl > MAX_SEG || sl.abs_diff(cl) * 4 > cl.max(8) {
                            continue;
                        }
                        if ti.is_none() {
                            out.push(Segment {
                                contig: *contig,
                                window: wi as u32,
                                seq: oriented[r0..r1].to_vec(),
                                c0: c0 as u32,
                                c1: c1 as u32,
                            });
                            continue;
                        }
                        // Sparse anchors: cut the read closer to the window.
                        let cseg = &seqs[c][c0 as usize..c1 as usize];
                        let rseg = &oriented[r0..r1];
                        let x_lo = (ws - MARGIN - c0).max(0) as usize;
                        let x_hi = (we + MARGIN - c0) as usize;
                        if let Some(((x0, y0), (x1, y1))) = cut_points(cseg, rseg, x_lo, x_hi) {
                            out.push(Segment {
                                contig: *contig,
                                window: wi as u32,
                                seq: rseg[y0..y1].to_vec(),
                                c0: (c0 as usize + x0) as u32,
                                c1: (c0 as usize + x1) as u32,
                            });
                        }
                    }
                }
                out
            })
            .collect();
        segs.extend(part.into_iter().flatten());
    }
    segs.sort_unstable_by_key(|s| (s.contig, s.window));
    // Group the segments by window and decide every window.
    let mut groups: Vec<(u32, u32, usize, usize)> = Vec::new();
    let mut i = 0usize;
    while i < segs.len() {
        let mut j = i + 1;
        while j < segs.len() && segs[j].contig == segs[i].contig && segs[j].window == segs[i].window
        {
            j += 1;
        }
        groups.push((segs[i].contig, segs[i].window, i, j));
        i = j;
    }
    let decisions: Vec<Option<(u32, u32, Vec<u8>)>> = groups
        .par_iter()
        .map(|&(c, wi, a, b)| {
            let (ws, we) = windows[c as usize][wi as usize];
            let group: Vec<&Segment> = segs[a..b].iter().collect();
            decide(&seqs[c as usize], ws as usize, we as usize, &group, model).map(|s| (c, wi, s))
        })
        .collect();
    let mut repl: Vec<HashMap<u32, Vec<u8>>> = vec![HashMap::new(); seqs.len()];
    let mut changed = 0usize;
    for (c, wi, s) in decisions.into_iter().flatten() {
        repl[c as usize].insert(wi, s);
        changed += 1;
    }
    let out: Vec<Vec<u8>> = seqs
        .iter()
        .enumerate()
        .map(|(c, s)| {
            if repl[c].is_empty() {
                return s.clone();
            }
            let mut o = Vec::with_capacity(s.len() + 64);
            let mut last = 0usize;
            for (wi, &(ws, we)) in windows[c].iter().enumerate() {
                if let Some(r) = repl[c].get(&(wi as u32)) {
                    o.extend_from_slice(&s[last..ws as usize]);
                    o.extend_from_slice(r);
                    last = we as usize;
                }
            }
            o.extend_from_slice(&s[last..]);
            o
        })
        .collect();
    (out, groups.len(), changed)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn banded_edit_distance() {
        assert_eq!(edit_distance(b"ACGTACGT", b"ACGTACGT", 4), 0);
        assert_eq!(edit_distance(b"ACGTACGT", b"ACGAACGT", 4), 1);
        assert_eq!(edit_distance(b"ACGTACGT", b"ACGTCGT", 4), 1);
        assert_eq!(edit_distance(b"ACGTACGT", b"ACGTTACGT", 4), 1);
        assert_eq!(edit_distance(b"", b"ACG", 2), 3);
        assert_eq!(edit_distance(b"CTCCCCCA", b"CCCCCCCA", 3), 1);
    }

    #[test]
    fn run_length_guard() {
        assert!(long_run_length_only(b"ACCCCCCG", b"ACCCCCG"));
        assert!(!long_run_length_only(b"ACCCG", b"ACCG"));
        assert!(!long_run_length_only(b"ACTCCCCCG", b"ACCCCCCCG"));
    }

    #[test]
    fn broken_run_is_repaired() {
        // Draft carries CTCCCCC; most reads carry CCCCCCC, some under-call it.
        let left = b"GATCGGTACCATGGTTTC".to_vec();
        let right = b"ACCGTTAGCAATCGGA".to_vec();
        let mk = |mid: &[u8]| [left.as_slice(), mid, right.as_slice()].concat();
        let draft = mk(b"CTCCCCC");
        let (ws, we) = (left.len(), left.len() + 7);
        let reads: Vec<Vec<u8>> = [
            &b"CCCCCCC"[..],
            b"CCCCCCC",
            b"CCCCCCC",
            b"CCCCCC",
            b"CCCCC",
            b"CTCCCCC",
            b"CCCCCCC",
        ]
        .iter()
        .map(|m| mk(m))
        .collect();
        let segs: Vec<Segment> = reads
            .into_iter()
            .map(|s| Segment {
                contig: 0,
                window: 0,
                seq: s,
                c0: 0,
                c1: draft.len() as u32,
            })
            .collect();
        let refs: Vec<&Segment> = segs.iter().collect();
        assert_eq!(
            decide(&draft, ws, we, &refs, None),
            Some(b"CCCCCCC".to_vec())
        );
    }
}
