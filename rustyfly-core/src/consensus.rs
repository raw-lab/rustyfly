//! Pileup consensus polishing.
//!
//! A draft contig is treated as a reference. Each member read is anchored to it
//! through shared unique minimizers, the read is laid down with a sequence of
//! short *banded* alignments between consecutive anchors (which keeps the cost
//! linear and absorbs indel drift), and the resulting per-column pileup is voted
//! to a corrected consensus. The very same anchored alignment is exposed to the
//! phasing module so SNPs are called from exactly the same layout.

use crate::align::{banded_align, Op};
use crate::config::Params;
use crate::graph::Assembly;
use crate::minimizer::{sketch, Minimizer};
use crate::seq::{base_to_code, code_to_base, revcomp, Record};
use std::collections::HashMap;

/// Read laid against a reference: the bases it contributes per reference column.
pub struct ReadAln {
    /// `(reference_position, read_base_code)` for aligned columns (code 0..=3).
    pub matches: Vec<(u32, u8)>,
    /// Reference positions where the read carries a deletion.
    pub dels: Vec<u32>,
    /// `(reference_position_before, inserted_bases)` for read insertions.
    pub inserts: Vec<(u32, Vec<u8>)>,
}

/// Build a minimizer position index over a reference sequence, recording only
/// the positions of each hash (used to find anchors quickly).
fn ref_index(seq: &[u8], k: usize, w: usize) -> HashMap<u64, Vec<u32>> {
    let mut idx: HashMap<u64, Vec<u32>> = HashMap::new();
    for m in sketch(seq, k, w) {
        idx.entry(m.hash).or_default().push(m.pos);
    }
    idx
}

/// Decide the read orientation against the reference and return the oriented
/// read together with a colinear chain of `(ref_pos, read_pos)` anchors built
/// only from minimizers that are unique in the reference (so repeats inside one
/// contig never create false anchors).
fn anchor_chain(
    ref_idx: &HashMap<u64, Vec<u32>>,
    read: &[u8],
    k: usize,
    w: usize,
) -> Option<(Vec<u8>, Vec<(u32, u32)>)> {
    let mut best: Option<(usize, bool, Vec<(u32, u32)>)> = None;
    for fwd in [true, false] {
        let oriented = if fwd { read.to_vec() } else { revcomp(read) };
        let sk: Vec<Minimizer> = sketch(&oriented, k, w);
        if sk.is_empty() {
            continue;
        }
        // Collect anchors from reference-unique minimizers and find the
        // dominant diagonal (binned) for robustness against spurious hits.
        let mut anchors: Vec<(u32, u32)> = Vec::new();
        let mut diag_votes: HashMap<i64, usize> = HashMap::new();
        for m in &sk {
            if let Some(pos) = ref_idx.get(&m.hash) {
                if pos.len() == 1 {
                    let rp = pos[0];
                    anchors.push((rp, m.pos));
                    let diag = rp as i64 - m.pos as i64;
                    *diag_votes.entry(diag / 32).or_default() += 1;
                }
            }
        }
        if anchors.is_empty() {
            continue;
        }
        let dom = diag_votes
            .iter()
            .max_by_key(|(_, c)| **c)
            .map(|(d, _)| *d * 32)
            .unwrap_or(0);
        // Keep anchors near the dominant diagonal, then enforce a strictly
        // increasing colinear chain in both coordinates.
        let tol = (read.len() as i64 / 4).max(256);
        anchors.retain(|&(rp, qp)| ((rp as i64 - qp as i64) - dom).abs() <= tol);
        anchors.sort_unstable_by_key(|&(_, qp)| qp);
        let mut chain: Vec<(u32, u32)> = Vec::new();
        let (mut lr, mut lq) = (-1i64, -1i64);
        for &(rp, qp) in &anchors {
            if (rp as i64) > lr && (qp as i64) > lq {
                chain.push((rp, qp));
                lr = rp as i64;
                lq = qp as i64;
            }
        }
        let support = chain.len();
        if support >= 2 && best.as_ref().map_or(true, |(b, _, _)| support > *b) {
            best = Some((support, fwd, chain));
        }
    }
    best.map(|(_, fwd, chain)| {
        let oriented = if fwd { read.to_vec() } else { revcomp(read) };
        (oriented, chain)
    })
}

/// Maximum span (bp) of a single inter-anchor segment we will banded-align; a
/// gap larger than this is left to the draft (keeps worst-case cost bounded).
const MAX_SEG: usize = 4000;

/// Align one read to a reference, returning the per-column contributions.
pub fn align_read(reference: &[u8], read: &[u8], k: usize, w: usize) -> Option<ReadAln> {
    let ref_idx = ref_index(reference, k, w);
    align_read_with_index(reference, &ref_idx, read, k, w)
}

/// Same as [`align_read`] but reuses a prebuilt reference index.
pub fn align_read_with_index(
    reference: &[u8],
    ref_idx: &HashMap<u64, Vec<u32>>,
    read: &[u8],
    k: usize,
    w: usize,
) -> Option<ReadAln> {
    let (oriented, chain) = anchor_chain(ref_idx, read, k, w)?;
    let mut aln = ReadAln {
        matches: Vec::new(),
        dels: Vec::new(),
        inserts: Vec::new(),
    };

    // Walk consecutive anchors, plus short flanks before the first / after the
    // last anchor so contig ends still receive votes.
    let n = chain.len();
    for idx in 0..=n {
        let (r0, q0, r1, q1) = if idx == 0 {
            // Leading flank.
            let (ar, aq) = chain[0];
            let lead = aq.min(ar) as usize;
            if lead == 0 || lead > 2000 {
                continue;
            }
            ((ar as usize - lead), (aq as usize - lead), ar as usize, aq as usize)
        } else if idx == n {
            // Trailing flank.
            let (ar, aq) = chain[n - 1];
            let ref_rem = reference.len().saturating_sub(ar as usize);
            let read_rem = oriented.len().saturating_sub(aq as usize);
            let tail = ref_rem.min(read_rem);
            if tail == 0 || tail > 2000 {
                continue;
            }
            (ar as usize, aq as usize, ar as usize + tail, aq as usize + tail)
        } else {
            let (ar0, aq0) = chain[idx - 1];
            let (ar1, aq1) = chain[idx];
            (ar0 as usize, aq0 as usize, ar1 as usize, aq1 as usize)
        };

        if r1 <= r0 && q1 <= q0 {
            continue;
        }
        let ref_seg = &reference[r0..r1.min(reference.len())];
        let read_seg = &oriented[q0..q1.min(oriented.len())];
        if ref_seg.len() > MAX_SEG || read_seg.len() > MAX_SEG {
            continue;
        }
        let band = (ref_seg.len().abs_diff(read_seg.len())) + 8;
        let al = banded_align(ref_seg, read_seg, band);

        // Replay ops onto absolute reference coordinates.
        let mut ri = r0;
        let mut qi = q0;
        let mut pending: Vec<u8> = Vec::new();
        for op in &al.ops {
            match op {
                Op::Match => {
                    if !pending.is_empty() {
                        aln.inserts.push((ri as u32, std::mem::take(&mut pending)));
                    }
                    if qi < oriented.len() {
                        if let Some(code) = base_to_code(oriented[qi]) {
                            aln.matches.push((ri as u32, code));
                        }
                    }
                    ri += 1;
                    qi += 1;
                }
                Op::Del => {
                    if !pending.is_empty() {
                        aln.inserts.push((ri as u32, std::mem::take(&mut pending)));
                    }
                    aln.dels.push(ri as u32);
                    ri += 1;
                }
                Op::Ins => {
                    if qi < oriented.len() {
                        pending.push(oriented[qi]);
                    }
                    qi += 1;
                }
            }
        }
        if !pending.is_empty() {
            aln.inserts.push((ri as u32, pending));
        }
    }

    if aln.matches.is_empty() {
        None
    } else {
        Some(aln)
    }
}

/// One pileup-and-vote polishing pass over a draft using a set of reads.
fn polish_once(draft: &[u8], members: &[&[u8]], k: usize, w: usize) -> Vec<u8> {
    let len = draft.len();
    if len == 0 {
        return draft.to_vec();
    }
    let ref_idx = ref_index(draft, k, w);
    // Per-column base/deletion tallies: indices 0..=3 bases, 4 = deletion.
    let mut counts = vec![[0u32; 5]; len];
    let mut span = vec![0u32; len];
    // Insertions keyed by the reference column they precede.
    let mut ins: HashMap<usize, HashMap<Vec<u8>, u32>> = HashMap::new();

    for &read in members {
        let aln = match align_read_with_index(draft, &ref_idx, read, k, w) {
            Some(a) => a,
            None => continue,
        };
        for (pos, code) in aln.matches {
            let p = pos as usize;
            if p < len {
                counts[p][code as usize] += 1;
                span[p] += 1;
            }
        }
        for pos in aln.dels {
            let p = pos as usize;
            if p < len {
                counts[p][4] += 1;
                span[p] += 1;
            }
        }
        for (pos, seq) in aln.inserts {
            let p = pos as usize;
            *ins.entry(p).or_default().entry(seq).or_default() += 1;
        }
    }

    let mut out = Vec::with_capacity(len);
    let emit_insertion = |out: &mut Vec<u8>, col: usize, span_here: u32| {
        if let Some(im) = ins.get(&col) {
            if let Some((seq, &cnt)) = im.iter().max_by_key(|(_, c)| **c) {
                if cnt * 2 > span_here {
                    out.extend_from_slice(seq);
                }
            }
        }
    };

    for i in 0..len {
        // Insertion before this column (majority over local coverage).
        emit_insertion(&mut out, i, span[i]);
        let c = counts[i];
        let total: u32 = c.iter().sum();
        if total == 0 {
            // No read covered this column: keep the draft base unchanged.
            out.push(draft[i]);
            continue;
        }
        let mut bi = 0usize;
        let mut bc = c[0];
        for j in 1..5 {
            if c[j] > bc {
                bc = c[j];
                bi = j;
            }
        }
        if bi != 4 {
            out.push(code_to_base(bi as u8));
        }
        // bi == 4 -> deletion wins -> emit nothing for this column.
    }
    // Trailing insertion at the very end.
    let last_span = *span.last().unwrap_or(&0);
    emit_insertion(&mut out, len, last_span);

    if out.is_empty() {
        draft.to_vec()
    } else {
        out
    }
}

/// Polish every contig of an assembly in place for `p.polish_iters` rounds.
pub fn polish(asm: &mut Assembly, reads: &[Record], p: &Params) {
    if p.polish_iters == 0 {
        return;
    }
    for c in asm.contigs.iter_mut() {
        let members: Vec<&[u8]> = c
            .reads
            .iter()
            .map(|&r| reads[r as usize].seq.as_slice())
            .collect();
        if members.len() < 2 {
            continue; // nothing to vote against
        }
        let mut seq = c.seq.clone();
        for _ in 0..p.polish_iters {
            let next = polish_once(&seq, &members, p.k, p.w);
            let changed = next != seq;
            seq = next;
            if !changed {
                break;
            }
        }
        c.seq = seq;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn polish_fixes_substitutions() {
        // Non-repetitive truth (so unique-minimizer anchoring has anchors).
        let mut rng = 0x1234_5678_9abc_def0u64;
        let mut base = || {
            rng ^= rng << 13;
            rng ^= rng >> 7;
            rng ^= rng << 17;
            match rng & 3 {
                0 => b'A',
                1 => b'C',
                2 => b'G',
                _ => b'T',
            }
        };
        let truth: Vec<u8> = (0..400).map(|_| base()).collect();
        // Draft with several interior errors (away from the ends).
        let mut draft = truth.clone();
        for &pos in &[50usize, 120, 200, 305] {
            draft[pos] = if draft[pos] == b'A' { b'C' } else { b'A' };
        }
        let members: Vec<&[u8]> = vec![&truth, &truth, &truth, &truth, &truth];
        let out = polish_once(&draft, &members, 15, 5);
        assert_eq!(out, truth, "majority vote should restore the truth");
    }
}
