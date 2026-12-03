//! Read bridging between contig ends: gap closing and circularization.
//!
//! The string graph breaks where too few reads span a repeat (e.g. a 5 kb rRNA
//! operon at low depth). The reads that *do* span it are still in the input:
//! a read that aligns up to the end of one contig and then continues into the
//! end of another is direct physical evidence that the two ends are adjacent.
//! Every contig end is indexed (oriented outward), each read is anchored on the
//! ends, and two ends are joined when at least [`MIN_SUPPORT`] reads with
//! consistent gap lengths bridge them and each end is the other's best-supported
//! partner. The gap is filled with the sequence of the median bridging read
//! (polishing corrects it afterwards). A contig whose own two ends are bridged
//! is closed into a circle.

use crate::config::Params;
use crate::consensus::ContigIndex;
use crate::graph::{Assembly, Contig};
use crate::minimizer::sketch;
use crate::overlap::chain_anchors;
use crate::seq::{revcomp, Record};
use rayon::prelude::*;
use std::collections::HashMap;

/// Length of contig end indexed for bridging.
const END_LEN: usize = 30_000;
/// Reads required to accept a join.
const MIN_SUPPORT: usize = 2;
/// Largest overlap between two contig ends that a join may resolve.
const MAX_OVERLAP: i64 = 20_000;
/// Unique sequence (bp) a bridging read must align into on each contig,
/// beyond any stretch the two ends share.
const MIN_UNIQUE: i64 = 1000;

/// A read that reaches a contig end and continues past it.
#[derive(Clone, Copy, Debug)]
struct EndHit {
    /// End id: `2*contig` = head (left end), `2*contig+1` = tail (right end).
    end: u32,
    /// Read-forward coordinate of the contig terminus (a boundary).
    term: i64,
    /// `+1`: read continues past the terminus toward higher coordinates.
    dir: i8,
    /// How far into the contig (from its terminus) the read's alignment reaches.
    depth_in: i64,
    anchors: u32,
}

/// One bridging read observation between two ends, oriented `from -> to`
/// (the read covers `from` on `[.., t1)` and `to` on `[t2, ..)`).
#[derive(Clone, Copy, Debug)]
struct Obs {
    from: u32,
    to: u32,
    read: u32,
    t1: i64,
    t2: i64,
}

/// Sequence to place after leaving an end, plus bases to trim from the next
/// contig (negative gap = the ends overlap).
#[derive(Clone, Debug)]
struct Join {
    to: u32,
    seq: Vec<u8>,
    trim: usize,
}

fn end_hits(
    read: &[u8],
    idx: &ContigIndex,
    end_seqs: &[Vec<u8>],
    end_ids: &[u32],
    p: &Params,
) -> Vec<EndHit> {
    let (k, w) = (p.polish_k, p.polish_w);
    let sk = sketch(read, k, w);
    let rl = read.len() as i64;
    let mut hits: Vec<(u64, i64, u32, u32)> = Vec::new();
    for m in &sk {
        let occ = idx.get(m.hash);
        if occ.is_empty() || occ.len() > 8 {
            continue;
        }
        for &e in occ {
            let si = (e >> 32) as u32;
            let epos = ((e >> 1) & 0x7fff_ffff) as i64;
            let rev = m.strand != (e & 1 == 1);
            let rpos = if rev {
                rl - m.pos as i64 - k as i64
            } else {
                m.pos as i64
            };
            if rpos < 0 {
                continue;
            }
            hits.push((((si as u64) << 1) | rev as u64, epos - rpos, rpos as u32, epos as u32));
        }
    }
    hits.sort_unstable();
    let eps = p.diag_eps as i64;
    let mut best: HashMap<u32, EndHit> = HashMap::new();
    let mut g = 0usize;
    while g < hits.len() {
        let mut ge = g + 1;
        while ge < hits.len() && hits[ge].0 == hits[g].0 {
            ge += 1;
        }
        let key = hits[g].0;
        let si = (key >> 1) as usize;
        let rev = key & 1 == 1;
        let pairs: Vec<(u32, u32)> = hits[g..ge].iter().map(|h| (h.2, h.3)).collect();
        let mut pairs = pairs;
        pairs.sort_unstable();
        pairs.dedup();
        let chain = chain_anchors(&pairs, eps, 3000);
        g = ge;
        if chain.len() < 8 {
            continue;
        }
        let e_len = end_seqs[si].len() as i64;
        let (r_last, e_last) = *chain.last().unwrap();
        let depth_in = e_len - chain[0].1 as i64;
        // The alignment must run (nearly) to the contig terminus...
        if e_len - (e_last as i64 + k as i64) > 1500 {
            continue;
        }
        // ...and the read must continue past it.
        let tr = r_last as i64 + (e_len - e_last as i64);
        if tr >= rl - 50 {
            continue;
        }
        let (term, dir) = if !rev { (tr, 1i8) } else { (rl - tr, -1i8) };
        let h = EndHit {
            end: end_ids[si],
            term,
            dir,
            depth_in,
            anchors: chain.len() as u32,
        };
        let slot = best.entry(h.end).or_insert(h);
        if h.anchors > slot.anchors {
            *slot = h;
        }
    }
    best.into_values().collect()
}

/// Join contigs whose ends are bridged by reads. Returns the number of joins.
pub fn bridge_contigs(asm: &mut Assembly, reads: &[Record], p: &Params) -> usize {
    let n = asm.contigs.len();
    let lin: Vec<usize> = (0..n).filter(|&i| !asm.contigs[i].circular).collect();
    if lin.is_empty() {
        return 0;
    }
    // Contig ends oriented outward (terminus = last base of the end sequence).
    let mut end_seqs: Vec<Vec<u8>> = Vec::new();
    let mut end_ids: Vec<u32> = Vec::new();
    for &ci in &lin {
        let s = &asm.contigs[ci].seq;
        let e = s.len().min(END_LEN);
        end_seqs.push(revcomp(&s[..e]));
        end_ids.push((2 * ci) as u32);
        end_seqs.push(s[s.len() - e..].to_vec());
        end_ids.push((2 * ci + 1) as u32);
    }
    let refs: Vec<&[u8]> = end_seqs.iter().map(|s| s.as_slice()).collect();
    let idx = ContigIndex::build(&refs, p.polish_k, p.polish_w);

    let clen: Vec<i64> = asm.contigs.iter().map(|c| c.seq.len() as i64).collect();
    // Bridging observations from every read.
    let obs: Vec<Obs> = reads
        .par_iter()
        .enumerate()
        .flat_map_iter(|(ri, r)| {
            let hits = end_hits(&r.seq, &idx, &end_seqs, &end_ids, p);
            let mut out = Vec::new();
            for a in &hits {
                for b in &hits {
                    if a.end == b.end || a.dir != 1 || b.dir != -1 {
                        continue;
                    }
                    // Overlapping ends are allowed, but a read that merely
                    // contains a short contig (overlap = whole contig) is not
                    // evidence of adjacency.
                    let ovl = a.term - b.term;
                    let shorter = clen[(a.end / 2) as usize].min(clen[(b.end / 2) as usize]);
                    if ovl > MAX_OVERLAP || ovl * 2 >= shorter {
                        continue;
                    }
                    // The read must align past the shared stretch into unique
                    // sequence of *both* contigs; a read that only matches a
                    // repeat at the two ends (e.g. two rRNA copies) is not a
                    // bridge.
                    let need = ovl.max(0) + MIN_UNIQUE;
                    if a.depth_in < need || b.depth_in < need {
                        continue;
                    }
                    out.push(Obs {
                        from: a.end,
                        to: b.end,
                        read: ri as u32,
                        t1: a.term,
                        t2: b.term,
                    });
                }
            }
            out
        })
        .collect();
    if obs.is_empty() {
        return 0;
    }

    // Group by unordered end pair.
    let mut by_pair: HashMap<(u32, u32), Vec<Obs>> = HashMap::new();
    for o in obs {
        let key = (o.from.min(o.to), o.from.max(o.to));
        by_pair.entry(key).or_default().push(o);
    }
    // Keep only gap-consistent support.
    let mut support: HashMap<(u32, u32), (usize, Obs)> = HashMap::new();
    for (key, mut v) in by_pair {
        v.sort_by_key(|o| o.t2 - o.t1);
        let med = v[v.len() / 2];
        let mg = med.t2 - med.t1;
        let tol = (mg.abs() / 10).max(500);
        let n_ok = v.iter().filter(|o| ((o.t2 - o.t1) - mg).abs() <= tol).count();
        if n_ok >= MIN_SUPPORT {
            support.insert(key, (n_ok, med));
        }
    }
    // Mutual-best partner per end.
    let n_ends = 2 * n;
    let mut best: Vec<Option<(u32, usize)>> = vec![None; n_ends];
    for (&(a, b), &(cnt, _)) in &support {
        for (x, y) in [(a, b), (b, a)] {
            let slot = &mut best[x as usize];
            if slot.map_or(true, |(_, c)| cnt > c) {
                *slot = Some((y, cnt));
            }
        }
    }
    let mut joins: Vec<Option<Join>> = vec![None; n_ends];
    for (&(a, b), &(_, o)) in &support {
        let mutual = best[a as usize].map(|x| x.0) == Some(b) && best[b as usize].map(|x| x.0) == Some(a);
        if !mutual {
            continue;
        }
        let read = &reads[o.read as usize].seq;
        let (gap_seq, trim) = if o.t2 >= o.t1 {
            (read[o.t1 as usize..o.t2 as usize].to_vec(), 0usize)
        } else {
            (Vec::new(), (o.t1 - o.t2) as usize)
        };
        // Leaving `from` the read is read forward; leaving `to`, reverse-complemented.
        joins[o.from as usize] = Some(Join {
            to: o.to,
            seq: gap_seq.clone(),
            trim,
        });
        joins[o.to as usize] = Some(Join {
            to: o.from,
            seq: revcomp(&gap_seq),
            trim,
        });
    }
    if joins.iter().all(|j| j.is_none()) {
        return 0;
    }

    // Walk chains of oriented contigs. Left end of (c, fwd) is the head if fwd;
    // right end is the tail if fwd.
    let oriented = |c: usize, fwd: bool| -> Vec<u8> {
        if fwd {
            asm.contigs[c].seq.clone()
        } else {
            revcomp(&asm.contigs[c].seq)
        }
    };
    let left_end = |c: usize, fwd: bool| -> usize { if fwd { 2 * c } else { 2 * c + 1 } };
    let right_end = |c: usize, fwd: bool| -> usize { if fwd { 2 * c + 1 } else { 2 * c } };
    let mut used = vec![false; n];
    let mut out: Vec<Contig> = Vec::new();
    let mut n_joins = 0usize;
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| asm.contigs[b].seq.len().cmp(&asm.contigs[a].seq.len()));
    for &c in &order {
        if used[c] {
            continue;
        }
        if asm.contigs[c].circular {
            used[c] = true;
            out.push(asm.contigs[c].clone());
            continue;
        }
        // Find the chain start by walking left.
        let (mut cur, mut fwd) = (c, true);
        let mut cyclic = false;
        for _ in 0..n {
            let le = left_end(cur, fwd);
            let j = match &joins[le] {
                Some(j) => j,
                None => break,
            };
            let pc = (j.to / 2) as usize;
            let pf = j.to % 2 == 1; // j.to is the right end of the previous contig
            if used[pc] || asm.contigs[pc].circular {
                break;
            }
            if (pc, pf) == (c, true) {
                cyclic = true;
                break;
            }
            if pc == c {
                break; // hairpin
            }
            cur = pc;
            fwd = pf;
        }
        let start = if cyclic { (c, true) } else { (cur, fwd) };
        let mut seq = oriented(start.0, start.1);
        let mut members = asm.contigs[start.0].reads.clone();
        let mut path = asm.contigs[start.0].path.clone();
        used[start.0] = true;
        let (mut x, mut xf) = start;
        let mut circular = false;
        let mut front_trim = 0usize;
        for _ in 0..n {
            let j = match &joins[right_end(x, xf)] {
                Some(j) => j,
                None => break,
            };
            let nc = (j.to / 2) as usize;
            let nf = j.to % 2 == 0; // j.to is the left end of the next contig
            if (nc, nf) == start {
                seq.extend_from_slice(&j.seq);
                front_trim = j.trim;
                circular = true;
                n_joins += 1;
                break;
            }
            if used[nc] || asm.contigs[nc].circular {
                break;
            }
            let nseq = oriented(nc, nf);
            if j.trim >= nseq.len() {
                break;
            }
            seq.extend_from_slice(&j.seq);
            seq.extend_from_slice(&nseq[j.trim..]);
            members.extend_from_slice(&asm.contigs[nc].reads);
            path.extend_from_slice(&asm.contigs[nc].path);
            used[nc] = true;
            n_joins += 1;
            x = nc;
            xf = nf;
        }
        if circular && front_trim > 0 && front_trim < seq.len() {
            seq.drain(..front_trim);
        }
        out.push(Contig {
            name: String::new(),
            seq,
            reads: members,
            circular,
            coverage: 0.0,
            multiplicity: 1,
            is_repeat: false,
            path,
        });
    }
    if n_joins > 0 {
        out.sort_by(|a, b| b.seq.len().cmp(&a.seq.len()));
        for (i, c) in out.iter_mut().enumerate() {
            c.name = format!("contig_{}", i + 1);
        }
        asm.contigs = out;
        asm.links.clear(); // read-graph links no longer describe the joined contigs
    }
    n_joins
}
