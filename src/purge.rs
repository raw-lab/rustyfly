//! Duplicate-contig (haplotig) purging for single-genome assemblies.
//!
//! In a diploid or polyploid genome, regions where the haplotypes differ by
//! more than the bubble popper resolves (structural variants, divergent
//! haplotype blocks) are assembled twice: once in the main contigs and once
//! as a separate contig at about half the depth. Such a contig is almost
//! entirely contained, colinearly, in a longer contig. It is moved to
//! `haplotigs.fasta` so the primary assembly is one copy of the genome.
//! Collapsed repeats (above-average depth) and circular elements are kept,
//! and nothing is purged in metagenomic / metatranscriptomic mode or with
//! `--keep-haplotypes`, where alternative sequences are the point.

use crate::config::Params;
use crate::consensus::contig_index;
use crate::graph::Assembly;
use crate::minimizer::sketch;
use crate::overlap::chain_anchors;
use rayon::prelude::*;

/// Fraction of a contig's length that must align to a longer contig.
const MIN_CONTAINED: f64 = 0.80;

/// Move duplicated contigs from `asm.contigs` to `asm.alt`; returns how many.
pub fn purge_duplicates(asm: &mut Assembly, p: &Params) -> usize {
    if p.meta || p.rna || p.keep_haplotypes || asm.contigs.len() < 2 {
        return 0;
    }
    let k = 19usize;
    let w = crate::bridge::index_w(asm, 10, p);
    // Length-weighted median depth: the single-copy baseline.
    let mut d: Vec<(f64, usize)> = asm
        .contigs
        .iter()
        .map(|c| (c.coverage, c.seq.len()))
        .collect();
    d.sort_by(|a, b| a.0.total_cmp(&b.0));
    let tot: usize = d.iter().map(|x| x.1).sum();
    let (mut acc, mut med) = (0usize, 0.0f64);
    for &(c, l) in &d {
        acc += l;
        if acc * 2 >= tot {
            med = c;
            break;
        }
    }
    if med <= 0.0 {
        return 0;
    }
    let refs: Vec<&[u8]> = asm.contigs.iter().map(|c| c.seq.as_slice()).collect();
    let lens: Vec<usize> = refs.iter().map(|s| s.len()).collect();
    let idx = contig_index(&refs, k, w);
    let dup: Vec<bool> = (0..asm.contigs.len())
        .into_par_iter()
        .map(|ci| {
            let c = &asm.contigs[ci];
            let l = c.seq.len();
            if c.circular || l < 1000 || c.coverage > 1.25 * med {
                return false;
            }
            let sk = sketch(&c.seq, k, w);
            let mut hits: Vec<(u64, u32, u32)> = Vec::new();
            for m in &sk {
                let occ = idx.get(m.hash);
                if occ.len() > 16 {
                    continue;
                }
                for e in occ.iter() {
                    let o = (e >> 32) as usize;
                    if o == ci || lens[o] < l || (lens[o] == l && o > ci) {
                        continue;
                    }
                    let tpos = ((e >> 1) & 0x7fff_ffff) as u32;
                    let rev = m.strand != (e & 1 == 1);
                    let t = if rev {
                        (lens[o] as u32).saturating_sub(tpos + k as u32)
                    } else {
                        tpos
                    };
                    hits.push((((o as u64) << 1) | rev as u64, m.pos, t));
                }
            }
            hits.sort_unstable();
            let mut best = 0u32;
            let mut pairs: Vec<(u32, u32)> = Vec::new();
            let mut i = 0usize;
            while i < hits.len() {
                let mut j = i + 1;
                while j < hits.len() && hits[j].0 == hits[i].0 {
                    j += 1;
                }
                pairs.clear();
                pairs.extend(hits[i..j].iter().map(|h| (h.1, h.2)));
                // Haplotypes differ by structural variants (kilobase
                // indels), so the chain may jump the diagonal by that much.
                let ch = chain_anchors(&pairs, 20_000, 30_000);
                if ch.len() >= 10 {
                    best = best.max(ch.last().unwrap().0 + k as u32 - ch[0].0);
                }
                i = j;
            }
            let frac = best as f64 / l as f64;
            // Half-depth and contained: an alternative haplotype. Full depth
            // and contained end to end: a redundant copy.
            (frac >= MIN_CONTAINED && c.coverage <= 0.75 * med) || frac >= 0.98
        })
        .collect();
    let n = dup.iter().filter(|&&x| x).count();
    if n == 0 {
        return 0;
    }
    let drop: std::collections::HashSet<String> = asm
        .contigs
        .iter()
        .zip(&dup)
        .filter(|(_, &d)| d)
        .map(|(c, _)| c.name.clone())
        .collect();
    for (c, &d) in asm.contigs.iter().zip(&dup) {
        if d {
            asm.alt.push(c.clone());
        }
    }
    crate::meta::retain_contigs(asm, |c| !drop.contains(&c.name));
    for (i, c) in asm.alt.iter_mut().enumerate() {
        c.name = format!("haplotig_{}", i + 1);
    }
    n
}

/// Minimizer k / w for comparing transcript contigs (raw reads among them).
const TX_K: usize = 15;
const TX_W: usize = 5;

/// Does `sk` (of a sequence of length `len`) align to itself at an offset
/// over >= 30 % of its length — two copies of one transcript in one read
/// (a cDNA concatemer, direct or inverted)?
fn self_duplicated(sk: &[crate::minimizer::Minimizer], len: usize) -> bool {
    let k = TX_K as u32;
    let mut at: std::collections::HashMap<u64, Vec<(u32, bool)>> = std::collections::HashMap::new();
    for m in sk {
        at.entry(m.hash).or_default().push((m.pos, m.strand));
    }
    let mut direct: Vec<(u32, u32)> = Vec::new();
    let mut inverted: Vec<(u32, u32)> = Vec::new();
    for v in at.values() {
        if v.len() > 8 {
            continue; // low complexity (poly-A, microsatellite)
        }
        for i in 0..v.len() {
            for j in i + 1..v.len() {
                let (a, b) = (v[i], v[j]);
                if a.1 == b.1 {
                    if b.0 >= a.0 + 50 {
                        direct.push((a.0, b.0));
                    }
                } else {
                    inverted.push((a.0, (len as u32).saturating_sub(b.0 + k)));
                }
            }
        }
    }
    let need = (len as f64 * 0.3) as u32;
    [direct, inverted].iter().any(|pairs| {
        if pairs.len() < 10 {
            return false;
        }
        let ch = chain_anchors(pairs, 50, 500);
        ch.len() >= 10 && ch.last().unwrap().0 - ch[0].0 >= need
    })
}

/// Transcript mode: collapse copies of one transcript into one contig.
///
/// Reads of a very highly expressed transcript share mostly over-frequent
/// minimizers and can stay unconnected in the overlap graph, so each would
/// be output as its own contig (a thousand copies of one transcript).
/// Before polishing, a contig that aligns over >= 90 % of its length,
/// colinearly and without an exon-sized gap, to a longer kept contig is
/// dropped; its reads then polish the kept copy. Isoforms (an exon skipped
/// or added, other ends) do not align that way and are kept. Reads holding
/// two copies of a transcript (cDNA concatemers) are only kept if no other
/// contig covers them. Returns the number of contigs dropped.
pub fn collapse_transcript_copies(asm: &mut Assembly) -> usize {
    let n = asm.contigs.len();
    if n < 2 {
        return 0;
    }
    let k = TX_K as u32;
    let lens: Vec<usize> = asm.contigs.iter().map(|c| c.seq.len()).collect();
    let sks: Vec<Vec<crate::minimizer::Minimizer>> = asm
        .contigs
        .par_iter()
        .map(|c| sketch(&c.seq, TX_K, TX_W))
        .collect();
    let dup: Vec<bool> = (0..n)
        .into_par_iter()
        .map(|i| self_duplicated(&sks[i], lens[i]))
        .collect();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| (dup[i], std::cmp::Reverse(lens[i]), i));
    // Minimizers of the kept contigs: hash -> (contig, pos, strand).
    let mut kept: std::collections::HashMap<u64, Vec<(u32, u32, bool)>> =
        std::collections::HashMap::new();
    let mut drop = vec![false; n];
    let mut hits: Vec<(u64, u32, u32)> = Vec::new();
    let mut pairs: Vec<(u32, u32)> = Vec::new();
    for &i in &order {
        let len = lens[i] as u32;
        hits.clear();
        for m in &sks[i] {
            if let Some(v) = kept.get(&m.hash) {
                if v.len() > 64 {
                    continue;
                }
                for &(c, tpos, ts) in v {
                    let rev = m.strand != ts;
                    let y = if rev {
                        (lens[c as usize] as u32).saturating_sub(tpos + k)
                    } else {
                        tpos
                    };
                    hits.push((((c as u64) << 1) | rev as u64, m.pos, y));
                }
            }
        }
        hits.sort_unstable();
        let mut covered = false;
        // Stretches of a concatemer covered by kept contigs.
        let mut spans: Vec<(u32, u32)> = Vec::new();
        let mut a = 0;
        while a < hits.len() && !covered {
            let mut b = a + 1;
            while b < hits.len() && hits[b].0 == hits[a].0 {
                b += 1;
            }
            pairs.clear();
            pairs.extend(hits[a..b].iter().map(|h| (h.1, h.2)));
            a = b;
            // Small indels (read errors) only: an exon-sized jump ends the
            // chain. A concatemer aligns once per copy.
            for _ in 0..if dup[i] { 4 } else { 1 } {
                if pairs.len() < 5 {
                    break;
                }
                let ch = chain_anchors(&pairs, 50, 500);
                if ch.len() < 5 {
                    break;
                }
                let (x0, x1) = (ch[0].0, ch.last().unwrap().0 + k);
                if (x1 - x0) as f64 >= 0.9 * len as f64 {
                    covered = true;
                    break;
                }
                spans.push((x0, x1));
                pairs.retain(|q| q.0 < x0 || q.0 >= x1);
            }
        }
        if dup[i] && !covered && !spans.is_empty() {
            spans.sort_unstable();
            let (mut tot, mut end) = (0u32, 0u32);
            for &(x0, x1) in &spans {
                let s0 = x0.max(end);
                if x1 > s0 {
                    tot += x1 - s0;
                }
                end = end.max(x1);
            }
            covered = tot as f64 >= 0.8 * len as f64;
        }
        if covered {
            drop[i] = true;
            continue;
        }
        for m in &sks[i] {
            kept.entry(m.hash)
                .or_default()
                .push((i as u32, m.pos, m.strand));
        }
    }
    let n_drop = drop.iter().filter(|&&d| d).count();
    if n_drop == 0 {
        return 0;
    }
    let names: std::collections::HashSet<String> = (0..n)
        .filter(|&i| drop[i])
        .map(|i| asm.contigs[i].name.clone())
        .collect();
    crate::meta::retain_contigs(asm, |c| !names.contains(&c.name));
    n_drop
}

/// Longest circle that reads can run around more than once.
const MAX_TURN: usize = 100_000;

/// If `seq` is a circular molecule read around more than once — its end
/// repeats its start at an offset `d` (one turn), directly and over the
/// whole overlap — the `(start, d)` of one exact turn.
fn self_period(seq: &[u8]) -> Option<(usize, usize)> {
    const K: usize = 15;
    let len = seq.len();
    let sk = sketch(seq, K, 10);
    if sk.len() < 50 {
        return None;
    }
    let mut at: std::collections::HashMap<u64, Vec<(u32, bool)>> = std::collections::HashMap::new();
    for m in &sk {
        at.entry(m.hash).or_default().push((m.pos, m.strand));
    }
    let mut diffs: Vec<u32> = Vec::new();
    for v in at.values() {
        if v.len() > 16 {
            continue;
        }
        for w in v.windows(2) {
            if w[0].1 == w[1].1 && w[1].0 > w[0].0 {
                diffs.push(w[1].0 - w[0].0);
            }
        }
    }
    if diffs.len() < 20 {
        return None;
    }
    diffs.sort_unstable();
    // Densest offset window of +-0.5%.
    let (mut best, mut best_d, mut lo) = (0usize, 0u32, 0usize);
    for hi in 0..diffs.len() {
        while (diffs[hi] - diffs[lo]) as f64 > 0.01 * diffs[hi] as f64 {
            lo += 1;
        }
        if hi + 1 - lo > best {
            best = hi + 1 - lo;
            best_d = diffs[(lo + hi) / 2];
        }
    }
    let d = best_d as usize;
    if !(1000..=MAX_TURN).contains(&d) || len < d + 300 || (best as f64) < 0.6 * diffs.len() as f64
    {
        return None;
    }
    // The start [0, len - d) must recur at +d: an interior repeat covers
    // only part of it. Pairs (p, p') of one turn, with exact k-mer matches.
    let tol = (d / 200).max(20) as i64;
    let mut pairs: Vec<(u32, u32)> = Vec::new();
    let mut n_pre = 0usize;
    for m in &sk {
        if m.pos as usize + d >= len {
            break;
        }
        n_pre += 1;
        if let Some(v) = at.get(&m.hash) {
            if let Some(&(p2, _)) = v.iter().find(|&&(p2, st)| {
                st == m.strand && ((p2 as i64 - m.pos as i64) - d as i64).abs() <= tol
            }) {
                pairs.push((m.pos, p2));
            }
        }
    }
    if n_pre < 20 || (pairs.len() as f64) < 0.6 * n_pre as f64 {
        return None;
    }
    // Turns of one molecule are identical after polishing — except near the
    // contig ends, polished from fewer reads; copies of a repeat
    // (segmental duplication) differ throughout. Judge the middle 5 kb.
    let mid = ((len - d) / 2) as i64;
    let (w0, w1) = (mid - 2500, mid + 2500);
    let n_mid = sk
        .iter()
        .filter(|m| (m.pos as usize) + d < len && (w0..w1).contains(&(m.pos as i64)))
        .count();
    let p_mid = pairs
        .iter()
        .filter(|p| (w0..w1).contains(&(p.0 as i64)))
        .count();
    if n_mid < 10 || (p_mid as f64) < 0.9 * n_mid as f64 {
        return None;
    }
    // Cut one turn at the pair nearest the middle of the repeated start.
    let &(a, b) = pairs.iter().min_by_key(|p| (p.0 as i64 - mid).abs())?;
    Some((a as usize, (b - a) as usize))
}

/// Circular molecules read around more than once by reads longer than
/// themselves (organelles, plasmids, phages at high depth) can come out as
/// linear contigs one or more turns long, often as several copies. A contig
/// whose turns (at most [`MAX_TURN`]) are identical is cut to one exact turn
/// and marked circular when it is deep (>= 3x the median depth) or when the
/// same molecule came out more than once — a nuclear contig starting and
/// ending in copies of a duplication is neither, and its copies differ.
/// Circular copies of one molecule are then merged (the deepest kept,
/// coverage summed), and linear contigs made mostly (>= 80 %) of a small circle's k-mers
/// (its fragments, up to four turns) are absorbed into it. Returns
/// (circularized, merged or absorbed).
pub fn finish_circular_molecules(asm: &mut Assembly) -> (usize, usize) {
    use std::collections::HashSet;
    // Length-weighted median depth of contigs longer than any turn: the bulk
    // of the genome(s); none in an organelle- or plasmid-only sample.
    let mut d: Vec<(f64, usize)> = asm
        .contigs
        .iter()
        .filter(|c| c.seq.len() > MAX_TURN)
        .map(|c| (c.coverage, c.seq.len()))
        .collect();
    d.sort_by(|a, b| a.0.total_cmp(&b.0));
    let tot: usize = d.iter().map(|x| x.1).sum();
    let (mut acc, mut med) = (0usize, 0.0f64);
    for &(c, l) in &d {
        acc += l;
        if acc * 2 >= tot {
            med = c;
            break;
        }
    }
    let kset =
        |seq: &[u8]| -> HashSet<u64> { sketch(seq, 15, 10).into_iter().map(|m| m.hash).collect() };
    let shares = |a: &HashSet<u64>, b: &HashSet<u64>, f: f64| -> bool {
        a.iter().filter(|h| b.contains(h)).count() as f64 >= f * a.len().max(1) as f64
    };
    let turns: Vec<Option<(usize, usize)>> = asm
        .contigs
        .par_iter()
        .map(|c| {
            if c.circular || c.seq.len() < 1300 {
                None
            } else {
                self_period(&c.seq)
            }
        })
        .collect();
    let cand: Vec<usize> = (0..asm.contigs.len())
        .filter(|&i| turns[i].is_some())
        .collect();
    let cand_sets: Vec<HashSet<u64>> = cand
        .par_iter()
        .map(|&i| {
            let (a, t) = turns[i].unwrap();
            kset(&asm.contigs[i].seq[a..a + t])
        })
        .collect();
    let mut n_circ = 0usize;
    for (x, &i) in cand.iter().enumerate() {
        let (a, t) = turns[i].unwrap();
        let deep = asm.contigs[i].coverage >= 3.0 * med;
        let repeated = cand.iter().enumerate().any(|(y, &j)| {
            let tj = turns[j].unwrap().1 as f64;
            y != x
                && (t as f64 - tj).abs() <= 0.03 * tj.max(t as f64)
                && shares(&cand_sets[x], &cand_sets[y], 0.8)
        });
        if !(deep || repeated) {
            continue;
        }
        let c = &mut asm.contigs[i];
        // The reads spread over all turns now cover one.
        c.coverage *= c.seq.len() as f64 / t as f64;
        c.seq = c.seq[a..a + t].to_vec();
        c.circular = true;
        n_circ += 1;
    }
    // Copies of one circle: similar length, nearly all minimizers shared.
    let circ: Vec<usize> = (0..asm.contigs.len())
        .filter(|&i| asm.contigs[i].circular && asm.contigs[i].seq.len() <= MAX_TURN)
        .collect();
    if circ.is_empty() {
        return (n_circ, 0);
    }
    let sets: Vec<HashSet<u64>> = circ
        .par_iter()
        .map(|&i| kset(&asm.contigs[i].seq))
        .collect();
    let mut order: Vec<usize> = (0..circ.len()).collect();
    order.sort_by(|&a, &b| {
        let (ca, cb) = (&asm.contigs[circ[a]], &asm.contigs[circ[b]]);
        cb.coverage
            .total_cmp(&ca.coverage)
            .then(cb.seq.len().cmp(&ca.seq.len()))
            .then(a.cmp(&b))
    });
    let mut keep: Vec<usize> = Vec::new();
    // (contig index, kept circle index into `circ`, coverage to add)
    let mut absorbed: Vec<(usize, usize, f64)> = Vec::new();
    for &x in &order {
        let lx = asm.contigs[circ[x]].seq.len() as f64;
        let into = keep.iter().copied().find(|&y| {
            let ly = asm.contigs[circ[y]].seq.len() as f64;
            (lx - ly).abs() <= 0.03 * lx.max(ly) && shares(&sets[x], &sets[y], 0.8)
        });
        match into {
            Some(y) => absorbed.push((circ[x], y, asm.contigs[circ[x]].coverage)),
            None => keep.push(x),
        }
    }
    // Linear fragments of a kept circle (up to four turns long): made of its
    // minimizers, or holding all of the circle and mostly made of it (a
    // read-around copy several turns long whose turns, polished from a
    // fraction of the reads, still differ in places).
    let lin: Vec<usize> = (0..asm.contigs.len())
        .filter(|&i| !asm.contigs[i].circular && asm.contigs[i].seq.len() <= 4 * MAX_TURN)
        .collect();
    let frag: Vec<Option<(usize, usize, f64)>> = lin
        .par_iter()
        .map(|&i| {
            let c = &asm.contigs[i];
            let set = kset(&c.seq);
            keep.iter().copied().find_map(|y| {
                let ly = asm.contigs[circ[y]].seq.len();
                let part = shares(&set, &sets[y], 0.8)
                    || (c.seq.len() >= ly
                        && shares(&sets[y], &set, 0.95)
                        && shares(&set, &sets[y], 0.6));
                (c.seq.len() <= 4 * ly && part)
                    .then(|| (i, y, c.coverage * c.seq.len() as f64 / ly as f64))
            })
        })
        .collect();
    absorbed.extend(frag.into_iter().flatten());
    if absorbed.is_empty() {
        return (n_circ, 0);
    }
    let mut drop = HashSet::new();
    for &(i, y, add) in &absorbed {
        asm.contigs[circ[y]].coverage += add;
        drop.insert(asm.contigs[i].name.clone());
    }
    let n = absorbed.len();
    crate::meta::retain_contigs(asm, |c| !drop.contains(&c.name));
    (n_circ, n)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Contig;

    fn rand_seq(n: usize, mut s: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                b"ACGT"[(s % 4) as usize]
            })
            .collect()
    }

    /// A read of `t`: ~3% substitutions and single-base indels.
    fn noisy(t: &[u8], mut s: u64) -> Vec<u8> {
        let mut out = Vec::with_capacity(t.len());
        for &b in t {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            match s % 100 {
                0 => {}
                1 => {
                    out.push(b);
                    out.push(b"ACGT"[(s >> 8) as usize % 4]);
                }
                2 => out.push(if b == b'A' { b'C' } else { b'A' }),
                _ => out.push(b),
            }
        }
        out
    }

    fn contig(name: &str, seq: Vec<u8>) -> Contig {
        Contig {
            name: name.to_string(),
            seq,
            reads: Vec::new(),
            circular: false,
            coverage: 0.0,
            multiplicity: 1,
            is_repeat: false,
            path: Vec::new(),
        }
    }

    #[test]
    fn collapses_copies_keeps_isoforms() {
        let (e1, e2, e3) = (rand_seq(600, 1), rand_seq(250, 2), rand_seq(700, 3));
        let full: Vec<u8> = [e1.clone(), e2.clone(), e3.clone()].concat();
        let skip: Vec<u8> = [e1.clone(), e3.clone()].concat();
        let mut contigs = vec![contig("full", noisy(&full, 10))];
        for i in 0..20u64 {
            // Full-length and 5'-truncated copies, both strands.
            let mut r = noisy(&full[(i as usize * 30) % 400..], 100 + i);
            if i % 2 == 1 {
                r = crate::seq::revcomp(&r);
            }
            contigs.push(contig(&format!("copy{i}"), r));
        }
        contigs.push(contig("skip", noisy(&skip, 7)));
        let mut cat = noisy(&full, 8);
        cat.extend(noisy(&full, 9));
        contigs.push(contig("concatemer", cat));
        let mut asm = Assembly {
            contigs,
            links: Vec::new(),
            alt: Vec::new(),
        };
        let dropped = collapse_transcript_copies(&mut asm);
        assert_eq!(
            dropped,
            21,
            "kept: {:?}",
            asm.contigs.iter().map(|c| c.seq.len()).collect::<Vec<_>>()
        );
        let mut lens: Vec<usize> = asm.contigs.iter().map(|c| c.seq.len()).collect();
        lens.sort_unstable();
        // The exon-skipping isoform and one full-length copy remain.
        assert_eq!(lens.len(), 2);
        assert!(lens[0] < 1400 && lens[1] > 1500 && lens[1] < 1700);
    }

    #[test]
    fn duplication_at_both_ends_is_not_a_circle() {
        // 300 kb linear contig starting and ending in copies of a 30 kb
        // duplication that differ by 1%, at high depth: not circularized.
        let r = rand_seq(30_000, 51);
        let mut r2 = r.clone();
        for i in (50..r2.len()).step_by(100) {
            r2[i] = if r2[i] == b'A' { b'C' } else { b'A' };
        }
        let mut s: Vec<u8> = r.clone();
        s.extend_from_slice(&rand_seq(240_000, 52));
        s.extend_from_slice(&r2);
        let mut asm = Assembly {
            contigs: vec![contig("x", s), contig("bulk", rand_seq(400_000, 53))],
            links: Vec::new(),
            alt: Vec::new(),
        };
        asm.contigs[0].coverage = 200.0;
        asm.contigs[1].coverage = 20.0;
        assert_eq!(finish_circular_molecules(&mut asm), (0, 0));
        assert!(!asm.contigs[0].circular);
        // Same within one turn's reach: 60 kb, the copies 40 kb apart.
        let mut s: Vec<u8> = r[..20_000].to_vec();
        s.extend_from_slice(&rand_seq(20_000, 54));
        s.extend_from_slice(&r2[..20_000]);
        let mut asm = Assembly {
            contigs: vec![contig("y", s), contig("bulk", rand_seq(400_000, 53))],
            links: Vec::new(),
            alt: Vec::new(),
        };
        asm.contigs[0].coverage = 200.0;
        asm.contigs[1].coverage = 20.0;
        assert_eq!(finish_circular_molecules(&mut asm), (0, 0));
    }

    #[test]
    fn read_around_circles_become_one_circle() {
        let m = rand_seq(16_500, 41);
        // One copy with a 900 bp wrap, one 2.75 turns long, a rotated copy
        // with 1.5 kb of wrap, and an unrelated linear contig.
        let mut a = m.clone();
        a.extend_from_slice(&m[..900]);
        let mut b: Vec<u8> = [m.clone(), m.clone()].concat();
        b.extend_from_slice(&m[..12_400]);
        let mut c = m[5000..].to_vec();
        c.extend_from_slice(&m[..6500]);
        let lin = rand_seq(200_000, 42);
        let mut asm = Assembly {
            contigs: vec![
                contig("a", a),
                contig("b", b),
                contig("c", c),
                contig("lin", lin),
            ],
            links: Vec::new(),
            alt: Vec::new(),
        };
        for (i, ctg) in asm.contigs.iter_mut().enumerate() {
            ctg.coverage = 100.0 + i as f64;
        }
        asm.contigs[3].coverage = 20.0;
        let (circ, merged) = finish_circular_molecules(&mut asm);
        assert_eq!((circ, merged), (3, 2));
        assert_eq!(asm.contigs.len(), 2);
        let mito = asm.contigs.iter().find(|c| c.circular).unwrap();
        assert_eq!(mito.seq.len(), 16_500);
        // Coverage of each copy scaled to one turn, then summed.
        let want =
            100.0 * 17_400.0 / 16_500.0 + 101.0 * 45_400.0 / 16_500.0 + 102.0 * 18_000.0 / 16_500.0;
        assert!((mito.coverage - want).abs() < 1e-6, "{}", mito.coverage);
        assert!(asm
            .contigs
            .iter()
            .any(|c| !c.circular && c.seq.len() == 200_000));
    }

    /// A shallow read-around copy (2.3 turns, reverse strand) whose turns
    /// still carry scattered errors joins the circle even though a fifth of
    /// its minimizers are its own; an unrelated contig of the same length
    /// does not.
    #[test]
    fn noisy_read_around_copy_joins_the_circle() {
        let m = rand_seq(16_500, 61);
        let mut circle = contig("mito", m.clone());
        circle.circular = true;
        circle.coverage = 480.0;
        let mut copy: Vec<u8> = [m.clone(), m.clone()].concat();
        copy.extend_from_slice(&m[..5_000]);
        for i in (37..copy.len()).step_by(70) {
            copy[i] = if copy[i] == b'A' { b'C' } else { b'A' };
        }
        let copy = crate::seq::revcomp(&copy);
        let kset = |s: &[u8]| -> std::collections::HashSet<u64> {
            sketch(s, 15, 10).into_iter().map(|x| x.hash).collect()
        };
        let (sc, sm) = (kset(&copy), kset(&m));
        let fwd = sc.iter().filter(|h| sm.contains(h)).count() as f64 / sc.len() as f64;
        let back = sm.iter().filter(|h| sc.contains(h)).count() as f64 / sm.len() as f64;
        assert!((0.6..0.8).contains(&fwd) && back >= 0.95, "{fwd} {back}");
        let mut frag = contig("copy", copy);
        frag.coverage = 43.0;
        let mut other = contig("other", rand_seq(38_000, 62));
        other.coverage = 40.0;
        let mut bulk = contig("bulk", rand_seq(300_000, 63));
        bulk.coverage = 29.0;
        let mut asm = Assembly {
            contigs: vec![bulk, circle, frag, other],
            links: Vec::new(),
            alt: Vec::new(),
        };
        let (_, merged) = finish_circular_molecules(&mut asm);
        assert_eq!(merged, 1);
        // Contigs are renumbered: the bulk contig, the circle, the other.
        let kept: Vec<(usize, bool)> = asm
            .contigs
            .iter()
            .map(|c| (c.seq.len(), c.circular))
            .collect();
        assert_eq!(kept, [(300_000, false), (16_500, true), (38_000, false)]);
    }
}
