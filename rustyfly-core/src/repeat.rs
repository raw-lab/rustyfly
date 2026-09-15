//! Coverage analysis, copy-number (multiplicity) estimation and repeat tagging.
//!
//! After the layout is fixed we estimate each contig's read depth by *recruiting*
//! every input read back to the contig it best matches (minimizer vote) and
//! summing recruited bases over contig length — so contained and redundant reads
//! that were dropped during graph simplification still contribute to depth. A
//! single-copy depth baseline is then derived from the bulk of the assembly and
//! contigs whose depth is a clear multiple of that baseline are flagged as
//! collapsed repeats. In metagenomic mode low-abundance organisms are never
//! mistaken for repeats; in RNA mode no repeats are called at all.

use crate::config::Params;
use crate::graph::Assembly;
use crate::minimizer::sketch;
use crate::seq::Record;
use std::collections::HashMap;

/// Recruit reads to contigs and return recruited base totals per contig.
fn recruit(asm: &Assembly, reads: &[Record], p: &Params) -> Vec<u64> {
    // Combined minimizer index over all contigs: hash -> (contig_id, count not
    // needed). We store the contig id list; a read votes for the contig with the
    // most shared minimizers.
    let mut index: HashMap<u64, Vec<u32>> = HashMap::new();
    for (ci, c) in asm.contigs.iter().enumerate() {
        for m in sketch(&c.seq, p.k, p.w) {
            index.entry(m.hash).or_default().push(ci as u32);
        }
    }
    let mut totals = vec![0u64; asm.contigs.len()];
    for r in reads {
        let sk = sketch(&r.seq, p.k, p.w);
        if sk.is_empty() {
            continue;
        }
        let mut votes: HashMap<u32, u32> = HashMap::new();
        for m in &sk {
            if let Some(cids) = index.get(&m.hash) {
                // A minimizer shared with several contigs (e.g. a repeat) votes
                // for each once; the best-supported contig still wins.
                let mut seen: Vec<u32> = cids.clone();
                seen.sort_unstable();
                seen.dedup();
                for ci in seen {
                    *votes.entry(ci).or_default() += 1;
                }
            }
        }
        if let Some((&best, &hits)) = votes.iter().max_by_key(|(_, h)| **h) {
            // Require a minimal anchor count so stray hits do not inflate depth.
            if hits >= 3 {
                totals[best as usize] += r.seq.len() as u64;
            }
        }
    }
    totals
}

/// Length-weighted median depth over contigs at least `min_len` long.
fn baseline_depth(asm: &Assembly, min_len: usize) -> f64 {
    let mut depths: Vec<(f64, usize)> = asm
        .contigs
        .iter()
        .filter(|c| c.seq.len() >= min_len)
        .map(|c| (c.coverage, c.seq.len()))
        .collect();
    if depths.is_empty() {
        depths = asm.contigs.iter().map(|c| (c.coverage, c.seq.len())).collect();
    }
    if depths.is_empty() {
        return 1.0;
    }
    depths.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    let total_len: usize = depths.iter().map(|(_, l)| *l).sum();
    let mut acc = 0usize;
    let mut median = depths[0].0;
    for (d, l) in &depths {
        acc += l;
        median = *d;
        if acc * 2 >= total_len {
            break;
        }
    }
    median.max(1.0)
}

/// Fill in coverage, multiplicity and the repeat flag for every contig.
pub fn annotate(asm: &mut Assembly, reads: &[Record], p: &Params) {
    // 1. Per-contig depth from read recruitment.
    let totals = recruit(asm, reads, p);
    for (c, &bases) in asm.contigs.iter_mut().zip(totals.iter()) {
        c.coverage = if c.seq.is_empty() {
            0.0
        } else {
            bases as f64 / c.seq.len() as f64
        };
    }

    // 2. Single-copy baseline from the bulk of the assembly.
    let min_len = (p.min_overlap * 3).max(2000);
    let baseline = baseline_depth(asm, min_len);

    // 3. Multiplicity + repeat flag.
    for c in asm.contigs.iter_mut() {
        let mult = (c.coverage / baseline).round().max(1.0) as u32;
        c.multiplicity = mult;
        c.is_repeat = if p.rna {
            false
        } else {
            c.coverage >= baseline * 1.8 && c.seq.len() < min_len * 4
        };
    }
}

/// Genome-wide single-copy depth baseline (exposed for reporting).
pub fn estimate_baseline(asm: &Assembly, p: &Params) -> f64 {
    let min_len = (p.min_overlap * 3).max(2000);
    baseline_depth(asm, min_len)
}
