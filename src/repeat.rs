//! Copy-number (multiplicity) estimation and repeat tagging.
//!
//! Contig depth comes from the polishing pass, which places every input read
//! (contained reads included) on the contigs. A single-copy depth baseline is
//! derived from the bulk of the assembly, and contigs whose depth is a clear
//! multiple of that baseline are flagged as collapsed repeats. In metagenomic
//! mode low-abundance organisms are never mistaken for repeats; in RNA mode no
//! repeats are called at all.

use crate::config::Params;
use crate::graph::Assembly;

/// Length-weighted median depth over contigs at least `min_len` long.
fn baseline_depth(asm: &Assembly, min_len: usize) -> f64 {
    let mut depths: Vec<(f64, usize)> = asm
        .contigs
        .iter()
        .filter(|c| c.seq.len() >= min_len)
        .map(|c| (c.coverage, c.seq.len()))
        .collect();
    if depths.is_empty() {
        depths = asm
            .contigs
            .iter()
            .map(|c| (c.coverage, c.seq.len()))
            .collect();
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

/// Fill in multiplicity and the repeat flag from existing contig coverage.
pub fn annotate(asm: &mut Assembly, p: &Params) {
    let min_len = (p.min_overlap * 3).max(2000);
    let baseline = baseline_depth(asm, min_len);
    for c in asm.contigs.iter_mut() {
        let mult = (c.coverage / baseline).round().max(1.0) as u32;
        c.multiplicity = mult;
        c.is_repeat = if p.rna || p.meta {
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
