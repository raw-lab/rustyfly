//! Metagenomic and metatranscriptomic finishing.
//!
//! Single-genome assemblers discard low-coverage contigs on the assumption of
//! uniform depth. Metagenomes and metatranscriptomes break that assumption:
//! organisms and transcripts span orders of magnitude in abundance. This module
//! keeps anything above an absolute depth floor (rather than relative to a
//! genome-wide mean) and rebuilds the contig/link bookkeeping after filtering.

use crate::config::Params;
use crate::graph::{Assembly, Link};

/// Retain contigs matching `keep`, rebuilding links and contig names so indices
/// stay consistent. Links referencing a dropped contig are removed.
pub fn retain_contigs<F: Fn(&crate::graph::Contig) -> bool>(asm: &mut Assembly, keep: F) {
    let old = std::mem::take(&mut asm.contigs);
    let mut remap: Vec<Option<usize>> = vec![None; old.len()];
    let mut new_contigs = Vec::with_capacity(old.len());
    for (i, c) in old.into_iter().enumerate() {
        if keep(&c) {
            remap[i] = Some(new_contigs.len());
            new_contigs.push(c);
        }
    }
    asm.contigs = new_contigs;

    let old_links = std::mem::take(&mut asm.links);
    let mut new_links = Vec::with_capacity(old_links.len());
    for l in old_links {
        if let (Some(f), Some(t)) = (remap[l.from], remap[l.to]) {
            new_links.push(Link {
                from: f,
                from_fwd: l.from_fwd,
                to: t,
                to_fwd: l.to_fwd,
                overlap: l.overlap,
            });
        }
    }
    asm.links = new_links;

    for (i, c) in asm.contigs.iter_mut().enumerate() {
        c.name = format!("contig_{}", i + 1);
    }
}

/// Apply coverage-based finishing appropriate to the run mode.
pub fn finalize(asm: &mut Assembly, p: &Params) {
    if p.rna {
        // Keep every transcript that has any support.
        retain_contigs(asm, |c| c.coverage > 0.0 || !c.seq.is_empty());
        return;
    }
    if p.meta {
        // Keep anything at or above ~1× depth (or circular, which is real).
        let floor = (p.min_coverage as f64).min(2.0).max(1.0);
        retain_contigs(asm, move |c| c.coverage + 1e-9 >= floor || c.circular);
    } else {
        let floor = p.min_coverage as f64;
        retain_contigs(asm, move |c| c.coverage + 1e-9 >= floor || c.circular);
    }
}
