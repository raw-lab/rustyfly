//! Top-level assembly driver: reads → overlaps → graph → polish → annotate →
//! finish. Each stage is a thin call into its dedicated module; this file just
//! sequences them and reports progress.

use crate::config::Params;
use crate::graph::{assemble_graph, Assembly};
use crate::overlap::{all_vs_all, Index};
use crate::seq::Record;
use crate::stats::Stats;
use crate::{consensus, meta, repeat, Error, Result};

/// Progress callback: receives a short status line per stage.
pub type Progress<'a> = dyn Fn(&str) + 'a;

/// Run the full assembly pipeline over the given reads.
pub fn assemble(reads: &[Record], p: &Params, log: &Progress) -> Result<(Assembly, Stats)> {
    if reads.is_empty() {
        return Err(Error::Empty("no input reads".into()));
    }
    log(&format!(
        "loaded {} reads ({} bp total)",
        reads.len(),
        reads.iter().map(|r| r.seq.len()).sum::<usize>()
    ));

    log("indexing minimizers");
    let index = Index::build(reads, p);

    log("computing all-vs-all overlaps");
    let overlaps = all_vs_all(reads, &index, p);
    log(&format!("{} overlaps passed filtering", overlaps.len()));
    // Free the index before the graph stage to keep peak memory low.
    drop(index);

    log("building and simplifying the assembly graph");
    let mut asm = assemble_graph(reads, &overlaps, p);
    log(&format!("{} raw contigs", asm.contigs.len()));

    if p.polish_iters > 0 {
        log(&format!("polishing ({} iteration(s))", p.polish_iters));
        consensus::polish(&mut asm, reads, p);
    }

    log("estimating coverage and multiplicity");
    repeat::annotate(&mut asm, reads, p);

    log("coverage-based finishing");
    meta::finalize(&mut asm, p);
    // Recompute names already handled by finalize; annotate once more so depth
    // statistics reflect only surviving contigs.
    repeat::annotate(&mut asm, reads, p);

    if asm.contigs.is_empty() {
        return Err(Error::Empty(
            "no contigs survived assembly; try lowering --min-overlap or check input depth".into(),
        ));
    }

    let stats = Stats::from_assembly(&asm);
    log("done");
    Ok((asm, stats))
}
