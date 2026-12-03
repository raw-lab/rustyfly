//! Top-level assembly driver: reads → overlaps → string graph → unitigs →
//! polish (all reads) → coverage/multiplicity → finish. Each stage is a thin
//! call into its dedicated module; this file sequences them and reports
//! progress.

use crate::config::Params;
use crate::graph::{read_of, Assembly, StringGraph};
use crate::overlap::{all_vs_all_with_breaks, Index};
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
    log(&format!(
        "{} minimizer postings indexed (repeat cutoff {})",
        index.n_postings(),
        index.cutoff
    ));

    log("computing all-vs-all overlaps");
    let (overlaps, breaks) = all_vs_all_with_breaks(reads, &index, p);
    log(&format!("{} overlaps passed filtering", overlaps.len()));
    drop(index);

    let chimeric = crate::overlap::detect_chimeras(reads, &overlaps, &breaks, p);
    drop(breaks);
    let n_chim = chimeric.iter().filter(|&&c| c).count();
    let overlaps: Vec<_> = if n_chim > 0 {
        overlaps
            .into_iter()
            .filter(|o| !chimeric[o.q as usize] && !chimeric[o.t as usize])
            .collect()
    } else {
        overlaps
    };
    log(&format!("{n_chim} chimeric read(s) excluded from the layout"));

    log("building and simplifying the string graph");
    let mut g = StringGraph::from_overlaps(reads, &overlaps);
    g.debug_dir = std::env::var("RUSTYFLY_DEBUG").ok().filter(|d| !d.is_empty());
    drop(overlaps);
    let n_contained = g.read_del.iter().filter(|&&d| d).count();
    log(&format!(
        "{} contained reads removed, {} arcs",
        n_contained,
        g.arcs.len()
    ));
    g.simplify(p);
    let mut asm = g.unitigs(reads, p);
    log(&format!(
        "{} unitigs ({} circular), {} arcs after simplification",
        asm.contigs.len(),
        asm.contigs.iter().filter(|c| c.circular).count(),
        g.arcs.len()
    ));
    debug_dump(&g, &asm, reads);
    drop(g);

    if asm.contigs.iter().any(|c| !c.circular) && !p.rna {
        let n = crate::bridge::bridge_contigs(&mut asm, reads, p);
        if n > 0 {
            log(&format!(
                "{} read-bridged join(s): {} contig(s), {} circular",
                n,
                asm.contigs.len(),
                asm.contigs.iter().filter(|c| c.circular).count()
            ));
        }
    }

    if p.polish_iters > 0 {
        log(&format!(
            "polishing with all reads ({} round(s))",
            p.polish_iters
        ));
    } else {
        log("placing reads for coverage");
    }
    consensus::polish(&mut asm, reads, p);

    log("estimating coverage and multiplicity");
    repeat::annotate(&mut asm, p);

    log("coverage-based finishing");
    meta::finalize(&mut asm, p);
    repeat::annotate(&mut asm, p);

    if asm.contigs.is_empty() {
        return Err(Error::Empty(
            "no contigs survived assembly; try lowering --min-overlap or check input depth".into(),
        ));
    }

    let stats = Stats::from_assembly(&asm);
    log("done");
    Ok((asm, stats))
}

/// When `RUSTYFLY_DEBUG=<dir>` is set, write the simplified read graph and the
/// unitig read paths for offline inspection.
fn debug_dump(g: &StringGraph, asm: &Assembly, reads: &[Record]) {
    let dir = match std::env::var("RUSTYFLY_DEBUG") {
        Ok(d) if !d.is_empty() => d,
        _ => return,
    };
    let _ = std::fs::create_dir_all(&dir);
    let mut arcs = String::from("#from\tfrom_strand\tto\tto_strand\tlen\tol\n");
    for a in &g.arcs {
        if a.del {
            continue;
        }
        arcs.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\n",
            reads[read_of(a.v) as usize].id,
            if a.v & 1 == 0 { '+' } else { '-' },
            reads[read_of(a.w) as usize].id,
            if a.w & 1 == 0 { '+' } else { '-' },
            a.len,
            a.ol
        ));
    }
    let _ = std::fs::write(format!("{dir}/graph_arcs.tsv"), arcs);
    let mut u = String::from("#unitig\tlength\tcircular\tn_reads\tpath\n");
    for c in &asm.contigs {
        let path: Vec<String> = c
            .path
            .iter()
            .map(|&v| {
                format!(
                    "{}{}",
                    reads[read_of(v) as usize].id,
                    if v & 1 == 0 { '+' } else { '-' }
                )
            })
            .collect();
        u.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\n",
            c.name,
            c.seq.len(),
            c.circular,
            c.path.len(),
            path.join(",")
        ));
    }
    let _ = std::fs::write(format!("{dir}/unitigs.tsv"), u);
}
