//! Top-level assembly driver: reads → overlaps → string graph → unitigs →
//! polish (all reads) → coverage/multiplicity → finish. Each stage is a thin
//! call into its dedicated module; this file sequences them and reports
//! progress.

use crate::config::Params;
use crate::graph::{read_of, Assembly, StringGraph};
use crate::overlap::{compute_overlaps, detect_chimeras};
use crate::stats::Stats;
use crate::store::ReadStore;
use crate::{consensus, meta, repeat, Error, Result};

/// Progress callback: receives a short status line per stage.
pub type Progress<'a> = dyn Fn(&str) + 'a;

/// Run the full assembly pipeline over the given reads.
pub fn assemble(reads: &ReadStore, p: &Params, log: &Progress) -> Result<(Assembly, Stats)> {
    if reads.is_empty() {
        return Err(Error::Empty("no input reads".into()));
    }
    log(&format!(
        "{} reads ({} bp) in {} MB; memory limit {} MB",
        reads.len(),
        reads.total_bases(),
        reads.heap_bytes() >> 20,
        p.mem_limit() >> 20
    ));
    let lens = reads.lengths();

    log("computing all-vs-all overlaps");
    let (overlaps, breaks, mut rep) = match std::env::var("RUSTYFLY_OVERLAP_CACHE") {
        Ok(path) if !path.is_empty() => {
            let key = (reads.len() as u64, reads.total_bases());
            match crate::overlap::load_cache(&path, key) {
                Some(c) => {
                    log(&format!("loaded overlaps from {path}"));
                    c
                }
                None => {
                    let c = compute_overlaps(reads, &lens, p, log);
                    crate::overlap::save_cache(&path, key, &c);
                    c
                }
            }
        }
        _ => compute_overlaps(reads, &lens, p, log),
    };
    log(&format!(
        "{} overlaps passed filtering ({} reads >= {} bp; depth ~{}, minimizer cutoffs {}/{}, cap {}/read, divergence <= {:.3})",
        overlaps.len(),
        rep.eligible,
        p.min_overlap,
        rep.depth,
        rep.cutoff,
        rep.hard_cutoff,
        rep.cap,
        rep.max_divergence
    ));

    let chimeric = detect_chimeras(&lens, &overlaps, &breaks, p);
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
    log(&format!(
        "{n_chim} chimeric read(s) excluded from the layout"
    ));

    log("building and simplifying the string graph");
    let mut g = StringGraph::from_overlaps(lens, &overlaps, &std::mem::take(&mut rep.contained));
    drop(overlaps);
    // Chimeric reads stay out of the layout entirely.
    for (r, &c) in chimeric.iter().enumerate() {
        if c {
            g.read_del[r] = true;
        }
    }
    if let Some(dir) = std::env::var("RUSTYFLY_DEBUG")
        .ok()
        .filter(|d| !d.is_empty())
    {
        g.enable_debug(dir, reads);
    }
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

    if p.rna {
        let n = crate::purge::collapse_transcript_copies(&mut asm);
        if n > 0 {
            log(&format!(
                "{n} redundant transcript copies collapsed: {} contig(s)",
                asm.contigs.len()
            ));
        }
    }

    let n_tandem = asm.collapse_tandem_circles();
    if n_tandem > 0 {
        log(&format!(
            "{n_tandem} circular contig(s) were repeated copies of one unit; collapsed"
        ));
    }

    if p.polish_iters > 0 {
        log(&format!(
            "polishing with all reads ({} round(s))",
            p.polish_iters
        ));
    } else {
        log("placing reads for coverage");
    }
    consensus::polish(&mut asm, reads, p, log);

    let n_alt = crate::purge::purge_duplicates(&mut asm, p);
    if n_alt > 0 {
        log(&format!(
            "{n_alt} duplicated haplotype contig(s), {} bp, moved to haplotigs.fasta",
            asm.alt.iter().map(|c| c.seq.len()).sum::<usize>()
        ));
    }
    let n_ovl = crate::bridge::join_overlapping_ends(&mut asm, p);
    if n_ovl > 0 {
        log(&format!(
            "{n_ovl} overlapping contig end(s) joined: {} contig(s), {} circular",
            asm.contigs.len(),
            asm.contigs.iter().filter(|c| c.circular).count()
        ));
    }
    if !p.rna {
        let (n_circ, n_copies) = crate::purge::finish_circular_molecules(&mut asm);
        if n_circ + n_copies > 0 {
            log(&format!(
                "{n_circ} read-around circular molecule(s) cut to one turn, {n_copies} copy(ies) merged: {} contig(s), {} circular",
                asm.contigs.len(),
                asm.contigs.iter().filter(|c| c.circular).count()
            ));
        }
    }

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
fn debug_dump(g: &StringGraph, asm: &Assembly, reads: &ReadStore) {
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
            reads.name(read_of(a.v) as usize),
            if a.v & 1 == 0 { '+' } else { '-' },
            reads.name(read_of(a.w) as usize),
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
                    reads.name(read_of(v) as usize),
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
