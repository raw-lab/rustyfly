//! Command-line interface: argument parsing, the run driver, and `doctor`.

pub mod args;
pub mod banner;
pub mod doctor;

use crate::assembly::assemble;
use crate::phase::{phase_assembly, strains_to_fasta};
use crate::report;
use crate::seq::ReadFilter;
use crate::stats::{assembly_info, write_fasta};
use crate::store::ReadStore;
use args::{Command, RunArgs};
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

/// Run the command line given in `std::env::args`; returns the exit code.
pub fn main() -> i32 {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let cmd = match args::parse(&argv) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("rustyfly: error: {e}");
            eprintln!("try 'rustyfly --help' for usage.");
            return 2;
        }
    };

    match cmd {
        Command::Help => {
            args::print_help();
            0
        }
        Command::Version => {
            args::print_version();
            0
        }
        Command::Doctor => doctor::run(),
        Command::Assemble(run) => match run_assemble(&run, false) {
            Ok(()) => 0,
            Err(e) => {
                eprintln!("rustyfly: error: {e}");
                1
            }
        },
        Command::Phase(run) => match run_assemble(&run, true) {
            Ok(()) => 0,
            Err(e) => {
                eprintln!("rustyfly: error: {e}");
                1
            }
        },
    }
}

/// Execute an assembly (and optionally phasing), writing outputs to disk.
fn run_assemble(run: &RunArgs, do_phase: bool) -> Result<(), String> {
    banner::eprint_banner();
    let t0 = Instant::now();

    // Configure the global thread pool up front.
    crate::set_threads(run.params.threads);

    eprintln!("  read type : {}", run.params.read_type.label());
    eprintln!("  threads   : {}", run.params.threads);
    eprintln!("  k / w     : {} / {}", run.params.k, run.params.w);
    eprintln!("  min overlap: {} bp", run.params.min_overlap);
    eprintln!(
        "  memory    : {} MB limit{}",
        run.params.mem_limit() >> 20,
        if run.params.max_mem > 0 {
            ""
        } else {
            " (detected)"
        }
    );
    eprintln!("  mode      : {}", mode_label(run));
    if run.params.genome_size > 0 {
        eprintln!("  est. size : {} bp", run.params.genome_size);
    }
    eprintln!("  output    : {}", run.out_dir);
    eprintln!();

    // Prepare output directory.
    let out = Path::new(&run.out_dir);
    std::fs::create_dir_all(out).map_err(|e| format!("cannot create {}: {e}", run.out_dir))?;

    // Load reads.
    eprintln!("[1/2] loading reads");
    let filter = ReadFilter {
        min_rq: run.params.min_rq,
        min_len: 1,
    };
    let (reads, ls) = ReadStore::load(&run.inputs, filter).map_err(|e| e.to_string())?;
    eprintln!(
        "      - {} reads, {} bp ({:.1}s, {} MB packed)",
        ls.records,
        ls.bases,
        t0.elapsed().as_secs_f64(),
        reads.heap_bytes() >> 20
    );
    if ls.filtered > 0 {
        eprintln!(
            "      - {} record(s) skipped (rq < {:.3} or empty)",
            ls.filtered, run.params.min_rq
        );
    }

    // Assemble with a stderr progress logger.
    eprintln!("[2/2] assembling");
    let logger = |msg: &str| {
        eprintln!(
            "      - [{:7.1}s {:>11}] {msg}",
            t0.elapsed().as_secs_f64(),
            peak_rss()
        )
    };
    let (asm, stats) = assemble(&reads, &run.params, &logger).map_err(|e| e.to_string())?;

    // Write core outputs.
    let fasta_path = out.join("assembly.fasta");
    let gfa_path = out.join("assembly_graph.gfa");
    let info_path = out.join("assembly_info.txt");
    write_with(&fasta_path, |w| write_fasta(&asm, w))?;
    write_with(&gfa_path, |w| asm.write_gfa(w))?;
    write_file(&info_path, assembly_info(&asm))?;
    let alt_note = if asm.alt.is_empty() {
        String::new()
    } else {
        let alt = crate::graph::Assembly {
            contigs: asm.alt.clone(),
            links: Vec::new(),
            alt: Vec::new(),
        };
        write_with(&out.join("haplotigs.fasta"), |w| write_fasta(&alt, w))?;
        format!(
            "\n    haplotigs.fasta    {} duplicated haplotype contig(s)",
            asm.alt.len()
        )
    };

    // Optional phasing.
    let mut strain_note = String::new();
    let mut n_strains = None;
    if do_phase {
        eprintln!(
            "      - phasing strains (min allele freq {:.2})",
            run.min_allele_freq
        );
        let strains = phase_assembly(&asm, &reads, &run.params, run.min_allele_freq);
        let strain_path = out.join("strains.fasta");
        write_file(&strain_path, strains_to_fasta(&strains))?;
        strain_note = format!(
            "\n    strains.fasta      {} strain unitig(s)",
            strains.len()
        );
        n_strains = Some(strains.len());
    }
    drop(reads);
    let asm_seconds = t0.elapsed().as_secs_f64();
    let asm_peak_mb = crate::sys::rss().1 >> 20;

    // HTML report (statistics via rustyomestats when built with `report`).
    let mut report_note = String::new();
    if run.report {
        eprintln!("      - writing report.html");
        let contigs: Vec<report::ContigRow> = asm
            .contigs
            .iter()
            .map(|c| report::ContigRow::new(&c.name, &c.seq, c.coverage, c.circular, c.is_repeat))
            .collect();
        let n_alt = asm.alt.len();
        let n_contigs = asm.contigs.len();
        drop(asm);
        let mut outputs = vec![
            (
                "assembly.fasta".to_string(),
                format!("{n_contigs} contig(s)"),
            ),
            (
                "assembly_graph.gfa".to_string(),
                "assembly graph (GFA v1)".to_string(),
            ),
            (
                "assembly_info.txt".to_string(),
                "per-contig length, depth, topology".to_string(),
            ),
        ];
        if n_alt > 0 {
            outputs.push((
                "haplotigs.fasta".to_string(),
                format!("{n_alt} duplicated haplotype contig(s)"),
            ));
        }
        if let Some(n) = n_strains {
            outputs.push(("strains.fasta".to_string(), format!("{n} strain unitig(s)")));
        }
        if cfg!(feature = "report") {
            outputs.push((
                "stats/".to_string(),
                "genome statistics tables (CSV) and figures (PNG) from rustyomestats".to_string(),
            ));
        }
        let command = std::iter::once("rustyfly".to_string())
            .chain(std::env::args().skip(1))
            .collect::<Vec<_>>()
            .join(" ");
        let inp = report::ReportInput {
            command,
            read_type: run.params.read_type.label(),
            mode: mode_label(run),
            threads: run.params.threads,
            mem_limit_mb: run.params.mem_limit() >> 20,
            inputs: &run.inputs,
            reads: ls.records,
            read_bases: ls.bases,
            filtered: ls.filtered,
            seconds: asm_seconds,
            peak_mb: asm_peak_mb,
            stats: &stats,
            contigs,
            outputs,
        };
        match report::write_report(out, &fasta_path, &inp) {
            Ok(_) => {
                report_note =
                    "\n    report.html        run report (statistics, figures, contigs)".into();
                if cfg!(feature = "report") {
                    report_note.push_str("\n    stats/             genome statistics (CSV, PNG)");
                }
            }
            Err(e) => eprintln!("      - warning: report not written: {e}"),
        }
    }

    // Final summary.
    eprintln!();
    eprintln!("=== assembly summary ===");
    for line in stats.summary().lines() {
        eprintln!("  {line}");
    }
    eprintln!();
    eprintln!("  outputs in {}/", run.out_dir);
    eprintln!("    assembly.fasta     {} contig(s)", stats.n_contigs);
    eprintln!("    assembly_graph.gfa GFA v1 graph");
    eprintln!("    assembly_info.txt  per-contig table{alt_note}{strain_note}{report_note}");
    eprintln!();
    eprintln!("  completed in {:.2}s", t0.elapsed().as_secs_f64());
    Ok(())
}

/// Human-readable run mode.
fn mode_label(run: &RunArgs) -> &'static str {
    if run.params.rna {
        "metatranscriptomic (RNA)"
    } else if run.params.meta {
        "metagenomic"
    } else {
        "isolate"
    }
}

/// Stream a file through a buffered writer with a contextual error message.
fn write_with<F>(path: &Path, f: F) -> Result<(), String>
where
    F: FnOnce(&mut BufWriter<std::fs::File>) -> std::io::Result<()>,
{
    let ctx = |e: std::io::Error| format!("cannot write {}: {e}", path.display());
    let file = std::fs::File::create(path).map_err(ctx)?;
    let mut w = BufWriter::with_capacity(1 << 20, file);
    f(&mut w).map_err(ctx)?;
    w.flush().map_err(ctx)
}

/// Write a string to a file with a contextual error message.
fn write_file(path: &Path, contents: String) -> Result<(), String> {
    std::fs::write(path, contents).map_err(|e| format!("cannot write {}: {e}", path.display()))
}

/// Peak resident memory so far (Linux `VmHWM`), formatted for the log.
fn peak_rss() -> String {
    match crate::sys::rss() {
        (_, 0) => String::new(),
        (cur, peak) => format!("{}/{}MB", cur >> 20, peak >> 20),
    }
}
