//! RustyFly command-line entry point.

mod banner;
mod cli;
mod doctor;

use cli::{Command, RunArgs};
use rustyfly_core::assembly::assemble;
use rustyfly_core::phase::{phase_assembly, strains_to_fasta};
use rustyfly_core::seq::{read_all_paths_filtered, ReadFilter};
use rustyfly_core::stats::{assembly_info, assembly_to_fasta};
use std::path::Path;
use std::process::exit;
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let cmd = match cli::parse(&args) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("rustyfly: error: {e}");
            eprintln!("try 'rustyfly --help' for usage.");
            exit(2);
        }
    };

    match cmd {
        Command::Help => {
            cli::print_help();
        }
        Command::Version => {
            cli::print_version();
        }
        Command::Doctor => {
            exit(doctor::run());
        }
        Command::Assemble(run) => {
            if let Err(e) = run_assemble(&run, false) {
                eprintln!("rustyfly: error: {e}");
                exit(1);
            }
        }
        Command::Phase(run) => {
            if let Err(e) = run_assemble(&run, true) {
                eprintln!("rustyfly: error: {e}");
                exit(1);
            }
        }
    }
}

/// Execute an assembly (and optionally phasing), writing outputs to disk.
fn run_assemble(run: &RunArgs, do_phase: bool) -> Result<(), String> {
    banner::eprint_banner();
    let t0 = Instant::now();

    // Configure the global thread pool up front.
    rustyfly_core::set_threads(run.params.threads);

    eprintln!("  read type : {}", run.params.read_type.label());
    eprintln!("  threads   : {}", run.params.threads);
    eprintln!("  k / w     : {} / {}", run.params.k, run.params.w);
    eprintln!("  min overlap: {} bp", run.params.min_overlap);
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
    let (reads, n_filtered) =
        read_all_paths_filtered(&run.inputs, filter).map_err(|e| e.to_string())?;
    if n_filtered > 0 {
        eprintln!(
            "      - {n_filtered} record(s) skipped (rq < {:.3})",
            run.params.min_rq
        );
    }

    // Assemble with a stderr progress logger.
    eprintln!("[2/2] assembling");
    let logger = |msg: &str| {
        eprintln!(
            "      - [{:7.1}s {:>6}] {msg}",
            t0.elapsed().as_secs_f64(),
            peak_rss()
        )
    };
    let (asm, stats) = assemble(&reads, &run.params, &logger).map_err(|e| e.to_string())?;

    // Write core outputs.
    let fasta_path = out.join("assembly.fasta");
    let gfa_path = out.join("assembly_graph.gfa");
    let info_path = out.join("assembly_info.txt");
    write_file(&fasta_path, assembly_to_fasta(&asm))?;
    write_file(&gfa_path, asm.to_gfa())?;
    write_file(&info_path, assembly_info(&asm))?;

    // Optional phasing.
    let mut strain_note = String::new();
    if do_phase {
        eprintln!("      - phasing strains (min allele freq {:.2})", run.min_allele_freq);
        let strains = phase_assembly(&asm, &reads, &run.params, run.min_allele_freq);
        let strain_path = out.join("strains.fasta");
        write_file(&strain_path, strains_to_fasta(&strains))?;
        strain_note = format!("\n  strains.fasta      {} strain unitig(s)", strains.len());
    }

    // Final report.
    eprintln!();
    eprintln!("=== assembly summary ===");
    for line in stats.summary().lines() {
        eprintln!("  {line}");
    }
    eprintln!();
    eprintln!("  outputs in {}/", run.out_dir);
    eprintln!("    assembly.fasta     {} contig(s)", asm.contigs.len());
    eprintln!("    assembly_graph.gfa GFA v1 graph");
    eprintln!("    assembly_info.txt  per-contig table{strain_note}");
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

/// Write a string to a file with a contextual error message.
fn write_file(path: &Path, contents: String) -> Result<(), String> {
    std::fs::write(path, contents).map_err(|e| format!("cannot write {}: {e}", path.display()))
}

/// Peak resident memory so far (Linux `VmHWM`), formatted for the log.
fn peak_rss() -> String {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|st| {
            st.lines()
                .find(|l| l.starts_with("VmHWM:"))
                .and_then(|l| l.split_whitespace().nth(1))
                .and_then(|kb| kb.parse::<u64>().ok())
        })
        .map(|kb| format!("{}MB", kb / 1024))
        .unwrap_or_default()
}
