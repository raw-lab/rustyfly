//! Hand-rolled command-line parsing (no external arg crate) plus the detailed
//! help text with worked nanopore and pacbio examples.

use super::banner::{BANNER, TAGLINE};
use crate::config::{Params, ReadType};

/// Which subcommand the user invoked.
pub enum Command {
    /// Assemble (the default).
    Assemble(Box<RunArgs>),
    /// Assemble then phase into strains.
    Phase(Box<RunArgs>),
    /// Environment / installation self-check.
    Doctor,
    /// Print help and exit.
    Help,
    /// Print version and exit.
    Version,
}

/// Parsed assembly / phasing arguments.
pub struct RunArgs {
    /// Input read files.
    pub inputs: Vec<String>,
    /// Output directory.
    pub out_dir: String,
    /// Resolved parameter bundle.
    pub params: Params,
    /// Minor-allele frequency threshold for phasing.
    pub min_allele_freq: f32,
    /// Write `report.html` and `stats/` (default on).
    pub report: bool,
}

/// Parse a genome-size string like `5m`, `2.6g`, `120k`, or a bare integer.
pub fn parse_size(s: &str) -> Result<u64, String> {
    let s = s.trim();
    if s.is_empty() {
        return Err("empty genome size".into());
    }
    let (num, mult) = match s.chars().last().unwrap().to_ascii_lowercase() {
        'k' => (&s[..s.len() - 1], 1_000f64),
        'm' => (&s[..s.len() - 1], 1_000_000f64),
        'g' => (&s[..s.len() - 1], 1_000_000_000f64),
        '0'..='9' => (s, 1f64),
        c => return Err(format!("invalid genome-size suffix '{c}' (use k/m/g)")),
    };
    let v: f64 = num
        .parse()
        .map_err(|_| format!("could not parse genome size '{s}'"))?;
    Ok((v * mult) as u64)
}

/// Read-type flags mapped to their [`ReadType`].
fn read_type_flag(flag: &str) -> Option<ReadType> {
    match flag {
        "--nano-raw" => Some(ReadType::NanoRaw),
        "--nano-corr" => Some(ReadType::NanoCorr),
        "--nano-hq" => Some(ReadType::NanoHq),
        "--pacbio-raw" => Some(ReadType::PacbioRaw),
        "--pacbio-corr" => Some(ReadType::PacbioCorr),
        "--pacbio-hifi" => Some(ReadType::PacbioHifi),
        _ => None,
    }
}

/// Collect file arguments following an input flag until the next option.
fn collect_inputs(args: &[String], i: &mut usize) -> Vec<String> {
    let mut out = Vec::new();
    while *i < args.len() && !args[*i].starts_with('-') {
        out.push(args[*i].clone());
        *i += 1;
    }
    out
}

/// Parse the full argument vector (excluding argv[0]).
pub fn parse(args: &[String]) -> Result<Command, String> {
    if args.is_empty() {
        return Ok(Command::Help);
    }
    // Subcommand dispatch.
    match args[0].as_str() {
        "doctor" => return Ok(Command::Doctor),
        "-h" | "--help" | "help" => return Ok(Command::Help),
        "-V" | "--version" | "version" => return Ok(Command::Version),
        _ => {}
    }
    let phasing = args[0] == "phase";
    let rest = if phasing { &args[1..] } else { args };

    let mut inputs: Vec<String> = Vec::new();
    let mut out_dir: Option<String> = None;
    let mut read_type: Option<ReadType> = None;
    let mut genome_size: u64 = 0;
    let mut threads: usize = 1;
    let mut min_overlap: Option<usize> = None;
    let mut kmer: Option<usize> = None;
    let mut iters: Option<usize> = None;
    let mut min_cov: Option<u32> = None;
    let mut max_div: Option<f32> = None;
    let mut meta = false;
    let mut rna = false;
    let mut keep_haps = false;
    let mut min_af: f32 = 0.2;
    let mut min_rq: Option<f32> = None;
    let mut max_mem: Option<u64> = None;
    let mut batch: Option<u64> = None;
    let mut max_ovl: Option<usize> = None;
    let mut report = true;

    let mut i = 0usize;
    while i < rest.len() {
        let a = rest[i].as_str();
        if let Some(rt) = read_type_flag(a) {
            if read_type.is_some() {
                return Err("multiple read-type flags given; choose one".into());
            }
            read_type = Some(rt);
            i += 1;
            let files = collect_inputs(rest, &mut i);
            if files.is_empty() {
                return Err(format!("{a} requires at least one input file"));
            }
            inputs.extend(files);
            continue;
        }
        match a {
            "-o" | "--out-dir" => {
                i += 1;
                out_dir = Some(req(rest, i, a)?);
                i += 1;
            }
            "-g" | "--genome-size" => {
                i += 1;
                genome_size = parse_size(&req(rest, i, a)?)?;
                i += 1;
            }
            "-t" | "--threads" => {
                i += 1;
                threads = req(rest, i, a)?
                    .parse()
                    .map_err(|_| "invalid --threads".to_string())?;
                i += 1;
            }
            "-m" | "--min-overlap" => {
                i += 1;
                min_overlap = Some(
                    req(rest, i, a)?
                        .parse()
                        .map_err(|_| "invalid --min-overlap".to_string())?,
                );
                i += 1;
            }
            "-k" | "--kmer" => {
                i += 1;
                kmer = Some(
                    req(rest, i, a)?
                        .parse()
                        .map_err(|_| "invalid --kmer".to_string())?,
                );
                i += 1;
            }
            "-i" | "--iterations" => {
                i += 1;
                iters = Some(
                    req(rest, i, a)?
                        .parse()
                        .map_err(|_| "invalid --iterations".to_string())?,
                );
                i += 1;
            }
            "--min-coverage" => {
                i += 1;
                min_cov = Some(
                    req(rest, i, a)?
                        .parse()
                        .map_err(|_| "invalid --min-coverage".to_string())?,
                );
                i += 1;
            }
            "--max-divergence" => {
                i += 1;
                max_div = Some(
                    req(rest, i, a)?
                        .parse()
                        .map_err(|_| "invalid --max-divergence".to_string())?,
                );
                i += 1;
            }
            "-a" | "--min-allele-freq" => {
                i += 1;
                min_af = req(rest, i, a)?
                    .parse()
                    .map_err(|_| "invalid --min-allele-freq".to_string())?;
                i += 1;
            }
            "--min-rq" => {
                i += 1;
                min_rq = Some(
                    req(rest, i, a)?
                        .parse()
                        .map_err(|_| "invalid --min-rq".to_string())?,
                );
                i += 1;
            }
            "--max-mem" | "--memory" => {
                i += 1;
                let v = req(rest, i, a)?;
                let v = v.trim_end_matches(['b', 'B']);
                max_mem = Some(parse_size(v).map_err(|e| format!("--max-mem: {e}"))?);
                if max_mem == Some(0) {
                    return Err("--max-mem must be > 0".into());
                }
                i += 1;
            }
            "--batch-size" => {
                i += 1;
                batch =
                    Some(parse_size(&req(rest, i, a)?).map_err(|e| format!("--batch-size: {e}"))?);
                i += 1;
            }
            "--max-overlaps" => {
                i += 1;
                max_ovl = Some(
                    req(rest, i, a)?
                        .parse()
                        .map_err(|_| "invalid --max-overlaps".to_string())?,
                );
                i += 1;
            }
            "--meta" => {
                meta = true;
                i += 1;
            }
            "--rna" | "--metatranscriptome" => {
                rna = true;
                i += 1;
            }
            "--keep-haplotypes" => {
                keep_haps = true;
                i += 1;
            }
            "--no-report" => {
                report = false;
                i += 1;
            }
            "-h" | "--help" => return Ok(Command::Help),
            "-V" | "--version" => return Ok(Command::Version),
            other => return Err(format!("unknown argument: {other}")),
        }
    }

    let read_type = read_type.ok_or_else(|| {
        "no read type given; pass one of --nano-raw/--nano-corr/--nano-hq/\
         --pacbio-raw/--pacbio-corr/--pacbio-hifi"
            .to_string()
    })?;
    if inputs.is_empty() {
        return Err("no input read files given".into());
    }
    let out_dir = out_dir.ok_or_else(|| "no output directory (-o/--out-dir) given".to_string())?;

    // Build parameters from the read-type preset, then apply overrides.
    let mut params = Params::for_read_type(read_type);
    params.genome_size = genome_size;
    params.threads = threads.max(1);
    if meta {
        params.enable_meta();
    }
    if rna {
        params.enable_rna();
    }
    if keep_haps {
        params.keep_haplotypes = true;
    }
    if let Some(m) = min_overlap {
        params.min_overlap = m;
    }
    if let Some(k) = kmer {
        if !(5..=31).contains(&k) {
            return Err("--kmer must be in 5..=31".into());
        }
        params.k = k;
    }
    if let Some(it) = iters {
        params.polish_iters = it;
    }
    if let Some(mc) = min_cov {
        params.min_coverage = mc;
    }
    if let Some(md) = max_div {
        params.max_divergence = md;
        params.auto_divergence = false;
    }
    if let Some(q) = min_rq {
        if !(0.0..=1.0).contains(&q) {
            return Err("--min-rq must be in 0..=1".into());
        }
        params.min_rq = q;
    }
    if let Some(m) = max_mem {
        params.max_mem = m;
    }
    if let Some(b) = batch {
        params.batch_bases = b;
    }
    if let Some(c) = max_ovl {
        params.max_overlaps_per_read = c;
    }

    let run = Box::new(RunArgs {
        inputs,
        out_dir,
        params,
        min_allele_freq: min_af,
        report,
    });
    if phasing {
        Ok(Command::Phase(run))
    } else {
        Ok(Command::Assemble(run))
    }
}

/// Fetch a required option argument or error with the flag name.
fn req(args: &[String], i: usize, flag: &str) -> Result<String, String> {
    args.get(i)
        .cloned()
        .ok_or_else(|| format!("{flag} requires a value"))
}

/// Print the full help text (banner + options + examples).
pub fn print_help() {
    println!("{BANNER}");
    println!("  {TAGLINE}\n");
    println!(
        r#"USAGE:
  rustyfly <READ-TYPE> <reads...> -o <out-dir> [options]
  rustyfly phase <READ-TYPE> <reads...> -o <out-dir> [options]
  rustyfly doctor
  rustyfly --help | --version

DESCRIPTION:
  RustyFly assembles long reads (Oxford Nanopore or PacBio) into contigs using a
  minimizer / colinear-chaining overlapper, a Myers string graph (containment
  removal, transitive reduction, tip & bubble cleanup, unitig contraction), and
  a pileup consensus polisher — all implemented natively in Rust. Metagenomic
  and metatranscriptomic modes handle uneven coverage and isoforms, and the
  `phase` subcommand resolves strain-level haplotypes from SNP-linked reads.

READ TYPE (exactly one required):
  --nano-raw     FILE...   ONT pre-R10 raw reads        (~10-15% error)
  --nano-hq      FILE...   ONT R10 / Q20 reads          (<3% error)
  --nano-corr    FILE...   ONT error-corrected reads    (~2% error)
  --pacbio-raw   FILE...   PacBio CLR raw reads          (~13% error)
  --pacbio-hifi  FILE...   PacBio HiFi / CCS reads       (<1% error)
  --pacbio-corr  FILE...   PacBio error-corrected reads  (~2% error)
                 (FASTA/FASTQ, optionally .gz, or PacBio/ONT unaligned BAM;
                  multiple files allowed)

OUTPUT:
  -o, --out-dir DIR        Output directory (created if absent). Produces:
                             assembly.fasta        final contigs
                             assembly_graph.gfa    graph in GFA v1
                             assembly_info.txt     per-contig depth/length table
                             report.html           run report: statistics, figures,
                                                   contig table (one shareable file)
                             stats/                genome statistics tables (CSV)
                                                   and figures (PNG)
                             haplotigs.fasta       duplicated haplotypes (if any)
                             strains.fasta         (phase mode only)

COMMON OPTIONS:
  -g, --genome-size SIZE   Estimated genome/metagenome size (e.g. 5m, 2.6g, 120k).
  -t, --threads N          Worker threads (default 1).
  -m, --min-overlap N      Minimum overlap length in bp (default per read type).
  -k, --kmer N             Minimizer k (5..=31; default per read type).
  -i, --iterations N       Consensus polishing rounds (default per read type).
      --min-rq F           Minimum PacBio rq (predicted accuracy) for BAM input
                           (default 0.99 for --pacbio-hifi, otherwise none).
      --min-coverage N     Minimum contig depth to keep (default per read type).
      --max-divergence F   Max overlap divergence accepted (0..1).
      --meta               Metagenomic mode (uneven coverage, keep low-depth).
      --rna,
      --metatranscriptome  Metatranscriptomic mode (keep isoforms & short tx).
      --keep-haplotypes    Do not collapse divergent bubbles.
      --no-report          Skip report.html and stats/.
      --max-mem SIZE       Memory ceiling (e.g. 64g); default: available RAM or
                           the job/cgroup limit. Index batches and polishing
                           groups are sized to fit.
      --batch-size SIZE    Read bases per overlap-index batch (e.g. 8g);
                           default: derived from --max-mem.
      --max-overlaps N     Overlaps kept per read, longest first (default: 16x
                           estimated depth, 256..4096).
  -a, --min-allele-freq F  Minor-allele freq for phasing SNPs (default 0.20).
  -h, --help               Show this help.
  -V, --version            Show version.

EXAMPLES:

  # 1) Nanopore raw metagenome, 8 threads, ~50 Mb community
  rustyfly --nano-raw reads.fastq.gz -o asm_nano --meta -g 50m -t 8

  # 2) Nanopore R10 (high-quality) single isolate, ~5 Mb
  rustyfly --nano-hq ont_q20.fq -o asm_hq -g 5m -t 8

  # 3) PacBio HiFi isolate straight from the instrument BAM (rq >= 0.99 kept)
  rustyfly --pacbio-hifi m64004.hifi_reads.bam -o asm_hifi -g 5m -t 16

  # 4) PacBio CLR raw reads with a larger minimum overlap
  rustyfly --pacbio-raw clr.fasta -o asm_clr -g 8m -m 3000 -t 8

  # 5) Nanopore metatranscriptome (keeps isoforms / short transcripts)
  rustyfly --nano-raw rna_ont.fq.gz -o asm_meta_rna --rna -t 8

  # 6) Combine several input files (lanes / runs)
  rustyfly --pacbio-hifi run1.fq.gz run2.fq.gz run3.fq.gz -o asm_all -t 16

  # 7) Strain phasing of a nanopore metagenome
  rustyfly phase --nano-hq reads.fq.gz -o phased --meta -a 0.15 -t 8

  # 8) Large eukaryote (2.3 Gb, ONT R10, 100+ Gb of reads) on a 256 GB node
  rustyfly --nano-hq reads/*.fastq.gz -o asm_euk -g 2.3g -t 48 --max-mem 230g

  # 9) Verify the install end-to-end (runs a tiny internal assembly)
  rustyfly doctor

CITATION:
  White III, R.A. (2026). RustyFly: a pure-Rust long-read metagenomic and
  metatranscriptomic assembler with strain phasing. RAW Molecular Systems LLC."#
    );
}

/// Print the version line.
pub fn print_version() {
    println!("rustyfly {}", crate::VERSION);
}
