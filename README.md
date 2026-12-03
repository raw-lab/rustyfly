<div align="center">

```
   ____            _         _____ _
  |  _ \ _   _ ___| |_ _   _|  ___| |_   _
  | |_) | | | / __| __| | | | |_  | | | | |
  |  _ <| |_| \__ \ |_| |_| |  _| | | |_| |
  |_| \_\\__,_|___/\__|\__, |_|   |_|\__, |
                       |___/         |___/    >o)~
```

# 🪰 RustyFly

**A pure-Rust long-read assembler for isolates, metagenomes & metatranscriptomes, with strain phasing**

[![Rust](https://img.shields.io/badge/rust-1.75%2B-orange?logo=rust)](https://www.rust-lang.org)
[![Build](https://img.shields.io/badge/build-passing-brightgreen)](#-build--install)
[![Unsafe](https://img.shields.io/badge/unsafe-forbidden-success)](https://doc.rust-lang.org/nomicon/)
[![License](https://img.shields.io/badge/license-CC--BY--NC--4.0-blue)](LICENSE)
[![Platform](https://img.shields.io/badge/platform-linux%20%7C%20macOS%20%7C%20WSL-lightgrey)](#-build--install)
[![Reads](https://img.shields.io/badge/reads-ONT%20%7C%20PacBio%20HiFi%2FCLR-9cf)](#-usage)
[![Input](https://img.shields.io/badge/input-FASTA%20%7C%20FASTQ%20%7C%20BAM-informational)](#-usage)

</div>

---

## 📖 Overview

**RustyFly** is a ground-up rewrite, in **100% safe Rust**, of a long-read assembly +
strain-resolution stack inspired by [Flye](https://github.com/fenderglass/Flye) (assembly)
and [Strainy](https://github.com/katenester/Strainy) (strain phasing). It targets
**Oxford Nanopore** and **PacBio** data — single isolates, **metagenomes** and
**metatranscriptomes** (uneven coverage, many genomes, isoforms, closely related strains).

Every step — minimizer sketching, overlap chaining, chimera detection, string-graph layout,
read bridging, quality-aware consensus polishing and SNP-based strain phasing — is
implemented natively in Rust. There are **no shell-outs**, **no Python**, **no C/C++**, and
**no `unsafe`** in the core. The result is a single static, `cargo install`-able binary that
reads PacBio **unaligned BAM** directly.

On real PacBio HiFi data from *E. coli* K-12 MG1655, RustyFly 1.1 produces the **same single
circular chromosome as Flye, base for base**, in **33 s instead of 3 min 55 s** and with
**508 MB instead of 1.15 GB** of RAM — see [Benchmark](#-benchmark).

```mermaid
flowchart LR
    A[Long reads<br/>FASTA / FASTQ / gz<br/>PacBio BAM rq filter] --> B[Two-pass minimizer index]
    B --> C[All-vs-all overlaps<br/>diagonal clustering + colinear LIS<br/>exact k-mer anchors]
    C --> D[Chimera detection<br/>breakpoint clusters]
    D --> E[String graph<br/>containment, transitive reduction,<br/>false-overlap pruning, tips, bubbles]
    E --> F[Unitig layout<br/>anchor-exact splicing<br/>circular closure]
    F --> G[Read bridging<br/>gap closing / circularization]
    G --> H[Consensus polish<br/>all reads, circular-aware,<br/>quality-weighted votes]
    H --> I{Mode}
    I -->|assemble| J[assembly.fasta<br/>assembly_graph.gfa<br/>assembly_info.txt]
    I -->|phase| K[SNP calling +<br/>read clustering] --> L[strains.fasta]
```

---

## ✨ Features

- 🧬 **Long-read overlap assembly** — two-pass minimizer index → all-vs-all overlaps
  (diagonal clustering + strictly colinear chains) → Myers string graph (containment removal,
  transitive reduction, repeat-induced false-overlap pruning, tip cutting, length-consistent
  bubble popping) → unitigs spliced at **exact shared k-mer anchors** (no duplicated or missing
  bases at read junctions) with **exact circular closure**.
- ✂️ **Chimera detection** — reads joining two unrelated molecules are found from clusters of
  internal-alignment breakpoints with no spanning overlap, and kept out of the layout.
- 🌉 **Read bridging** — contig ends joined (or a contig closed into a circle) when ≥ 2 reads
  align into unique sequence on both sides with consistent gap lengths.
- 🎯 **Quality-aware consensus** — every read (contained reads included) is placed on the draft,
  aligned between exact anchors, indels left-normalized, and votes weighted by base quality
  (homopolymer-run minimum) with a HiFi deletion-bias prior; reads spanning the origin of
  circular contigs are used.
- 📦 **Native PacBio BAM input** — BGZF inflated in parallel, `rq` filter (`--min-rq`,
  default 0.99 for `--pacbio-hifi`), secondary/supplementary records skipped.
- 🦠 **Metagenomic mode** (`--meta`) — uneven-coverage-aware finishing that keeps low-depth genomes.
- 🧫 **Metatranscriptomic mode** (`--rna` / `--metatranscriptome`) — preserves isoforms and short transcripts.
- 🧩 **Strain phasing** (`rustyfly phase`) — SNP calling + single-linkage read clustering to
  separate closely related strains into `strains.fasta`.
- 🩺 **`doctor` subcommand** — eight self-checks (toolchain, temp I/O, gzip, thread pool, sketching,
  alignment, end-to-end assembly, strain separation) that prove the install actually runs.
- 📊 **Progress log with time and peak memory per stage**.
- 🛡️ **`#![forbid(unsafe_code)]`** on the core. Reproducible: pinned dependencies (only `flate2`
  and `rayon`), deterministic output, MSRV **rustc 1.75**.

---

## 🔬 Read types

| Flag | Platform | Description |
|------|----------|-------------|
| `--nano-raw` | ONT | Standard / older basecaller reads (higher error) |
| `--nano-corr` | ONT | Error-corrected nanopore reads |
| `--nano-hq` | ONT | R10 / Q20+ high-quality reads |
| `--pacbio-raw` | PacBio | CLR raw reads |
| `--pacbio-corr` | PacBio | Error-corrected reads |
| `--pacbio-hifi` | PacBio | HiFi / CCS reads (BAM: `rq ≥ 0.99` kept by default) |

Each read type sets defaults for overlap and polishing *k*/window, overhang and diagonal
tolerances, minimum overlap, accepted divergence and polishing rounds; any default can be
overridden on the command line.

---

## 🛠️ Build & install

RustyFly builds with the **stock `apt` Rust toolchain (rustc ≥ 1.75)** — no `rustup` required.

```bash
# Debian / Ubuntu
sudo apt install -y cargo rustc

# Build (optimized)
cargo build --release

# Binary lands here:
./target/release/rustyfly --help

# Or install into ~/.cargo/bin
cargo install --path rustyfly-cli
```

Confirm the toolchain and pipeline are healthy:

```bash
rustyfly doctor
```

---

## 🚀 Usage

```text
rustyfly [SUBCOMMAND] <READ-TYPE> <reads...> -o <out_dir> [options]
```

### Examples

```bash
# 1) PacBio HiFi bacterial isolate straight from the instrument BAM
rustyfly --pacbio-hifi m64004.hifi_reads.bam -o asm_hifi -g 5m -t 16

# 2) Nanopore R10 (high-quality) single isolate, ~5 Mb
rustyfly --nano-hq ont_q20.fq -o asm_hq -g 5m -t 8

# 3) Nanopore raw metagenome, 8 threads, ~50 Mb community
rustyfly --nano-raw reads.fastq.gz -o asm_nano --meta -g 50m -t 8

# 4) PacBio CLR raw reads with a larger minimum overlap
rustyfly --pacbio-raw clr.fasta -o asm_clr -g 8m -m 3000 -t 8

# 5) Nanopore metatranscriptome (keeps isoforms / short transcripts)
rustyfly --nano-raw rna_ont.fq.gz -o asm_meta_rna --rna -t 8

# 6) Combine several input files (lanes / runs / formats)
rustyfly --pacbio-hifi run1.bam run2.fq.gz -o asm_all -t 16

# 7) Strain phasing of a nanopore metagenome
rustyfly phase --nano-raw reads.fq.gz -o phased --meta -a 0.15 -t 8

# 8) Verify the install end-to-end (runs a tiny internal assembly)
rustyfly doctor
```

### Common options

| Option | Meaning |
|--------|---------|
| `-g, --genome-size SIZE` | Estimated genome/metagenome size (`5m`, `2.6g`, `120k`) |
| `-t, --threads N` | Worker threads (default 1) |
| `-m, --min-overlap N` | Minimum overlap length (bp) |
| `-k, --kmer N` | Overlap minimizer *k* (5..=31) |
| `-i, --iterations N` | Consensus polishing rounds |
| `--min-rq F` | Minimum PacBio `rq` for BAM input (default 0.99 for HiFi) |
| `--min-coverage N` | Minimum contig depth to keep |
| `--max-divergence F` | Max overlap divergence accepted (0..1) |
| `--meta` | Metagenomic mode (uneven coverage) |
| `--rna`, `--metatranscriptome` | Metatranscriptomic mode (keep isoforms) |
| `--keep-haplotypes` | Do not collapse divergent bubbles |
| `-a, --min-allele-freq F` | Minor-allele freq for phasing SNPs (default 0.20) |

Inputs may be **FASTA or FASTQ** (plain or **gzip/bgzip**) or **unaligned BAM**, auto-detected.
FASTQ / BAM base qualities are used by the polisher; FASTA input is polished with uniform weights.

---

## 📂 Outputs

| File | Description |
|------|-------------|
| `assembly.fasta` | Final contigs (`len`, `cov`, `circular`, `repeat` in the header) |
| `assembly_graph.gfa` | Assembly graph in **GFA v1** (segments + links; circular contigs self-linked) |
| `assembly_info.txt` | Per-contig table: `length`, `coverage`, `circular`, `repeat`, `mult`, `graph_path` |
| `strains.fasta` | *(phase mode)* per-strain consensus sequences with read & SNP counts |

Setting `RUSTYFLY_DEBUG=<dir>` additionally writes the read-level string graph after every
simplification stage and the read path of every unitig, for inspection.

---

## 🏗️ Architecture

A two-crate Cargo workspace:

```
rustyfly/
├── rustyfly-core/        # library — all algorithms, #![forbid(unsafe_code)]
│   └── src/
│       ├── seq.rs          # FASTA/FASTQ(.gz) + BAM (parallel BGZF) readers, rq filter, revcomp
│       ├── minimizer.rs    # canonical (k,w) minimizers, O(n) window minimum, hash map type
│       ├── overlap.rs      # two-pass index, all-vs-all overlaps, chaining, chimera detection
│       ├── align.rs        # banded global alignment
│       ├── graph.rs        # string graph, simplification, anchor-exact unitig layout, GFA
│       ├── bridge.rs       # read bridging between contig ends (gap closing, circularization)
│       ├── consensus.rs    # read placement + quality-weighted pileup polishing
│       ├── phase.rs        # SNP calling + union-find strain clustering
│       ├── repeat.rs       # coverage baseline, multiplicity, repeat flags
│       ├── meta.rs         # coverage-based finishing (meta / rna / isolate)
│       ├── config.rs       # per-read-type parameter presets
│       ├── stats.rs        # N50, assembly_info, fasta writers
│       └── assembly.rs     # end-to-end pipeline driver
└── rustyfly-cli/         # binary `rustyfly`
    └── src/
        ├── main.rs         # dispatch, I/O, per-stage time + peak-RSS log
        ├── cli.rs          # hand-rolled argument parser
        ├── banner.rs       # ASCII banner
        └── doctor.rs       # 8-point environment & pipeline self-check
```

---

## 🔧 What changed in 1.1

Version 1.0 fragmented real data. On the *E. coli* HiFi run below it gave **76 contigs**,
5.47 Mb for a 4.64 Mb genome (15 % of the genome assembled twice) and one false circle. Root
causes found and fixed:

| # | Bug (1.0) | Effect on real data | Fix (1.1) |
|---|-----------|--------------------|-----------|
| 1 | Unitig sequence built from approximate overlap *spans* | contigs off by up to ±0.3 %, junction errors | splice reads at **exact shared k-mer anchors** |
| 2 | 1.5 kb overhang tolerance for every chemistry | repeat-confined matches became containments/dovetails | per-chemistry hangs (HiFi 300 bp) |
| 3 | Fixed repeat-minimizer cutoff (200) | IS-element anchors dropped at 25× → overlaps split → reads lost | coverage-scaled cutoff; 5 kb max anchor gap for HiFi |
| 4 | Bubbles popped before false overlaps removed | sweeps through rRNA tangles deleted true paths | overlap-ratio pruning first; only length-consistent bubbles popped |
| 5 | No chimera handling | one 30.8 kb chimeric read joined 4.34 Mb to 3.03 Mb | breakpoint-cluster chimera detection |
| 6 | Single reads and both strands emitted as contigs | 693 kb duplicated | unitigs need ≥ 2 reads; strand-unique walk |
| 7 | Polishing used only layout reads, one pass, no wrap-around | residual errors, unpolished origin | all reads, circular-aware, 2 rounds, left-normalized indels, quality-weighted votes |
| 8 | Coverage recomputed by re-sketching every read | slow | depth from the polishing placement |
| 9 | No BAM input | PacBio data needed conversion | native BAM / BGZF reader with `rq` filter |

Speed and memory: two-pass minimizer index (peak RSS 764 → 508 MB), O(n) window minimum,
hash-map minimizer lookups and allocation-free segment comparison (52 → 33 s).

---

## 🧪 Reproducibility & constraints

- **MSRV: rustc 1.75** (builds with the `apt` toolchain; no `rustup`).
- Dependencies pinned in `Cargo.lock`; only `flate2` (gzip/BGZF) and `rayon` (threads) are used.
- `#![forbid(unsafe_code)]` on the core crate.
- Deterministic: repeated runs (FASTQ or BAM input) give bit-identical assemblies.
- No network access, no microservices, no shell-outs at runtime.
- `testdata/gen.py` generates a small synthetic 2-genome community (one linear strain pair,
  one circular genome, a shared repeat) for smoke-testing assembly and phasing.

---

## 📊 Benchmark

### Real data: PacBio HiFi, *E. coli* K-12 MG1655

| | |
|---|---|
| Run | PacBio Sequel II, `ccs` 6.2.0 + `lima` (96-plex microbial plate), one barcode |
| Input | unaligned BAM, 444 MB (with kinetics) → 13,085 reads, 118.8 Mb, all `rq ≥ 0.99` (25.6×), read N50 10.0 kb |
| Reference | NC_000913.3 (*E. coli* K-12 MG1655, 4,641,652 bp) |
| Machine | 2 vCPU, 7.8 GB RAM; every run `-t 2`, strictly sequential, nothing else running |
| Flye | 2.9.6, stock `--pacbio-hifi`, on FASTQ converted from the BAM (Flye does not read BAM) |
| RustyFly | 1.1.0 on the same FASTQ, and on the BAM directly |

| | Flye 2.9.6 | **RustyFly 1.1** (FASTQ) | **RustyFly 1.1** (BAM) |
|---|:---:|:---:|:---:|
| Contigs | 1, circular | **1, circular** | **1, circular** |
| Chromosome length | 4,638,970 bp | 4,638,970 bp | 4,638,970 bp |
| Differences from NC_000913.3 | 11 | 11 (the same 11) | 11 (the same 11) |
| Assembler-specific errors | 0 | **0** | **0** |
| Wall time | 3 min 54.7 s (2 runs) | **33.5 s** (3 runs) | **37.1 s** (3 runs) |
| Peak RAM | 1.15 GB | **508 MB** | **531 MB** |

The RustyFly and Flye chromosomes are **identical base for base** (they differ only in where
the circle starts). Both differ from NC_000913.3 at the same 11 sites (4 SNPs, 2 insertions
totalling 182 bp, 5 deletions totalling 2,864 bp, including IS-sized deletions of 776, 776 and
1,199 bp); the reads carry the assembly allele, so these are differences of this isolate from
the reference strain record, not assembly errors. Aligning all reads back to the chromosome
finds **no position where the read majority disagrees** with it (minimum depth 11×).
RustyFly is **7.0× faster** and uses **56 % less memory** than Flye on the same input.

### Coverage stress test

Random read subsamples (fixed seed, identical input to both tools), scored against the
verified chromosome above. QV = −10·log₁₀(error bp / covered bp); 69.7 is the ceiling for a
zero-error 4.64 Mb assembly.

| Depth | Assembler | Contigs | Circular | Genome covered | Errors | QV | Wall | Peak RAM |
|:-----:|-----------|:-------:|:--------:|:--------------:|-------:|:--:|-----:|---------:|
| 15× | Flye | 1 | ✔ | 100 % | **0** | **69.7** | 2:33.8 | 1.08 GB |
| 15× | **RustyFly** | 1 | ✔ | 100 % | 1 | 66.7 | **16.7 s** | **368 MB** |
| 10× | Flye | 3 | — | **100 %** | 28 | 52.2 | 2:11.8 | 868 MB |
| 10× | **RustyFly** | **2** | — | 99.87 % | **4** | **60.6** | **10.6 s** | **306 MB** |
| 8× | Flye | 10 | — | 99.35 % | 61 | 48.7 | 1:26.6 | 733 MB |
| 8× | **RustyFly** | **5** | — | **99.74 %** | **39** | **50.7** | **8.2 s** | **310 MB** |

Across the three depths RustyFly makes 44 errors to Flye's 89, with fewer contigs at 10× and
8×, while running 9–12× faster in under half the memory. Where Flye is ahead: at 15× the
single RustyFly error is a GGG homopolymer at which 3 of the 5 covering reads carry the same
high-quality deletion (Flye gets this site right at 15× and wrong at 10×); at 10× RustyFly
leaves out 6.1 kb at the *rrnA* operon, which only one read spans — RustyFly does not join
contigs on single-read evidence, while Flye keeps the repeat copy at a contig end.

> Note. Flye's bundled samtools 1.9 aborts on zlib-ng systems (htslib's
> `compressBound(BGZF_BLOCK_SIZE) < BGZF_MAX_BLOCK_SIZE` assertion in `bgzf.c`); that
> assertion was relaxed so Flye's consensus stage could run here. No Flye parameter was
> changed. All numbers are measured; none are estimated.

---

## 📜 Citation

If you use RustyFly, please cite:

```bibtex
@software{white2026rustyfly,
  author  = {White III, Richard Allen},
  title   = {{RustyFly}: a pure-Rust long-read metagenomic and
             metatranscriptomic assembler with strain phasing},
  year    = {2026},
  version = {1.1.0},
  note    = {RAW Molecular Systems LLC},
  url     = {https://github.com/raw-molecular-systems/rustyfly}
}
```

Underlying methods are inspired by:

```bibtex
@article{kolmogorov2019flye,
  author  = {Kolmogorov, Mikhail and Yuan, Jeffrey and Lin, Yu and Pevzner, Pavel A.},
  title   = {Assembly of long, error-prone reads using repeat graphs},
  journal = {Nature Biotechnology},
  volume  = {37}, number = {5}, pages = {540--546}, year = {2019}
}

@article{kolmogorov2020metaflye,
  author  = {Kolmogorov, Mikhail and others},
  title   = {metaFlye: scalable long-read metagenome assembly using repeat graphs},
  journal = {Nature Methods},
  volume  = {17}, number = {11}, pages = {1103--1110}, year = {2020}
}

@article{li2016miniasm,
  author  = {Li, Heng},
  title   = {Minimap and miniasm: fast mapping and de novo assembly for noisy long sequences},
  journal = {Bioinformatics},
  volume  = {32}, number = {14}, pages = {2103--2110}, year = {2016}
}

@article{myers2005string,
  author  = {Myers, Eugene W.},
  title   = {The fragment assembly string graph},
  journal = {Bioinformatics},
  volume  = {21}, number = {suppl\_2}, pages = {ii79--ii85}, year = {2005}
}
```

---

## ⚖️ License

Released under **CC-BY-NC-4.0** (Creative Commons Attribution-NonCommercial 4.0 International).
See [LICENSE](LICENSE).

© 2026 Richard Allen White III · RAW Molecular Systems LLC · RAW Lab, UNC Charlotte
