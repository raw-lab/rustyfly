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

**A pure-Rust long-read metagenomic & metatranscriptomic assembler with strain phasing**

[![Rust](https://img.shields.io/badge/rust-1.75%2B-orange?logo=rust)](https://www.rust-lang.org)
[![Build](https://img.shields.io/badge/build-passing-brightgreen)](#-build--install)
[![Unsafe](https://img.shields.io/badge/unsafe-forbidden-success)](https://doc.rust-lang.org/nomicon/)
[![License](https://img.shields.io/badge/license-CC--BY--NC--4.0-blue)](LICENSE)
[![Platform](https://img.shields.io/badge/platform-linux%20%7C%20macOS%20%7C%20WSL-lightgrey)](#-build--install)
[![Reads](https://img.shields.io/badge/reads-ONT%20%7C%20PacBio-9cf)](#-usage)

</div>

---

## 📖 Overview

**RustyFly** is a ground-up rewrite, in **100% safe Rust**, of a long-read assembly +
strain-resolution stack inspired by [Flye](https://github.com/fenderglass/Flye) (assembly)
and [Strainy](https://github.com/katenester/Strainy) (strain phasing). It targets
**Oxford Nanopore** and **PacBio** data and is built for **metagenomes** and
**metatranscriptomes** — uneven coverage, many genomes, isoforms, and closely related strains.

Every model and every numeric step — minimizer sketching, overlap chaining, divergence
estimation, repeat-graph layout, consensus polishing, and SNP-based strain phasing — is
implemented natively in Rust. There are **no shell-outs**, **no Python**, **no C/C++**, and
**no `unsafe`** in the core. The result is a single static, `cargo install`-able binary.

```mermaid
flowchart LR
    A[Long reads<br/>ONT / PacBio<br/>fastq/fasta/gz] --> B[Minimizer sketch]
    B --> C[All-vs-all overlap<br/>chaining + mash divergence]
    C --> D[Repeat graph<br/>transitive reduction<br/>tip/bubble cleanup]
    D --> E[Unitig layout<br/>circularity detection]
    E --> F[Consensus polish<br/>pileup majority vote]
    F --> G[Coverage &amp; multiplicity<br/>read recruitment]
    G --> H{Mode}
    H -->|assemble| I[assembly.fasta<br/>assembly_graph.gfa<br/>assembly_info.txt]
    H -->|phase| J[SNP calling +<br/>read clustering] --> K[strains.fasta]
```

---

## ✨ Features

- 🧬 **Long-read overlap assembly** — minimizer sketch → minimap2-style chained overlaps →
  repeat-graph layout (containment removal, transitive reduction, tip trimming, bubble popping)
  → unitig generation with **circular-contig detection**.
- 🦠 **Metagenomic mode** (`--meta`) — uneven-coverage-aware finishing that keeps low-depth genomes.
- 🧫 **Metatranscriptomic mode** (`--rna` / `--metatranscriptome`) — preserves isoforms and short transcripts.
- 🧩 **Strain phasing** (`rustyfly phase`) — SNP calling + single-linkage read clustering to
  separate closely related strains into `strains.fasta`.
- ⚙️ **All math in Rust** — canonical (k,w) minimizers, banded alignment, mash-style divergence,
  Myers transitive reduction, pileup consensus, union-find clustering. No external numeric libs.
- 🩺 **`doctor` subcommand** — eight self-checks (toolchain, temp I/O, gzip, thread pool, sketching,
  alignment, end-to-end assembly, phasing) that prove the install actually runs.
- 📦 **Standard outputs** — `assembly.fasta`, **GFA v1** `assembly_graph.gfa`, and a per-contig
  `assembly_info.txt` (length, coverage, circular, repeat, multiplicity, graph path).
- 🛡️ **`#![forbid(unsafe_code)]`** on the core. Reproducible: pinned dependencies, MSRV **rustc 1.75**.
- 🚀 **Parallel** via `rayon` (`-t/--threads`); single hand-rolled CLI (no `clap`).

---

## 🔬 Read types

| Flag | Platform | Description |
|------|----------|-------------|
| `--nano-raw` | ONT | Standard / older basecaller reads (higher error) |
| `--nano-corr` | ONT | Error-corrected nanopore reads |
| `--nano-hq` | ONT | R10 / Q20+ high-quality reads |
| `--pacbio-raw` | PacBio | CLR raw reads |
| `--pacbio-corr` | PacBio | Error-corrected reads |
| `--pacbio-hifi` | PacBio | HiFi / CCS reads (polishing skipped by default) |

Each read type sets sensible defaults for `k`, window, minimum overlap, accepted divergence,
and polishing rounds; any default can be overridden on the command line.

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
# 1) Nanopore raw metagenome, 8 threads, ~50 Mb community
rustyfly --nano-raw reads.fastq.gz -o asm_nano --meta -g 50m -t 8

# 2) Nanopore R10 (high-quality) single isolate, ~5 Mb
rustyfly --nano-hq ont_q20.fq -o asm_hq -g 5m -t 8

# 3) PacBio HiFi metagenome (no polishing needed for HiFi)
rustyfly --pacbio-hifi hifi.fastq.gz -o asm_hifi --meta -g 120m -t 16

# 4) PacBio CLR raw reads with a larger minimum overlap
rustyfly --pacbio-raw clr.fasta -o asm_clr -g 8m -m 3000 -t 8

# 5) Nanopore metatranscriptome (keeps isoforms / short transcripts)
rustyfly --nano-raw rna_ont.fq.gz -o asm_meta_rna --rna -t 8

# 6) Combine several input files (lanes / runs)
rustyfly --pacbio-hifi run1.fq.gz run2.fq.gz run3.fq.gz -o asm_all -t 16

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
| `-k, --kmer N` | Minimizer *k* (5..=31) |
| `-i, --iterations N` | Consensus polishing rounds |
| `--min-coverage N` | Minimum contig depth to keep |
| `--max-divergence F` | Max overlap divergence accepted (0..1) |
| `--meta` | Metagenomic mode (uneven coverage) |
| `--rna`, `--metatranscriptome` | Metatranscriptomic mode (keep isoforms) |
| `--keep-haplotypes` | Do not collapse divergent bubbles |
| `-a, --min-allele-freq F` | Minor-allele freq for phasing SNPs (default 0.20) |

Inputs may be **FASTA or FASTQ**, plain or **gzip-compressed** (auto-detected).

---

## 📂 Outputs

| File | Description |
|------|-------------|
| `assembly.fasta` | Final assembled contigs |
| `assembly_graph.gfa` | Assembly graph in **GFA v1** (segments + links) |
| `assembly_info.txt` | Per-contig table: `length`, `coverage`, `circular`, `repeat`, `mult`, `graph_path` |
| `strains.fasta` | *(phase mode)* per-strain consensus sequences with read & SNP counts |

---

## 🏗️ Architecture

A two-crate Cargo workspace:

```
rustyfly/
├── rustyfly-core/        # library — all algorithms, #![forbid(unsafe_code)]
│   └── src/
│       ├── seq.rs          # FASTA/FASTQ(.gz) parsing, 2-bit codec, revcomp
│       ├── minimizer.rs    # canonical (k,w) minimizer sketching
│       ├── overlap.rs      # all-vs-all overlap, chaining, mash divergence
│       ├── align.rs        # banded global alignment
│       ├── graph.rs        # repeat graph, transitive reduction, unitigs, GFA
│       ├── consensus.rs    # anchored read layout + pileup polishing
│       ├── phase.rs        # SNP calling + union-find strain clustering
│       ├── repeat.rs       # read-recruitment coverage & multiplicity
│       ├── meta.rs         # coverage-based finishing (meta / rna / isolate)
│       ├── config.rs       # per-read-type parameter presets
│       ├── stats.rs        # N50, assembly_info, fasta writers
│       └── assembly.rs     # end-to-end pipeline driver
└── rustyfly-cli/         # binary `rustyfly`
    └── src/
        ├── main.rs         # dispatch + I/O
        ├── cli.rs          # hand-rolled argument parser
        ├── banner.rs       # ASCII banner
        └── doctor.rs       # 8-point environment & pipeline self-check
```

---

## 🧪 Reproducibility & constraints

- **MSRV: rustc 1.75** (builds with the `apt` toolchain; no `rustup`).
- Dependencies pinned in `Cargo.lock`; only `flate2` (gzip) and `rayon` (threads) are used.
- `#![forbid(unsafe_code)]` on the core crate.
- No network access, no microservices, no shell-outs at runtime.
- `testdata/gen.py` generates a small synthetic 2-genome community (one linear strain pair,
  one circular genome, a shared repeat) for smoke-testing assembly and phasing.

---

## 📊 Benchmark

A simple 3-organism synthetic metagenome with **uneven coverage** (the metagenomic
hallmark): orgA 50 kb @ 40×, orgB 35 kb @ 25×, orgC 25 kb @ 15× — 110 kb of truth,
440 ONT-like reads (3–12 kb, ~5 % error, 29.5× overall). Every tool run single-core.
Assemblies scored against the known truth with `minimap2 -x asm10` (genome fraction =
union of truth covered; identity = gap-compressed, indel runs counted once).

| Assembler | Contigs (truth = 3) | Total bp | Largest | N50 | Genome frac. | Gap-comp. id. | Wall | Peak RAM |
|-----------|:-------------------:|---------:|--------:|------:|:------------:|:-------------:|-----:|---------:|
| **RustyFly** 1.0 | **3** | 108,815 | 49,810 | 34,874 | **98.8 %** | 99.21 % | **4.2 s** | 107 MB |
| Flye 2.9.6 (metaFlye) | 3 | 107,356 | 49,819 | 34,879 | 97.5 % | 99.88 % | 31.7 s | 579 MB |
| Raven 1.8.3 | 3 | — | — | — | 92.9 % | **100.0 %** | 8.9 s | **52 MB** |

All three recover the correct **3 contigs**. RustyFly gives the **most complete**
assembly (98.8 % of truth, including 96 % of the low-abundance 15× organism, where
Raven recovers only 82 %) and is the **fastest**, at a small cost in residual indels
(99.21 % vs Flye 99.88 % / Raven 100 %) — RustyFly's pileup polisher runs fewer
correction passes than Flye's repeat-graph polisher or Raven's built-in Racon.

> Notes. On a 3.9 GB single-core box, Flye's default k=17 flat k-mer counter needs
> 8 GiB (`4^17/2`) and its consensus `samtools sort` requests 4 GB; both were lowered
> (k=15 → 512 MiB; sort → 1×512 MiB) to fit. **Canu 2.2** is HPC-oriented and could not
> complete here — its read-correction stage requires ≥ 6 GB and its overlap/meryl stages
> impose multi-thread, multi-GB floors that exceed this environment. Numbers above are
> measured, not estimated; tools that did not finish are reported as such rather than
> filled in.

---

## 📜 Citation

If you use RustyFly, please cite:

```bibtex
@software{white2026rustyfly,
  author  = {White III, Richard Allen},
  title   = {{RustyFly}: a pure-Rust long-read metagenomic and
             metatranscriptomic assembler with strain phasing},
  year    = {2026},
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

@article{vaser2021raven,
  author  = {Vaser, Robert and {\v{S}}iki{\'c}, Mile},
  title   = {Time- and memory-efficient genome assembly with Raven},
  journal = {Nature Computational Science},
  volume  = {1}, number = {5}, pages = {332--336}, year = {2021}
}

@article{koren2017canu,
  author  = {Koren, Sergey and Walenz, Brian P. and Berlin, Konstantin and
             Miller, Jason R. and Bergman, Nicholas H. and Phillippy, Adam M.},
  title   = {Canu: scalable and accurate long-read assembly via adaptive
             k-mer weighting and repeat separation},
  journal = {Genome Research},
  volume  = {27}, number = {5}, pages = {722--736}, year = {2017}
}
```

---

## ⚖️ License

Released under **CC-BY-NC-4.0** (Creative Commons Attribution-NonCommercial 4.0 International).
See [LICENSE](LICENSE).

© 2026 Richard Allen White III · RAW Molecular Systems LLC · RAW Lab, UNC Charlotte
