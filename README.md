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

RustyFly 1.2 removes the 32-bit and stack limits that crashed 1.1 on 32 Gb and 104 Gb read
sets and keeps every memory-heavy stage within `--max-mem` (packed reads, batched indexes,
grouped polishing), from a single bacterium to **large eukaryotic genomes**; assembles
**diploid, repeat-rich genomes** to chromosome-scale contigs
(haplotype bubbles popped instead of broken, haplotigs purged, overlapping contig ends joined
only where the sequence is unique and the same locus); and handles **raw and accurate reads of
both platforms**, uneven-coverage **metagenomes** (plasmids, phages and organelles at hundreds
of times the depth of their hosts) and **metatranscriptomes**. See
[What changed in 1.2](#-what-changed-in-12) and [Benchmark](#-benchmark).

```mermaid
flowchart LR
    A[Long reads<br/>FASTA / FASTQ / gz<br/>PacBio BAM rq filter] --> R[Packed 2-bit read store]
    R --> B[Batched bucketed minimizer index<br/>sized to --max-mem]
    B --> C[All-vs-all overlaps<br/>drift-tolerant DP chaining<br/>repeat & divergence filters]
    C --> D[Chimera detection<br/>breakpoint clusters]
    D --> E[String graph<br/>containment, transitive reduction,<br/>false-overlap pruning, tips, bubbles]
    E --> F[Unitig layout<br/>anchor-exact splicing<br/>circular closure]
    F --> G[Read bridging<br/>unique, uncontested placements]
    G --> H[Consensus polish<br/>contig groups, homopolymer-run model,<br/>quality-weighted votes, contig-end votes]
    H --> P[Haplotig purge<br/>isolate mode]
    P --> O[End-overlap joining<br/>unique, same-locus overlaps;<br/>read-around circles finished]
    O --> I{Mode}
    I -->|assemble| J[assembly.fasta<br/>assembly_graph.gfa<br/>assembly_info.txt]
    I -->|phase| K[SNP calling +<br/>read clustering] --> L[strains.fasta]
```

---

## ✨ Features

- 🧬 **Long-read overlap assembly** — bucketed minimizer index → all-vs-all overlaps
  (minimap2-style DP chaining that follows the diagonal drift of long noisy reads) → Myers
  string graph (containment removal, transitive reduction, repeat-induced false-overlap pruning
  that leaves haplotype bubbles to the bubble popper, tip cutting that never erodes a molecule
  end, bubble popping up to structural-variant size) → unitigs spliced at **exact shared k-mer
  anchors** (no duplicated or missing bases at read junctions) with **exact circular closure**.
- 🐘 **Large genomes in bounded memory** — reads packed at 2 bits/base (+2-bit quality bins);
  overlap index built in batches and polishing done in contig groups, both sized to `--max-mem`
  (detected from RAM and cgroup/SLURM limits by default); all index offsets 64-bit.
- 🎚️ **Self-calibrating** — the overlap divergence threshold follows the data (raw R9, CLR,
  R10/Q20, HiFi alike), repeat-only overlaps are rejected by anchor depth, and frequent
  minimizers are *rescued* where a read has nothing else, so deep plasmids, phages, organelles
  and highly expressed transcripts still assemble.
- ✂️ **Chimera detection** — reads joining two unrelated molecules are found from clusters of
  internal-alignment breakpoints with no spanning overlap, and kept out of the layout.
- 🌉 **Read bridging** — contig ends joined (or a contig closed into a circle) when ≥ 2 reads
  align, with consistent gap lengths, into sequence that is unique in the whole assembly on
  both sides, and no read segment used aligns comparably well anywhere else.
- 🔗 **End-overlap joining** (isolate mode) — after haplotig purging, two contigs whose ends
  overlap in sequence found nowhere else in the assembly, colinearly, from one terminus to the
  other and at allelic identity (≥ 85 % of all k-mers shared at the chained offset; repeat
  copies differ more) are joined at a shared k-mer in the middle of the overlap. Spans the
  forks left by structural variants and satellite / rDNA arrays both contigs end inside.
- 🎯 **Quality-aware, homopolymer-aware consensus** — every read (contained reads included) is
  placed on the draft, aligned between exact anchors, indels left-normalized, votes weighted by
  base quality; each homopolymer run gets the length most likely under a length-error model
  learned from the data in every round, and an insertion reported at shifted columns by noisy
  reads is pooled; reads spanning the origin of circular contigs are used, and a read that runs
  off the end of a linear contig also votes on that end, so contig termini are polished too.
- 🧹 **Haplotig purging** (isolate mode) — half-depth duplicate contigs of the other haplotype
  go to `haplotigs.fasta`; circular elements read through more than once (linear contigs
  several turns long, or several copies) are cut to one exact turn and merged.
- 📦 **Native PacBio BAM input** — BGZF inflated in parallel, `rq` filter (`--min-rq`,
  default 0.99 for `--pacbio-hifi`), secondary/supplementary records skipped.
- 🦠 **Metagenomic mode** (`--meta`) — uneven-coverage-aware finishing that keeps low-depth genomes.
- 🧫 **Metatranscriptomic mode** (`--rna` / `--metatranscriptome`) — preserves isoforms and short
  transcripts; copies of one transcript (reads of a very highly expressed gene that stay
  unconnected, 5′-truncated copies, cDNA concatemers) are collapsed before polishing, so their
  reads polish one representative.
- 🧩 **Strain phasing** (`rustyfly phase`) — SNP columns are called on every contig, reads that
  share SNP columns and agree at them are linked into clusters, and clusters that overlap and
  differ consistently are written to `strains.fasta` as strains, each with its own consensus
  over the span it covers; clonal contigs, whose SNP calls are read errors, stay whole. Work
  grows with contig length × depth.
- 🩺 **`doctor` subcommand** — eight self-checks (toolchain, temp I/O, gzip, thread pool, sketching,
  alignment, end-to-end assembly, strain separation) that prove the install actually runs.
- 📊 **Progress log with time, current and peak memory per stage and per polishing round**.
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

# 6) Large eukaryote (2.3 Gb, ONT R10, 100+ Gb of reads) on a 256 GB node
rustyfly --nano-hq reads/*.fastq.gz -o asm_euk -g 2.3g -t 48 --max-mem 230g

# 7) Combine several input files (lanes / runs / formats)
rustyfly --pacbio-hifi run1.bam run2.fq.gz -o asm_all -t 16

# 8) Strain phasing of a nanopore metagenome
rustyfly phase --nano-hq reads.fq.gz -o phased --meta -a 0.15 -t 8

# 9) Verify the install end-to-end (runs a tiny internal assembly)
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
| `--max-divergence F` | Max overlap divergence (0..1); disables the data calibration |
| `--max-mem SIZE` | Memory ceiling (`64g`); default: available RAM / cgroup / job limit |
| `--batch-size SIZE` | Read bases per overlap-index batch; default from `--max-mem` |
| `--max-overlaps N` | Overlaps kept per read, longest first (default 16× depth, 256..4096) |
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
| `haplotigs.fasta` | *(isolate mode, if any)* duplicated other-haplotype contigs moved out of the primary assembly |
| `strains.fasta` | *(phase mode)* every contig, either unchanged or as its strains: each strain's consensus over the span it covers (`span=` on the parent contig), with read and SNP counts |

Setting `RUSTYFLY_DEBUG=<dir>` additionally writes the read-level string graph after every
simplification stage and the read path of every unitig, and logs every contig-join decision.
`RUSTYFLY_OVERLAP_CACHE=<file>` (developer option) saves the all-vs-all overlaps on the first
run and reloads them on later runs over the same reads, so layout and later stages can be
re-run without recomputing overlaps; delete the file when changing overlap parameters.

---

## 🏗️ Architecture

A two-crate Cargo workspace:

```
rustyfly/
├── rustyfly-core/        # library — all algorithms, #![forbid(unsafe_code)]
│   └── src/
│       ├── seq.rs          # FASTA/FASTQ(.gz) + BAM (parallel BGZF) readers, rq filter, revcomp
│       ├── store.rs        # packed 2-bit read store, pipelined loaders
│       ├── minimizer.rs    # canonical (k,w) minimizers, O(n) window minimum, hash map type
│       ├── index.rs        # bucketed minimizer index (u64 offsets, no whole-array sort)
│       ├── overlap.rs      # batched all-vs-all overlaps, DP chaining, rescue, chimera detection
│       ├── align.rs        # banded global alignment
│       ├── graph.rs        # string graph, simplification, anchor-exact unitig layout, GFA
│       ├── bridge.rs       # contig-end joins: read bridging, sequence end overlaps, circularization
│       ├── consensus.rs    # read placement, run-length-aware pileup polishing, contig groups
│       ├── purge.rs        # haplotig purging, transcript-copy collapse
│       ├── phase.rs        # SNP calling + union-find strain clustering
│       ├── repeat.rs       # coverage baseline, multiplicity, repeat flags
│       ├── meta.rs         # coverage-based finishing (meta / rna / isolate)
│       ├── config.rs       # per-read-type parameter presets
│       ├── sys.rs          # memory limits (RAM, cgroup v1/v2), RSS
│       ├── stats.rs        # N50, assembly_info, fasta writers
│       └── assembly.rs     # end-to-end pipeline driver
└── rustyfly-cli/         # binary `rustyfly`
    └── src/
        ├── main.rs         # dispatch, streamed I/O, per-stage time + RSS log
        ├── cli.rs          # hand-rolled argument parser
        ├── banner.rs       # ASCII banner
        └── doctor.rs       # 8-point environment & pipeline self-check
```

---

## 🔧 What changed in 1.2

### The two crashes on large inputs (`--nano-hq … -g 2.3g -t 48`, 32 Gb and 104 Gb)

| # | 1.1 failure | Root cause | Fix in 1.2 |
|---|-------------|-----------|------------|
| 1 | `thread '<unknown>' has overflowed its stack` (SIGABRT) | `par_sort_unstable` over **every** minimizer hash of the read set (billions) on rayon's default 2 MiB worker stacks | No whole-array sort anywhere: entries are scattered by hash prefix into MB-sized parts that are sorted independently (bounded stack); rayon workers get 64 MiB stacks (or `RUST_MIN_STACK` if larger). The contig index used for polishing/bridging is built the same way |
| 2 | `index out of bounds` at `overlap.rs:175` (exit 101) | `u32` posting offsets/fill counters wrapped past 4,294,967,295 postings (~24 Gb of reads) | All index offsets are `u64` (prefix table + part bases); no 32-bit counter of postings remains. Independently of that, the index is now built in **batches** sized to memory, so a 104 Gb read set never needs one 19-billion-posting index |

### Scaling to large eukaryotic genomes

- **Packed read store**: 2-bit bases + 2-bit quality bins + sparse `N` runs → 0.5 byte/base
  (0.25 for FASTA); 104 Gb of reads ≈ 52 GB instead of ≈ 210 GB as text records.
  Decompression and parsing run on separate threads.
- **Batched overlap index**: targets are indexed a few Gb at a time (size from `--max-mem`, or
  `--batch-size`); every read with a smaller id queries each batch, so every pair is still
  examined exactly once. Repeat cutoffs come from an exact count over a uniform 1/64–1/256
  sample of minimizer hashes across all reads and are scaled to each batch. Batches are of
  equal size, so the plan — and the assembly — changes only when the number of batches does,
  not with every fluctuation of free memory, and no small remainder batch gets noisy cutoffs.
- **Grouped polishing**: contigs are polished in groups sized to memory (≈ 95 bytes per contig
  base measured on 30× nanopore data, budgeted at 100); reads are first assigned to contigs
  with a sparse index, and a read that runs off a contig end in another group joins that group
  as a guest (it votes, but counts towards no depth), so group boundaries do not leave contig
  ends under-polished. Insertion evidence is pruned with its weight kept per inserted length,
  so pruning never changes a call.
- Reads shorter than the minimum overlap skip the overlap stage; graph arcs are only built for
  reads that are not contained; FASTA/GFA are streamed; the contig table is O(n) (was O(n²)).
- **Memory limit detection** reads `/proc/meminfo` and cgroup v1/v2 limits (SLURM, PBS,
  containers) and uses 85 % of the smaller.

### Any read type, any rawness

- **DP chaining** (minimap2-style, per-step diagonal tolerance) replaces the fixed diagonal
  window: long raw reads drift by 2–3 % against each other, which truncated 50 kb overlaps and
  fragmented raw-read assemblies (simulated raw R9 *E. coli*: 1.1 gave 6 unitigs, 4 contigs
  covering 97.4 % → **1 contig, 99.997 %**).
- **Divergence threshold calibrated from the data**: overlaps are collected up to a ceiling
  (0.35 raw, 0.15 corrected/R10, 0.08 HiFi) and the threshold set at the 95th percentile of long
  overlaps × 1.25 (never below the preset). Mixed-quality R10 data no longer loses overlaps
  between 95 %-identity reads (simulated R10 *E. coli*: 2 contigs covering 98.5 % with 2
  misjoins → **1 contig, 99.95 %, none**), and CLR data assembles at all (1.1: 20 overlaps
  passed, no contigs → **1 contig, 99.99 %**).
- **Repeat-only overlaps rejected**: an overlap whose anchors all sit above 4× the read's median
  minimizer depth is two reads ending in different copies of a repeat.
- **Homopolymer-aware consensus**: each draft run receives one vote per read for the read's run
  length found there (whatever the base-level alignment did at its edges); a length-error model
  is learned from all runs in every round and ambiguous runs get their maximum-likelihood
  length. Insertions that noisy reads report at shifted columns are pooled (simulated raw R9,
  all 1.2 changes together: 10,569 → 2,533 errors, QV 23.7 → 30.4).
  Next to a heterozygous/strain-split column only a clear plurality changes a length.
- Chimera junction slack follows the measured anchor spacing; alignment cost per segment is
  bounded; read placement weighs hits by 1/occurrence so duplicated loci are polished too.

### Metagenomes, organelles, plasmids, phages, transcripts

- **Frequent-minimizer rescue**: minimizers above the soft cutoff (~20 single-copy depths) are
  kept up to 32× that and used only where a read window has no ordinary minimizer — densely for
  reads from a deep locus. A 600× phage and a 750× plasmid (simulated metagenome) and a 590×
  mitochondrion (simulated eukaryote) come out as single circles next to 3–100× hosts.
- **Per-read overlap cap** (longest first) bounds time and memory in extreme-depth loci, and
  containments seen in dropped overlaps are kept, so deep loci still collapse to one copy.
- **Read-around circles**: reads longer than a small circular molecule (organelle, plasmid,
  phage) can leave it as linear contigs one or more turns long, several times over. A contig
  whose turns (≤ 100 kb) are identical is cut to one exact turn and marked circular when it is
  deep (≥ 3× the bulk depth) or came out more than once; circular copies of one molecule are
  merged and linear fragments made of its k-mers absorbed, with coverage summed (a nuclear
  contig that starts and ends in copies of a duplication is neither deep nor identical across
  the copies).
- Circular contigs that are several copies of one unit (an organelle read through twice) are
  collapsed; RNA mode emits isolated full-length reads (each transcript's representative),
  uses a strict containment order (no containment cycles among equal-length reads), and
  collapses copies of one transcript before polishing: a contig aligned over ≥ 90 % of its
  length, colinearly and without an exon-sized gap, to a longer one is dropped and its reads
  polish the kept copy; isoforms (exon skipped or added, other ends) stay; cDNA concatemers
  never serve as the representative.
- A read of an extremely deep locus (thousands of candidate partners) chains only its
  best-supported 4× per-read-cap candidates; the rest could not survive the cap anyway.

### Strain phasing

The 1.1 phaser compared every pair of a contig's reads at every SNP column (quadratic in the
number of reads), kept every read's alignment in memory (8 bytes per aligned base), and wrote
any two read clusters as strains: a clonal genome whose reads share a few errors came out as
several full-length "strains" padded with the contig sequence, in hash order. Now:

- Candidate pairs come from a sweep over reads sorted by their first SNP column (only reads
  covering common columns can be compared) and are scored in parallel; alignments are recomputed
  in bounded batches for each pass, so memory per contig is 20 bytes per base plus the reads'
  alleles at SNP columns.
- A SNP column needs ≥ 3 reads carrying the second allele (and at least the `-a` fraction) and
  must not be an indel-noise column; two reads are linked only if they share at least half of
  the shorter read's SNP columns and agree at most of them.
- Two clusters are strains only if each has ≥ 5 reads and, where both call alleles, they differ
  at ≥ 3 columns and at more columns than they agree. Each strain is written over the span its
  reads cover (ends trimmed to ≥ 3 of its reads); output order is deterministic.
- Contig sequence that a strain's reads skip while other reads cover it — a deletion in that
  strain too long to align (> 4 kb) — is left out of the strain instead of being copied from
  the contig (its breakpoints can be off by a few bases). Not yet handled: an insertion of a
  strain relative to the contig is added only where its reads agree on the exact inserted
  bases, so insertions longer than a few tens of bases are missing from the strain sequence.

On the simulated metagenome of the [benchmark](#-benchmark), phasing takes 58 s and recovers
both 25× strains exactly; the 1.1 phaser was stopped unfinished after 11 minutes. On
synthetic reads with 2–14 % random substitutions (30 kb genome, 3 kb reads, 10–40× in total,
10 seeds each) it split none of 150 clonal genomes, and it separated every 0.3 % and 1 %
divergent strain pair at ≤ 4 % substitutions, and at 6.7 % from 20× upward; at 10–14 % it
needs 20–40× and still misses some pairs.

### Diploid / repeat-rich genomes

Before the changes below, the simulated diploid genome of the [benchmark](#-benchmark) came out
in 17 contigs that overlapped their neighbours by 30–110 kb, with the other haplotype of each
junction as a separate contig, and one segmental duplication joined two distant parts of a
chromosome (NG50 3.19 Mb; now 6.99 Mb, no misjoin). Each cause, and its fix:

- **Haplotype bubbles are popped, not broken.** At a heterozygous structural variant the reads
  of the two haplotypes stop overlapping, and the fork read often overlaps the first read of one
  haplotype by much less than the other's. False-overlap pruning (drop arcs below 0.5–0.7× the
  best overlap) cut that branch off, leaving the haplotype as a dangling path. An arc is now kept
  when its branch rejoins the best branch within 100 kb at about the same distance and is not
  reachable from it — then the bubble popper resolves it. Bubbles up to 100 kb whose branches
  differ by ≤ 12 kb are popped; repeat tangles (larger differences, cycles) are not.
- **Molecule ends are not eroded.** Tip cutting runs after every pruning round; a dead end is now
  removed only if another branch into the same junction runs on into the graph or reaches further
  back. At a chromosome end or a coverage gap every branch is such a short dead end, and the one
  reaching furthest is kept (simulated CLR *E. coli* with a linear reference: the contig now runs
  end to end).
- **Read bridging trusts only unambiguous placements.** Anchors must be unique in the *whole*
  assembly, not only among contig ends, and a bridging read whose segment also aligns at least
  half as well elsewhere is not used: in unpolished unitigs a segmental-duplication copy can look
  unique where the layout read of the other copy has errors — the cause of the misjoin. Equal
  support for two partners is ambiguous; join decisions no longer depend on hash order.
- **Contig ends are polished.** Each read counted only on the contig it shares most sequence
  with, so where two contig ends overlap, the last read length of each was polished from a
  dwindling share of reads (2–3 % error over the last 10–30 kb). A read is now also aligned to a
  linear contig end it runs off (isolate mode; not across strains or isoforms).
- **Overlapping contig ends are joined** after haplotig purging (see Features): unique k-mers,
  colinear, terminus to terminus, ≥ 85 % of all k-mers shared at the chained offset (allelic
  sequence or the same array; paralogous repeat copies differ by ≥ 1 %), each end the other's
  clear best partner, spliced at a shared k-mer so no unpolished sequence enters.
- **Haplotig purging** moves half-depth contigs that are ≥ 80 % contained in a longer contig (and
  full-depth ones ≥ 98 % contained) to `haplotigs.fasta`.
- Bubble-popping bug fixed: a vertex could be re-queued once per extra in-arc, growing the sweep
  exponentially in repeat tangles (out-of-memory on a 30 Mb repeat-rich genome).

Memory stays bounded at every new step: the whole-assembly indexes used for bridging, end
joining, purging and read assignment thin their minimizers until they fit an eighth (a quarter
for read assignment) of the memory limit.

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
- Deterministic: repeated runs (FASTQ or BAM input) give bit-identical assemblies for a given
  thread count and memory plan. The number of overlap-index batches and polishing groups follows
  the memory limit (batches are equal-sized, so small changes in free memory do not change the
  plan); fix it with `--max-mem` / `--batch-size` when comparing runs across machines.
- No network access, no microservices, no shell-outs at runtime.
- `testdata/gen.py` generates a small synthetic 2-genome community (one linear strain pair,
  one circular genome, a shared repeat) for smoke-testing assembly and phasing.

---

## 📊 Benchmark

Every number below is measured, none estimated. One machine (2 vCPU, 7.8 GB RAM), every run
`-t 2`, all runs strictly sequential with nothing else running, all in one session
(2026-11-25/26; RustyFly 1.1 run at its start and end took 28.8 s and 29.9 s on the HiFi data,
so machine speed was stable). Flye 2.9.6 with its stock settings. Flye's raw-read modes
(`--nano-raw`, `--pacbio-raw`) abort at start-up with `std::bad_alloc` on this machine (their
k-mer counter allocates a fixed table larger than the RAM); to compare at all, Flye was also run
with that one counter switched to its sparse variant (`_kmerCounter.count(false)`, marked
*Flye-nf*); nothing else in Flye was changed. Peak RAM is the maximum resident set size.

### Real data: PacBio HiFi, *E. coli* K-12 MG1655

| | |
|---|---|
| Run | PacBio Sequel II, `ccs` 6.2.0 + `lima` (96-plex microbial plate), one barcode |
| Input | unaligned BAM, 444 MB (with kinetics) → 13,085 reads, 118.8 Mb, all `rq ≥ 0.99` (25.6×), read N50 10.0 kb |
| Reference | NC_000913.3 (*E. coli* K-12 MG1655, 4,641,652 bp) |

| | Flye 2.9.6 | RustyFly 1.1 | **RustyFly 1.2** (FASTQ) | **RustyFly 1.2** (BAM) |
|---|:---:|:---:|:---:|:---:|
| Contigs | 1, circular | 1, circular | **1, circular** | **1, circular** |
| Chromosome length | 4,638,970 bp | 4,638,970 bp | 4,638,970 bp | 4,638,970 bp |
| Differences from NC_000913.3 | 11 | 11 (the same) | 11 (the same) | 11 (the same) |
| Assembler-specific errors | 0 | 0 | **0** | **0** |
| Wall time | 3 min 25.9 s | 30.1 s (repeats 28.8, 29.9 s) | **29.8 s** (repeats 30.1, 31.0 s) | 32.1 s (1.1: 33.6 s) |
| Peak RAM | 1,125 MB | 503 MB | **467 MB** | 514 MB (1.1: 512 MB) |

All four chromosomes are **identical base for base** (they differ only in where the circle
starts). They differ from NC_000913.3 at the same 11 sites (4 SNPs, 2 insertions totalling
182 bp, 5 deletions totalling 2,864 bp, including IS-sized deletions of 776, 776 and 1,199 bp);
the reads carry the assembly allele, so these are differences of this isolate from the reference
strain record, not assembly errors. RustyFly 1.2 is **6.9× faster** than Flye in **41 % of its
memory** — the same speed as 1.1 here, with 7 % less memory.

### Coverage stress test

Random read subsamples of the HiFi data (fixed seed, identical input to every tool), scored
against the verified chromosome above. QV = −10·log₁₀(error bp / covered bp); 69.7 is the
ceiling for a zero-error 4.64 Mb assembly.

| Depth | Assembler | Contigs | Genome covered | Errors | QV | Wall | Peak RAM |
|:-----:|-----------|:-------:|:--------------:|-------:|:--:|-----:|---------:|
| 15× | Flye | 1 (circular) | 100 % | **0** | **69.7** | 2:14.8 | 1,050 MB |
| 15× | RustyFly 1.1 | 1 (circular) | 100 % | 1 | 66.7 | 14.2 s | 360 MB |
| 15× | **RustyFly 1.2** | 1 (circular) | 100 % | 1 | 66.7 | 15.7 s | **351 MB** |
| 10× | Flye | 3 | **100 %** | 28 | 52.2 | 2:08.8 | 847 MB |
| 10× | RustyFly 1.1 | **2** | 99.87 % | 4 | 60.6 | **9.2 s** | **298 MB** |
| 10× | **RustyFly 1.2** | **2** | 99.87 % | **2** | **63.6** | 10.8 s | 353 MB |
| 8× | Flye | 10 | 99.35 % | 61 | 48.7 | 1:17.0 | 716 MB |
| 8× | RustyFly 1.1 | 5 | **99.74 %** | **39** | **50.7** | **7.5 s** | **303 MB** |
| 8× | **RustyFly 1.2** | **4** | **99.74 %** | 43 | 50.2 | 8.3 s | 331 MB |

Where Flye is ahead: at 15× its chromosome has no error, while RustyFly 1.2 calls one T
homopolymer a base too long (TTTT for TTT; 1.1's one error was a different site); at 10×
RustyFly leaves out 6.1 kb at the *rrnA* operon, which only one read spans — RustyFly does not
join contigs on single-read evidence, while Flye keeps the repeat copy at a contig end. At 8×,
1.2 makes 4 more errors than 1.1 but one contig fewer and 7.2 kb less duplicated sequence.

### Simulated *E. coli*, other read types

Badread v0.4.2 from NC_000913.3 (Badread treats the reference as linear: no read spans the
origin, so no assembler can close the circle). R10: `nanopore2023` models, mean identity 97 %,
6,882 reads, 103.4 Mb (22×), N50 21.8 kb. Raw R9: `nanopore2020`, identity 89 % (max 95 %),
11,818 reads, 139.3 Mb (30×), N50 17.2 kb. CLR: `pacbio2016`, identity 87 % (max 94 %), 10,123
reads, 139.3 Mb (30×), N50 18.5 kb. Errors = mismatch and indel events against the reference.

| Reads | Assembler | Contigs | Genome covered | Misjoins | Errors | QV | Wall | Peak RAM |
|-------|-----------|:-------:|:--------------:|:--------:|-------:|:--:|-----:|---------:|
| R10 | Flye | 2 (+ a spurious 6.7 kb circle) | **100 %** | 0 | **1** | **66.7** | 5:27.5 | 1,152 MB |
| R10 | RustyFly 1.1 | 2 | 98.48 % (74 kb duplicated) | 2 | 859 | 35.8 | **31.8 s** | **649 MB** |
| R10 | **RustyFly 1.2** | **1** | 99.95 % | 0 | 4 | 59.7 | 56.9 s | 675 MB |
| raw R9 | Flye | *aborts: `std::bad_alloc`* | | | | | 0.8 s | |
| raw R9 | Flye-nf | 1 | 99.95 % | 0 | 5,971 | 28.7 | 7:15.4 | 3,592 MB |
| raw R9 | RustyFly 1.1 | 4 | 97.45 % | 0 | 10,569 | 23.7 | **59.1 s** | **1,511 MB** |
| raw R9 | **RustyFly 1.2** | **1** | **99.997 %** | 0 | **2,533** | **30.4** | 2:05.9 | 1,760 MB |
| CLR | Flye | *aborts: `std::bad_alloc`* | | | | | 0.8 s | |
| CLR | Flye-nf | 1 | **100.00 %** | 0 | 6,692 | 28.4 | 9:32.3 | 3,591 MB |
| CLR | RustyFly 1.1 | *no contigs (20 overlaps passed)* | | | | | 11.2 s | 1,056 MB |
| CLR | **RustyFly 1.2** | **1** | 99.99 % | 0 | **5,257** | **28.7** | **2:24.3** | **2,091 MB** |

On R10 reads Flye is more accurate (1 error to RustyFly's 4) and 5.8× slower; RustyFly gives
one contig where Flye gives a chromosome plus a 6.7 kb circle that is not in the genome. On raw
reads RustyFly 1.2 makes 2.4× (R9) and 1.3× (CLR) fewer errors than Flye-nf, 3.5–4× faster, in
49–58 % of the memory. RustyFly 1.2 is slower than 1.1 on these reads because it polishes them in 4
rounds instead of 2 (overlapping takes the same time); 1.1's speed came with misjoins,
duplications and, on CLR, no assembly at all.

### Diploid, repeat-rich eukaryote (simulated)

A 30 Mb diploid genome (3 chromosomes of 12, 9.9 and 8.1 Mb; second haplotype with 0.3 % SNPs,
0.03 % small indels and 20 structural variants of 1–10 kb per chromosome; LINE, LTR and SINE
families at 0.5–18 % divergence, two 120–300 kb satellite arrays per chromosome (171 bp unit,
2 % divergence), a 90 kb rDNA array of 9 kb units at 0.2 %, three 20–80 kb segmental
duplications per chromosome at 1–4 %, microsatellites) plus a 16.5 kb mitochondrion. Nanopore
R10-like reads from RustyFly's benchmark simulator: 50,944 reads, 915 Mb (15× per haplotype,
~590× mitochondrion), N50 23.4 kb (max 400 kb), mean 2.0 % error with homopolymer length
errors, 0.5 % chimeric reads. Contigs scored against haplotype 1 (coverage, misjoins = a
contig jumping by > 10 kb, to another chromosome or strand) and errors against the better
haplotype per contig. Haplotype switches at heterozygous SVs, which every collapsed assembly
makes, are not counted as misjoins. The haplotypes differ at ~3.3 sites per kb, so a collapsed
contig that takes either allele at random differs from either haplotype at ~1.65 per kb — the
level all three assemblers reach.

| | Flye 2.9.6 | RustyFly 1.1 | **RustyFly 1.2** | **RustyFly 1.2** `--max-mem 2g` |
|---|:---:|:---:|:---:|:---:|
| Contigs | 15 | 39 | **6** | **5** |
| Largest contig | 8.10 Mb | 3.81 Mb | **11.99 Mb** (chr1, complete) | **11.99 Mb** (chr1) + 8.13 Mb (chr3), complete |
| NG50 / NG90 | 6.96 / 2.15 Mb | 1.33 / 0.29 Mb | 6.99 / 2.92 Mb | **8.13 / 6.99 Mb** |
| Haplotype 1 covered | 99.76 % | 91.26 % | **99.98 %** | **99.98 %** |
| Misjoins | 0 | 2 | 0 | 0 |
| Errors per kb (best haplotype) | **1.603** | 1.932 | 1.619 | 1.623 |
| Mitochondrion | 32.5 kb circle (two copies) | 16.5 kb circle, exact (and a false 1.67 Mb nuclear circle) | **16.5 kb circle, exact** | **16.5 kb circle, exact** |
| Wall time | 40:19.6 | **6:06.3** | 10:50.7 | 11:51.4 |
| Peak RAM | 2,958 MB | 4,404 MB | 3,460 MB | **1,878 MB** (limit 1,907 MB) |

RustyFly 1.2 is 3.7× faster than Flye, with less than half of Flye's contigs and chromosome 1
complete (chromosomes 1 and 3 with `--max-mem 2g`). Where Flye is ahead: 1 % fewer errors per
kb, and less memory than RustyFly's default run, which uses what is free — with `--max-mem 2g`
RustyFly stays under the limit. The two RustyFly 1.2 runs differ because the memory limit
changes the overlap batch plan (2 batches by default, 4 at 2 GB); both are deterministic. The
remaining breaks are at chromosome 2's segmental duplication and chromosome 3's second
satellite array. 1.1 was faster but left 8.7 % of the genome out, broke it into 39 contigs and
made 2 misjoins; earlier 1.2 builds without the haplotype changes gave 17 contigs (NG50
3.19 Mb) and one misjoin through a segmental duplication.

`rustyfly phase` on the same reads (same assembly, bit for bit) splits 4 of the 5 nuclear
contigs (27.2 Mb) into **27 haplotype blocks: 52.2 Mb, block N50 3.10 Mb**, each matching one
haplotype over its whole aligned length, with **0.127 differences per kb** from that haplotype
(0.107 substitutions, 0.020 small indels) against 1.599 for the collapsed contigs. Structural
variants are not phased: 39 indels of 0.9–9 kb remain in the blocks (22 where a block keeps
sequence its haplotype lacks, 17 where it lacks sequence its haplotype has). The 2.92 Mb contig
stays whole. Phasing adds 3:57 and 94 MB (14:57.2 and 3,554 MB in all).

### Metagenome (simulated)

Eight genomes (1–5 Mb, GC 32–68 %, 3–100× deep, each with rRNA-like operons and IS-like
elements), a second strain of one of them (99 % ANI), two plasmids (60 kb at 150×, 8 kb at
750×) and a 45 kb phage at 600×. Nanopore R10-like reads: 36,448 reads, 436.5 Mb, N50 15.6 kb,
mean 2.0 % error. Each cell: share of the member covered · contigs · errors per 100 kb (against
the member each contig block matches best). Circularity from each assembler's own contig table.

| Member | Length | Depth | Flye `--meta` | RustyFly 1.1 | **RustyFly 1.2** |
|--------|-------:|------:|:---:|:---:|:---:|
| sp1 | 1.0 Mb | 100× | 100 % · 1 circular · 0.0 | 100 % · 1 circular · 0.0 | 100 % · 1 circular · 0.1 |
| sp2 | 1.5 Mb | 50× | 100 % · 1 circular · 0.0 | 100 % · 1 circular · 0.0 | 100 % · 1 circular · 0.0 |
| sp3 + sp3b (strains) | 2 × 2.0 Mb | 25× + 25× | 1 circular, mixed · 483 / 459 | 1 circular, mixed · 491 | 1 circular, mixed · 492 |
| sp4 | 2.5 Mb | 15× | 100 % · 1 circular · 0.1 | 100 % · 1 circular · 0.0 | 100 % · 1 circular · 0.0 |
| sp5 | 3.0 Mb | 10× | 99.97 % · 1 · 10.9 | 99.99 % · 1 · 7.1 | 99.99 % · 1 · **6.9** |
| sp6 | 3.5 Mb | 6× | 99.01 % · 9 · 118.5 | **99.28 % · 6** · **74.8** | **99.28 % · 6** · 77.1 |
| sp7 | 4.0 Mb | 4× | 96.13 % · 24 · 394.5 | **98.13 % · 20** · **241.7** | **98.13 % · 20** · 262.3 |
| sp8 | 5.0 Mb | 3× | 53.96 % · **26** · 510.6 | 75.56 % · 28 · **336.4** | **78.42 %** · 30 · 366.2 |
| plasmid | 60 kb | 150× | 100 % · 1 circular, 60,344 bp · 0.0 | 100 % · 1 circular, exact | 100 % · 1 circular, exact |
| plasmid | 8 kb | 750× | 100 % · 1 circular, 31,962 bp · 40.7 | 100 % · 1 circular, exact | 100 % · 1 circular, exact |
| phage | 45 kb | 600× | 100 % · 1 circular, exact | 100 % · 1 circular, exact | 100 % · 1 circular, exact |
| **Contigs / total** | | | 67 / 20.16 Mb | 62 / 21.29 Mb | 64 / 21.43 Mb |
| **Wall / peak RAM** | | | 17:22.2 / **1,576 MB** | **3:47.9** / 2,240 MB | 5:19.2 / 1,973 MB |

Every contig of every assembly belongs to a community member. All three assemblers close
sp1–sp4, both plasmids and the phage as circles; RustyFly gives each small replicon as one exact
turn, where Flye gives the 8 kb plasmid as a 32 kb circle of four copies and repeats 344 bp of
the 60 kb plasmid at its junction. On the 3–10× genomes RustyFly 1.2 covers as much or more
(3×: 78.4 % against 54.0 %) with 28–37 % fewer errors per 100 kb, 3.3× faster than Flye. None
of the three separates the two 25× strains (1.0 % divergent): each assembles one 2.0 Mb circle
that mixes their alleles, 0.46–0.49 % from either strain (Flye's contig matches sp3 best over
81 % of its length and sp3b over 19 %; RustyFly's matches sp3 throughout). `rustyfly phase` on
the same reads splits that contig, and no other, into two strains of 2,000,000 bp that are
**identical to sp3 and to sp3b** (0 differences each, each one complete turn of its circular
genome). Phasing adds 58 s and 58 MB to the assembly run (6:20.9 and 2,031 MB in all). Where
Flye is ahead: 20 % less memory.
Against 1.1, RustyFly 1.2 covers 2.9 points more of the 3× genome but makes 3–9 % more errors
per 100 kb on the 3–6× genomes, and takes 40 % longer: reads with 2 % error now get 4
polishing rounds instead of 2 (the last two change the total length by under 250 bp).

### Metatranscriptome (simulated)

1,569 transcripts (0.5–5 kb, from the community genomes) including 69 isoforms that skip an
internal exon, expressed over four orders of magnitude (up to 4,556×); nanopore cDNA-like reads:
82,214 reads, 150 Mb, N50 2.0 kb, mean 3.0 % error, 0.3 % chimeric. Share of transcripts
recovered over ≥ 90 % of their length, by expression depth:

| Depth | Transcripts | RustyFly 1.1 | **RustyFly 1.2** |
|------:|------------:|:---:|:---:|
| < 1× | 234 | 1.3 % | **21.4 %** |
| 1–3× | 270 | 6.7 % | **64.8 %** |
| 3–10× | 373 | 14.2 % | **86.6 %** |
| 10–100× | 533 | 31.5 % | **92.5 %** |
| ≥ 100× | 159 | 53.5 % | **91.2 %** |
| Isoforms (≥ 90 %) | 69 | 13 | **41** |
| Contigs / wall / peak RAM | | 629 / 2:00.5 / 1,446 MB | 1,255 / 2:48.4 / 2,063 MB |

Mean identity of the recovered transcripts is 99.4–99.8 % above 3×. Flye is not designed for
transcripts and was not run.

### Scaling and determinism

The HiFi run with the overlap index split into 6 batches (`--batch-size 20m`) and with a 1 GB
memory limit gives the **same assembly bit for bit** (MD5 `2f9c2f47a293…`) as the default run
and its repeat; the 6-batch run peaks at 340 MB instead of 467 MB (32.4 s instead of 29.8 s).
On the eukaryote, `--max-mem 2g` keeps the whole run under 1.9 GB (4 index batches, 3 polishing
groups). The large-input crashes of 1.1 (stack overflow; 32-bit posting offsets past ~24 Gb of
reads) are fixed by construction — see [What changed in 1.2](#-what-changed-in-12). The 32 Gb
and 104 Gb runs themselves were not repeated here: the benchmark machine has 7.8 GB of RAM, and
104 Gb of reads alone take ≈ 52 GB packed.

---

## 📜 Citation

If you use RustyFly, please cite:

```bibtex
@software{white2026rustyfly,
  author  = {White III, Richard Allen},
  title   = {{RustyFly}: a pure-Rust long-read metagenomic and
             metatranscriptomic assembler with strain phasing},
  year    = {2026},
  version = {1.2.0},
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
