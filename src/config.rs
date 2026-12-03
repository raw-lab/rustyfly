//! Read-type presets and the tunable parameter bundle threaded through every
//! stage. Values are chosen to match the operating points of the corresponding
//! long-read assembler configurations (k-mer size, error tolerance, overlap
//! geometry) for each platform/chemistry.

/// Supported input read types, mirroring the `--nano-*` / `--pacbio-*` family.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReadType {
    /// ONT pre-R10 raw reads (~10-15% error).
    NanoRaw,
    /// ONT corrected reads (~2% error).
    NanoCorr,
    /// ONT R10 / Q20 high-quality reads (<3% error).
    NanoHq,
    /// PacBio CLR raw reads (~13% error).
    PacbioRaw,
    /// PacBio corrected reads (~2% error).
    PacbioCorr,
    /// PacBio HiFi / CCS reads (<1% error).
    PacbioHifi,
}

impl ReadType {
    /// Human-readable label.
    pub fn label(&self) -> &'static str {
        match self {
            ReadType::NanoRaw => "nanopore-raw",
            ReadType::NanoCorr => "nanopore-corrected",
            ReadType::NanoHq => "nanopore-hq (R10/Q20)",
            ReadType::PacbioRaw => "pacbio-raw (CLR)",
            ReadType::PacbioCorr => "pacbio-corrected",
            ReadType::PacbioHifi => "pacbio-hifi (CCS)",
        }
    }

    /// `true` for the high-accuracy chemistries (HiFi / corrected / Q20).
    pub fn is_hq(&self) -> bool {
        matches!(
            self,
            ReadType::PacbioHifi | ReadType::PacbioCorr | ReadType::NanoHq | ReadType::NanoCorr
        )
    }
}

/// Full tunable parameter set for an assembly run.
#[derive(Clone, Debug)]
pub struct Params {
    /// Read chemistry preset in effect.
    pub read_type: ReadType,
    /// Minimizer k-mer length for read overlapping (1..=31).
    pub k: usize,
    /// Minimizer window length for read overlapping.
    pub w: usize,
    /// Minimizer k used to anchor reads onto contigs during polishing.
    pub polish_k: usize,
    /// Minimizer window used to anchor reads onto contigs during polishing.
    pub polish_w: usize,
    /// Absolute floor for the repeat minimizer-occurrence cutoff.
    pub max_minimizer_occ: usize,
    /// Minimum anchors required to accept a chain.
    pub min_anchors: u32,
    /// Maximum gap (bp) between consecutive chained anchors before the chain is split.
    pub max_jump: u32,
    /// Maximum unaligned overhang (bp) at either end for a proper overlap.
    pub max_overhang: u32,
    /// Minimum fraction of the extended overlap that must be aligned.
    pub overhang_ratio: f32,
    /// Diagonal tolerance (bp) when clustering anchors into one alignment.
    pub diag_eps: u32,
    /// Minimum overlap length (bp).
    pub min_overlap: usize,
    /// Maximum estimated divergence accepted for an overlap.
    pub max_divergence: f32,
    /// Indel slop (bp) when judging transitive overlap triangles.
    pub gap_fuzz: u32,
    /// Minimum per-contig read coverage to keep a contig.
    pub min_coverage: u32,
    /// Number of consensus polishing iterations.
    pub polish_iters: usize,
    /// Minimum PacBio `rq` predicted accuracy for BAM input (0 = no filter).
    pub min_rq: f32,
    /// Metagenomic mode (uneven coverage handling).
    pub meta: bool,
    /// Metatranscriptomic / RNA mode.
    pub rna: bool,
    /// Keep divergent haplotype/strain bubbles instead of collapsing them.
    pub keep_haplotypes: bool,
    /// Optional user genome-size estimate in bp (0 = unknown).
    pub genome_size: u64,
    /// Threads requested.
    pub threads: usize,
    /// Approximate memory ceiling in bytes (0 = detect from the system).
    pub max_mem: u64,
    /// Read bases per overlap-index batch (0 = derived from `max_mem`).
    pub batch_bases: u64,
    /// Overlaps kept per query read, longest first (0 = from read depth).
    pub max_overlaps_per_read: usize,
    /// Contig bases polished together (0 = derived from `max_mem`).
    pub polish_group_bases: u64,
    /// Vote on run-length-encoded reads (homopolymer-aware consensus).
    pub polish_rle: bool,
    /// Shortest draft homopolymer run decided as a whole by the run-length
    /// model (shorter runs column by column).
    pub polish_run_min: u16,
    /// From the third polishing round on, re-vote only around the previous
    /// round's edits, along the reads' tracks.
    pub polish_targeted: bool,
    /// Re-decide uncertain consensus windows by read edit distance.
    pub polish_rescore: bool,
    /// Calibrate `max_divergence` from the data (off when the user sets it):
    /// overlaps are found up to `max_divergence_ceiling`, and the final
    /// threshold follows the observed divergence of true overlaps, never
    /// below the preset value.
    pub auto_divergence: bool,
    /// Upper bound for the calibrated divergence threshold.
    pub max_divergence_ceiling: f32,
}

impl Params {
    /// Construct the default parameters for a given read type.
    pub fn for_read_type(rt: ReadType) -> Self {
        // Baseline (noisy long reads).
        let mut p = Params {
            read_type: rt,
            k: 15,
            w: 5,
            polish_k: 15,
            // Placement window for polishing: w = 8 is as accurate as 5 and
            // ~20% faster per round (E. coli R10: 0 errors either way;
            // R9: 2,480 vs 2,519 errors; metagenome: same calls).
            polish_w: 8,
            max_minimizer_occ: 200,
            min_anchors: 4,
            max_jump: 3000,
            max_overhang: 1000,
            overhang_ratio: 0.8,
            diag_eps: 500,
            min_overlap: 1000,
            max_divergence: 0.15,
            gap_fuzz: 1000,
            min_coverage: 3,
            polish_iters: 2,
            min_rq: 0.0,
            meta: false,
            rna: false,
            keep_haplotypes: false,
            genome_size: 0,
            threads: 1,
            max_mem: 0,
            batch_bases: 0,
            max_overlaps_per_read: 0,
            polish_group_bases: 0,
            polish_rle: true,
            polish_run_min: 3,
            polish_targeted: true,
            polish_rescore: std::env::var_os("RUSTYFLY_NO_RESCORE").is_none(),
            auto_divergence: true,
            max_divergence_ceiling: 0.35,
        };
        match rt {
            // Raw reads: the threshold applies to the *pair*, whose divergence
            // is roughly the sum of both reads' error rates (two 10%-error
            // reads differ by ~20%).
            ReadType::NanoRaw | ReadType::PacbioRaw => {
                p.max_divergence = 0.30;
                p.polish_iters = 4;
                // A raw read's own sequence over a window carries several
                // errors: read-derived candidates are no better than the votes.
                p.polish_rescore = false;
                // At 10-15% error even single bases are better called by
                // their run-length votes (E. coli R9 30x: 2,519 errors vs
                // 4,200; CLR 30x: 5,688 vs 12,032). Accurate reads keep 1-
                // and 2-base runs column-called, which is what holds at low
                // depth (3-6x metagenome members: ~9% fewer errors).
                p.polish_run_min = 1;
                // Targeted rounds cost CLR accuracy (E. coli 30x: 5,579 vs
                // 5,251 errors without them); R9 reads lose less (2,519 vs
                // 2,478 at polish_w 5) and keep them for speed.
                p.polish_targeted = rt != ReadType::PacbioRaw;
            }
            ReadType::NanoCorr | ReadType::NanoHq | ReadType::PacbioCorr => {
                p.k = 17;
                p.w = 10;
                p.polish_k = 15;
                p.polish_w = 8;
                p.max_overhang = 500;
                p.diag_eps = 200;
                p.max_divergence = if rt == ReadType::PacbioCorr {
                    0.04
                } else {
                    0.06
                };
                p.max_divergence_ceiling = 0.15;
                p.gap_fuzz = 200;
                p.min_anchors = 8;
                p.polish_iters = 4;
            }
            ReadType::PacbioHifi => {
                p.k = 19;
                p.w = 15;
                p.polish_k = 17;
                p.polish_w = 8;
                p.max_overhang = 300;
                p.diag_eps = 100;
                p.max_jump = 5000;
                p.min_overlap = 1000;
                p.max_divergence = 0.03;
                p.max_divergence_ceiling = 0.08;
                p.gap_fuzz = 100;
                p.min_anchors = 10;
                // Two pileup rounds: the layout is a mosaic of single-read
                // segments, so consensus is what makes the contigs accurate.
                p.polish_iters = 2;
                p.min_rq = 0.99;
            }
        }
        p
    }

    /// Memory ceiling in bytes: `max_mem` if set, else what the system (or
    /// the enclosing cgroup / job limit) makes available.
    pub fn mem_limit(&self) -> u64 {
        if self.max_mem > 0 {
            self.max_mem
        } else {
            crate::sys::available_memory()
        }
    }

    /// Apply metagenomic adjustments: tolerate uneven coverage and keep
    /// lower-coverage contigs that a single-genome assembler would discard.
    pub fn enable_meta(&mut self) {
        self.meta = true;
        self.min_coverage = self.min_coverage.min(2);
        // Slightly more permissive divergence so related strains still overlap.
        self.max_divergence += 0.02;
    }

    /// Apply metatranscriptomic (RNA) adjustments: transcripts vary wildly in
    /// abundance and length, so we keep short, low-coverage contigs and treat
    /// each transcript independently (no enforced single-copy coverage).
    pub fn enable_rna(&mut self) {
        self.rna = true;
        self.meta = true;
        self.min_coverage = 1;
        self.min_overlap = self.min_overlap.min(500);
        self.keep_haplotypes = true; // isoforms are real, do not collapse
    }
}
