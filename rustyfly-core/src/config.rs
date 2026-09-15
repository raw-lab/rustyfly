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
    /// Minimizer k-mer length (1..=31).
    pub k: usize,
    /// Minimizer window length.
    pub w: usize,
    /// Absolute floor for the repeat minimizer-occurrence cutoff.
    pub max_minimizer_occ: usize,
    /// Minimum anchors required to even consider a chain.
    pub min_anchors: u32,
    /// Maximum colinear jump (bp) allowed between consecutive anchors.
    pub max_jump: u32,
    /// Maximum overhang (bp) for an overlap to count as a dovetail.
    pub max_overhang: u32,
    /// Fraction of overlap length permitted as overhang before rejection.
    pub overhang_ratio: f32,
    /// Minimum overlap length (bp).
    pub min_overlap: usize,
    /// Maximum estimated divergence accepted for an overlap.
    pub max_divergence: f32,
    /// Minimum per-contig read coverage to keep a contig.
    pub min_coverage: u32,
    /// Number of consensus polishing iterations.
    pub polish_iters: usize,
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
}

impl Params {
    /// Construct the default parameters for a given read type.
    pub fn for_read_type(rt: ReadType) -> Self {
        // Baseline shared across platforms.
        let mut p = Params {
            read_type: rt,
            k: 15,
            w: 5,
            max_minimizer_occ: 200,
            min_anchors: 4,
            max_jump: 1500,
            max_overhang: 1500,
            overhang_ratio: 0.8,
            min_overlap: 1000,
            max_divergence: 0.10,
            min_coverage: 3,
            polish_iters: 1,
            meta: false,
            rna: false,
            keep_haplotypes: false,
            genome_size: 0,
            threads: 1,
        };
        match rt {
            ReadType::NanoRaw => {
                p.k = 15;
                p.max_divergence = 0.15;
                p.polish_iters = 2;
            }
            ReadType::NanoCorr => {
                p.k = 17;
                p.max_divergence = 0.05;
                p.polish_iters = 1;
            }
            ReadType::NanoHq => {
                p.k = 17;
                p.max_divergence = 0.06;
                p.polish_iters = 1;
            }
            ReadType::PacbioRaw => {
                p.k = 15;
                p.max_divergence = 0.13;
                p.polish_iters = 2;
            }
            ReadType::PacbioCorr => {
                p.k = 17;
                p.max_divergence = 0.04;
                p.polish_iters = 1;
            }
            ReadType::PacbioHifi => {
                p.k = 19;
                p.w = 10;
                p.max_divergence = 0.03;
                p.min_overlap = 1000;
                // One pass cleans up approximate overlap-layout junctions even
                // though HiFi bases themselves are accurate; without it contigs
                // run ~10% long and downstream SNP calling/phasing is degraded.
                p.polish_iters = 1;
            }
        }
        p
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
