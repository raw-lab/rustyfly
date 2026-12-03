//! # RustyFly
//!
//! A 100% pure-Rust toolkit for **long-read assembly** — isolates, large
//! eukaryotes, metagenomes, metatranscriptomes — and **strain-level phasing**.
//! No C/C++ shell-outs, no `unsafe`.
//!
//! The pipeline mirrors the algorithmic structure of established long-read
//! assemblers while implementing every stage natively in Rust:
//!
//! 1. [`seq`]        – streaming FASTA/FASTQ/BAM readers (plain, gzip, BGZF), 2-bit DNA codec.
//!    [`store`]      – packed 2-bit read store (0.25-0.5 byte/base) with pipelined loaders.
//! 2. [`minimizer`]  – `(k, w)` canonical minimizers via invertible hashing + monotonic deque.
//!    [`index`]      – bucketed minimizer index (u64 offsets, no whole-array sorts).
//! 3. [`overlap`]    – memory-bounded batched all-vs-all overlaps, colinear chaining, classification.
//! 4. [`align`]      – banded edit-distance / alignment for divergence refinement and consensus.
//! 5. [`graph`]      – string/overlap graph, containment removal, transitive reduction, tip/bubble cleanup, unitigs, GFA.
//!    [`bridge`]     – read bridging between contig ends (gap closing, circularization).
//! 6. [`consensus`]  – pileup consensus polishing (quality-weighted, homopolymer-aware).
//!    [`rescore`]    – uncertain windows re-decided by read edit distance.
//! 7. [`repeat`]     – coverage-based multiplicity, repeat tagging, circularity detection.
//! 8. [`meta`]       – metagenomic uneven-coverage and metatranscriptomic (RNA) handling.
//! 9. [`phase`]      – SNP calling, read clustering and community detection for strain separation.
//! 10. [`assembly`]  – top-level driver tying the stages together.
//! 11. [`report`]    – self-contained `report.html` (genome statistics and figures from
//!     `rustyomestats` with the default `report` feature).
//!
//! The `rustyfly` binary is a thin wrapper over [`cli`].
//!
//! Everything here is deterministic given a fixed thread count and input order.

#![forbid(unsafe_code)]
#![allow(clippy::needless_range_loop)]

pub mod align;
pub mod assembly;
pub mod bridge;
pub mod cli;
pub mod config;
pub mod consensus;
pub mod graph;
pub mod index;
pub mod meta;
pub mod minimizer;
pub mod overlap;
pub mod phase;
pub mod purge;
pub mod repeat;
pub mod report;
pub mod rescore;
pub mod seq;
pub mod stats;
pub mod store;
pub mod sys;

use std::fmt;

/// Crate version.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Unified error type for the whole crate.
#[derive(Debug)]
pub enum Error {
    /// Wrapped I/O failure with contextual message.
    Io(String),
    /// Malformed FASTA/FASTQ record.
    Parse(String),
    /// Invalid parameter / configuration combination.
    Config(String),
    /// A stage produced no usable output (e.g. no overlaps survived filtering).
    Empty(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Io(m) => write!(f, "I/O error: {m}"),
            Error::Parse(m) => write!(f, "parse error: {m}"),
            Error::Config(m) => write!(f, "configuration error: {m}"),
            Error::Empty(m) => write!(f, "empty result: {m}"),
        }
    }
}

impl std::error::Error for Error {}

impl From<std::io::Error> for Error {
    fn from(e: std::io::Error) -> Self {
        Error::Io(e.to_string())
    }
}

/// Convenience result alias.
pub type Result<T> = std::result::Result<T, Error>;

/// Worker stack size. Rayon's default (2 MiB) is too small for deeply
/// nested work-stealing on very large inputs; 64 MiB is address space, not
/// resident memory. `RUST_MIN_STACK` can raise it further.
pub const WORKER_STACK: usize = 64 << 20;

/// Configure the global rayon thread pool. Safe to call once at start-up;
/// subsequent calls are ignored by rayon and the error is swallowed.
pub fn set_threads(n: usize) {
    let n = n.max(1);
    let env = std::env::var("RUST_MIN_STACK")
        .ok()
        .and_then(|v| v.trim().parse::<usize>().ok())
        .unwrap_or(0);
    let _ = rayon::ThreadPoolBuilder::new()
        .num_threads(n)
        .stack_size(WORKER_STACK.max(env))
        .build_global();
}
