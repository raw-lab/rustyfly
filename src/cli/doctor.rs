//! `rustyfly doctor`: verify the runtime environment and prove the pipeline
//! works by assembling a tiny synthetic dataset in-process.

use crate::assembly::assemble;
use crate::config::{Params, ReadType};
use crate::seq::Record;
use flate2::read::GzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use std::io::{Read, Write};

/// Run all checks; returns the process exit code (0 = all passed).
pub fn run() -> i32 {
    println!("RustyFly doctor — environment & pipeline self-check\n");
    let mut failures = 0;

    failures += check("rustc/cargo build toolchain", check_build_info());
    failures += check("temp directory writable", check_tempdir());
    failures += check("gzip (flate2) round-trip", check_gzip());
    failures += check("thread pool configuration", check_threads());
    failures += check("minimizer sketching", check_sketch());
    failures += check("banded alignment", check_align());
    failures += check("end-to-end assembly (synthetic)", check_assembly());
    failures += check("strain phasing (synthetic)", check_phasing());
    failures += check("HTML report (synthetic)", check_report());

    println!();
    if failures == 0 {
        println!("All checks passed. RustyFly is ready to use.");
        0
    } else {
        println!("{failures} check(s) FAILED. See messages above.");
        1
    }
}

/// Print a single check result line and return 1 on failure (for tallying).
fn check(name: &str, res: Result<String, String>) -> i32 {
    match res {
        Ok(detail) => {
            if detail.is_empty() {
                println!("  [ OK ] {name}");
            } else {
                println!("  [ OK ] {name} — {detail}");
            }
            0
        }
        Err(why) => {
            println!("  [FAIL] {name} — {why}");
            1
        }
    }
}

fn check_build_info() -> Result<String, String> {
    // If this binary is running, it compiled; report what was built in.
    Ok(format!(
        "rustyfly {}{}",
        crate::VERSION,
        if cfg!(feature = "report") {
            " (with HTML report)"
        } else {
            ""
        }
    ))
}

fn check_tempdir() -> Result<String, String> {
    let dir = std::env::temp_dir();
    let path = dir.join(format!("rustyfly_doctor_{}.tmp", std::process::id()));
    std::fs::write(&path, b"rustyfly").map_err(|e| format!("write failed: {e}"))?;
    let back = std::fs::read(&path).map_err(|e| format!("read failed: {e}"))?;
    let _ = std::fs::remove_file(&path);
    if back == b"rustyfly" {
        Ok(format!("{}", dir.display()))
    } else {
        Err("readback mismatch".into())
    }
}

fn check_gzip() -> Result<String, String> {
    let data = b"RustyFly gzip self-test ACGTACGTACGT";
    let mut enc = GzEncoder::new(Vec::new(), Compression::default());
    enc.write_all(data).map_err(|e| e.to_string())?;
    let comp = enc.finish().map_err(|e| e.to_string())?;
    let mut dec = GzDecoder::new(&comp[..]);
    let mut out = Vec::new();
    dec.read_to_end(&mut out).map_err(|e| e.to_string())?;
    if out == data {
        Ok(format!("{} -> {} bytes", data.len(), comp.len()))
    } else {
        Err("decompressed payload mismatch".into())
    }
}

fn check_threads() -> Result<String, String> {
    let n = std::thread::available_parallelism()
        .map(|x| x.get())
        .unwrap_or(1);
    crate::set_threads(n);
    Ok(format!("{n} logical core(s) available"))
}

fn check_sketch() -> Result<String, String> {
    use crate::minimizer::sketch;
    let seq = b"ACGTACGTACGTTGCATTGCAACGTACGTACGTACGTACGTAAGGCCTTAACCGGTT";
    let m = sketch(seq, 15, 5);
    if m.is_empty() {
        return Err("no minimizers produced".into());
    }
    // Reverse complement must yield the same canonical set.
    let rc = crate::seq::revcomp(seq);
    let m2 = sketch(&rc, 15, 5);
    let mut h1: Vec<u64> = m.iter().map(|x| x.hash).collect();
    let mut h2: Vec<u64> = m2.iter().map(|x| x.hash).collect();
    h1.sort_unstable();
    h1.dedup();
    h2.sort_unstable();
    h2.dedup();
    if h1 == h2 {
        Ok(format!("{} minimizers, strand-symmetric", m.len()))
    } else {
        Err("forward/reverse minimizer sets differ".into())
    }
}

fn check_align() -> Result<String, String> {
    use crate::align::banded_align;
    let a = b"ACGTACGTACGTACGTACGT";
    let b = b"ACGTACGTAGGTACGTACGT"; // one substitution
    let al = banded_align(a, b, 6);
    if al.matches == 19 && al.length == 20 {
        Ok(format!("identity {:.0}%", al.identity() * 100.0))
    } else {
        Err(format!(
            "unexpected alignment (matches={}, len={})",
            al.matches, al.length
        ))
    }
}

/// Build a synthetic two-genome metagenome, assemble it, and confirm contigs.
fn check_assembly() -> Result<String, String> {
    let reads = crate::store::ReadStore::from_records(&synthetic_reads());
    let mut p = Params::for_read_type(ReadType::NanoRaw);
    p.enable_meta();
    p.min_overlap = 500;
    p.polish_iters = 1;
    let (asm, stats) = assemble(&reads, &p, &|_| {}).map_err(|e| e.to_string())?;
    if asm.contigs.is_empty() {
        return Err("assembly produced no contigs".into());
    }
    // Sanity: GFA and info render without panic.
    let _ = asm.to_gfa();
    let _ = crate::stats::assembly_info(&asm);
    Ok(format!(
        "{} contig(s), N50 {} bp, {} reads",
        stats.n_contigs,
        stats.n50,
        reads.len()
    ))
}

/// Assemble the synthetic metagenome and render its report (with the
/// rustyomestats statistics and figures when built with `report`) into a
/// temporary directory.
fn check_report() -> Result<String, String> {
    let reads = crate::store::ReadStore::from_records(&synthetic_reads());
    let mut p = Params::for_read_type(ReadType::NanoRaw);
    p.enable_meta();
    p.min_overlap = 500;
    p.polish_iters = 1;
    let (asm, stats) = assemble(&reads, &p, &|_| {}).map_err(|e| e.to_string())?;
    let dir = std::env::temp_dir().join(format!("rustyfly_doctor_report_{}", std::process::id()));
    std::fs::create_dir_all(&dir).map_err(|e| format!("cannot create {}: {e}", dir.display()))?;
    let fasta = dir.join("assembly.fasta");
    std::fs::write(&fasta, crate::stats::assembly_to_fasta(&asm))
        .map_err(|e| format!("cannot write {}: {e}", fasta.display()))?;
    let contigs = asm
        .contigs
        .iter()
        .map(|c| {
            crate::report::ContigRow::new(&c.name, &c.seq, c.coverage, c.circular, c.is_repeat)
        })
        .collect();
    let inputs = ["synthetic".to_string()];
    let inp = crate::report::ReportInput {
        command: "rustyfly doctor".into(),
        read_type: p.read_type.label(),
        mode: "metagenomic",
        threads: 1,
        mem_limit_mb: p.mem_limit() >> 20,
        inputs: &inputs,
        reads: reads.len(),
        read_bases: reads.total_bases(),
        filtered: 0,
        seconds: 0.0,
        peak_mb: crate::sys::rss().1 >> 20,
        stats: &stats,
        contigs,
        outputs: vec![("assembly.fasta".into(), "contigs".into())],
    };
    let res = crate::report::write_report(&dir, &fasta, &inp).and_then(|path| {
        let html = std::fs::read_to_string(&path).map_err(|e| e.to_string())?;
        let figures = html.matches("data:image/png;base64,").count();
        if !html.trim_end().ends_with("</html>") {
            return Err("report.html is incomplete".into());
        }
        if cfg!(feature = "report") && figures == 0 {
            return Err("no rustyomestats figures in report.html".into());
        }
        Ok(format!("{} KB, {figures} figure(s)", html.len() >> 10))
    });
    let _ = std::fs::remove_dir_all(&dir);
    res
}

/// Phase a synthetic *two-strain single genome* and confirm the phaser actually
/// SEPARATES it into distinct strains (not merely that it runs).
fn check_phasing() -> Result<String, String> {
    let reads = crate::store::ReadStore::from_records(&synthetic_strain_reads());
    let mut p = Params::for_read_type(ReadType::PacbioHifi);
    p.min_overlap = 800;
    let (asm, _) = assemble(&reads, &p, &|_| {}).map_err(|e| e.to_string())?;
    let strains = crate::phase::phase_assembly(&asm, &reads, &p, 0.2);
    if strains.is_empty() {
        return Err("phasing returned no strains".into());
    }
    // How many strains were resolved from the most-divided parent contig?
    use std::collections::HashMap;
    let mut per_parent: HashMap<String, usize> = HashMap::new();
    for s in &strains {
        *per_parent.entry(s.parent.clone()).or_default() += 1;
    }
    let max_split = per_parent.values().copied().max().unwrap_or(0);
    if max_split < 2 {
        return Err(format!(
            "phaser did not separate the two strains (got {} unitig(s) from {} contig(s))",
            strains.len(),
            per_parent.len()
        ));
    }
    Ok(format!(
        "separated one contig into {max_split} strains ({} unitig(s) total)",
        strains.len()
    ))
}

/// Deterministic pseudo-random base generator (xorshift) for synthetic data.
struct Rng(u64);
impl Rng {
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn base(&mut self) -> u8 {
        match self.next_u64() & 3 {
            0 => b'A',
            1 => b'C',
            2 => b'G',
            _ => b'T',
        }
    }
    fn upto(&mut self, n: usize) -> usize {
        (self.next_u64() % n as u64) as usize
    }
}

/// Two synthetic genomes sampled into overlapping noisy reads.
fn synthetic_reads() -> Vec<Record> {
    let mut rng = Rng(0x9E3779B97F4A7C15);
    // Two reference genomes.
    let make_genome =
        |rng: &mut Rng, len: usize| -> Vec<u8> { (0..len).map(|_| rng.base()).collect() };
    let g1 = make_genome(&mut rng, 6000);
    let g2 = make_genome(&mut rng, 5000);

    let mut reads = Vec::new();
    let mut sample = |rng: &mut Rng, genome: &[u8], n: usize, rlen: usize, tag: &str| {
        for r in 0..n {
            if genome.len() <= rlen {
                continue;
            }
            let start = rng.upto(genome.len() - rlen);
            let mut seq: Vec<u8> = genome[start..start + rlen].to_vec();
            // Inject ~3% substitution noise.
            let nerr = rlen / 33;
            for _ in 0..nerr {
                let pos = rng.upto(seq.len());
                seq[pos] = rng.base();
            }
            reads.push(Record {
                id: format!("{tag}_{r}"),
                seq,
                qual: Vec::new(),
            });
        }
    };
    // ~12x of each genome with 2 kb reads.
    sample(&mut rng, &g1, 36, 2000, "g1");
    sample(&mut rng, &g2, 30, 2000, "g2");
    reads
}

/// One genome present as two ~1.2%-divergent strains, sampled to clean
/// overlapping reads at ~20x each. Used to prove the phaser can SEPARATE
/// strains rather than merely run without panicking.
fn synthetic_strain_reads() -> Vec<Record> {
    let mut rng = Rng(0xD1B54A32D192ED03);
    let glen = 8000usize;
    let strain_a: Vec<u8> = (0..glen).map(|_| rng.base()).collect();
    // Strain B differs at ~1.2% of sites (a clear, callable SNP density).
    let mut strain_b = strain_a.clone();
    let nsnp = glen * 12 / 1000;
    for _ in 0..nsnp {
        let pos = rng.upto(glen);
        let mut nb = rng.base();
        while nb == strain_b[pos] {
            nb = rng.base();
        }
        strain_b[pos] = nb;
    }
    let mut reads = Vec::new();
    let mut sample = |rng: &mut Rng, genome: &[u8], n: usize, rlen: usize, tag: &str| {
        for r in 0..n {
            let start = rng.upto(genome.len() - rlen);
            let mut seq: Vec<u8> = genome[start..start + rlen].to_vec();
            // ~0.2% substitution noise (HiFi-like), below the strain divergence.
            let nerr = rlen / 500;
            for _ in 0..nerr {
                let pos = rng.upto(seq.len());
                seq[pos] = rng.base();
            }
            reads.push(Record {
                id: format!("{tag}_{r}"),
                seq,
                qual: Vec::new(),
            });
        }
    };
    // ~20x of each strain with 2.5 kb reads (64 * 2500 / 8000 = 20).
    sample(&mut rng, &strain_a, 64, 2500, "sa");
    sample(&mut rng, &strain_b, 64, 2500, "sb");
    reads
}
