//! Assembly statistics and the `assembly_info.txt` report.

use crate::graph::Assembly;

/// Summary statistics for a finished assembly.
#[derive(Clone, Debug)]
pub struct Stats {
    /// Number of contigs.
    pub n_contigs: usize,
    /// Sum of all contig lengths (bp).
    pub total_len: u64,
    /// Longest contig length (bp).
    pub largest: u64,
    /// Length-weighted N50 (bp).
    pub n50: u64,
    /// Number of circular contigs.
    pub n_circular: usize,
    /// Number of contigs flagged as repeats.
    pub n_repeat: usize,
    /// Mean depth across contigs (length-weighted).
    pub mean_depth: f64,
}

impl Stats {
    /// Compute statistics from an assembly.
    pub fn from_assembly(asm: &Assembly) -> Self {
        let mut lengths: Vec<u64> = asm.contigs.iter().map(|c| c.seq.len() as u64).collect();
        let total_len: u64 = lengths.iter().sum();
        let largest = lengths.iter().copied().max().unwrap_or(0);
        lengths.sort_unstable_by(|a, b| b.cmp(a)); // descending
        let mut acc = 0u64;
        let mut n50 = 0u64;
        for &l in &lengths {
            acc += l;
            if acc * 2 >= total_len {
                n50 = l;
                break;
            }
        }
        let n_circular = asm.contigs.iter().filter(|c| c.circular).count();
        let n_repeat = asm.contigs.iter().filter(|c| c.is_repeat).count();
        let weighted: f64 = asm
            .contigs
            .iter()
            .map(|c| c.coverage * c.seq.len() as f64)
            .sum();
        let mean_depth = if total_len > 0 {
            weighted / total_len as f64
        } else {
            0.0
        };
        Stats {
            n_contigs: asm.contigs.len(),
            total_len,
            largest,
            n50,
            n_circular,
            n_repeat,
            mean_depth,
        }
    }

    /// Multi-line human-readable summary.
    pub fn summary(&self) -> String {
        format!(
            "contigs:        {}\n\
             total length:   {} bp\n\
             largest contig: {} bp\n\
             N50:            {} bp\n\
             mean depth:     {:.1}x\n\
             circular:       {}\n\
             repeats:        {}",
            self.n_contigs,
            self.total_len,
            self.largest,
            self.n50,
            self.mean_depth,
            self.n_circular,
            self.n_repeat
        )
    }
}

/// Render the tab-separated `assembly_info.txt` table.
pub fn assembly_info(asm: &Assembly) -> String {
    let mut s = String::from("#seq_name\tlength\tcoverage\tcircular\trepeat\tmult\tgraph_path\n");
    // Graph neighbours (contig ids each contig links to).
    let mut nbrs: Vec<Vec<usize>> = vec![Vec::new(); asm.contigs.len()];
    for l in &asm.links {
        if l.from < nbrs.len() && l.to < asm.contigs.len() {
            nbrs[l.from].push(l.to);
        }
    }
    for (ci, c) in asm.contigs.iter().enumerate() {
        let mut names: Vec<&str> = nbrs[ci]
            .iter()
            .map(|&j| asm.contigs[j].name.as_str())
            .collect();
        names.sort_unstable();
        names.dedup();
        let path = if names.is_empty() {
            "*".to_string()
        } else {
            names.join(",")
        };
        s.push_str(&format!(
            "{}\t{}\t{:.1}\t{}\t{}\t{}\t{}\n",
            c.name,
            c.seq.len(),
            c.coverage,
            if c.circular { "Y" } else { "N" },
            if c.is_repeat { "Y" } else { "N" },
            c.multiplicity,
            path
        ));
    }
    s
}

/// Stream contigs as FASTA with depth/circularity annotations in the header.
pub fn write_fasta<W: std::io::Write>(asm: &Assembly, out: &mut W) -> std::io::Result<()> {
    for c in &asm.contigs {
        writeln!(
            out,
            ">{} len={} cov={:.1} circular={} repeat={}",
            c.name,
            c.seq.len(),
            c.coverage,
            if c.circular { "yes" } else { "no" },
            if c.is_repeat { "yes" } else { "no" }
        )?;
        for chunk in c.seq.chunks(80) {
            out.write_all(chunk)?;
            out.write_all(b"\n")?;
        }
    }
    Ok(())
}

/// Render contigs as FASTA with depth/circularity annotations in the header.
pub fn assembly_to_fasta(asm: &Assembly) -> String {
    let mut s = String::new();
    for c in &asm.contigs {
        s.push_str(&format!(
            ">{} len={} cov={:.1} circular={} repeat={}\n",
            c.name,
            c.seq.len(),
            c.coverage,
            if c.circular { "yes" } else { "no" },
            if c.is_repeat { "yes" } else { "no" }
        ));
        for chunk in c.seq.chunks(80) {
            s.push_str(std::str::from_utf8(chunk).unwrap_or(""));
            s.push('\n');
        }
    }
    s
}
