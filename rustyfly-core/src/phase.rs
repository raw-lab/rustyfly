//! Strain-level phasing (the Strainy stage, in pure Rust).
//!
//! For each assembled contig we lay every member read onto it (re-using the
//! anchored alignment from [`crate::consensus`]), call heterozygous columns
//! whose minor-allele frequency clears a threshold, and build a read×SNP allele
//! matrix. Reads are then clustered by allele agreement (single-linkage over an
//! agreement graph, resolved with union–find — a deterministic stand-in for the
//! community detection used by graph-based strain phasers), and a separate
//! consensus is voted for each strain cluster, yielding strain-resolved unitigs.

use crate::config::Params;
use crate::consensus::{align_read_with_index, ReadAln};
use crate::graph::Assembly;
use crate::minimizer::sketch;
use crate::seq::{code_to_base, Record};
use std::collections::HashMap;

/// A strain-resolved unitig derived from one parent contig.
pub struct Strain {
    /// Parent contig name.
    pub parent: String,
    /// 1-based strain index within the parent.
    pub id: usize,
    /// Strain consensus sequence.
    pub seq: Vec<u8>,
    /// Number of reads assigned to this strain.
    pub n_reads: usize,
    /// Number of phased SNP sites on the parent contig.
    pub snp_count: usize,
}

/// Minimum read depth at a column before it can be called as a SNP.
const MIN_SNP_DEPTH: u32 = 4;
/// Minimum number of SNP sites two reads must share before they can be linked.
const MIN_SHARED_SNPS: usize = 2;
/// Minimum reads for a cluster to be emitted as its own strain.
const MIN_CLUSTER_READS: usize = 3;

/// Union–find for read clustering.
struct UnionFind {
    parent: Vec<usize>,
    rank: Vec<u8>,
}
impl UnionFind {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
            rank: vec![0; n],
        }
    }
    fn find(&mut self, x: usize) -> usize {
        let mut r = x;
        while self.parent[r] != r {
            self.parent[r] = self.parent[self.parent[r]];
            r = self.parent[r];
        }
        r
    }
    fn union(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra == rb {
            return;
        }
        if self.rank[ra] < self.rank[rb] {
            self.parent[ra] = rb;
        } else if self.rank[ra] > self.rank[rb] {
            self.parent[rb] = ra;
        } else {
            self.parent[rb] = ra;
            self.rank[ra] += 1;
        }
    }
}

/// Phase one contig. Returns one [`Strain`] per detected cluster (≥2 clusters),
/// or a single strain covering the whole contig when it is not divisible.
fn phase_contig(
    name: &str,
    contig_seq: &[u8],
    members: &[&[u8]],
    p: &Params,
    min_af: f32,
) -> Vec<Strain> {
    let single = |reads: usize, snps: usize| Strain {
        parent: name.to_string(),
        id: 1,
        seq: contig_seq.to_vec(),
        n_reads: reads,
        snp_count: snps,
    };
    if members.len() < MIN_CLUSTER_READS * 2 || contig_seq.len() < p.k {
        return vec![single(members.len(), 0)];
    }

    // Lay every read down once and keep the alignment.
    let mut ref_idx: HashMap<u64, Vec<u32>> = HashMap::new();
    for m in sketch(contig_seq, p.k, p.w) {
        ref_idx.entry(m.hash).or_default().push(m.pos);
    }
    let alns: Vec<Option<ReadAln>> = members
        .iter()
        .map(|r| align_read_with_index(contig_seq, &ref_idx, r, p.k, p.w))
        .collect();

    // Column base tallies for SNP calling.
    let len = contig_seq.len();
    let mut counts = vec![[0u32; 4]; len];
    for a in alns.iter().flatten() {
        for &(pos, code) in &a.matches {
            counts[pos as usize][code as usize] += 1;
        }
    }
    // A SNP column has ≥2 alleles each above the frequency threshold.
    let mut snp_cols: Vec<usize> = Vec::new();
    for (i, c) in counts.iter().enumerate() {
        let depth: u32 = c.iter().sum();
        if depth < MIN_SNP_DEPTH {
            continue;
        }
        let mut sorted = *c;
        sorted.sort_unstable_by(|a, b| b.cmp(a));
        let minor = sorted[1] as f32 / depth as f32;
        if sorted[1] >= 2 && minor >= min_af {
            snp_cols.push(i);
        }
    }
    if snp_cols.is_empty() {
        return vec![single(members.len(), 0)];
    }
    let col_rank: HashMap<usize, usize> = snp_cols
        .iter()
        .enumerate()
        .map(|(rank, &col)| (col, rank))
        .collect();

    // Build per-read allele vectors over SNP columns (255 = not covered).
    let n = members.len();
    let mut alleles = vec![vec![255u8; snp_cols.len()]; n];
    for (ri, a) in alns.iter().enumerate() {
        if let Some(a) = a {
            for &(pos, code) in &a.matches {
                if let Some(&rank) = col_rank.get(&(pos as usize)) {
                    alleles[ri][rank] = code;
                }
            }
        }
    }

    // Single-linkage clustering on an agreement graph.
    let mut uf = UnionFind::new(n);
    let agree_threshold = 1.0 - p.max_divergence.max(0.05);
    for i in 0..n {
        for j in (i + 1)..n {
            let (mut shared, mut agree) = (0usize, 0usize);
            for s in 0..snp_cols.len() {
                let (ai, aj) = (alleles[i][s], alleles[j][s]);
                if ai != 255 && aj != 255 {
                    shared += 1;
                    if ai == aj {
                        agree += 1;
                    }
                }
            }
            if shared >= MIN_SHARED_SNPS && (agree as f32 / shared as f32) >= agree_threshold {
                uf.union(i, j);
            }
        }
    }

    // Group reads by cluster root.
    let mut groups: HashMap<usize, Vec<usize>> = HashMap::new();
    for i in 0..n {
        let r = uf.find(i);
        groups.entry(r).or_default().push(i);
    }
    let mut clusters: Vec<Vec<usize>> = groups
        .into_values()
        .filter(|g| g.len() >= MIN_CLUSTER_READS)
        .collect();
    clusters.sort_by(|a, b| b.len().cmp(&a.len()));

    if clusters.len() < 2 {
        return vec![single(members.len(), snp_cols.len())];
    }

    // Vote a consensus per cluster using its alignments (deletions and
    // insertions included, exactly like the main polisher).
    let mut strains = Vec::new();
    for (ci, cluster) in clusters.iter().enumerate() {
        let mut col = vec![[0u32; 5]; len];
        let mut span = vec![0u32; len];
        let mut ins: HashMap<usize, HashMap<Vec<u8>, u32>> = HashMap::new();
        for &ri in cluster {
            if let Some(a) = &alns[ri] {
                for &(pos, code) in &a.matches {
                    col[pos as usize][code as usize] += 1;
                    span[pos as usize] += 1;
                }
                for &pos in &a.dels {
                    col[pos as usize][4] += 1;
                    span[pos as usize] += 1;
                }
                for (pos, seq) in &a.inserts {
                    *ins.entry(*pos as usize)
                        .or_default()
                        .entry(seq.clone())
                        .or_default() += 1;
                }
            }
        }
        let mut seq = Vec::with_capacity(len);
        for i in 0..len {
            if let Some(im) = ins.get(&i) {
                if let Some((s, &cnt)) = im.iter().max_by_key(|(_, c)| **c) {
                    if cnt * 2 > span[i] {
                        seq.extend_from_slice(s);
                    }
                }
            }
            let c = col[i];
            let total: u32 = c.iter().sum();
            if total == 0 {
                seq.push(contig_seq[i]);
                continue;
            }
            let mut bi = 0usize;
            let mut bc = c[0];
            for j in 1..5 {
                if c[j] > bc {
                    bc = c[j];
                    bi = j;
                }
            }
            if bi != 4 {
                seq.push(code_to_base(bi as u8));
            }
        }
        strains.push(Strain {
            parent: name.to_string(),
            id: ci + 1,
            seq,
            n_reads: cluster.len(),
            snp_count: snp_cols.len(),
        });
    }
    strains
}

/// Phase every contig of an assembly into strain-resolved unitigs.
pub fn phase_assembly(asm: &Assembly, reads: &[Record], p: &Params, min_af: f32) -> Vec<Strain> {
    let mut out = Vec::new();
    for c in &asm.contigs {
        let members: Vec<&[u8]> = c
            .reads
            .iter()
            .map(|&r| reads[r as usize].seq.as_slice())
            .collect();
        let strains = phase_contig(&c.name, &c.seq, &members, p, min_af);
        out.extend(strains);
    }
    out
}

/// Render strain unitigs as FASTA.
pub fn strains_to_fasta(strains: &[Strain]) -> String {
    let mut s = String::new();
    for st in strains {
        s.push_str(&format!(
            ">{}_strain_{} reads={} snps={} len={}\n",
            st.parent,
            st.id,
            st.n_reads,
            st.snp_count,
            st.seq.len()
        ));
        for chunk in st.seq.chunks(80) {
            s.push_str(std::str::from_utf8(chunk).unwrap_or(""));
            s.push('\n');
        }
    }
    s
}
