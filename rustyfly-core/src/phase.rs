//! Strain-level phasing (the Strainy stage, in pure Rust).
//!
//! For each assembled contig every member read is laid onto it with the anchored
//! aligner of [`crate::consensus`], and columns where a second allele clears the
//! frequency threshold (and deletions do not) are called as SNPs. Two reads are
//! linked when they share at least two SNP columns and agree at most of them;
//! linked reads form clusters (union–find, a deterministic stand-in for the
//! community detection of graph-based strain phasers). Only reads whose SNP ranges
//! overlap can share a column, so candidate pairs come from a sweep over reads
//! sorted by their first SNP: the work grows with contig length × depth, not with
//! the square of the number of reads. Clusters that overlap another cluster and
//! differ from it at several SNP columns are strains, and each strain is voted its
//! own consensus over the span its reads cover; contig sequence that the strain's
//! reads skip while other reads cover it (a deletion in that strain longer than an
//! aligned segment) is left out.
//! A contig without such a pair — a clonal genome, whose SNP calls are read errors —
//! is reported unchanged. Insertions of a strain relative to the contig are only
//! added when its reads agree on the exact inserted sequence (short insertions).
//!
//! Memory per contig: base counts (20 bytes per contig base, then 1), every read's
//! alleles at the SNP columns, and one strain's votes at a time. Alignments are
//! recomputed in bounded batches for each pass instead of being kept.

use crate::config::Params;
use crate::consensus::{align_read_with_index, ReadAln};
use crate::graph::Assembly;
use crate::minimizer::sketch;
use crate::seq::code_to_base;
use crate::store::ReadStore;
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap};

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
    /// Number of SNP columns called on the parent contig.
    pub snp_count: usize,
    /// Span of the parent contig this strain covers (0-based, end exclusive).
    pub start: usize,
    pub end: usize,
}

/// Minimum read depth at a column before it can be called as a SNP.
const MIN_SNP_DEPTH: u32 = 4;
/// Minimum reads carrying the second allele of a SNP column (two reads sharing an
/// error at one column are common at low depth; three are not).
const MIN_MINOR_READS: u32 = 3;
/// Minimum number of SNP sites two reads must share before they can be linked.
const MIN_SHARED_SNPS: usize = 2;
/// Minimum reads for a cluster to be considered at all.
const MIN_CLUSTER_READS: usize = 3;
/// Minimum reads for a cluster to be emitted as its own strain (a few reads that
/// share errors at a few columns can stay apart from the rest).
const MIN_STRAIN_READS: usize = 5;
/// SNP columns at which two overlapping clusters' alleles must differ for both to
/// count as strains (and they must differ at more columns than they agree).
const MIN_STRAIN_DIFFS: usize = 3;
/// Candidate partners examined per read (and per cluster) in the sweeps; bounds
/// the work in extremely deep loci without breaking chains of linked reads.
const MAX_PARTNERS: usize = 128;
/// Read bases aligned per parallel batch (bounds the alignments held at once).
const BATCH_BASES: usize = 32 << 20;
/// A strain's sequence ends where fewer of its reads vote (two reads that disagree
/// leave a coin toss).
const MIN_END_DEPTH: u32 = 3;

type RefIdx = HashMap<u64, Vec<u32>>;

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

/// Align the reads `ids` to `contig` in parallel batches, map each alignment with
/// `f`, and hand the results to `sink` in input order (index into `ids`).
fn map_alignments<T: Send>(
    contig: &[u8],
    idx: &RefIdx,
    reads: &ReadStore,
    ids: &[u32],
    p: &Params,
    f: impl Fn(ReadAln) -> T + Sync,
    mut sink: impl FnMut(usize, T),
) {
    let mut lo = 0;
    while lo < ids.len() {
        let (mut hi, mut bases) = (lo, 0usize);
        while hi < ids.len() && (hi == lo || bases < BATCH_BASES) {
            bases += reads.read_len(ids[hi] as usize);
            hi += 1;
        }
        let out: Vec<Option<T>> = ids[lo..hi]
            .par_iter()
            .map(|&r| {
                let s = reads.seq(r as usize);
                align_read_with_index(contig, idx, &s, p.k, p.w).map(&f)
            })
            .collect();
        for (j, t) in out.into_iter().enumerate() {
            if let Some(t) = t {
                sink(lo + j, t);
            }
        }
        lo = hi;
    }
}

/// A read's alleles at SNP columns: `rank << 2 | base`, in rank order.
fn alleles_of(mut a: ReadAln, snp: &[u32]) -> Vec<u32> {
    if !a.matches.windows(2).all(|w| w[0].0 <= w[1].0) {
        a.matches.sort_unstable();
    }
    let mut out = Vec::new();
    let first = match a.matches.first() {
        Some(m) => m.0,
        None => return out,
    };
    let mut r = snp.partition_point(|&c| c < first);
    for &(pos, code) in &a.matches {
        while r < snp.len() && snp[r] < pos {
            r += 1;
        }
        if r == snp.len() {
            break;
        }
        if snp[r] == pos {
            out.push((r as u32) << 2 | code as u32);
        }
    }
    out
}

/// Whether two reads (allele lists, `b` starting at or after `a`) are the same strain:
/// they share at least half of the shorter list's SNP columns (two reads that only
/// touch can share a couple of columns where the strains do not differ) and agree at
/// most of them.
fn linked(a: &[u32], b: &[u32], agree_min: f32) -> bool {
    let start = b[0] >> 2;
    let mut i = a.partition_point(|&x| x >> 2 < start);
    let mut j = 0;
    let (mut shared, mut agree) = (0usize, 0usize);
    while i < a.len() && j < b.len() {
        let (ra, rb) = (a[i] >> 2, b[j] >> 2);
        if ra < rb {
            i += 1;
        } else if rb < ra {
            j += 1;
        } else {
            shared += 1;
            agree += usize::from(a[i] == b[j]);
            i += 1;
            j += 1;
        }
    }
    shared >= MIN_SHARED_SNPS
        && shared * 2 >= a.len().min(b.len())
        && agree as f32 >= agree_min * shared as f32
}

/// A read cluster: its reads, the SNP ranks and contig span they cover, and its
/// allele votes per rank.
struct Cluster {
    reads: Vec<usize>,
    lo: u32,
    hi: u32,
    votes: Vec<[u32; 4]>,
    start: u32,
    end: u32,
}

impl Cluster {
    /// The cluster's allele at SNP rank `r`: a clear majority of ≥ 2 reads.
    fn call(&self, r: u32) -> Option<usize> {
        if r < self.lo || r > self.hi {
            return None;
        }
        let v = &self.votes[(r - self.lo) as usize];
        let total: u32 = v.iter().sum();
        let (best, &n) = v.iter().enumerate().max_by_key(|&(i, n)| (*n, 3 - i))?;
        (n >= 2 && n * 5 >= total * 3).then_some(best)
    }

    /// Whether the clusters are different strains: both large enough, and where both
    /// call an allele they differ at `MIN_STRAIN_DIFFS` or more columns and at more
    /// columns than they agree. Reads sharing a read error at a few columns can form
    /// a cluster of their own, but it agrees with the rest at the other columns.
    fn is_other_strain(&self, o: &Cluster) -> bool {
        if self.reads.len() < MIN_STRAIN_READS || o.reads.len() < MIN_STRAIN_READS {
            return false;
        }
        let (mut diff, mut same) = (0usize, 0usize);
        for r in self.lo.max(o.lo)..=self.hi.min(o.hi) {
            if let (Some(a), Some(b)) = (self.call(r), o.call(r)) {
                if a == b {
                    same += 1;
                } else {
                    diff += 1;
                }
            }
        }
        diff >= MIN_STRAIN_DIFFS && diff > same
    }
}

/// Phase one contig: one [`Strain`] per strain cluster, or the contig itself when it
/// does not divide.
fn phase_contig(
    name: &str,
    contig: &[u8],
    ids: &[u32],
    reads: &ReadStore,
    p: &Params,
    min_af: f32,
) -> Vec<Strain> {
    let single = |snps: usize| {
        vec![Strain {
            parent: name.to_string(),
            id: 1,
            seq: contig.to_vec(),
            n_reads: ids.len(),
            snp_count: snps,
            start: 0,
            end: contig.len(),
        }]
    };
    let (n, len) = (ids.len(), contig.len());
    if n < MIN_CLUSTER_READS * 2 || len < p.k {
        return single(0);
    }
    let mut idx: RefIdx = HashMap::new();
    for m in sketch(contig, p.k, p.w) {
        idx.entry(m.hash).or_default().push(m.pos);
    }

    // Pass 1: base and deletion counts per column; SNP calling. `cov` keeps the
    // depth of all reads per column (saturating) for the strain consensus.
    let mut cov = vec![0u8; len];
    let snp: Vec<u32> = {
        let mut counts = vec![[0u32; 4]; len];
        let mut dels = vec![0u32; len];
        map_alignments(
            contig,
            &idx,
            reads,
            ids,
            p,
            |a| a,
            |_, a| {
                for &(pos, code) in &a.matches {
                    counts[pos as usize][code as usize] += 1;
                }
                for &pos in &a.dels {
                    dels[pos as usize] += 1;
                }
            },
        );
        let mut snp = Vec::new();
        for (i, c) in counts.iter().enumerate() {
            let depth = c.iter().sum::<u32>() + dels[i];
            cov[i] = depth.min(255) as u8;
            if depth < MIN_SNP_DEPTH {
                continue;
            }
            let (mut first, mut second) = (0u32, 0u32);
            for &x in c {
                if x > first {
                    second = first;
                    first = x;
                } else if x > second {
                    second = x;
                }
            }
            let floor = min_af * depth as f32;
            // A column where reads often lack a base is indel noise, not a SNP.
            if second >= MIN_MINOR_READS && second as f32 >= floor && (dels[i] as f32) < floor {
                snp.push(i as u32);
            }
        }
        snp
    };
    if snp.is_empty() {
        return single(0);
    }

    // Pass 2: every read's alleles at the SNP columns and its aligned span.
    let mut alle: Vec<Vec<u32>> = vec![Vec::new(); n];
    let mut span: Vec<(u32, u32)> = vec![(0, 0); n];
    map_alignments(
        contig,
        &idx,
        reads,
        ids,
        p,
        |a| {
            let lo = a.matches.iter().map(|m| m.0).min().unwrap_or(0);
            let hi = a.matches.iter().map(|m| m.0 + 1).max().unwrap_or(0);
            ((lo, hi), alleles_of(a, &snp))
        },
        |i, (s, v)| {
            span[i] = s;
            alle[i] = v;
        },
    );

    // Link reads that agree at shared SNP columns (sweep in SNP-rank order).
    let agree_min = 1.0 - p.max_divergence.max(0.05);
    let first = |i: usize| alle[i][0] >> 2;
    let last = |i: usize| alle[i][alle[i].len() - 1] >> 2;
    let mut order: Vec<usize> = (0..n)
        .filter(|&i| alle[i].len() >= MIN_SHARED_SNPS)
        .collect();
    order.sort_unstable_by_key(|&i| (first(i), last(i), i));
    let edges: Vec<Vec<u32>> = (0..order.len())
        .into_par_iter()
        .map(|oi| {
            let i = order[oi];
            let end = last(i);
            let mut out = Vec::new();
            for &j in order[oi + 1..].iter().take(MAX_PARTNERS) {
                if first(j) > end {
                    break;
                }
                if linked(&alle[i], &alle[j], agree_min) {
                    out.push(j as u32);
                }
            }
            out
        })
        .collect();
    let mut uf = UnionFind::new(n);
    for (oi, es) in edges.iter().enumerate() {
        for &j in es {
            uf.union(order[oi], j as usize);
        }
    }
    drop(edges);

    // Clusters with their allele votes, largest first (ties by first read).
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &i in &order {
        let r = uf.find(i);
        groups.entry(r).or_default().push(i);
    }
    let mut clusters: Vec<Cluster> = groups
        .into_values()
        .filter(|g| g.len() >= MIN_CLUSTER_READS)
        .map(|mut g| {
            g.sort_unstable();
            let lo = g.iter().map(|&i| first(i)).min().unwrap_or(0);
            let hi = g.iter().map(|&i| last(i)).max().unwrap_or(0);
            let mut votes = vec![[0u32; 4]; (hi - lo + 1) as usize];
            for &i in &g {
                for &x in &alle[i] {
                    votes[((x >> 2) - lo) as usize][(x & 3) as usize] += 1;
                }
            }
            let start = g.iter().map(|&i| span[i].0).min().unwrap_or(0);
            let end = g.iter().map(|&i| span[i].1).max().unwrap_or(0);
            Cluster {
                reads: g,
                lo,
                hi,
                votes,
                start,
                end,
            }
        })
        .collect();
    clusters.sort_by_key(|c| (std::cmp::Reverse(c.reads.len()), c.reads[0]));

    // Strains: clusters that overlap another one and call different alleles there.
    let mut strain = vec![false; clusters.len()];
    let mut by_lo: Vec<usize> = (0..clusters.len()).collect();
    by_lo.sort_by_key(|&c| (clusters[c].lo, c));
    for (x, &a) in by_lo.iter().enumerate() {
        for &b in by_lo[x + 1..].iter().take(MAX_PARTNERS) {
            if clusters[b].lo > clusters[a].hi {
                break;
            }
            if clusters[a].is_other_strain(&clusters[b]) {
                strain[a] = true;
                strain[b] = true;
            }
        }
    }
    drop(alle);
    if !strain.iter().any(|&s| s) {
        return single(snp.len());
    }

    // Pass 3: each strain's consensus over the span its reads cover.
    let mut out = Vec::new();
    for (ci, cl) in clusters.iter().enumerate() {
        if !strain[ci] {
            continue;
        }
        let (s, e) = (cl.start as usize, (cl.end as usize).min(len));
        if e <= s {
            continue;
        }
        let mut col = vec![[0u32; 5]; e - s];
        let mut ins: HashMap<u32, HashMap<Vec<u8>, u32>> = HashMap::new();
        let cids: Vec<u32> = cl.reads.iter().map(|&i| ids[i]).collect();
        map_alignments(
            contig,
            &idx,
            reads,
            &cids,
            p,
            |a| a,
            |_, a| {
                for &(pos, code) in &a.matches {
                    if let Some(c) = (pos as usize).checked_sub(s).and_then(|i| col.get_mut(i)) {
                        c[code as usize] += 1;
                    }
                }
                for &pos in &a.dels {
                    if let Some(c) = (pos as usize).checked_sub(s).and_then(|i| col.get_mut(i)) {
                        c[4] += 1;
                    }
                }
                for (pos, sq) in a.inserts {
                    if (s..e).contains(&(pos as usize)) {
                        *ins.entry(pos).or_default().entry(sq).or_default() += 1;
                    }
                }
            },
        );
        // Trim to where enough of the strain's reads vote.
        let depth = |c: &[u32; 5]| c.iter().sum::<u32>();
        let (Some(f), Some(l)) = (
            col.iter().position(|c| depth(c) >= MIN_END_DEPTH),
            col.iter().rposition(|c| depth(c) >= MIN_END_DEPTH),
        ) else {
            continue;
        };
        let mut seq = Vec::with_capacity(l + 1 - f);
        for (i, c) in col.iter().enumerate().take(l + 1).skip(f) {
            let total = depth(c);
            if i > f && total > 0 {
                if let Some(m) = ins.get(&((s + i) as u32)) {
                    let best = m.iter().max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0)));
                    if let Some((sq, &cnt)) = best {
                        if cnt * 2 > total {
                            seq.extend_from_slice(sq);
                        }
                    }
                }
            }
            if total == 0 {
                // Skipped by every read of this strain: a deletion in the strain where
                // other reads cover the column, otherwise sequence no read anchors in.
                if u32::from(cov[s + i]) < MIN_SNP_DEPTH {
                    seq.push(contig[s + i]);
                }
                continue;
            }
            let mut bi = 0usize;
            for j in 1..5 {
                if c[j] > c[bi] {
                    bi = j;
                }
            }
            if bi != 4 {
                seq.push(code_to_base(bi as u8));
            }
        }
        out.push(Strain {
            parent: name.to_string(),
            id: out.len() + 1,
            seq,
            n_reads: cl.reads.len(),
            snp_count: snp.len(),
            start: s + f,
            end: s + l + 1,
        });
    }
    if out.is_empty() {
        return single(snp.len());
    }
    out
}

/// Phase every contig of an assembly into strain-resolved unitigs.
pub fn phase_assembly(asm: &Assembly, reads: &ReadStore, p: &Params, min_af: f32) -> Vec<Strain> {
    let mut out = Vec::new();
    for c in &asm.contigs {
        out.extend(phase_contig(&c.name, &c.seq, &c.reads, reads, p, min_af));
    }
    out
}

/// Render strain unitigs as FASTA.
pub fn strains_to_fasta(strains: &[Strain]) -> String {
    let mut s = String::new();
    for st in strains {
        s.push_str(&format!(
            ">{}_strain_{} reads={} snps={} span={}-{} len={}\n",
            st.parent,
            st.id,
            st.n_reads,
            st.snp_count,
            st.start + 1,
            st.end,
            st.seq.len()
        ));
        for chunk in st.seq.chunks(80) {
            s.push_str(std::str::from_utf8(chunk).unwrap_or(""));
            s.push('\n');
        }
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::ReadType;
    use crate::graph::Contig;
    use crate::seq::Record;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn upto(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
        fn base(&mut self) -> u8 {
            code_to_base((self.next() & 3) as u8)
        }
    }

    /// `n` reads of length `rlen` from `g` with substitution noise every ~`err` bases.
    fn sample(rng: &mut Rng, g: &[u8], n: usize, rlen: usize, err: usize) -> Vec<Vec<u8>> {
        (0..n)
            .map(|_| {
                let st = rng.upto(g.len() - rlen);
                let mut s = g[st..st + rlen].to_vec();
                for _ in 0..rlen / err {
                    let i = rng.upto(rlen);
                    s[i] = rng.base();
                }
                s
            })
            .collect()
    }

    fn run(contig: &[u8], seqs: Vec<Vec<u8>>) -> Vec<Strain> {
        let recs: Vec<Record> = seqs
            .into_iter()
            .enumerate()
            .map(|(i, seq)| Record {
                id: format!("r{i}"),
                seq,
                qual: Vec::new(),
            })
            .collect();
        let reads = ReadStore::from_records(&recs);
        let asm = Assembly {
            contigs: vec![Contig {
                name: "c".into(),
                seq: contig.to_vec(),
                reads: (0..recs.len() as u32).collect(),
                circular: false,
                coverage: 0.0,
                multiplicity: 1,
                is_repeat: false,
                path: vec![],
            }],
            links: vec![],
            alt: vec![],
        };
        let p = Params::for_read_type(ReadType::NanoHq);
        phase_assembly(&asm, &reads, &p, 0.2)
    }

    fn mismatches(a: &[u8], b: &[u8]) -> usize {
        a.iter().zip(b).filter(|(x, y)| x != y).count() + a.len().abs_diff(b.len())
    }

    #[test]
    fn separates_two_strains() {
        let mut rng = Rng(0x2545F4914F6CDD1D);
        let a: Vec<u8> = (0..30_000).map(|_| rng.base()).collect();
        let mut b = a.clone();
        for _ in 0..300 {
            let i = rng.upto(b.len());
            let old = b[i];
            while b[i] == old {
                b[i] = rng.base();
            }
        }
        let mut seqs = sample(&mut rng, &a, 150, 3000, 100);
        seqs.extend(sample(&mut rng, &b, 150, 3000, 100));
        let strains = run(&a, seqs);
        assert_eq!(strains.len(), 2, "two strains expected");
        for st in &strains {
            assert!(
                st.end - st.start > 25_000,
                "strain spans most of the contig"
            );
            let (ta, tb) = (&a[st.start..st.end], &b[st.start..st.end]);
            let best = mismatches(&st.seq, ta).min(mismatches(&st.seq, tb));
            assert!(
                best <= 10,
                "strain consensus matches one strain ({best} differences)"
            );
        }
        let (sa, sb) = (&strains[0], &strains[1]);
        let a_like = |s: &Strain| {
            mismatches(&s.seq, &a[s.start..s.end]) < mismatches(&s.seq, &b[s.start..s.end])
        };
        assert_ne!(a_like(sa), a_like(sb), "one strain of each");
    }

    #[test]
    fn strain_deletion_is_left_out() {
        // Strain b lacks 4.5 kb of strain a (the contig); 20 kb reads span the gap.
        let mut rng = Rng(0xA0761D6478BD642F);
        let a: Vec<u8> = (0..60_000).map(|_| rng.base()).collect();
        let mut b = a.clone();
        for _ in 0..600 {
            let i = rng.upto(b.len());
            let old = b[i];
            while b[i] == old {
                b[i] = rng.base();
            }
        }
        let (d0, d1) = (30_000, 34_500);
        b.drain(d0..d1);
        let mut seqs = sample(&mut rng, &a, 30, 20_000, 100);
        seqs.extend(sample(&mut rng, &b, 30, 20_000, 100));
        let strains = run(&a, seqs);
        // The b strain spans the deletion without the 4.5 kb (the reads skip a few
        // bases next to each breakpoint, so the length is compared, not the bases),
        // and matches b on both sides of it.
        let to_b = |x: usize| if x <= d0 { x } else { x - (d1 - d0) };
        let b_like = strains.iter().find(|st| {
            st.start + 5_000 < d0 && st.end > d1 + 5_000 && {
                let t = &b[to_b(st.start)..to_b(st.end)];
                st.seq.len().abs_diff(t.len()) <= 64
                    && mismatches(&st.seq[..5_000], &t[..5_000]) <= 5
                    && mismatches(&st.seq[st.seq.len() - 5_000..], &t[t.len() - 5_000..]) <= 5
            }
        });
        assert!(b_like.is_some(), "a strain matches b across the deletion");
    }

    #[test]
    fn clonal_genome_is_not_split() {
        // 10× of noisy reads: a few columns carry the same error in 2+ reads and are
        // called as SNPs, but no two read clusters differ there consistently.
        let mut rng = Rng(0x9E3779B97F4A7C15);
        let g: Vec<u8> = (0..30_000).map(|_| rng.base()).collect();
        let strains = run(&g, sample(&mut rng, &g, 100, 3000, 40));
        assert_eq!(strains.len(), 1);
        assert_eq!(strains[0].seq, g);
        // Raw-read noise (10 % substitutions) at 20×: many error columns, no split.
        let strains = run(&g, sample(&mut rng, &g, 200, 3000, 10));
        assert_eq!(strains.len(), 1);
    }
}
