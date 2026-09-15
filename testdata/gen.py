#!/usr/bin/env python3
"""Generate a synthetic long-read metagenome for RustyFly end-to-end testing.

Contents:
  * genomeA : 8 kb linear, present as two strains differing by ~0.6% SNPs
  * genomeB : 6 kb circular (reads sampled across the origin)
  * a 1.2 kb repeat element inserted into both genomes (collapsed-repeat test)
Reads are sampled with substitution noise to mimic Nanopore raw (~4%) or
PacBio HiFi (~0.2%) depending on the profile.
"""
import random, gzip, sys

random.seed(20260613)
BASES = "ACGT"

def rand_seq(n):
    return "".join(random.choice(BASES) for _ in range(n))

def mutate(seq, rate):
    s = list(seq)
    for i in range(len(s)):
        if random.random() < rate:
            s[i] = random.choice([b for b in BASES if b != s[i]])
    return "".join(s)

def revcomp(seq):
    comp = {"A":"T","C":"G","G":"C","T":"A","N":"N"}
    return "".join(comp[b] for b in reversed(seq))

# ---- Build reference genomes -------------------------------------------------
repeat = rand_seq(1200)                      # shared mobile element
A_core = rand_seq(3500) + repeat + rand_seq(3300)   # ~8 kb linear
B_core = rand_seq(2400) + repeat + rand_seq(2400)   # ~6 kb circular

# Two strains of genome A (SNP-level divergence for phasing).
A1 = A_core
A2 = mutate(A_core, 0.006)

def sample_linear(genome, depth, mean_len, err, tag, reads, qdefault="I"):
    glen = len(genome)
    n = max(1, depth * glen // mean_len)
    for i in range(n):
        rlen = min(glen, max(800, int(random.gauss(mean_len, mean_len * 0.2))))
        start = random.randint(0, max(0, glen - rlen))
        frag = genome[start:start + rlen]
        if random.random() < 0.5:
            frag = revcomp(frag)
        frag = mutate(frag, err)
        reads.append((f"{tag}_{i}", frag, qdefault * len(frag)))

def sample_circular(genome, depth, mean_len, err, tag, reads, qdefault="I"):
    glen = len(genome)
    doubled = genome + genome
    n = max(1, depth * glen // mean_len)
    for i in range(n):
        rlen = min(glen, max(800, int(random.gauss(mean_len, mean_len * 0.2))))
        start = random.randint(0, glen - 1)
        frag = doubled[start:start + rlen]
        if random.random() < 0.5:
            frag = revcomp(frag)
        frag = mutate(frag, err)
        reads.append((f"{tag}_{i}", frag, qdefault * len(frag)))

def write_fastq(path, reads, gz=False):
    op = gzip.open(path, "wt") if gz else open(path, "w")
    with op as fh:
        for name, seq, qual in reads:
            fh.write(f"@{name}\n{seq}\n+\n{qual}\n")

def write_fasta(path, reads):
    with open(path, "w") as fh:
        for name, seq, _ in reads:
            fh.write(f">{name}\n")
            for j in range(0, len(seq), 80):
                fh.write(seq[j:j+80] + "\n")

profile = sys.argv[1] if len(sys.argv) > 1 else "nano"
out = sys.argv[2] if len(sys.argv) > 2 else "reads"

reads = []
if profile == "nano":
    err = 0.04
    mean_len = 2500
elif profile == "hifi":
    err = 0.002
    mean_len = 2500
else:
    err = 0.02
    mean_len = 2500

# Genome A: two strains, ~12x each.
sample_linear(A1, 12, mean_len, err, "A1", reads)
sample_linear(A2, 12, mean_len, err, "A2", reads)
# Genome B: circular, ~16x.
sample_circular(B_core, 16, mean_len, err, "B", reads)

random.shuffle(reads)

write_fastq(out + ".fastq", reads, gz=False)
write_fastq(out + ".fastq.gz", reads, gz=True)
write_fasta(out + ".fasta", reads)

print(f"profile={profile} err={err}")
print(f"reads={len(reads)}  totbp={sum(len(s) for _,s,_ in reads)}")
print(f"genomeA={len(A1)}bp (2 strains)  genomeB={len(B_core)}bp circular  repeat=1200bp")
print(f"wrote {out}.fastq / {out}.fastq.gz / {out}.fasta")
