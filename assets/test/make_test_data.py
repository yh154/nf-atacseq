#!/usr/bin/env python3
"""Generate a tiny synthetic paired-end ATAC-seq dataset (pure stdlib, deterministic).

Design: 2 conditions (control, treat) x 3 replicates.
  genome   chr1 (400 kb) + chrM (6 kb); a 1.5 kb repeat is copied inside chr1 so some reads multimap
  genes    24 genes on chr1 with versioned Ensembl IDs (ENSG0000010xxxx.N), symbols and biotypes
  peaks    60 open regions: 40 constant, 10 more open in treat, 10 more open in control; most at promoters
  blacklist one 3 kb chr1 region that receives reads (they must be removed by the pipeline)
  reads    fragments = nucleosome-free (~40-120 bp) + mono-nucleosome (~180-300 bp), 2x50 bp,
           Nextera adapter read-through on short fragments, ~12% chrM, ~8% PCR duplicates
Usage: python3 make_test_data.py [outdir]   (default: the directory of this script)
"""
import gzip
import os
import random
import sys

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
FQ = os.path.join(OUT, "fastq")
os.makedirs(FQ, exist_ok=True)
rng = random.Random(20240601)

CHR1, CHRM = 400_000, 6_000
READ_LEN = 50
PAIRS = 45_000           # per sample
ADAPTER1 = "CTGTCTCTTATACACATCTCCGAGCCCACGAGAC"   # Nextera R1 read-through
ADAPTER2 = "CTGTCTCTTATACACATCTGACGCTGCCGACGA"    # Nextera R2 read-through
COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(COMP)[::-1]


def rand_seq(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


# ---------------- genome ----------------
chr1 = list(rand_seq(CHR1))
repeat_src, repeat_dst, repeat_len = 150_000, 330_000, 1_500
chr1[repeat_dst:repeat_dst + repeat_len] = chr1[repeat_src:repeat_src + repeat_len]
chr1 = "".join(chr1)
chrm = rand_seq(CHRM)
genome = {"chr1": chr1, "chrM": chrm}

with open(os.path.join(OUT, "genome.fa"), "w") as fh:
    for name, seq in genome.items():
        fh.write(f">{name}\n")
        for i in range(0, len(seq), 60):
            fh.write(seq[i:i + 60] + "\n")

# ---------------- genes / GTF ----------------
genes = []
with open(os.path.join(OUT, "genes.gtf"), "w") as gtf:
    for i in range(24):
        start = 8_000 + i * 15_500 + rng.randint(0, 2_000)
        strand = "+" if i % 2 == 0 else "-"
        end = start + rng.randint(3_000, 8_000)
        gid, ver = f"ENSG{100000 + i:011d}", rng.randint(1, 12)
        gname = f"GENE{i + 1}"
        biotype = "protein_coding" if i % 6 else "lncRNA"
        tid = f"ENST{100000 + i:011d}"
        attr_g = f'gene_id "{gid}.{ver}"; gene_version "{ver}"; gene_name "{gname}"; gene_biotype "{biotype}";'
        attr_t = attr_g + f' transcript_id "{tid}.1"; transcript_biotype "{biotype}";'
        gtf.write(f"chr1\ttest\tgene\t{start + 1}\t{end}\t.\t{strand}\t.\t{attr_g}\n")
        gtf.write(f"chr1\ttest\ttranscript\t{start + 1}\t{end}\t.\t{strand}\t.\t{attr_t}\n")
        # 3 exons
        L = end - start
        exons = [(start, start + 400), (start + L // 2, start + L // 2 + 300), (end - 500, end)]
        for n, (es, ee) in enumerate(exons, 1):
            gtf.write(f"chr1\ttest\texon\t{es + 1}\t{ee}\t.\t{strand}\t.\t{attr_t} exon_number \"{n}\";\n")
        tss = start if strand == "+" else end
        genes.append((gid, tss, strand))

# ---------------- peaks ----------------
# (center, constant/up/down); promoters of the first 20 genes + 40 distal sites
peaks = []
for k, (gid, tss, strand) in enumerate(genes):
    peaks.append(tss + rng.randint(-100, 100))
while len(peaks) < 60:
    c = rng.randint(5_000, CHR1 - 5_000)
    if all(abs(c - p) > 3_000 for p in peaks) and not (120_000 <= c <= 123_000) \
            and not (repeat_src - 500 <= c <= repeat_src + repeat_len + 500) \
            and not (repeat_dst - 500 <= c <= repeat_dst + repeat_len + 500):
        peaks.append(c)
peak_class = ["const"] * 40 + ["treat"] * 10 + ["control"] * 10
# shuffle but keep determinism; promoters can be any class
order = list(range(60))
rng.shuffle(order)
peak_class = [peak_class[o] for o in order]

BLACK = (120_000, 123_000)
with open(os.path.join(OUT, "blacklist.bed"), "w") as fh:
    fh.write(f"chr1\t{BLACK[0]}\t{BLACK[1]}\tsynthetic_blacklist\n")


def peak_weight(cls, cond):
    base = 1.0
    if cls == "const":
        return base
    if cls == cond:
        return base * 2.2  # strongly more open in that condition
    return base * 0.35


# ---------------- fragments ----------------
def frag_len():
    r = rng.random()
    if r < 0.55:
        return rng.randint(40, 120)          # nucleosome-free
    if r < 0.90:
        return int(rng.gauss(200, 20))       # mono-nucleosome
    return int(rng.gauss(400, 30))           # di-nucleosome


def qual(n):
    return "".join(rng.choice("FFFFFFFFF:,") for _ in range(n))


def mutate(seq, rate=0.005):
    s = list(seq)
    for i in range(len(s)):
        if rng.random() < rate:
            s[i] = rng.choice("ACGT")
    return "".join(s)


def make_pair(chrom, fstart, flen):
    seq = genome[chrom][fstart:fstart + flen]
    if len(seq) < flen or "N" in seq:
        return None
    r1 = seq[:READ_LEN]
    r2 = revcomp(seq)[:READ_LEN]
    if flen < READ_LEN:  # read-through into adapters
        r1 = (seq + ADAPTER1)[:READ_LEN]
        r2 = (revcomp(seq) + ADAPTER2)[:READ_LEN]
    return mutate(r1), mutate(r2)


def simulate(cond, rep, name):
    weights = [peak_weight(c, cond) * rng.uniform(0.8, 1.25) for c in peak_class]
    total_w = sum(weights)
    # depth varies a bit between replicates
    n_pairs = int(PAIRS * rng.uniform(0.85, 1.15))
    pairs, made = [], 0
    while made < n_pairs:
        r = rng.random()
        flen = max(30, frag_len())
        if r < 0.12:                                   # chrM
            chrom, fs = "chrM", rng.randint(0, CHRM - flen - 1)
        elif r < 0.62:                                 # in peaks (~50% of nuclear -> FRiP ~0.5)
            x, acc = rng.random() * total_w, 0.0
            for c, w in zip(peaks, weights):
                acc += w
                if x <= acc:
                    break
            chrom, fs = "chr1", max(0, c + int(rng.gauss(0, 150)) - flen // 2)
        elif r < 0.66:                                 # blacklist region
            chrom, fs = "chr1", rng.randint(BLACK[0], BLACK[1] - flen)
        elif r < 0.70:                                 # multimapping repeat
            off = rng.randint(0, repeat_len - flen)
            chrom, fs = "chr1", (repeat_src if rng.random() < 0.5 else repeat_dst) + off
        else:                                          # background
            chrom, fs = "chr1", rng.randint(0, CHR1 - flen - 1)
        if chrom == "chr1" and fs + flen >= CHR1:
            continue
        p = make_pair(chrom, fs, flen)
        if p is None:
            continue
        pairs.append(p)
        made += 1
        if rng.random() < 0.08:                        # PCR duplicate
            pairs.append(p)
    rng.shuffle(pairs)
    with gzip.open(os.path.join(FQ, f"{name}_R1.fastq.gz"), "wt", compresslevel=6) as f1, \
            gzip.open(os.path.join(FQ, f"{name}_R2.fastq.gz"), "wt", compresslevel=6) as f2:
        for i, (a, b) in enumerate(pairs):
            f1.write(f"@{name}.{i} 1:N:0\n{a}\n+\n{qual(len(a))}\n")
            f2.write(f"@{name}.{i} 2:N:0\n{b}\n+\n{qual(len(b))}\n")


rows = ["sample,fastq_1,fastq_2,condition,replicate,batch"]
for cond in ("control", "treat"):
    for rep in (1, 2, 3):
        name = f"{cond}_{rep}"
        simulate(cond, rep, name)
        rows.append(f"{name},assets/test/fastq/{name}_R1.fastq.gz,assets/test/fastq/{name}_R2.fastq.gz,"
                    f"{cond},{rep},b{rep}")
with open(os.path.join(OUT, "samplesheet.csv"), "w") as fh:
    fh.write("\n".join(rows) + "\n")
print("wrote test data to", OUT)
