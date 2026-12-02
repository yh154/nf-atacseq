#!/usr/bin/env python3
"""Synthetic RNA-seq DE tables for testing the RNA-seq integration (run from the project root after a DiffBind run).
Usage: python3 assets/test/make_rna_test.py hpc_results_test/diffbind/treat_vs_control/treat_vs_control.diffbind_results.annotated.tsv
Writes assets/test/rna/{rna_ok,rna_symbol,rna_mouse,rna_unrelated}.csv for contrast treat_vs_control."""
import csv, os, random, re, sys
random.seed(1)
contrast = "treat_vs_control"
best = {}                                   # gene_id_nover -> (FDR, Fold, symbol)
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    g = r["gene_id_nover"]
    if g and (g not in best or float(r["FDR"]) < best[g][0]):
        best[g] = (float(r["FDR"]), float(r["Fold"]), r["gene_name"])
genes = {}                                  # all GTF genes: id -> symbol
for l in open("assets/test/genes.gtf"):
    f = l.rstrip("\n").split("\t")
    if len(f) > 8 and f[2] == "gene":
        genes[re.search(r'gene_id "([^.";]+)', f[8]).group(1)] = re.search(r'gene_name "([^"]+)"', f[8]).group(1)
rows = []
for i, (g, sym) in enumerate(sorted(genes.items())):
    fdr, fold, _ = best.get(g, (1, 0, sym))
    lfc = 0.7 * fold + random.gauss(0, 0.3)          # concordant with ATAC, plus noise
    if i % 8 == 7: lfc = -lfc                        # a few discordant genes
    padj = 1e-6 if abs(lfc) > 0.8 else 0.4
    rows.append((g, sym, round(lfc, 3), padj))
os.makedirs("assets/test/rna", exist_ok=True)
def write(name, recs):
    with open(f"assets/test/rna/{name}.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["contrast", "gene", "log2FoldChange", "padj"])
        for gene, lfc, padj in recs: w.writerow([contrast, gene, lfc, padj])
write("rna_ok",        [(f"{g}.{9 + i % 3}", l, p) for i, (g, s, l, p) in enumerate(rows)])   # other version suffixes
write("rna_symbol",    [(s, l, p) for g, s, l, p in rows])
write("rna_mouse",     [(g.replace("ENSG", "ENSMUSG"), l, p) for g, s, l, p in rows])
write("rna_unrelated", [(f"ENSG0000{200000 + i}", l, p) for i, (g, s, l, p) in enumerate(rows)])
print(len(rows), "genes;", sum(g in best for g, *_ in rows), "with ATAC peaks")
