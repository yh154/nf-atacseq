#!/usr/bin/env python3
"""Pick TFs for footprint aggregate plots from a TOBIAS BINDetect results table.

select_footprint_tfs.py <bindetect_results.txt> [--top 12] [--alpha 0.05]

Prints one output_prefix (the BINDetect sub-directory name) per line: the TFs with the largest differential
binding (|change|) at p < alpha, balanced between gained (change > 0, more bound in the first condition) and lost.
If fewer than --top TFs pass, only those are printed; nothing is printed if none pass.
"""
import argparse
import csv
import sys

ap = argparse.ArgumentParser()
ap.add_argument("table")
ap.add_argument("--top", type=int, default=12)
ap.add_argument("--alpha", type=float, default=0.05)
a = ap.parse_args()

with open(a.table, newline="") as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))
if not rows:
    sys.exit(0)

cols = rows[0].keys()
change_col = [c for c in cols if c.endswith("_change")]
pval_col = [c for c in cols if c.endswith("_pvalue")]
if len(change_col) != 1 or len(pval_col) != 1:
    sys.exit("Expected exactly one *_change and one *_pvalue column in %s, found %s / %s" % (a.table, change_col, pval_col))
change_col, pval_col = change_col[0], pval_col[0]


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


hits = []
for r in rows:
    ch, p = num(r[change_col]), num(r[pval_col])
    if ch is not None and p is not None and p < a.alpha:
        hits.append((r["output_prefix"], ch))

hits.sort(key=lambda x: -abs(x[1]))
half = (a.top + 1) // 2
gained = [h for h in hits if h[1] > 0][:half]
lost = [h for h in hits if h[1] < 0][:half]
chosen = gained + lost
if len(chosen) < a.top:
    rest = [h for h in hits if h not in chosen]
    chosen += rest[: a.top - len(chosen)]
for name, _ in sorted(chosen, key=lambda x: -abs(x[1])):
    print(name)
