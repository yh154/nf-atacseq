#!/usr/bin/env python3
"""TSS enrichment per sample from a deepTools computeMatrix (reference-point, TSS-centred) matrix.

score = mean signal in the +/-50 bp around the TSS / mean signal in the outermost 100 bp on each side.
Writes a MultiQC custom-content table.
"""
import gzip
import json
import sys

import numpy as np


def main(matrix_path, out_path):
    with gzip.open(matrix_path, "rt") as fh:
        header = json.loads(fh.readline().lstrip("@"))
        bounds = header["sample_boundaries"]
        labels = header["sample_labels"]

        def first(x):
            return x[0] if isinstance(x, list) else x

        up, down, bin_size = first(header["upstream"]), first(header["downstream"]), first(header["bin size"])

        total = np.zeros(bounds[-1])
        count = np.zeros(bounds[-1])
        for line in fh:
            row = np.array(line.rstrip("\n").split("\t")[6:], dtype=float)
            ok = ~np.isnan(row)
            total[ok] += row[ok]
            count[ok] += 1

    with np.errstate(invalid="ignore", divide="ignore"):
        profile = total / count

    n_up = int(up / bin_size)
    centre = slice(n_up - int(50 / bin_size), n_up + int(50 / bin_size))
    flank = int(100 / bin_size)

    with open(out_path, "w") as out:
        out.write("# id: 'tss_enrichment'\n")
        out.write("# section_name: 'TSS enrichment'\n")
        out.write("# description: 'Mean CPM signal within 50 bp of the TSS divided by the mean in the outer 100 bp of the +/-2 kb window'\n")
        out.write("# plot_type: 'bargraph'\n")
        out.write("Sample\tTSS_enrichment\n")
        for i, label in enumerate(labels):
            p = profile[bounds[i]:bounds[i + 1]]
            flanks = np.concatenate([p[:flank], p[-flank:]])
            score = np.nanmean(p[centre]) / np.nanmean(flanks) if np.nanmean(flanks) > 0 else float("nan")
            out.write(f"{label}\t{score:.3f}\n")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("Usage: tss_enrichment.py <matrix.gz> <out_mqc.tsv>")
    main(sys.argv[1], sys.argv[2])
