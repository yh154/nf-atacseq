#!/usr/bin/env python3
"""Merge plot PDFs into one PDF, one plot per page (PyPDF2; vector output is kept).

collect_plots.py --output part.pdf <pdf files or directories ...>      one module's plots -> one PDF (sections + bookmarks)
collect_plots.py --merge --output plot_DDMMYY.pdf <part PDFs ...>       append the parts in file-name order (1_*, 2_*, 3_*), bookmarks kept

Pages are ordered by section (QC, consensus peaks, DiffBind, enrichment, motifs, footprinting); each section is a bookmark
and each plot is a sub-bookmark named after its file.
"""
import argparse
import os
import re
import sys

from PyPDF2 import PdfReader, PdfWriter

# (regex on file name, section title); first match wins, order = page order
SECTIONS = [
    (r"^fingerprint\.|^tss_(profile|heatmap)\.|insert_size_histogram", "Library QC"),
    (r"^consensus\.", "Consensus peaks"),
    (r"^(pca_all|correlation_heatmap)\.", "DiffBind: all samples"),
    (r"\.(pca|ma|volcano|heatmap)\.pdf$", "DiffBind: contrast"),
    (r"\.(annotation_pie|tss_distance)\.pdf$", "DiffBind: peak annotation"),
    (r"\.enrichment_dotplot\.pdf$", "Functional enrichment"),
    (r"\.motif_dotplot\.pdf$", "Motif enrichment"),
    (r"\.footprint\.pdf$", "TF footprinting"),
    (r"\.atac_vs_rna\.pdf$", "ATAC vs RNA-seq integration"),
]

FOOTPRINT_CROP_TOP = 0.678   # fraction of the PlotAggregate figure above the comparison panel (dropped)


def rank(name):
    for i, (pat, _) in enumerate(SECTIONS):
        if re.search(pat, name):
            return i, SECTIONS[i][1]
    return len(SECTIONS), "Other"


def gather(paths):
    out = []
    for p in paths:
        if os.path.isdir(p):
            for root, _, fs in os.walk(p):
                out += [os.path.join(root, f) for f in fs if f.lower().endswith(".pdf")]
        elif p.lower().endswith(".pdf"):
            out.append(p)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    ap.add_argument("--merge", action="store_true", help="inputs are finished part PDFs: concatenate them in name order")
    ap.add_argument("inputs", nargs="+")
    a = ap.parse_args()

    files = gather(a.inputs)
    if not files:
        sys.exit("No PDF files found")
    if a.merge:
        w = PdfWriter()
        for f in sorted(files, key=os.path.basename):
            w.append(f)                      # pages and the bookmarks of the part
        with open(a.output, "wb") as fh:
            w.write(fh)
        print(f"Wrote {a.output} ({len(w.pages)} pages from {len(files)} parts)")
        return
    files.sort(key=lambda f: (rank(os.path.basename(f))[0], os.path.basename(f)))

    w = PdfWriter()
    parents = {}
    n = 0
    for f in files:
        name = os.path.basename(f)
        section = rank(name)[1]
        first = len(w.pages)
        for page in PdfReader(f).pages:
            if name.endswith(".footprint.pdf"):
                # TOBIAS PlotAggregate stacks one panel per signal plus the comparison panel at the bottom: keep the latter
                box = page.mediabox
                bottom, top = float(box.bottom), float(box.top)
                new_top = bottom + (top - bottom) * (1 - FOOTPRINT_CROP_TOP)
                for b_ in (page.mediabox, page.cropbox):   # both, so every viewer / rasteriser shows the cropped page
                    b_.lower_left = (float(box.left), bottom)
                    b_.upper_right = (float(box.right), new_top)
            w.add_page(page)
            n += 1
        if section not in parents:
            parents[section] = w.add_outline_item(section, first)
        label = name[: -len(".footprint.pdf")] if name.endswith(".footprint.pdf") else name
        w.add_outline_item(label, first, parent=parents[section])
    with open(a.output, "wb") as fh:
        w.write(fh)
    print(f"Wrote {a.output} ({n} pages)")


if __name__ == "__main__":
    main()
