#!/usr/bin/env Rscript
# Functional enrichment of genes linked to differential peaks (over-representation, clusterProfiler::enricher).
#
# enrich_peaks.R --input <contrast.diffbind_results.annotated.tsv> --contrast <name> --gmt <gene sets.gmt>
#                [--id_col gene_name] [--fdr 0.05] [--lfc 0] [--max_dist 50000]
#                [--padj 0.05] [--min_genes 10] [--top 12] [--outdir .]
#
# Foreground: genes linked (ChIPseeker nearest gene, <= --max_dist from the TSS) to significantly up / down peaks.
# Universe  : genes linked to all tested peaks of the contrast.
# Gene sets : any GMT (GO, KEGG, Hallmark, ...); --id_col must match the identifiers used in the GMT
#             (gene_name for symbol GMTs, gene_id_nover for Ensembl ID GMTs).
# Writes <contrast>.{up,down}.clusterProfiler_ORA.tsv and <contrast>.enrichment_dotplot.pdf.

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(ggplot2)
})

parse_args <- function(argv) {
  out <- list(); i <- 1
  while (i <= length(argv)) { out[[sub("^--", "", argv[i])]] <- argv[i + 1]; i <- i + 2 }
  out
}
a <- parse_args(commandArgs(trailingOnly = TRUE))
if (is.null(a$input) || is.null(a$contrast) || is.null(a$gmt)) {
  stop("Usage: enrich_peaks.R --input <annotated.tsv> --contrast <name> --gmt <file.gmt>")
}
num <- function(x, default) if (is.null(x)) default else as.numeric(x)
id_col     <- if (is.null(a$id_col)) "gene_name" else a$id_col
fdr        <- num(a$fdr, 0.05)
lfc        <- num(a$lfc, 0)
max_dist   <- num(a$max_dist, 50000)
padj_cut   <- num(a$padj, 0.05)
min_genes  <- num(a$min_genes, 10)
top_n      <- num(a$top, 12)
outdir     <- if (is.null(a$outdir)) "." else a$outdir
cname      <- a$contrast
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

d <- read.delim(a$input, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
need <- c("FDR", "Fold", "distanceToTSS", id_col)
if (!all(need %in% names(d))) stop("Input is missing column(s): ", paste(setdiff(need, names(d)), collapse = ", "))

t2g <- read.gmt(a$gmt)
if (nrow(t2g) == 0) stop("No gene sets read from ", a$gmt)
names(t2g) <- c("term", "gene")

linked <- d[!is.na(d$distanceToTSS) & abs(d$distanceToTSS) <= max_dist & !is.na(d[[id_col]]) & d[[id_col]] != "", ]
universe <- unique(linked[[id_col]])
sig  <- !is.na(linked$FDR) & linked$FDR < fdr & abs(linked$Fold) >= lfc
genes <- list(up = unique(linked[[id_col]][sig & linked$Fold > 0]),
              down = unique(linked[[id_col]][sig & linked$Fold < 0]))

overlap <- mean(universe %in% t2g$gene)
message(sprintf("%s: %d universe genes, %.0f%% present in the gene sets (id column: %s)",
                cname, length(universe), 100 * overlap, id_col))
if (overlap < 0.2) {
  warning("Fewer than 20% of the linked genes appear in the GMT. Check --enrich_gene_id against the GMT identifiers.")
}

results <- list()
for (dir in names(genes)) {
  g <- genes[[dir]]
  of <- file.path(outdir, paste0(cname, ".", dir, ".clusterProfiler_ORA.tsv"))
  if (length(g) < min_genes) {
    message(sprintf("  %s: %d genes (< %d), skipped", dir, length(g), min_genes))
    writeLines(sprintf("Skipped: %d linked genes (< --min_genes_enrich %d)", length(g), min_genes),
               file.path(outdir, paste0(cname, ".", dir, ".clusterProfiler_ORA.SKIPPED.txt")))
    next
  }
  res <- tryCatch(
    enricher(g, universe = universe, TERM2GENE = t2g, pvalueCutoff = 1, qvalueCutoff = 1,
             minGSSize = 5, maxGSSize = 1000),
    error = function(e) { message("  enricher failed for ", dir, ": ", conditionMessage(e)); NULL })
  if (is.null(res) || nrow(as.data.frame(res)) == 0) {
    message("  ", dir, ": no gene set overlaps the foreground genes")
    next
  }
  r <- as.data.frame(res)
  r$direction <- dir
  write.table(r, of, sep = "\t", quote = FALSE, row.names = FALSE)
  results[[dir]] <- r
  message(sprintf("  %s: %d genes, %d terms with p.adjust < %g", dir, length(g), sum(r$p.adjust < padj_cut), padj_cut))
}

# ---- dot plot: top terms per direction among p.adjust < --padj
if (length(results)) {
  allr <- do.call(rbind, results)
  allr <- allr[allr$p.adjust < padj_cut, , drop = FALSE]
  if (nrow(allr) > 0) {
    ratio <- vapply(strsplit(allr$GeneRatio, "/", fixed = TRUE), function(x) as.numeric(x[1]) / as.numeric(x[2]), numeric(1))
    allr$ratio <- ratio
    keep <- do.call(rbind, lapply(split(allr, allr$direction), function(x) head(x[order(x$p.adjust), ], top_n)))
    keep$label <- ifelse(nchar(keep$ID) > 55, paste0(substr(keep$ID, 1, 52), "..."), keep$ID)
    keep$label <- factor(keep$label, levels = unique(keep$label[order(-keep$p.adjust)]))
    keep$direction <- factor(keep$direction, levels = c("up", "down"))
    p <- ggplot(keep, aes(x = ratio, y = label, size = Count, colour = p.adjust)) +
      geom_point() +
      facet_wrap(~direction, scales = "free_y", ncol = 1, labeller = labeller(direction = function(x) paste0(x, "-regulated peaks"))) +
      scale_colour_gradient(low = "#D55E00", high = "#56B4E9", name = "adj. p") +
      scale_size_continuous(range = c(2, 7)) +
      labs(title = paste0("Functional enrichment: ", cname), x = "Gene ratio", y = NULL) +
      theme_bw(base_size = 11) +
      theme(plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold"))
    pdf(file.path(outdir, paste0(cname, ".enrichment_dotplot.pdf")), width = 9, height = 1.2 + 0.28 * nrow(keep) + 0.5 * length(unique(keep$direction)))
    print(p)
    invisible(dev.off())
  } else {
    message("No term passed p.adjust < ", padj_cut, "; dot plot skipped (tables are still written)")
  }
}
message("Done: ", cname)
