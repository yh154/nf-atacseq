#!/usr/bin/env Rscript
# Peak annotation figures from an annotated peak table (output of annotate_peaks.R).
#
# plot_peak_annotation.R --input <x.annotated.tsv> --label <name> [--mode consensus|diff]
#                        [--fdr 0.05] [--lfc 0] [--max_dist 50000] [--outdir .]
#
# mode consensus: one group, "all peaks".
# mode diff     : DiffBind result table (needs FDR and Fold); groups "up", "down" and "all tested" (background).
# Writes <label>.annotation_pie.pdf, <label>.tss_distance.pdf and <label>.annotation_summary.tsv.

suppressPackageStartupMessages(library(ggplot2))

parse_args <- function(argv) {
  out <- list(); i <- 1
  while (i <= length(argv)) { out[[sub("^--", "", argv[i])]] <- argv[i + 1]; i <- i + 2 }
  out
}
a <- parse_args(commandArgs(trailingOnly = TRUE))
if (is.null(a$input) || is.null(a$label)) stop("Usage: plot_peak_annotation.R --input <annotated.tsv> --label <name>")
mode     <- if (is.null(a$mode)) "consensus" else a$mode
fdr      <- if (is.null(a$fdr)) 0.05 else as.numeric(a$fdr)
lfc      <- if (is.null(a$lfc)) 0 else as.numeric(a$lfc)
max_dist <- if (is.null(a$max_dist)) 50000 else as.numeric(a$max_dist)
outdir   <- if (is.null(a$outdir)) "." else a$outdir
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# quote = "" : annotation strings contain apostrophes ("5' UTR")
d <- read.delim(a$input, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
need <- c("annotation", "distanceToTSS")
if (!all(need %in% names(d))) stop("Input must contain columns: ", paste(need, collapse = ", "))

# "Exon (ENST..., exon 1 of 3)" -> "Exon", "Promoter (<=1kb)" -> "Promoter", "Downstream (<=300)" -> "Downstream"
d$feature <- sub(" \\(.*$", "", d$annotation)
d$feature[is.na(d$feature) | d$feature == ""] <- "Unannotated"

groups <- list()
if (mode == "consensus") {
  groups[["all peaks"]] <- d
} else if (mode == "diff") {
  if (!all(c("FDR", "Fold") %in% names(d))) stop("--mode diff needs FDR and Fold columns")
  sig <- !is.na(d$FDR) & d$FDR < fdr & abs(d$Fold) >= lfc
  groups[["up"]]         <- d[sig & d$Fold > 0, , drop = FALSE]
  groups[["down"]]       <- d[sig & d$Fold < 0, , drop = FALSE]
  groups[["all tested"]] <- d
} else stop("--mode must be consensus or diff")

groups <- groups[vapply(groups, nrow, integer(1)) > 0]
if (length(groups) == 0) { message("No peaks to plot for ", a$label); quit(status = 0) }

group_label <- function(n, g) sprintf("%s (n = %d)", n, nrow(g))
glevels <- vapply(names(groups), function(n) group_label(n, groups[[n]]), character(1))

long <- do.call(rbind, lapply(names(groups), function(n) {
  g <- groups[[n]]
  data.frame(group = group_label(n, g), feature = g$feature, dist = g$distanceToTSS, stringsAsFactors = FALSE)
}))
long$group <- factor(long$group, levels = glevels)

# ---- summary table
tab <- as.data.frame(table(group = long$group, feature = long$feature), stringsAsFactors = FALSE)
tab <- tab[tab$Freq > 0, ]
tab$percent <- round(100 * tab$Freq / ave(tab$Freq, tab$group, FUN = sum), 2)
names(tab)[names(tab) == "Freq"] <- "n_peaks"
write.table(tab, file.path(outdir, paste0(a$label, ".annotation_summary.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- pie chart
base_levels <- c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic")
all_levels  <- c(base_levels[base_levels %in% tab$feature], setdiff(sort(unique(tab$feature)), base_levels))
pal <- c("Promoter" = "#D55E00", "5' UTR" = "#E69F00", "3' UTR" = "#F0E442", "Exon" = "#009E73",
         "Intron" = "#56B4E9", "Downstream" = "#CC79A7", "Distal Intergenic" = "#999999")
extra <- setdiff(all_levels, names(pal))
if (length(extra)) pal <- c(pal, setNames(rep("#0072B2", length(extra)), extra))
tab$feature <- factor(tab$feature, levels = all_levels)
tab$group   <- factor(tab$group, levels = glevels)

pie <- ggplot(tab, aes(x = "", y = percent, fill = feature)) +
  geom_col(width = 1, colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(percent >= 4, sprintf("%.0f%%", percent), "")),
            position = position_stack(vjust = 0.5), size = 3) +
  coord_polar("y", start = 0) +
  facet_wrap(~group, nrow = 1) +
  scale_fill_manual(values = pal[all_levels], drop = FALSE) +
  labs(title = paste0("Peak annotation: ", a$label), fill = "Genomic feature") +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5), strip.text = element_text(face = "bold"))

ng <- length(glevels)
pdf(file.path(outdir, paste0(a$label, ".annotation_pie.pdf")), width = 3.2 * ng + 2, height = 3.8)
print(pie)
invisible(dev.off())

# ---- distance to TSS
dd <- long[!is.na(long$dist) & abs(long$dist) <= max_dist, ]
if (nrow(dd) > 0) {
  hist_p <- ggplot(dd, aes(x = dist / 1000)) +
    geom_histogram(bins = 60, fill = "#0072B2", colour = "white", linewidth = 0.1) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey30") +
    facet_wrap(~group, ncol = 1, scales = "free_y") +
    labs(title = paste0("Distance to nearest TSS: ", a$label),
         x = "Distance to TSS (kb)", y = "Peaks",
         caption = sprintf("Peaks within +/- %g kb of a TSS", max_dist / 1000)) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold"))
  pdf(file.path(outdir, paste0(a$label, ".tss_distance.pdf")), width = 7, height = 2.4 * ng + 1)
  print(hist_p)
  invisible(dev.off())
} else {
  message("No peaks within ", max_dist, " bp of a TSS; TSS distance plot skipped for ", a$label)
}
message("Done: ", a$label)
