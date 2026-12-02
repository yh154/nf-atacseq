#!/usr/bin/env Rscript
# Dot plot of HOMER known-motif enrichment.
#
# plot_motifs.R --prefix <name> --inputs <prefix.up.knownResults.txt,prefix.down.knownResults.txt,...> [--top 15] [--outdir .]
#
# Input file names are <prefix>.<direction>.knownResults.txt (direction = up | down | all).
# Rows: top motifs (by p-value) per direction, merged across directions. Columns: direction.
# Dot size = % of target sequences with the motif, colour = -log10(p-value).
# Writes <prefix>.motif_dotplot.pdf and <prefix>.motif_dotplot.tsv.

suppressPackageStartupMessages(library(ggplot2))

parse_args <- function(argv) {
  out <- list(); i <- 1
  while (i <= length(argv)) { out[[sub("^--", "", argv[i])]] <- argv[i + 1]; i <- i + 2 }
  out
}
a <- parse_args(commandArgs(trailingOnly = TRUE))
if (is.null(a$prefix) || is.null(a$inputs)) stop("Usage: plot_motifs.R --prefix <name> --inputs <f1,f2,...>")
top    <- if (is.null(a$top)) 15 else as.integer(a$top)
outdir <- if (is.null(a$outdir)) "." else a$outdir
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

read_known <- function(f) {
  nm <- basename(f)
  direction <- sub("\\.knownResults\\.txt$", "", substring(nm, nchar(a$prefix) + 2))   # <prefix>.<direction>.knownResults.txt
  k <- read.delim(f, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
  # a skipped HOMER run leaves a header plus an empty stub row: drop rows without a motif name or p-value
  k <- k[!is.na(k[[1]]) & nzchar(trimws(k[[1]])) & !is.na(suppressWarnings(as.numeric(k[[3]]))), , drop = FALSE]
  if (nrow(k) == 0) return(NULL)
  # HOMER columns: 1 Motif Name, 2 Consensus, 3 P-value, 4 Log P-value, 5 q-value, 6 # target, 7 % target, 8 # bg, 9 % bg
  pct <- function(x) as.numeric(sub("%", "", x, fixed = TRUE))
  data.frame(direction = direction,
             motif = sub("/.*$", "", k[[1]]),            # "Sox2(HMG)/mES-Sox2-ChIP-Seq(GSE11431)/Homer" -> "Sox2(HMG)"
             pvalue = as.numeric(k[[3]]),
             qvalue = as.numeric(k[[5]]),
             pct_target = pct(k[[7]]),
             pct_background = pct(k[[9]]),
             stringsAsFactors = FALSE)
}

files <- strsplit(a$inputs, ",", fixed = TRUE)[[1]]
dat <- do.call(rbind, lapply(files, read_known))
if (is.null(dat) || nrow(dat) == 0) { message("No motif results for ", a$prefix); quit(status = 0) }

# -log10(p), capped so that HOMER's p = 1e-300 style values do not dominate the colour scale
dat$neglog10p <- pmin(-log10(pmax(dat$pvalue, 1e-300)), 50)
dat$direction <- factor(dat$direction, levels = intersect(c("up", "down", "all"), unique(dat$direction)))

sel <- unique(unlist(lapply(split(dat, dat$direction), function(x) head(x$motif[order(x$pvalue)], top))))
plt <- dat[dat$motif %in% sel, ]
# same motif name can occur more than once (different databases): keep the best hit per motif and direction
plt <- plt[order(plt$pvalue), ]
plt <- plt[!duplicated(paste(plt$motif, plt$direction)), ]
best <- tapply(plt$pvalue, plt$motif, min)
plt$motif <- factor(plt$motif, levels = names(sort(best, decreasing = TRUE)))

write.table(plt[order(plt$direction, plt$pvalue), ], file.path(outdir, paste0(a$prefix, ".motif_dotplot.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

p <- ggplot(plt, aes(x = direction, y = motif, size = pct_target, colour = neglog10p)) +
  geom_point() +
  scale_colour_gradient(low = "#56B4E9", high = "#D55E00", name = expression(-log[10](italic(p)))) +
  scale_size_continuous(range = c(2, 9), name = "% targets\nwith motif") +
  labs(title = paste0("Known motif enrichment: ", a$prefix), x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

pdf(file.path(outdir, paste0(a$prefix, ".motif_dotplot.pdf")),
    width = 4.5 + 0.6 * nlevels(plt$direction), height = 1.5 + 0.25 * nlevels(plt$motif))
print(p)
invisible(dev.off())
message("Done: ", a$prefix)
