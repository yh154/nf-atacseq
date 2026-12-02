#!/usr/bin/env Rscript
# Final consensus table in the layout of diffbind_consensus_sites_example.csv (CSV).
#
# format_consensus.R --annotated <annotated.tsv from annotate_peaks.R> --sites <consensus_sites.tsv> --out <file>
# --annotated is a DiffBind result table annotated by ANNOTATE_PEAKS (the same sites as --sites).
# Columns: chr start end width | log2Conc_mean_* log2FC_* pvalue FDR | normCount_<sample> | called_<sample> | n_called |
#          annotation geneChr geneStart geneEnd geneLength geneStrand(1 = +, 2 = -) geneId transcriptId distanceToTSS
#          ENSEMBL SYMBOL GENENAME
# --sites comes from diffbind.R (statistics, normalised counts, called flags). start is 1-based (DiffBind convention).
# Rows follow --sites order.
# ENSEMBL = Ensembl id without version, SYMBOL = gene_name, GENENAME = GTF 'description' attribute (NA if the GTF has none).

parse_args <- function(argv) {
  out <- list(); i <- 1
  while (i <= length(argv)) { out[[sub("^--", "", argv[i])]] <- argv[i + 1]; i <- i + 2 }
  out
}
a <- parse_args(commandArgs(trailingOnly = TRUE))
if (is.null(a$annotated) || is.null(a$out) || is.null(a$sites)) stop("Usage: format_consensus.R --annotated <tsv> --out <file> --sites <tsv>")

ann <- read.delim(a$annotated, check.names = FALSE, stringsAsFactors = FALSE, quote = "", na.strings = "NA")
need <- c("Chr", "Start", "End", "annotation", "geneChr", "geneStart", "geneEnd", "geneLength", "gene_strand",
          "gene_id", "transcriptId", "distanceToTSS", "gene_id_nover", "gene_name", "gene_description")
if (length(miss <- setdiff(need, names(ann)))) stop("Annotated table lacks column(s): ", paste(miss, collapse = ", "))

ann_out <- data.frame(annotation = ann$annotation, geneChr = ann$geneChr, geneStart = ann$geneStart,
                      geneEnd = ann$geneEnd, geneLength = ann$geneLength,
                      geneStrand = ifelse(ann$gene_strand == "+", 1L, 2L),
                      geneId = ann$gene_id, transcriptId = ann$transcriptId, distanceToTSS = ann$distanceToTSS,
                      ENSEMBL = ann$gene_id_nover, SYMBOL = ann$gene_name, GENENAME = ann$gene_description,
                      stringsAsFactors = FALSE)
ann_key <- paste(ann$Chr, ann$Start, ann$End, sep = ":")   # DiffBind-derived table: 1-based start
if (anyDuplicated(ann_key)) stop("Duplicate sites in the annotated table")

s <- read.delim(a$sites, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
skey <- paste(s$chr, s$start, s$end, sep = ":")
if (anyDuplicated(skey)) stop("Duplicate sites in --sites")
idx <- match(skey, ann_key)
if (anyNA(idx)) stop(sum(is.na(idx)), " DiffBind site(s) are missing from the annotated table")
out <- cbind(s, ann_out[idx, , drop = FALSE])
for (cl in c("annotation", "geneId", "distanceToTSS", "SYMBOL"))
  if (all(is.na(out[[cl]]))) warning("annotation column ", cl, " is empty in the output")
write.csv(out, a$out, row.names = FALSE)   # quoted strings, as in the example
message("Wrote ", a$out, " (", nrow(out), " sites, ", ncol(out), " columns)")
