#!/usr/bin/env Rscript
# Annotate peak tables with ChIPseeker and carry gene identifiers.
#
# --gtf <gtf[.gz]>  [--txdb <txdb.sqlite>]  --inputs a.bed,b.diffbind_results.tsv,...  [--tss_region -3000,0]
# --tss_region: promoter window upstream,downstream of the TSS (default -3000,0 as in the DiffBind reference pipeline).
# Input: BED (no header; col4 = id if present) or TSV with a header containing Chr/Start/End (1-based start).
# Output (<input stem>.annotated.tsv): input columns + gene_id, gene_id_nover (Ensembl version stripped = primary key),
#   gene_name, gene_biotype, distanceToTSS, annotation, gene_strand, plus the raw ChIPseeker gene fields
#   geneChr, geneStart, geneEnd, geneLength, transcriptId and gene_description (GTF 'description' attribute, NA if absent).

suppressPackageStartupMessages({
  library(ChIPseeker)
  library(GenomicFeatures)
  library(GenomicRanges)
  library(rtracklayer)
})

parse_args <- function(argv) {
  out <- list(); i <- 1
  while (i <= length(argv)) { out[[sub("^--", "", argv[i])]] <- argv[i + 1]; i <- i + 2 }
  out
}
a <- parse_args(commandArgs(trailingOnly = TRUE))
if (is.null(a$gtf) || is.null(a$inputs)) stop("Usage: annotate_peaks.R --gtf <gtf> --inputs <f1,f2,...>")
inputs <- strsplit(a$inputs, ",", fixed = TRUE)[[1]]
tss_region <- as.integer(strsplit(if (is.null(a$tss_region)) "-3000,0" else a$tss_region, ",", fixed = TRUE)[[1]])
if (length(tss_region) != 2 || anyNA(tss_region)) stop("--tss_region must be 'upstream,downstream', e.g. -3000,0")

# conspicuous boxed warning (annotation missing / incomplete)
banner <- function(...) {
  bar <- strrep("!", 78)
  message("\n", paste(c(bar, paste0("!! ", c(...)), bar), collapse = "\n"), "\n")
}

# BioC >= 3.19 moved makeTxDbFromGFF() to txdbmaker, which the ChIPseeker image does not ship.
# The pipeline builds the TxDb once (BUILD_TXDB, txdbmaker image) and passes it with --txdb.
if (!is.null(a$txdb)) {
  message("Loading TxDb from ", a$txdb)
  txdb <- AnnotationDbi::loadDb(a$txdb)
} else if (requireNamespace("txdbmaker", quietly = TRUE)) {
  message("Building TxDb from ", a$gtf)
  txdb <- txdbmaker::makeTxDbFromGFF(a$gtf, format = "gtf")
} else {
  stop("Provide --txdb (SQLite from BUILD_TXDB) or install txdbmaker")
}

message("Reading gene attributes")
g <- import(a$gtf)
g <- g[g$type %in% c("gene", "transcript")]
m <- mcols(g)
pick <- function(cands) { c <- intersect(cands, names(m)); if (length(c)) as.character(m[[c[1]]]) else rep(NA_character_, length(g)) }
gene_tab <- data.frame(gene_id      = as.character(m$gene_id),
                       gene_name    = pick(c("gene_name", "gene_symbol")),
                       gene_biotype = pick(c("gene_biotype", "gene_type")),
                       gene_description = pick(c("description")),
                       stringsAsFactors = FALSE)
gene_tab <- gene_tab[!is.na(gene_tab$gene_id) & !duplicated(gene_tab$gene_id), ]
rm(g, m)

strip_version <- function(x) sub("\\.[0-9]+$", "", x)

# ---- read every input; sites are annotated ONCE (the DiffBind result tables of all contrasts share the same sites)
read_peaks <- function(f) {
  first <- strsplit(readLines(f, n = 1), "\t", fixed = TRUE)[[1]]
  if (length(first) && all(c("Chr", "Start", "End") %in% first)) {
    d <- read.delim(f, check.names = FALSE, stringsAsFactors = FALSE)
    shift <- 0L                                    # Start is already 1-based
  } else if (file.size(f) == 0) {
    d <- data.frame(Chr = character(0), Start = integer(0), End = integer(0), peak_id = character(0)); shift <- 1L
  } else {
    d <- read.delim(f, header = FALSE, stringsAsFactors = FALSE, quote = "")
    ids <- if (ncol(d) >= 4) d[[4]] else sprintf("%s:%d-%d", d[[1]], d[[2]], d[[3]])
    d <- data.frame(Chr = d[[1]], Start = d[[2]], End = d[[3]], peak_id = ids, stringsAsFactors = FALSE)  # BED 0-based start
    shift <- 1L
  }
  d$site_key <- paste(d$Chr, d$Start + shift, d$End, sep = ":")
  if (anyDuplicated(d$site_key)) stop("Duplicate sites in ", f)
  list(d = d, shift = shift)
}
tabs <- setNames(lapply(inputs, read_peaks), inputs)

keys <- unique(unlist(lapply(tabs, function(t) t$d$site_key)))
spl  <- do.call(rbind, strsplit(keys, ":", fixed = TRUE))
cols <- c("gene_id", "gene_id_nover", "gene_name", "gene_biotype", "distanceToTSS", "annotation", "gene_strand",
          "geneChr", "geneStart", "geneEnd", "geneLength", "transcriptId", "gene_description")
add_all <- NULL
if (length(keys)) {
  gr <- GRanges(spl[, 1], IRanges(as.integer(spl[, 2]), as.integer(spl[, 3])))
  gr$site_key <- keys
  # annotatePeak drops peaks on contigs without any transcript (chrM, unplaced scaffolds, even when the contig is in the TxDb
  # seqinfo): annotate only the peaks on contigs that carry genes and keep the rest with NA annotations.
  tx_contigs <- unique(as.character(seqnames(suppressWarnings(transcripts(txdb)))))
  known <- as.character(seqnames(gr)) %in% tx_contigs
  if (!all(known))
    message("Note: ", sum(!known), " of ", length(gr), " site(s) are on contigs without genes in the TxDb (",
            paste(unique(as.character(seqnames(gr))[!known]), collapse = ", "), "); left unannotated (NA)")
  # the Seqinfo-merge warnings are expected: the peaks only carry the contigs they sit on
  ann <- suppressWarnings(as.data.frame(annotatePeak(gr[known], tssRegion = tss_region, TxDb = txdb, annoDb = NULL, verbose = FALSE)@anno))
  ann <- ann[match(keys, ann$site_key), ]            # matched by exact coordinates, never by position
  lost <- known & is.na(ann$site_key)
  if (any(lost)) warning(sum(lost), " site(s) were lost by annotatePeak and are left unannotated")
  gid <- as.character(ann$geneId)
  idx <- match(gid, gene_tab$gene_id)
  add_all <- data.frame(site_key = keys,
                        gene_id = gid,
                        gene_id_nover = strip_version(gid),
                        gene_name = gene_tab$gene_name[idx],
                        gene_biotype = gene_tab$gene_biotype[idx],
                        distanceToTSS = ann$distanceToTSS,
                        annotation = as.character(ann$annotation),
                        gene_strand = ifelse(ann$geneStrand == 1, "+", "-"),
                        geneChr = ann$geneChr, geneStart = ann$geneStart, geneEnd = ann$geneEnd,
                        geneLength = ann$geneLength, transcriptId = as.character(ann$transcriptId),
                        gene_description = gene_tab$gene_description[idx],
                        stringsAsFactors = FALSE)
}

for (f in inputs) {
  d <- tabs[[f]]$d
  if (nrow(d) > 0) {
    add <- add_all[match(d$site_key, add_all$site_key), cols]
  } else {
    add <- as.data.frame(setNames(replicate(length(cols), character(0), simplify = FALSE), cols))
  }
  d$site_key <- NULL
  out <- cbind(d, add)
  if (nrow(out) > 0) {
    if (all(is.na(out$gene_name)))
      banner(paste0("NO GENE NAMES for ", f, ": the GTF lacks gene_name / gene_symbol for the linked genes."))
    if (all(is.na(out$gene_description)))
      message("Note: ", f, " has no gene descriptions (GTF 'description' attribute absent); GENENAME will be NA.")
  }
  of <- sub("\\.(tsv|bed)$", ".annotated.tsv", basename(f))
  write.table(out, of, sep = "\t", quote = FALSE, row.names = FALSE)
  message("Wrote ", of, " (", nrow(out), " peaks)")
}
