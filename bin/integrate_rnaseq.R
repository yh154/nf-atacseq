#!/usr/bin/env Rscript
# Integrate one contrast's annotated DiffBind table with a user-supplied RNA-seq DE table.
#
# Gene-level integration only (peaks are never lifted over). Primary key = Ensembl gene ID, version stripped.
# Gene symbols are carried along as annotation, never used as the join key.
#
# RNA table columns: contrast, gene, log2FoldChange, padj  (optional symbol column: gene_name / symbol / gene_symbol)
# `gene_id` is accepted for `gene`; `contrast` may be absent (then the whole table is this contrast, named by the file name)
# The contrast name must match the DiffBind contrast name, and log2FoldChange must be numerator vs denominator
# in the same orientation as the DiffBind contrast.

suppressPackageStartupMessages({
  library(rtracklayer)
  library(ggplot2)
  library(ggrepel)
})

parse_args <- function(argv) {
  out <- list(); i <- 1
  while (i <= length(argv)) { out[[sub("^--", "", argv[i])]] <- argv[i + 1]; i <- i + 2 }
  out
}
a <- parse_args(commandArgs(trailingOnly = TRUE))
req <- c("contrast", "atac", "consensus", "rnaseq", "gtf", "atac_genome", "rnaseq_genome", "id_type",
         "atac_fdr", "rna_padj", "min_overlap", "max_tss_distance", "outdir")
if (length(setdiff(req, names(a)))) stop("Missing argument(s): ", paste(setdiff(req, names(a)), collapse = ", "))

contrast <- a$contrast
atac_fdr <- as.numeric(a$atac_fdr); rna_padj <- as.numeric(a$rna_padj)
min_overlap <- as.numeric(a$min_overlap); max_dist <- as.numeric(a$max_tss_distance)
id_type <- tolower(a$id_type)
if (!id_type %in% c("ensembl", "symbol")) stop("--id_type must be 'ensembl' or 'symbol'")
dir.create(a$outdir, recursive = TRUE, showWarnings = FALSE)

strip_version <- function(x) sub("\\.[0-9]+$", "", x)

species_from_label <- function(x) {
  if (is.null(x) || is.na(x) || !nzchar(x)) return(NA_character_)
  x <- tolower(x)
  if (grepl("hg[0-9]+|grch3[78]|human|hsapiens", x)) return("human")
  if (grepl("mm[0-9]+|grcm3[89]|mouse|mmusculus", x)) return("mouse")
  NA_character_
}
# Ensembl gene ID prefix: ENSG (human), ENSMUSG (mouse), ENSRNOG (rat), ...
ensembl_species <- function(ids) {
  ids <- ids[grepl("^ENS[A-Z]*G[0-9]+", ids)]
  if (!length(ids)) return(NA_character_)
  code <- names(sort(table(sub("^ENS([A-Z]*)G[0-9]+.*$", "\\1", ids)), decreasing = TRUE))[1]
  if (code == "") "human" else if (code == "MUS") "mouse" else code
}

diag <- list()
add_diag <- function(metric, value) diag[[length(diag) + 1]] <<- data.frame(metric = metric, value = as.character(value))
write_diag <- function() {
  write.table(do.call(rbind, diag), file.path(a$outdir, "join_diagnostics.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

# ---------------------------------------------------------------- inputs
atac <- read.delim(a$atac, check.names = FALSE, stringsAsFactors = FALSE)
need_atac <- c("Chr", "Start", "End", "Fold", "FDR", "gene_id_nover", "gene_name", "distanceToTSS")
if (length(setdiff(need_atac, names(atac)))) stop("ATAC table lacks column(s): ", paste(setdiff(need_atac, names(atac)), collapse = ", "))

# only the ATAC consensus peak list is integrated: keep the table rows that are consensus sites (exact coordinates;
# consensus.bed has a 0-based start, the DiffBind tables a 1-based one)
cons <- read.delim(a$consensus, header = FALSE, quote = "", stringsAsFactors = FALSE)
if (ncol(cons) < 3 || nrow(cons) == 0) stop("Consensus peak list ", a$consensus, " is empty or not a BED file")
cons_key <- paste(cons[[1]], as.numeric(cons[[2]]) + 1, cons[[3]], sep = ":")
atac_key <- paste(atac$Chr, atac$Start, atac$End, sep = ":")
in_cons  <- atac_key %in% cons_key
if (!any(in_cons)) stop("None of the ", nrow(atac), " sites in the ATAC table is in the consensus peak list ", a$consensus)
n_outside <- sum(!in_cons)
if (n_outside) message("WARNING: ", n_outside, " ATAC table rows are not consensus sites and are ignored")
n_cons_missing <- length(setdiff(cons_key, atac_key))
if (n_cons_missing) message("WARNING: ", n_cons_missing, " consensus sites have no row in the ATAC table")
atac <- atac[in_cons, , drop = FALSE]

rna <- read.csv(a$rnaseq, stringsAsFactors = FALSE, check.names = FALSE)
# raw DESeq2-style tables are accepted: `gene_id` stands in for `gene`, and a table without a `contrast` column belongs to
# this contrast (main.nf already decided that from the file name)
if (!"gene" %in% names(rna) && "gene_id" %in% names(rna)) rna$gene <- rna$gene_id
if (!"contrast" %in% names(rna)) rna$contrast <- contrast
need_rna <- c("contrast", "gene", "log2FoldChange", "padj")
if (length(setdiff(need_rna, names(rna)))) stop("RNA-seq table lacks column(s): ", paste(setdiff(need_rna, names(rna)), collapse = ", "))
rna <- rna[rna$contrast == contrast, , drop = FALSE]
if (nrow(rna) == 0) stop("No rows for contrast '", contrast, "' in the RNA-seq table")
rna$log2FoldChange <- as.numeric(rna$log2FoldChange); rna$padj <- as.numeric(rna$padj)
rna$gene <- trimws(as.character(rna$gene))

add_diag("contrast", contrast)
add_diag("atac_genome", a$atac_genome)
add_diag("rnaseq_genome", a$rnaseq_genome)
add_diag("rnaseq_id_type", id_type)
add_diag("n_rna_rows", nrow(rna))
add_diag("n_consensus_sites", nrow(cons))
add_diag("n_atac_rows_outside_consensus_ignored", n_outside)
add_diag("n_consensus_sites_without_atac_row", n_cons_missing)

# ---------------------------------------------------------------- species / build compatibility
sp_atac_lab <- species_from_label(a$atac_genome)
sp_rna_lab  <- species_from_label(a$rnaseq_genome)
if (!is.na(sp_atac_lab) && !is.na(sp_rna_lab) && sp_atac_lab != sp_rna_lab) {
  add_diag("status", "FAILED: species mismatch between declared genomes"); write_diag()
  stop("Species mismatch: ATAC genome '", a$atac_genome, "' (", sp_atac_lab, ") vs RNA-seq genome '", a$rnaseq_genome, "' (", sp_rna_lab, ")")
}
if (!nzchar(a$rnaseq_genome)) {
  message("WARNING: --rnaseq_genome not given; genome/annotation compatibility can only be checked from gene IDs")
  add_diag("warning", "rnaseq_genome not declared")
} else if (nzchar(a$atac_genome) && tolower(a$atac_genome) != tolower(a$rnaseq_genome)) {
  message("WARNING: ATAC genome '", a$atac_genome, "' differs from RNA-seq genome '", a$rnaseq_genome,
          "'; genes are joined by Ensembl ID using the ATAC-run GTF, so renamed/retired genes will be lost")
  add_diag("warning", paste0("genome/annotation differs: ", a$atac_genome, " vs ", a$rnaseq_genome))
}

# ---------------------------------------------------------------- annotation (full gene table from the GTF)
g <- import(a$gtf)
g <- g[g$type %in% c("gene", "transcript")]
m <- mcols(g)
nm <- intersect(c("gene_name", "gene_symbol"), names(m))
gtf_genes <- data.frame(gene_id_nover = strip_version(as.character(m$gene_id)),
                        gene_name = if (length(nm)) as.character(m[[nm[1]]]) else NA_character_,
                        stringsAsFactors = FALSE)
gtf_genes <- gtf_genes[!duplicated(gtf_genes$gene_id_nover), ]
rm(g, m)

# ---------------------------------------------------------------- RNA gene IDs -> Ensembl (version stripped)
sym_col <- intersect(c("gene_name", "symbol", "gene_symbol"), names(rna))[1]
if (id_type == "ensembl") {
  rna$gene_id_nover <- strip_version(rna$gene)
  rna$rna_symbol <- if (!is.na(sym_col)) as.character(rna[[sym_col]]) else NA_character_
  sp_rna_ids <- ensembl_species(rna$gene_id_nover)
  sp_gtf_ids <- ensembl_species(gtf_genes$gene_id_nover)
  add_diag("species_from_rna_ids", sp_rna_ids); add_diag("species_from_gtf_ids", sp_gtf_ids)
  if (!is.na(sp_rna_ids) && !is.na(sp_gtf_ids) && sp_rna_ids != sp_gtf_ids) {
    add_diag("status", "FAILED: species mismatch from gene IDs"); write_diag()
    stop("Species mismatch from gene IDs: RNA-seq IDs look ", sp_rna_ids, ", ATAC annotation (GTF) looks ", sp_gtf_ids)
  }
  n_unmapped <- 0; n_ambiguous <- 0
} else {
  # symbols -> Ensembl IDs through the GTF (case-insensitive); ambiguous / unknown symbols are reported, not joined
  rna$rna_symbol <- rna$gene
  key <- tolower(gtf_genes$gene_name)
  tab <- table(key[!is.na(key)])
  amb <- names(tab)[tab > 1]
  rna$gene_id_nover <- gtf_genes$gene_id_nover[match(tolower(rna$gene), key)]
  is_amb <- tolower(rna$gene) %in% amb
  rna$gene_id_nover[is_amb] <- NA
  n_ambiguous <- sum(is_amb)
  n_unmapped  <- sum(is.na(rna$gene_id_nover)) - n_ambiguous
  add_diag("n_rna_symbols_ambiguous", n_ambiguous)
  add_diag("n_rna_symbols_unmapped", n_unmapped)
  if (n_ambiguous) add_diag("ambiguous_symbol_examples", paste(head(unique(rna$gene[is_amb]), 10), collapse = ","))
  rna <- rna[!is.na(rna$gene_id_nover), , drop = FALSE]
  if (nrow(rna) == 0) { add_diag("status", "FAILED: no RNA symbols mapped to Ensembl IDs"); write_diag(); stop("No RNA-seq symbols could be mapped to Ensembl IDs via the GTF") }
}

# one row per gene: keep the most significant
rna <- rna[order(rna$gene_id_nover, rna$padj), ]
rna <- rna[!duplicated(rna$gene_id_nover), ]

# ---------------------------------------------------------------- join diagnostics
in_gtf <- rna$gene_id_nover %in% gtf_genes$gene_id_nover
frac_rna_in_gtf <- mean(in_gtf)
add_diag("n_rna_genes", nrow(rna))
add_diag("frac_rna_genes_in_atac_annotation", signif(frac_rna_in_gtf, 4))
if (any(!in_gtf)) add_diag("unmatched_rna_gene_examples", paste(head(rna$gene[!in_gtf], 10), collapse = ","))

near <- atac[!is.na(atac$gene_id_nover) & !is.na(atac$distanceToTSS) & abs(atac$distanceToTSS) <= max_dist, , drop = FALSE]
atac_genes <- unique(near$gene_id_nover)
add_diag("n_atac_peaks_total", nrow(atac))
add_diag("n_atac_peaks_within_max_tss_distance", nrow(near))
add_diag("n_atac_linked_genes", length(atac_genes))
add_diag("frac_atac_linked_genes_in_rna", signif(mean(atac_genes %in% rna$gene_id_nover), 4))

if (frac_rna_in_gtf < min_overlap) {
  add_diag("status", sprintf("FAILED: only %.1f%% of RNA-seq genes are in the ATAC annotation (< %.0f%%)", 100 * frac_rna_in_gtf, 100 * min_overlap))
  write_diag()
  stop(sprintf("Only %.1f%% of RNA-seq genes match the ATAC-seq annotation (threshold %.0f%%). Likely a genome build / annotation release / ID type mismatch (ATAC: '%s', RNA: '%s', --rnaseq_id_type %s).",
               100 * frac_rna_in_gtf, 100 * min_overlap, a$atac_genome, a$rnaseq_genome, id_type))
}
add_diag("status", "OK")
write_diag()

# ---------------------------------------------------------------- peak level
rna_cols <- rna[, c("gene_id_nover", "rna_symbol", "log2FoldChange", "padj")]
names(rna_cols) <- c("gene_id_nover", "rna_symbol", "rna_log2FC", "rna_padj")
peak_level <- merge(near, rna_cols, by = "gene_id_nover", all.x = FALSE)
write.table(peak_level, file.path(a$outdir, paste0(contrast, ".atac_rna_peak_level.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---------------------------------------------------------------- gene level: most significant peak per gene
o <- peak_level[order(peak_level$gene_id_nover, peak_level$FDR), ]
npk <- table(o$gene_id_nover); nsig <- tapply(o$FDR < atac_fdr, o$gene_id_nover, sum)
best <- o[!duplicated(o$gene_id_nover), ]
gene_level <- data.frame(
  gene_id_nover = best$gene_id_nover,
  gene_name = ifelse(!is.na(best$gene_name), best$gene_name, best$rna_symbol),
  atac_log2FC = best$Fold, atac_FDR = best$FDR, atac_distanceToTSS = best$distanceToTSS,
  n_peaks = as.integer(npk[best$gene_id_nover]), n_sig_peaks = as.integer(nsig[best$gene_id_nover]),
  rna_log2FC = best$rna_log2FC, rna_padj = best$rna_padj, stringsAsFactors = FALSE)
atac_sig <- !is.na(gene_level$atac_FDR) & gene_level$atac_FDR < atac_fdr
rna_sig  <- !is.na(gene_level$rna_padj) & gene_level$rna_padj < rna_padj
gene_level$category <- "not_significant_in_both"
gene_level$category[atac_sig & !rna_sig] <- "atac_only"
gene_level$category[!atac_sig & rna_sig] <- "rna_only"
both <- atac_sig & rna_sig
gene_level$category[both & gene_level$atac_log2FC > 0 & gene_level$rna_log2FC > 0] <- "concordant_up"
gene_level$category[both & gene_level$atac_log2FC < 0 & gene_level$rna_log2FC < 0] <- "concordant_down"
gene_level$category[both & gene_level$atac_log2FC > 0 & gene_level$rna_log2FC < 0] <- "atac_up_rna_down"
gene_level$category[both & gene_level$atac_log2FC < 0 & gene_level$rna_log2FC > 0] <- "atac_down_rna_up"
write.table(gene_level, file.path(a$outdir, paste0(contrast, ".atac_rna_gene_level.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---------------------------------------------------------------- concordance + correlation
cats <- c("concordant_up", "concordant_down", "atac_up_rna_down", "atac_down_rna_up", "atac_only", "rna_only", "not_significant_in_both")
conc <- data.frame(category = cats, n_genes = as.integer(table(factor(gene_level$category, levels = cats))))
write.table(conc, file.path(a$outdir, paste0(contrast, ".concordance.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

cor_row <- function(x, y, label) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3) return(data.frame(subset = label, n = sum(ok), spearman_rho = NA, p_value = NA))
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
  data.frame(subset = label, n = sum(ok), spearman_rho = unname(ct$estimate), p_value = ct$p.value)
}
cor_tab <- rbind(cor_row(gene_level$atac_log2FC, gene_level$rna_log2FC, "all_matched_genes"),
                 cor_row(gene_level$atac_log2FC[atac_sig | rna_sig], gene_level$rna_log2FC[atac_sig | rna_sig], "significant_in_either"))
write.table(cor_tab, file.path(a$outdir, paste0(contrast, ".correlation.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

writeLines(unique(na.omit(gene_level$gene_id_nover[gene_level$category == "concordant_up"])),
           file.path(a$outdir, paste0(contrast, ".concordant_up_genes.txt")))
writeLines(unique(na.omit(gene_level$gene_id_nover[gene_level$category == "concordant_down"])),
           file.path(a$outdir, paste0(contrast, ".concordant_down_genes.txt")))

# ---------------------------------------------------------------- scatter
colmap <- c(concordant_up = "#d95f02", concordant_down = "#1b9e77", atac_up_rna_down = "#7570b3", atac_down_rna_up = "#e7298a",
            atac_only = "#666666", rna_only = "#999999", not_significant_in_both = "#dddddd")
label_top <- if (is.null(a$label_top)) 15 else as.integer(a$label_top)
gene_level$label <- ifelse(is.na(gene_level$gene_name) | gene_level$gene_name == "", gene_level$gene_id_nover, gene_level$gene_name)
gl <- gene_level[!is.na(gene_level$atac_log2FC) & !is.na(gene_level$rna_log2FC), ]
gl$category <- factor(gl$category, levels = cats)   # all 7 levels stay, also those with zero genes
legend_labels <- sprintf("%s (n = %d)", gsub("_", " ", cats), as.integer(table(factor(gl$category, levels = cats))))   # genes drawn in the plot (those with an RNA-seq result)
names(legend_labels) <- cats
gl <- gl[order(gl$category == "not_significant_in_both", decreasing = TRUE), ]   # significant points drawn on top

# label the most strongly concordant genes (significant in both, same direction): rank by sqrt(|ATAC log2FC| * |RNA log2FC|)
gl$strength <- ifelse(gl$category %in% c("concordant_up", "concordant_down"), sqrt(abs(gl$atac_log2FC) * abs(gl$rna_log2FC)), NA)
lab_df <- gl[!is.na(gl$strength), ]
lab_df <- head(lab_df[order(-lab_df$strength), ], label_top)

p <- ggplot(gl, aes(atac_log2FC, rna_log2FC, colour = category)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey60") + geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_point(size = 1.2) +
  # invisible layer with every category: keeps a coloured legend key for categories that have no genes
  geom_point(data = data.frame(atac_log2FC = NA_real_, rna_log2FC = NA_real_, category = factor(cats, levels = cats)),
             size = 1.2, na.rm = TRUE, show.legend = TRUE) +
  geom_text_repel(data = lab_df, aes(label = label), size = 3, show.legend = FALSE, max.overlaps = Inf) +
  # every category is kept in the legend (limits + breaks + drop = FALSE), even when it has no genes
  scale_colour_manual(values = colmap, limits = cats, breaks = cats, labels = legend_labels, name = NULL, drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  labs(x = "ATAC-seq log2FC (most significant peak)", y = "RNA-seq log2FC",
       title = sprintf("%s (n = %d genes; Spearman rho = %.2f)", contrast, nrow(gene_level), cor_tab$spearman_rho[1])) +
  theme_bw(base_size = 13)
ggsave(file.path(a$outdir, paste0(contrast, ".atac_vs_rna.pdf")), p, width = 9, height = 7)

message("Done: ", nrow(gene_level), " genes integrated for contrast ", contrast)
