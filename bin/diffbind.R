#!/usr/bin/env Rscript
# DiffBind differential accessibility for all requested contrasts.
#
# DiffBind builds the consensus (peaks called in >= --min_overlap samples), counts once, normalises once, then one analysis per
# contrast. Writes diffbind/consensus.{bed,saf} = the analysed sites (summit-centred windows when --summits > 0).
# Per contrast <c> writes diffbind/<c>/:
#   <c>.diffbind_results.tsv   all tested sites (Chr Start End Conc Conc_<num> Conc_<den> Fold p.value FDR), Fold = log2(num/den)
#   <c>.{up,down,tested}.bed   significant up / down sites and all tested sites (HOMER input / background)
#   <c>.{ma,volcano,pca,heatmap}.pdf   diagnostic plots (heatmap = significant peaks, row-scaled normalised counts)
# plus diffbind/consensus_sites.tsv (all sites: statistics, normalised counts, called flags; input of format_consensus.R)
# and diffbind/{pca_all.pdf,correlation_heatmap.pdf,consensus_normalized_counts.tsv,DBA.rds,sessionInfo.txt,run_info.csv}.

suppressPackageStartupMessages({
  library(DiffBind)
  library(GenomicRanges)
  library(ggplot2)
  library(ggrepel)
})
theme_set(theme_bw(base_size = 14))

parse_args <- function(argv) {
  out <- list()
  i <- 1
  while (i <= length(argv)) {
    if (!startsWith(argv[i], "--") || i == length(argv)) stop("Bad argument near: ", argv[i])
    out[[sub("^--", "", argv[i])]] <- argv[i + 1]
    i <- i + 2
  }
  out
}

a <- parse_args(commandArgs(trailingOnly = TRUE))
need <- c("samplesheet", "contrasts", "min_overlap", "outdir", "method", "fdr", "lfc",
          "summits", "norm", "block", "cpus", "genome", "gtf")
miss <- setdiff(need, names(a))
if (length(miss)) stop("Missing argument(s): ", paste(miss, collapse = ", "))

fdr      <- as.numeric(a$fdr)
lfc      <- as.numeric(a$lfc)
summits  <- as.numeric(a$summits)
cpus     <- as.integer(a$cpus)
use_block <- tolower(a$block) == "true"
method   <- switch(toupper(a$method), DESEQ2 = DBA_DESEQ2, EDGER = DBA_EDGER,
                   stop("--method must be DESEQ2 or EDGER"))
outdir   <- a$outdir

sheet     <- read.csv(a$samplesheet, stringsAsFactors = FALSE)
contrasts <- read.csv(a$contrasts, stringsAsFactors = FALSE)
if (nrow(contrasts) == 0) stop("No contrasts supplied")

# Replace hyphens with '_' in sample IDs and group names (DiffBind/R mangle '-' in column names, e.g. Conc_AtE-4 -> Conc_AtE.4).
# Contrast *names* (output folders/files) are left untouched.
fix_hyphen <- function(x) gsub("-", "_", x, fixed = TRUE)
for (col in intersect(c("SampleID", "Condition"), names(sheet))) sheet[[col]] <- fix_hyphen(sheet[[col]])
contrasts$numerator   <- fix_hyphen(contrasts$numerator)
contrasts$denominator <- fix_hyphen(contrasts$denominator)

# Hard guard: DiffBind needs >= 2 samples per group (Nextflow already drops smaller conditions)
cond_n <- table(sheet$Condition)
used <- unique(c(contrasts$numerator, contrasts$denominator))
if (any(cond_n[used] < 2)) {
  stop("Conditions with < 2 replicates reached DiffBind: ", paste(names(cond_n[used])[cond_n[used] < 2], collapse = ", "))
}
if (use_block && length(unique(sheet$Factor)) < 2) stop("--block true but the batch column has < 2 levels")

message("Loading ", nrow(sheet), " samples")
min_overlap <- as.integer(a$min_overlap)
# DiffBind builds the consensus itself: a site is kept when a peak is called in >= min_overlap samples (all samples, all
# conditions); dba$called records which samples called each consensus site.
dbObj <- dba(sampleSheet = sheet, minOverlap = min_overlap)
message("Counting reads (consensus = peaks called in >= ", min_overlap, " samples, summits = ",
        if (summits > 0) summits else "off", ")")

key <- function(chr, start, end) paste(chr, start, end, sep = ":")   # exact-coordinate site key

# Count serially: forked mclapply workers fail in the container ("wrong args for environment subassignment")
dbObj$config$cores <- 1
# dba.count() does not accept an inline conditional for `summits`: build the argument list first and only
# pass `summits` when it is > 0 (omitting it = no summit re-centring).
count_args <- list(DBA = dbObj, score = DBA_SCORE_NORMALIZED,
                   bLog = FALSE, bUseSummarizeOverlaps = TRUE, bRemoveDuplicates = FALSE,
                   bParallel = FALSE)
if (summits > 0) count_args$summits <- summits
dbObj <- do.call(dba.count, count_args)
dbObj$config$RunParallel <- FALSE   # no BiocParallel workers for normalise / analyse (saves memory)
if (is.null(dbObj$called)) stop("DiffBind did not record which samples called each consensus site (dba$called is NULL)")

message("Normalising (", a$norm, ")")
dbObj <- if (a$norm == "background") {
  dba.normalize(dbObj, method = method, background = TRUE)
} else if (a$norm == "default") {
  dba.normalize(dbObj, method = method)
} else stop("--norm must be 'default' or 'background'")

design <- if (use_block) "~ Factor + Condition" else "~ Condition"
for (i in seq_len(nrow(contrasts))) {
  dbObj <- dba.contrast(dbObj, design = design,
                        contrast = c("Condition", contrasts$numerator[i], contrasts$denominator[i]),
                        minMembers = 2)
}
con_tab <- dba.show(dbObj, bContrasts = TRUE)
if (nrow(con_tab) != nrow(contrasts) ||
    !all(as.character(con_tab$Group) == contrasts$numerator) ||
    !all(as.character(con_tab$Group2) == contrasts$denominator)) {
  print(con_tab)
  stop("DiffBind contrasts do not match the requested numerator/denominator order")
}

message("Analysing ", nrow(contrasts), " contrast(s)")
# dba.analyze() runs the contrasts in parallel (BiocParallel) when RunParallel is TRUE; use at most one worker per contrast.
# With one contrast (or one cpu) it stays serial. Memory scales with the number of workers (each holds a copy of the counts).
n_workers <- min(cpus, nrow(contrasts))
if (n_workers > 1) {
  dbObj$config$cores <- n_workers
  dbObj$config$RunParallel <- TRUE
  message("Running contrasts with ", n_workers, " parallel workers")
}
dbObj <- dba.analyze(dbObj, method = method)
dbObj$config$RunParallel <- FALSE   # reporting / plotting below is serial

safe_plot <- function(file, expr, w = 8, h = 8) {
  # plots are diagnostic only; report failures loudly but do not lose the tables. expr must return a ggplot.
  tryCatch(ggsave(file, force(expr), width = w, height = h),
           error = function(e) message("WARNING: plot ", basename(file), " failed: ", conditionMessage(e)))
}

# normalised count matrix (sites x samples, rownames = key) and sample table, shared by the PCA / heatmap plots
samp_tab <- dba.show(dbObj)
cnt_all  <- dba.peakset(dbObj, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)
stopifnot(ncol(cnt_all) - 3 == nrow(samp_tab))
cnt_mat <- as.matrix(cnt_all[, -(1:3), drop = FALSE])
dimnames(cnt_mat) <- list(key(cnt_all[, 1], cnt_all[, 2], cnt_all[, 3]), as.character(samp_tab$ID))
samp_meta <- data.frame(ID = as.character(samp_tab$ID), Condition = as.character(samp_tab$Condition), stringsAsFactors = FALSE)

plot_pca <- function(m, title) {
  x <- t(log2(m + 1))
  x <- x[, apply(x, 2, var) > 0, drop = FALSE]
  pc <- prcomp(x, center = TRUE, scale. = TRUE)
  ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  df <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], ID = rownames(pc$x))
  df$Condition <- samp_meta$Condition[match(df$ID, samp_meta$ID)]
  ggplot(df, aes(PC1, PC2, colour = Condition, label = ID)) +
    geom_point(size = 3.5) + geom_text_repel(show.legend = FALSE, max.overlaps = Inf) +
    labs(title = title, x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"))
}

# row-scaled heatmap of normalised counts (rows = sites clustered, columns = samples grouped by condition)
plot_heatmap <- function(m, title, max_rows = 5000) {
  m <- m[, order(samp_meta$Condition[match(colnames(m), samp_meta$ID)], colnames(m)), drop = FALSE]
  if (nrow(m) > max_rows) m <- m[seq_len(max_rows), , drop = FALSE]   # callers pass sites ordered by FDR
  z <- t(scale(t(log2(m + 1))))
  z <- z[stats::complete.cases(z), , drop = FALSE]
  z <- z[hclust(dist(z))$order, , drop = FALSE]
  df <- data.frame(site = factor(rep(rownames(z), ncol(z)), levels = rev(rownames(z))),
                   sample = factor(rep(colnames(z), each = nrow(z)), levels = colnames(z)), z = as.vector(z))
  df$Condition <- samp_meta$Condition[match(as.character(df$sample), samp_meta$ID)]
  ggplot(df, aes(sample, site, fill = z)) + geom_raster() +
    facet_grid(. ~ Condition, scales = "free_x", space = "free_x") +
    scale_fill_gradient2(low = "#4393C3", mid = "white", high = "#D6604D", name = "row z-score", limits = c(-2.5, 2.5), oob = scales::squish) +
    labs(title = title, x = NULL, y = paste0(nrow(z), " sites")) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid = element_blank(), panel.spacing = unit(2, "pt"))
}

write_bed <- function(d, file, prefix) {
  if (nrow(d) == 0) { file.create(file); return(invisible()) }
  b <- data.frame(Chr = d$Chr, Start = pmax(d$Start - 1L, 0L), End = d$End,
                  Name = sprintf("%s_%d", prefix, seq_len(nrow(d))), Score = 0, Strand = "+")
  write.table(b, file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
write.csv(dba.show(dbObj), file.path(outdir, "sample_counts_FRiP.csv"), row.names = FALSE)   # reads + FRiP per sample

site_parts <- list()
for (i in seq_len(nrow(contrasts))) {
  cname <- contrasts$name[i]
  cdir  <- file.path(outdir, cname)
  dir.create(cdir, showWarnings = FALSE, recursive = TRUE)
  message("Contrast ", cname, ": ", contrasts$numerator[i], " vs ", contrasts$denominator[i])

  rep <- dba.report(dbObj, contrast = i, method = method, th = 1, bUsePval = FALSE)
  d <- as.data.frame(rep)
  d$Chr <- as.character(d$seqnames)
  d <- d[, c("Chr", setdiff(names(d), c("seqnames", "width", "strand", "Chr")))]
  names(d)[names(d) == "start"] <- "Start"
  names(d)[names(d) == "end"]   <- "End"
  names(d)[names(d) == "p-value"] <- "p.value"   # name differs between DiffBind versions
  if (nrow(d) == 0) stop("DiffBind returned no sites for contrast ", cname)

  write.table(d, file.path(cdir, paste0(cname, ".diffbind_results.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  # per-site pieces of the consensus table (consensus_sites.tsv); normalised counts are the same for every contrast
  g1 <- contrasts$numerator[i]; g2 <- contrasts$denominator[i]
  suffix <- if (nrow(contrasts) > 1) paste0("_", cname) else ""
  if (anyDuplicated(key(d$Chr, d$Start, d$End))) stop("Duplicate sites in the report of contrast ", cname)
  st <- data.frame(key = key(d$Chr, d$Start, d$End), stringsAsFactors = FALSE)
  # group names with '-' etc. may be mangled by make.names() in the report columns (Conc_AtE-4 -> Conc_AtE.4)
  conc_col <- function(g) {
    for (nm in c(paste0("Conc_", g), make.names(paste0("Conc_", g)))) if (nm %in% names(d)) return(d[[nm]])
    stop("No Conc column for group '", g, "' in the report; columns: ", paste(names(d), collapse = ", "))
  }
  if (i == 1) st$log2Conc_mean_all <- d$Conc
  st[[paste0("log2Conc_mean_", g1)]] <- conc_col(g1)
  st[[paste0("log2Conc_mean_", g2)]] <- conc_col(g2)
  st[[paste0("log2FC_", g1, "_vs_", g2)]] <- d$Fold
  st[[paste0("pvalue", suffix)]] <- d$p.value
  st[[paste0("FDR", suffix)]] <- d$FDR
  site_parts[[i]] <- st
  if (i == 1) {
    # normalised counts per site, row-matched to the report by exact coordinates
    bind <- dba.peakset(dbObj, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)   # CHR START END + one column per sample
    samp <- dba.show(dbObj)                                                   # same order as the count columns
    stopifnot(ncol(bind) - 3 == nrow(samp), nrow(bind) == nrow(d))
    bkey <- key(bind[, 1], bind[, 2], bind[, 3])
    stopifnot(!anyDuplicated(bkey))
    idx <- match(st$key, bkey)
    if (anyNA(idx)) stop(sum(is.na(idx)), " report sites not found in the count matrix")
    called <- as.matrix(dbObj$called)
    stopifnot(nrow(called) == nrow(bind), ncol(called) == nrow(samp))
    site_called <- data.frame(key = bkey, setNames(as.data.frame(called * 1L), samp$ID), check.names = FALSE)
    site_called <- site_called[idx, ]
    site_counts <- data.frame(key = st$key, setNames(as.data.frame(bind[idx, -(1:3), drop = FALSE]), samp$ID),
                              stringsAsFactors = FALSE, check.names = FALSE)
    # sanity check: mean normalised counts of the numerator group agree with the report's concentration
    gcols <- as.character(samp$ID[samp$Condition == g1])
    message("  Cor(log2 mean normCount ", g1, ", report Conc): ",
            round(cor(log2(rowMeans(site_counts[, gcols, drop = FALSE]) + 1), conc_col(g1), use = "complete.obs"), 3))
  }

  sig <- !is.na(d$FDR) & d$FDR < fdr & abs(d$Fold) >= lfc
  write_bed(d[sig & d$Fold > 0, ], file.path(cdir, paste0(cname, ".up.bed")),     paste0(cname, "_up"))
  write_bed(d[sig & d$Fold < 0, ], file.path(cdir, paste0(cname, ".down.bed")),   paste0(cname, "_down"))
  write_bed(d,                     file.path(cdir, paste0(cname, ".tested.bed")), paste0(cname, "_tested"))
  message("  ", sum(sig & d$Fold > 0), " up, ", sum(sig & d$Fold < 0), " down (FDR < ", fdr, ", |log2FC| >= ", lfc, ")")

  ctitle <- paste0(cname, " (", contrasts$numerator[i], " vs ", contrasts$denominator[i], ")")
  # volcano / MA: gray70 = FDR > th, warm = FDR <= th & log2FC > 0 (up in numerator), cold = FDR <= th & log2FC < 0
  pd <- d[!is.na(d$FDR) & !is.na(d$Fold), ]
  sg <- pd$FDR <= fdr
  pd$cat <- factor(ifelse(sg & pd$Fold > 0, "up", ifelse(sg & pd$Fold < 0, "down", "ns")), levels = c("up", "down", "ns"))
  pd$nlogfdr <- -log10(pmax(pd$FDR, .Machine$double.xmin))
  pd <- pd[order(pd$cat != "ns"), ]   # draw significant points on top
  cat_cols <- c(up = "#D6604D", down = "#4393C3", ns = "gray70")
  cat_labs <- c(up = paste0("Up in ", contrasts$numerator[i], " (n=", sum(pd$cat == "up"), ")"),
                down = paste0("Down in ", contrasts$numerator[i], " (n=", sum(pd$cat == "down"), ")"),
                ns = paste0("FDR > ", fdr))
  cat_scale <- scale_colour_manual(values = cat_cols, labels = cat_labs, name = NULL, drop = FALSE)
  safe_plot(file.path(cdir, paste0(cname, ".ma.pdf")),
            ggplot(pd, aes(Conc, Fold, colour = cat)) + geom_point(size = 1.2) + cat_scale +
              geom_hline(yintercept = 0, linetype = 3, colour = "gray40") +
              labs(title = ctitle, x = "log2 mean concentration", y = "log2 fold change"))
  safe_plot(file.path(cdir, paste0(cname, ".volcano.pdf")),
            ggplot(pd, aes(Fold, nlogfdr, colour = cat)) + geom_point(size = 1.2) + cat_scale +
              geom_hline(yintercept = -log10(fdr), linetype = 2, colour = "gray40") +
              geom_vline(xintercept = 0, linetype = 3, colour = "gray40") +
              labs(title = ctitle, x = "log2 fold change", y = "-log10(FDR)") +
              theme(plot.margin = margin(t = 10, r = 80, b = 10, l = 10), aspect.ratio = 0.75), w = 10, h = 6.5)
  # PCA / heatmap on the significantly differential sites (as DiffBind does), sites ordered by FDR
  sigk <- key(d$Chr, d$Start, d$End)[order(d$FDR)][seq_len(sum(d$FDR < fdr, na.rm = TRUE))]
  sigk <- sigk[sigk %in% rownames(cnt_mat)]
  if (length(sigk) > 1) {
    safe_plot(file.path(cdir, paste0(cname, ".pca.pdf")),     plot_pca(cnt_mat[sigk, , drop = FALSE], paste0(ctitle, ": PCA of ", length(sigk), " significant sites")))
    safe_plot(file.path(cdir, paste0(cname, ".heatmap.pdf")), plot_heatmap(cnt_mat[sigk, , drop = FALSE], ctitle), h = 9)
  } else message("  fewer than 2 significant sites: no PCA / heatmap")
}

# consensus_sites.tsv: one row per consensus site (all tested): width, mean concentration, per-contrast statistics,
# normalised counts per sample, MACS3 "called" flag per sample (site overlaps the sample's own peaks) and n_called.
# Annotation columns are added downstream (format_consensus.R). Sorted by the first contrast's FDR.
sites <- Reduce(function(x, y) merge(x, y, by = "key", sort = FALSE), site_parts)
sites <- merge(sites, site_counts, by = "key", sort = FALSE)
sites <- sites[order(sites[[grep("^FDR", names(sites))[1]]]), ]
ids <- sheet$SampleID[order(sheet$Condition, sheet$Replicate)]   # sample columns grouped by condition
spl <- do.call(rbind, strsplit(sites$key, ":", fixed = TRUE))
site_called <- site_called[match(sites$key, site_called$key), ]
called <- as.matrix(site_called[, ids, drop = FALSE])
out <- data.frame(chr = spl[, 1], start = as.integer(spl[, 2]), end = as.integer(spl[, 3]),
                  width = as.integer(spl[, 3]) - as.integer(spl[, 2]) + 1L,
                  sites[, setdiff(names(sites), c("key", ids)), drop = FALSE],
                  stringsAsFactors = FALSE, check.names = FALSE)
cnt <- sites[, ids, drop = FALSE]; names(cnt) <- paste0("normCount_", ids)
cal <- as.data.frame(called);      names(cal) <- paste0("called_", ids)
out <- cbind(out, cnt, cal, n_called = rowSums(called))
write.table(out, file.path(outdir, "consensus_sites.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# consensus.bed / .saf: the analysed sites (0-based BED start), same order as consensus_sites.tsv; used by HOMER and TOBIAS
cb <- data.frame(chr = out$chr, start = out$start - 1L, end = out$end, id = paste0("consensus_peak_", seq_len(nrow(out))))
write.table(cb, file.path(outdir, "consensus.bed"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(data.frame(GeneID = cb$id, Chr = cb$chr, Start = out$start, End = out$end, Strand = "."),
            file.path(outdir, "consensus.saf"), sep = "\t", quote = FALSE, row.names = FALSE)

safe_plot(file.path(outdir, "pca_all.pdf"), plot_pca(cnt_mat, "PCA of all consensus sites"))
safe_plot(file.path(outdir, "correlation_heatmap.pdf"), {
  cm <- cor(log2(cnt_mat + 1))
  cm <- cm[hclust(as.dist(1 - cm))$order, ]
  cm <- cm[, rownames(cm)]
  df <- data.frame(a = factor(rep(rownames(cm), ncol(cm)), levels = rownames(cm)),
                   b = factor(rep(colnames(cm), each = nrow(cm)), levels = rev(colnames(cm))), r = as.vector(cm))
  ggplot(df, aes(a, b, fill = r)) + geom_tile() + geom_text(aes(label = sprintf("%.2f", r)), size = 3) +
    scale_fill_gradient(low = "white", high = "#D6604D", name = "Pearson r") +
    labs(title = "Sample correlation (log2 normalised counts)", x = NULL, y = NULL) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
})

counts <- dba.peakset(dbObj, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)
write.table(counts, file.path(outdir, "consensus_normalized_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

saveRDS(dbObj, file.path(outdir, "DBA.rds"))
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
write.csv(data.frame(genome = a$genome, gtf = a$gtf), file.path(outdir, "run_info.csv"), row.names = FALSE, quote = FALSE)
