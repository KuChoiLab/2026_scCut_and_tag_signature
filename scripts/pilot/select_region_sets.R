# select_region_sets.R  (pilot study only; not part of the H3K4me3 study pipeline)
# For each lineage (Mono, B, NK, T), select the set of H3K4me3 regions where every
# sample of that lineage is at least 2x above every other sample, starting from a
# region x sample raw count matrix (stage 2 output) and sample metadata.
# Pilot data has 1 sample per cell type -> a rule-based set, no p-values, no ranking.
#
# Run from the project root:  Rscript scripts/pilot/select_region_sets.R

suppressPackageStartupMessages({
  library(here)
  library(edgeR)
})
set.seed(1)

## ---- settings --------------------------------------------------------------
in_dir    <- here("data/raw/ryu_lab_pilot/20261117_pbmc_h3k4me3")
counts_f  <- file.path(in_dir, "H3K4me3_RAWReadCountMatrix.tsv")
meta_f    <- file.path(in_dir, "H3K4me3_13sample_SRX_metadata.tsv")
markers_f <- here("scripts/pilot/markers.tsv")              # known marker genes, for checking only
out_dir   <- here("work/pilot/20261124_region_sets")     # trial output; move to results/pilot/ once final
prefix    <- "pilot_pbmc_h3k4me3_"                       # every output file starts with this

id_col    <- "ChIP_SRX"     # metadata column matching the matrix column names
batch_col <- "GEO_Study"
drop_chr  <- "chrY"         # donor sex, not cell type; chrX kept (FOXP3 is on chrX)
min_gap   <- 1              # set rule: target >= 2x every other sample (log2 gap >= 1)
pca_top   <- 500            # most variable regions used for PCA (DESeq2 plotPCA default)
tss_win   <- 3000           # a region counts for a gene if within this many bp of its TSS

# Pilot only: lineage is not in the metadata yet, so it is mapped here.
# Every Cell_Type must be listed; the script stops on any that is not.
lineage_map <- c(
  "CD14 Monocyte" = "Mono", "CD19 B cell" = "B", "CD56 NK cell" = "NK",
  "CD3 T cell" = "T", "CD4 T cell" = "T", "CD8 T cell" = "T",
  "CD4 Tmem" = "T", "CD4 Naive" = "T", "CD4 Memory" = "T",
  "Th Stim MACS" = "T", "Th17 Stim" = "T", "Th" = "T", "Treg" = "T")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## ---- 1. read and check ------------------------------------------------------
cnt  <- read.delim(counts_f, check.names = FALSE)
meta <- read.delim(meta_f, check.names = FALSE)
meta$id <- meta[[id_col]]

regions <- cnt[, c("CHR", "START", "END")]
mat <- as.matrix(cnt[, -(1:3)])
rownames(mat) <- paste0(regions$CHR, ":", regions$START, "-", regions$END)

meta <- meta[match(colnames(mat), meta$id), ]   # same order as the matrix columns
stopifnot(!anyNA(meta$id), !anyDuplicated(colnames(mat)), !anyNA(mat), all(mat >= 0))

meta$lineage <- unname(lineage_map[meta$Cell_Type])
if (anyNA(meta$lineage)) {
  stop("not in lineage_map: ", paste(unique(meta$Cell_Type[is.na(meta$lineage)]), collapse = ", "))
}
lin <- factor(meta$lineage)

## ---- 2. filter and normalize ------------------------------------------------
# Library size = reads in consensus regions (total reads per BAM are not available).
keep <- !regions$CHR %in% drop_chr
y <- DGEList(mat[keep, ], group = lin)
keep2 <- filterByExpr(y)              # edgeR's standard filter (defaults); smallest group = 1 sample
y <- y[keep2, , keep.lib.sizes = FALSE]
# Normalization: library size only (DiffBind's default approach). TMM is not applied:
# here its factors follow how concentrated each sample's signal is (data quality / study),
# not composition, and it lowered the ranks of known markers. Its factors are kept in QC.
logcpm  <- cpm(y, log = TRUE, prior.count = 2)
regions <- regions[keep, ][keep2, ]
message(sprintf("regions: %d in, %d after filtering", nrow(mat), nrow(logcpm)))

## ---- 3. QC ------------------------------------------------------------------
qc <- data.frame(id = meta$id, cell_type = meta$Cell_Type, lineage = meta$lineage,
                 batch = meta[[batch_col]], reads_in_regions = colSums(mat),
                 zero_regions = colSums(mat == 0),
                 top2000_share = apply(mat, 2, function(v) sum(sort(v, decreasing = TRUE)[1:2000]) / sum(v)),
                 tmm_factor_qc_only = calcNormFactors(y, method = "TMM")$samples$norm.factors)
write.table(qc, file.path(out_dir, paste0(prefix, "qc_samples.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

labs <- meta$Cell_Type
pdf(file.path(out_dir, paste0(prefix, "qc_plots.pdf")), width = 8, height = 7)
cr <- cor(logcpm, method = "spearman"); dimnames(cr) <- list(labs, labs)
heatmap(cr, symm = TRUE, margins = c(10, 10), main = "Spearman correlation (log2 CPM)")
top_var <- order(apply(logcpm, 1, var), decreasing = TRUE)[1:min(pca_top, nrow(logcpm))]
pc <- prcomp(t(logcpm[top_var, ]))
ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
bat <- factor(meta[[batch_col]])
plot(pc$x[, 1:2], col = as.integer(lin), pch = c(16, 17)[as.integer(bat)],
     xlab = paste0("PC1 (", ve[1], "%)"), ylab = paste0("PC2 (", ve[2], "%)"),
     main = paste0("PCA, top ", length(top_var), " variable regions"))
text(pc$x[, 1:2], labels = labs, pos = 3, cex = 0.6)
legend("topright", c(levels(lin), levels(bat)), bty = "n", cex = 0.8,
       col = c(seq_along(levels(lin)), 1, 1), pch = c(rep(15, nlevels(lin)), 16, 17))
invisible(dev.off())

## ---- 4. annotation (ChIPseeker) ---------------------------------------------
# START is the 0-based start from the narrowPeak files (DiffBind keeps it unchanged),
# so GRanges (1-based) get START + 1.
annotate_all <- function(regions) {
  pkgs <- c("ChIPseeker", "TxDb.Hsapiens.UCSC.hg38.knownGene", "org.Hs.eg.db")
  missing <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
  if (length(missing)) stop("annotation needs these packages: ", paste(missing, collapse = ", "))
  gr <- GenomicRanges::GRanges(regions$CHR, IRanges::IRanges(regions$START + 1L, regions$END))
  an <- as.data.frame(ChIPseeker::annotatePeak(
    gr, TxDb = TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene,
    tssRegion = c(-tss_win, tss_win), annoDb = "org.Hs.eg.db", verbose = FALSE))
  data.frame(CHR = as.character(an$seqnames), START = an$start - 1L, END = an$end,
             annotation = an$annotation, distanceToTSS = an$distanceToTSS, SYMBOL = an$SYMBOL)
}
anno <- annotate_all(regions)

## ---- 5. score each lineage --------------------------------------------------
# gap: lowest target sample minus highest background sample (log2 CPM);
#      > 0 means every target sample is above every background sample.
# Tau (the standard tissue-specificity index) was tested as an alternative and dropped:
# with only 4 lineages and baseline H3K4me3 in every cell type its values bunch together,
# it uses lineage means (ignores whether all T samples agree), and it ranked every known
# marker far lower than the gap did (e.g. CD3D 31 vs 14,407).
# Output is in genome order (as in the count matrix); no ranking.
score_regions <- function(g) {
  t_mat <- logcpm[, lin == g, drop = FALSE]
  b_mat <- logcpm[, lin != g, drop = FALSE]
  res <- data.frame(regions,
                    target_log2cpm     = rowMeans(t_mat),
                    background_log2cpm = rowMeans(b_mat),
                    log2fc             = rowMeans(t_mat) - rowMeans(b_mat),
                    gap                = apply(t_mat, 1, min) - apply(b_mat, 1, max))
  res$in_set <- res$gap >= min_gap
  res$idx <- seq_len(nrow(res))
  res <- merge(res, anno, by = c("CHR", "START", "END"), all.x = TRUE, sort = FALSE)
  res <- res[order(res$idx), ]
  res$idx <- NULL
  res
}

## ---- 6. known-marker check --------------------------------------------------
# For each known marker gene: is a region within tss_win of its TSS in the set, and its gap.
markers <- read.delim(markers_f, comment.char = "#")
check_markers <- function(res, genes) {
  hit <- res[!is.na(res$SYMBOL) & res$SYMBOL %in% genes & abs(res$distanceToTSS) <= tss_win, ]
  best <- sapply(genes, function(gn) { v <- hit$gap[hit$SYMBOL == gn]; if (length(v)) max(v) else NA })
  data.frame(gene = genes, best_gap = round(best, 2),
             in_set = sapply(genes, function(gn) any(hit$in_set[hit$SYMBOL == gn])),
             row.names = NULL)
}

## ---- 7. write outputs -------------------------------------------------------
summary_rows <- list(); marker_rows <- list(); recovery_rows <- list()
for (g in levels(lin)) {
  res <- score_regions(g)
  write.table(res, file.path(out_dir, paste0(prefix, tolower(g), "_all_regions.tsv")),   # every region + its gap
              sep = "\t", quote = FALSE, row.names = FALSE)
  set <- res[res$in_set, ]
  write.table(set, file.path(out_dir, paste0(prefix, tolower(g), "_set.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  bed <- data.frame(set$CHR, set$START, set$END,               # BED4; START is already 0-based
                    paste0(set$CHR, ":", set$START, "-", set$END))   # gap stays in _set.tsv
  write.table(bed, file.path(out_dir, paste0(prefix, tolower(g), "_set.bed")),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  summary_rows[[g]] <- data.frame(
    lineage = g, n_target = sum(lin == g), n_background = sum(lin != g),
    n_set = nrow(set))

  mk <- check_markers(res, markers$gene[markers$lineage == g])
  if (nrow(mk)) {
    marker_rows[[g]] <- cbind(lineage = g, mk)
    recovery_rows[[g]] <- data.frame(lineage = g, markers = nrow(mk),
                                      with_region = sum(!is.na(mk$best_gap)), in_set = sum(mk$in_set))
  }
}
summ <- do.call(rbind, summary_rows)
write.table(summ, file.path(out_dir, paste0(prefix, "summary.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
print(summ, row.names = FALSE)
if (length(marker_rows)) {
  write.table(do.call(rbind, marker_rows), file.path(out_dir, paste0(prefix, "marker_check.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  recov <- do.call(rbind, recovery_rows)
  write.table(recov, file.path(out_dir, paste0(prefix, "marker_recovery.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  print(recov, row.names = FALSE)
}

writeLines(capture.output(sessionInfo()), file.path(out_dir, paste0(prefix, "session_info.txt")))
