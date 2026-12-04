# Main DE rerun: groups A, C, E, F, G; mare 56, groups B/D and prophylactic excluded.
# Outputs: 10 pairwise DE workbooks + volcanoes, DEG-count matrix, PCA (2D/3D), correlation heatmap.
# Usage: Rscript 01_main_de.R COUNTS META LENGTHS FILTER THREADS OUTDIR GPROF(yes|no)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 7)
counts_path <- args[1]; meta_path <- args[2]; lengths_path <- args[3]; gene_filter <- args[4]
threads <- as.integer(args[5]); outdir <- args[6]; gprof <- args[7] == "yes"
source("scripts/common.R")
suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize); library(grid) })
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

GROUPS <- c("A", "C", "E", "F", "G")
LABELS <- c(A = "(A) Neg. ctrl.", C = "(C) UPA +ABX", E = "(E) UD +ABX", F = "(F) Vulvar discharge", G = "(G) Pos. ctrl.")
EXCLUDE <- "56"

counts_all <- read_counts(counts_path)
md <- read_metadata(meta_path)
check_groups(md, counts_all)

keep <- md$ID[md$Letter %in% GROUPS & !(md$ID %in% EXCLUDE) & md$ID %in% colnames(counts_all)]
cd <- md[keep, ]
cd$Letter <- factor(cd$Letter, levels = GROUPS)
print(table(cd$Letter))
stopifnot(nrow(cd) == 42, all(table(cd$Letter) == c(11, 12, 7, 8, 4)))
write.csv(cd, file.path(outdir, "samples_used.csv"), row.names = FALSE)

cnt <- filter_genes(counts_all[, keep], counts_all, gene_filter, min(table(cd$Letter)))
dds <- run_deseq(cnt, cd, "Letter", threads)

# One fit, all 10 pairs. Numerator = later letter, so e.g. G_vs_A = positive vs negative control.
res <- list()
for (k in seq_len(ncol(combn(GROUPS, 2)))) {
  pr <- combn(GROUPS, 2)[, k]
  ref <- pr[1]; num <- pr[2]; nm <- paste0(num, "_vs_", ref)
  df <- get_res(dds, "Letter", num, ref)
  res[[nm]] <- df
  d <- file.path(outdir, nm); dir.create(d, showWarnings = FALSE)
  write_de_xlsx(df, file.path(d, paste0("261023_", nm, ".xlsx")), LABELS[num], LABELS[ref], gprof)
  save_plot(volcano_plot(df, paste0(LABELS[num], " vs ", LABELS[ref], " (reference)")), file.path(d, paste0("261023_", nm, "_volcano")))
  message(sprintf("%s: %d up, %d down", nm, sum(df$Class == "Up-regulated"), sum(df$Class == "Down-regulated")))
}

# DEG-count matrix: cell (row i, col j) = genes up/down in i relative to j.
n <- length(GROUPS)
total <- matrix(0, n, n, dimnames = list(GROUPS, GROUPS)); txt <- matrix("-", n, n, dimnames = list(GROUPS, GROUPS))
summary_rows <- list()
for (i in GROUPS) for (j in GROUPS) {
  if (i == j) { total[i, j] <- -1; next }
  if (!is.null(res[[paste0(i, "_vs_", j)]])) {
    df <- res[[paste0(i, "_vs_", j)]]; up <- sum(df$Class == "Up-regulated"); dn <- sum(df$Class == "Down-regulated")
  } else {
    df <- res[[paste0(j, "_vs_", i)]]; up <- sum(df$Class == "Down-regulated"); dn <- sum(df$Class == "Up-regulated")
  }
  total[i, j] <- up + dn
  txt[i, j] <- paste0(up, "↑\n", dn, "↓")
  summary_rows[[length(summary_rows) + 1]] <- data.frame(group = i, relative_to = j, up = up, down = dn, total = up + dn)
}
write.csv(do.call(rbind, summary_rows), file.path(outdir, "DEG_matrix_counts.csv"), row.names = FALSE)

dimnames(total) <- list(LABELS[GROUPS], LABELS[GROUPS])
col_fun <- colorRamp2(c(-1, 0, max(1, max(total))), c("grey85", "white", "red"))
ht <- Heatmap(total, name = "Total DEGs", col = col_fun, cluster_rows = FALSE, cluster_columns = FALSE,
              column_names_side = "top", row_names_side = "left", column_names_rot = 45,
              rect_gp = gpar(col = "black", lwd = 0.75),
              cell_fun = function(j, i, x, y, w, h, fill) grid.text(txt[i, j], x, y, gp = gpar(fontsize = 12)),
              heatmap_legend_param = list(at = c(0, max(1, max(total)))))
title <- sprintf("DEGs (padj ≤ %.2f, |log2FC| ≥ %g): row group relative to column group\nGene filter: %s", PADJ, LFC, gene_filter)
save_base(function() draw(ht, column_title = title, column_title_gp = gpar(fontsize = 13, fontface = "bold"),
                           padding = unit(c(2, 15, 2, 10), "mm")),   # bottom, left, top, right: room for row labels + legend
          file.path(outdir, "DEG_matrix"), 10, 9)

pca_outputs(dds, "Letter", outdir, LABELS)

# Counts + TPM once (not repeated in every workbook)
wb <- createWorkbook()
addWorksheet(wb, "RawCounts"); writeData(wb, "RawCounts", data.frame(gene = rownames(cnt), cnt, check.names = FALSE))
tpm <- tpm_table(counts_all[, keep], lengths_path)
addWorksheet(wb, "TPM"); writeData(wb, "TPM", data.frame(gene = rownames(tpm), tpm, check.names = FALSE))
saveWorkbook(wb, file.path(outdir, "RawCounts_and_TPM.xlsx"), overwrite = TRUE)

saveRDS(list(dds = dds, res = res, coldata = cd, gene_filter = gene_filter), file.path(outdir, "main_de.rds"))
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
message("Done.")
