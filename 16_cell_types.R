# Cell-type make-up of each chorioallantois sample (follow-up idea 4, 2026-11-13).
# There is no single-cell reference for equine placenta, so this uses marker-gene scores
# (the MCP-counter idea): for each cell type, the mean VST z-score of a panel of established
# marker genes, relative to the negative controls (0 = average negative control; 1 = one
# negative-control SD higher). Scores compare mares with each other for one cell type; they
# do not give proportions and cannot compare one cell type with another.
# Checks: (1) markers within a panel should co-vary across mares (panel coherence);
# (2) the neutrophil score should track the cervical neutrophil histology score.
# Usage: Rscript 16_cell_types.R COUNTS SIGNATURE_XLSX HISTO_XLSX GENE_TSV ORTHOLOGS HUMAN_INFO LOC_XLSX OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 8)
counts_csv <- args[1]; sig_xlsx <- args[2]; histo <- args[3]; gene_tsv <- args[4]; orth <- args[5]
info <- args[6]; loc_xlsx <- args[7]; outdir <- args[8]
source("scripts/common.R"); source("scripts/enrich_common.R")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
B <- 5000

# Marker panels (human symbols, mapped to horse genes through the NCBI orthologs)
PANELS <- list(
  Neutrophils = c("CSF3R", "FCGR3B", "CXCR2", "CXCR1", "FPR1", "FPR2", "MMP8", "MMP9", "S100A8", "S100A9", "S100A12", "SELL", "CMTM2", "PROK2", "MNDA"),
  `Monocytes/macrophages` = c("CD68", "CD163", "CD14", "MRC1", "MSR1", "C1QA", "C1QB", "C1QC", "MARCO", "VSIG4", "MS4A7", "FCGR1A", "LYZ"),
  `T cells` = c("CD3D", "CD3E", "CD3G", "CD2", "CD5", "CD6", "CD28", "LCK", "TRAT1", "CD247"),
  `Cytotoxic/NK cells` = c("NKG7", "GZMA", "GZMB", "GZMK", "PRF1", "KLRD1", "KLRK1", "CD8A"),
  `B cells` = c("CD79A", "CD79B", "MS4A1", "CD19", "CD22", "BLK", "PAX5", "BANK1"),
  `Plasma cells` = c("JCHAIN", "MZB1", "TNFRSF17", "POU2AF1", "DERL3", "TXNDC5"),
  `Mast cells` = c("CPA3", "TPSAB1", "KIT", "MS4A2", "HDC"),
  `Endothelial cells` = c("PECAM1", "VWF", "CDH5", "EMCN", "CLDN5", "TIE1", "TEK", "ESAM", "KDR"),
  Fibroblasts = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA", "FBLN1", "MFAP5"),
  `Smooth muscle/pericytes` = c("ACTA2", "MYH11", "CNN1", "DES", "TAGLN", "RGS5"),
  Trophoblast = c("KRT7", "KRT8", "KRT18", "GATA3", "TFAP2A", "TFAP2C", "GCM1", "ELF5", "CDX2"),
  `Red blood cells` = c("HBA1", "HBA2", "HBB", "ALAS2", "CA1", "GYPA"))

# ---- Expression: all sequenced mares, same >= 10 reads filter idea as the main analysis ----
cnt <- as.matrix(read.csv(counts_csv, row.names = 1, check.names = FALSE))
cnt <- cnt[rowSums(cnt >= 10) >= 4, ]
vsd <- DESeq2::varianceStabilizingTransformation(round(cnt), blind = TRUE)

sc <- openxlsx::read.xlsx(sig_xlsx, sheet = "Scores"); sc$ID <- as.character(sc$ID)
sc <- sc[match(colnames(vsd), sc$ID), ]
stopifnot(identical(sc$ID, colnames(vsd)))
A <- sc$SetLabel == "(A) Neg. ctrl."
z <- (vsd - rowMeans(vsd[, A])) / pmax(apply(vsd[, A], 1, sd), 0.1)

hmap <- build_human_map(gene_tsv, orth, info, loc_xlsx)
hum <- human_for(rownames(vsd), hmap, "with_LOC")

found <- list(); coh <- list()
cs0 <- t(vapply(names(PANELS), function(p) {
  g <- which(!is.na(hum) & hum %in% PANELS[[p]])
  found[[p]] <<- data.frame(cell_type = p, human_marker = hum[g], horse_gene = rownames(vsd)[g])
  if (length(g) < 3) return(rep(NA_real_, ncol(z)))
  cm <- cor(t(vsd[g, ]), method = "spearman"); coh[[p]] <<- mean(cm[upper.tri(cm)])
  colMeans(z[g, , drop = FALSE])
}, numeric(ncol(z))))
colnames(cs0) <- colnames(vsd)
cs <- cs0[rowSums(is.na(cs0)) == 0, , drop = FALSE]   # drop panels with < 3 markers found
panel_tab <- data.frame(cell_type = names(PANELS),
                        markers_in_panel = lengths(PANELS),
                        markers_found = sapply(names(PANELS), function(p) nrow(found[[p]])),
                        mean_marker_correlation = round(sapply(names(PANELS), function(p) if (is.null(coh[[p]])) NA else coh[[p]]), 2),
                        missing_markers = sapply(names(PANELS), function(p) paste(setdiff(PANELS[[p]], found[[p]]$human_marker), collapse = ", ")))
panel_tab$coherent <- panel_tab$mean_marker_correlation >= 0.3
rownames(panel_tab) <- NULL
cs_all <- cs
cs <- cs[intersect(rownames(cs), panel_tab$cell_type[panel_tab$coherent %in% TRUE]), , drop = FALSE]   # weak panels: scores kept in the workbook, not tested or plotted

# ---- Tests: each group vs negative controls (mare-level Wilcoxon), study mares vs signature score ----
is_pos <- sc$SetLabel == "(G) Pos. ctrl."
is56 <- sc$ID == "56"
groups <- setdiff(sort(unique(sc$SetLabel[!is56])), "(A) Neg. ctrl.")
tests <- do.call(rbind, lapply(rownames(cs), function(p) do.call(rbind, lapply(groups, function(g) {
  a <- cs[p, A]; b <- cs[p, sc$SetLabel == g & !is56]
  data.frame(cell_type = p, group = g, n = length(b), median_group = round(median(b), 2), median_negctrl = round(median(a), 2),
             p = signif(suppressWarnings(wilcox.test(b, a, exact = FALSE)$p.value), 2),
             mares_above_all_negctrl = paste(sort(as.integer(sc$ID[sc$SetLabel == g & !is56][b > max(a)])), collapse = " "))
}))))
tests$padj_BH <- signif(p.adjust(tests$p, "BH"), 2)

study <- !is_pos & !is56 & sc$SetLabel != "Prophylactic"
rho_ci <- function(a, b) {
  ok <- !is.na(a) & !is.na(b); a <- a[ok]; b <- b[ok]; n <- length(a)
  ct <- suppressWarnings(cor.test(a, b, method = "spearman", exact = FALSE))
  set.seed(123); bt <- replicate(B, { i <- sample.int(n, n, TRUE); suppressWarnings(cor(a[i], b[i], method = "spearman")) })
  c(n = n, rho = round(unname(ct$estimate), 2), CI95_low = round(quantile(bt, 0.025, na.rm = TRUE)[[1]], 2),
    CI95_high = round(quantile(bt, 0.975, na.rm = TRUE)[[1]], 2), p = signif(ct$p.value, 2))
}
vs_score <- do.call(rbind, lapply(rownames(cs), function(p) data.frame(cell_type = p, t(rho_ci(cs[p, study], sc$Score[study])))))
vs_score$padj_BH <- signif(p.adjust(vs_score$p, "BH"), 2)

# Histology check: cell-type scores vs cervical cell counts (study mares)
w <- as.data.frame(readxl::read_excel(histo, sheet = "Sheet2", .name_repair = "unique_quiet"))
w <- w[!is.na(w$ID), ]; w$ID <- as.character(as.integer(w$ID))
num <- function(v) suppressWarnings(as.numeric(v))
hcols <- c(C_neutrophil = "Neutrophils", C_INFLAMMATION_TOTAL = "Neutrophils", C_macrophage = "Monocytes/macrophages",
           C_Lymphocyte = "T cells", C_plasma_cell = "Plasma cells", C_haemorrhage = "Red blood cells",
           C_neovascularisation = "Endothelial cells", C_fibrosis = "Fibroblasts")
histo_chk <- do.call(rbind, lapply(names(hcols), function(h) {
  if (!h %in% colnames(w) || !hcols[[h]] %in% rownames(cs)) return(NULL)
  hv <- num(w[[h]][match(sc$ID, w$ID)])
  rbind(
    data.frame(histology = h, cell_type = hcols[[h]], mares = "Study mares (A–F)", nonzero = sum(hv[study] > 0, na.rm = TRUE), t(rho_ci(cs[hcols[[h]], study], hv[study]))),
    data.frame(histology = h, cell_type = hcols[[h]], mares = "Study mares + positive controls", nonzero = sum(hv[study | is_pos] > 0, na.rm = TRUE), t(rho_ci(cs[hcols[[h]], study | is_pos], hv[study | is_pos]))))
}))

# ---- Figures ----
lv <- rownames(cs)
ord <- order(factor(sc$SetLabel, levels = c(sort(setdiff(unique(sc$SetLabel), c("(G) Pos. ctrl.", "Prophylactic"))), "Prophylactic", "(G) Pos. ctrl.")), sc$Score)
keep <- ord[!is56[ord]]
hm <- data.frame(ID = rep(colnames(cs)[keep], each = nrow(cs)), cell_type = rep(lv, length(keep)), value = as.vector(cs[, keep]),
                 Group = rep(sc$SetLabel[keep], each = nrow(cs)))
hm$ID <- factor(hm$ID, levels = colnames(cs)[keep]); hm$cell_type <- factor(hm$cell_type, levels = rev(lv))
lim <- 3
p1 <- ggplot(hm, aes(ID, cell_type, fill = pmax(pmin(value, lim), -lim))) + geom_tile(colour = "white", linewidth = 0.3) +
  facet_grid(~ Group, scales = "free_x", space = "free_x", labeller = label_wrap_gen(12)) +
  scale_fill_gradient2(low = "#2a78d6", mid = "white", high = "#d6402a", midpoint = 0, limits = c(-lim, lim),
                       name = "Score\n(z vs neg. ctrl.)") +
  labs(x = "Horse ID (ordered by signature score within group)", y = NULL,
       title = "Estimated cell-type content of each chorioallantois sample",
       caption = "Marker-gene scores: 0 = average negative control. Compare mares within a row, not rows with each other. Mare 56 not shown.") +
  theme_minimal(base_size = 10) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 7), panel.grid = element_blank(),
                                        strip.text = element_text(size = 8))
save_plot(p1, file.path(outdir, "cell_type_scores_heatmap"), 15, 5.5)

grp_cols <- setNames(c(scales::hue_pal()(8), "grey40"), sort(unique(sc$SetLabel)))
long <- data.frame(ID = rep(colnames(cs), each = nrow(cs)), cell_type = rep(lv, ncol(cs)), value = as.vector(cs),
                   Group = rep(sc$SetLabel, each = nrow(cs)), Score = rep(sc$Score, each = nrow(cs)))
long <- long[long$ID != "56", ]
long$cell_type <- factor(long$cell_type, levels = lv)
long$Group <- factor(long$Group, levels = levels(factor(hm$Group, levels = unique(hm$Group))))
set.seed(1); long$xj <- as.numeric(long$Group) + runif(nrow(long), -0.18, 0.18)
p2 <- ggplot(long, aes(Group, value)) + geom_hline(yintercept = 0, colour = "grey60") +
  geom_boxplot(outlier.shape = NA, width = 0.6, colour = "grey50") +
  geom_point(aes(xj, colour = Group), size = 1.5) +
  ggrepel::geom_text_repel(data = long[long$value > 2, ], aes(xj, label = ID), size = 2.2, colour = "grey20", seed = 1,
                           max.overlaps = Inf, min.segment.length = 0.2, segment.size = 0.2) +
  facet_wrap(~ cell_type, scales = "free_y", ncol = 4) + scale_colour_manual(values = grp_cols, guide = "none") +
  labs(x = NULL, y = "Cell-type score (z vs neg. ctrl.)", title = "Cell-type scores by group",
       caption = "Numbers: horse ID, shown for scores above 2. Mare 56 not shown.") +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 7))
save_plot(p2, file.path(outdir, "cell_type_scores_by_group"), 14, 10)

# Validation: neutrophil score vs histology neutrophil score
hv <- num(w$C_neutrophil[match(sc$ID, w$ID)])
vd <- data.frame(ID = sc$ID, Group = sc$SetLabel, neut = cs["Neutrophils", ], histo = hv, pos = is_pos)[(study | is_pos) & !is.na(hv), ]
r1 <- histo_chk[histo_chk$histology == "C_neutrophil", ]
set.seed(1); vd$xj <- vd$histo + runif(nrow(vd), -0.12, 0.12)
p3 <- ggplot(vd, aes(xj, neut)) +
  geom_point(aes(colour = Group, shape = pos), size = 2.6) +
  ggrepel::geom_text_repel(aes(label = ID), size = 2.4, colour = "grey20", seed = 1, max.overlaps = Inf, min.segment.length = 0.2, segment.size = 0.2) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 2), labels = c("Study mare", "Positive control"), name = NULL) +
  scale_colour_manual(values = grp_cols, name = NULL) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.4, size = 3.4,
           label = sprintf("Study mares: ρ %.2f (95%% CI %.2f to %.2f), n = %d\nWith positive controls: ρ %.2f (95%% CI %.2f to %.2f), n = %d",
                           r1$rho[1], r1$CI95_low[1], r1$CI95_high[1], r1$n[1], r1$rho[2], r1$CI95_low[2], r1$CI95_high[2], r1$n[2])) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
  labs(x = "Cervical neutrophil score (histology)", y = "Neutrophil marker score (z vs neg. ctrl.)",
       title = "Does the expression-based neutrophil score agree with histology?", caption = "Numbers: horse ID. Mare 56 not shown.") +
  theme_bw(base_size = 11)
save_plot(p3, file.path(outdir, "neutrophil_score_vs_histology"), 10, 6.5)

meth <- data.frame(Item = c("Approach", "Marker panels", "Expression", "Scale", "Panel coherence", "Group tests", "Correlations", "Limitations"),
  Detail = c("Marker-gene scores (as in MCP-counter): no equine placenta single-cell reference exists, so formal deconvolution into proportions is not possible",
             "Established human marker genes per cell type (see Markers sheet), mapped to horse genes via NCBI orthologs (LOC genes included); panels with < 3 markers found are not scored",
             sprintf("All %d sequenced samples, genes with >= 10 reads in >= 4 samples, DESeq2 variance-stabilising transformation (blind)", ncol(cnt)),
             "Each marker as a z-score relative to the negative controls (SD floored at 0.1), averaged over the panel: 0 = average negative control",
             "Mean pairwise Spearman correlation of a panel's markers across all samples; >= 0.3 taken as coherent (the markers move together, as expected if they track the same cells). Only coherent panels are tested and plotted; the others' scores are in Scores_per_mare for reference only",
             "Each group vs negative controls, mare-level Wilcoxon rank-sum, BH across coherent cell types and groups. Mare 56 excluded. With 4 positive controls the smallest possible p is about 0.005, so mares_above_all_negctrl is the more informative column for that group",
             sprintf("Spearman ρ with percentile bootstrap 95%% CI (%d resamples). Study mares = groups A–F, positive controls, mare 56 and prophylactic mares excluded", B),
             "Scores are relative: they show which mares have more of a cell type than the negative controls, not the fraction of cells. Marker genes can also be expressed by other cell types (e.g. KRT8/18 in other epithelia; MMP9 in macrophages)"))
openxlsx::write.xlsx(list(Panels = panel_tab, Markers = do.call(rbind, found), Scores_per_mare = data.frame(ID = sc$ID, Group = sc$SetLabel, Signature_score = round(sc$Score, 3), round(t(cs_all), 3), check.names = FALSE),
                          Groups_vs_negctrl = tests, Vs_signature_score = vs_score, Vs_histology = histo_chk, Methods = meth),
                     file.path(outdir, "cell_types.xlsx"))
print(panel_tab[, 1:4]); print(vs_score); print(histo_chk)
print(tests[tests$padj_BH <= 0.05, ])
message("Done.")
