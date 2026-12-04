# Aurore's thesis, Chapter 4 (1 December 2026): the transcriptomic figures redrawn in one place.
#  - Only the study groups: N-CONT (A), UPA (C), UD (E), VD (F), P-CONT (G). Untreated UPA/UD
#    (B, D), the prophylactic mares and mare 56 are left out of the plots AND the statistics.
#  - Group names and colours as in Aurore's Figure 4.4; the same colour for a group everywhere.
#  - PCA with a 95% ellipse per group.
#  - Heatmaps keep their original colours; Figs 4.19-4.20 use the original category colours.
# Everything is read from saved results; no DE model is refitted. The main DE model already used
# only these groups, and the signature score is built from N-CONT vs P-CONT only, so neither changes.
# Statistics that pooled the excluded mares (correlations, foal-outcome AUCs) are recomputed here.
# Usage (from 261023_Update/): Rscript scripts/22_thesis_figures.R OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1)
outdir <- args[1]
source("scripts/common.R")
suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize); library(grid) })
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
B <- 5000

# ---- Groups, names, colours ----
GRP <- c(A = "N-CONT", C = "UPA", E = "UD", F = "VD", G = "P-CONT")
COLS <- setNames(scales::hue_pal()(5), GRP)          # = Aurore's Fig 4.4: salmon, olive, green, blue, pink
STUDY <- c("A", "C", "E", "F")                         # study mares; P-CONT shown as a reference
grp_scale <- function(...) scale_colour_manual(values = COLS, name = NULL, drop = TRUE, ...)
fig <- function(n) file.path(outdir, n)
stats <- list()                                        # numbers for the README / captions

sc <- openxlsx::read.xlsx("results/signature_min10/signature_results.xlsx", "Scores")
sc$ID <- as.character(sc$ID)
sc$Letter <- ifelse(grepl("^\\([A-G]\\)", sc$SetLabel), substr(sc$SetLabel, 2, 2), NA)
sc <- sc[sc$Letter %in% names(GRP) & sc$ID != "56", ]
sc$Group <- factor(GRP[sc$Letter], levels = GRP)
stopifnot(identical(as.vector(table(sc$Letter)), c(11L, 12L, 7L, 8L, 4L)))
max_A <- max(sc$Score[sc$Letter == "A"])
placlike <- sc$ID[sc$Score > max_A & sc$Letter != "G"]
message("Mares above every N-CONT: ", paste(placlike, collapse = " "))

w <- as.data.frame(readxl::read_excel("../Placentitits Worksheet + Histo.xlsx", sheet = "Sheet2", .name_repair = "unique_quiet"))
w <- w[!is.na(w$ID), ]; w$ID <- as.character(as.integer(w$ID))
num <- function(v) suppressWarnings(as.numeric(v))

rho <- function(a, b) suppressWarnings(cor(a, b, method = "spearman"))
rho_ci <- function(a, b) {
  ok <- !is.na(a) & !is.na(b); a <- a[ok]; b <- b[ok]; n <- length(a)
  ct <- suppressWarnings(cor.test(a, b, method = "spearman", exact = FALSE))
  set.seed(123); bt <- replicate(B, { i <- sample.int(n, n, TRUE); rho(a[i], b[i]) })
  data.frame(n = n, rho = unname(ct$estimate), lo = quantile(bt, 0.025, na.rm = TRUE)[[1]],
             hi = quantile(bt, 0.975, na.rm = TRUE)[[1]], p = ct$p.value)
}
rtxt <- function(r, lab) sprintf("%s: ρ %.2f (95%% CI %.2f to %.2f), n = %d", lab, r$rho, r$lo, r$hi, r$n)
stars <- function(p) ifelse(p <= 0.001, "***", ifelse(p <= 0.01, "**", ifelse(p <= 0.05, "*", "ns")))
# Boxplot significance: each group vs N-CONT within each panel (mare-level Wilcoxon rank-sum),
# BH across every test in the figure. Returns one row per panel x group, with a y position for the label.
group_tests <- function(d, panel, value) {
  out <- do.call(rbind, lapply(split(d, d[[panel]]), function(x) {
    a <- x[[value]][x$Group == "N-CONT"]
    do.call(rbind, lapply(setdiff(levels(x$Group), "N-CONT"), function(g) {
      b <- x[[value]][x$Group == g]
      data.frame(panel = x[[panel]][1], Group = g, n = length(b),
                 p = suppressWarnings(wilcox.test(b, a, exact = FALSE)$p.value),
                 y = max(x[[value]]) + 0.07 * diff(range(x[[value]])))
    }))
  }))
  out$padj <- p.adjust(out$p, "BH"); out$label <- stars(out$padj)
  out[[panel]] <- factor(out$panel, levels = levels(d[[panel]])); out$Group <- factor(out$Group, levels = levels(d$Group))
  out
}
# Key listing only the star levels that actually appear in a figure
star_key <- function(labs) {
  key <- c("*" = "* padj ≤ 0.05", "**" = "** padj ≤ 0.01", "***" = "*** padj ≤ 0.001")
  paste(c(key[intersect(names(key), labs)], if ("ns" %in% labs) "ns, not significant"), collapse = "; ")
}
sig_caption <- function(labs) paste0("Above each group: vs N-CONT, Wilcoxon rank-sum, BH-adjusted across all panels (", star_key(labs), ").")
jit <- function(v, frac = 0.025, seed = 1) { set.seed(seed); v + runif(length(v), -1, 1) * frac * max(v, na.rm = TRUE) }

# ======================= Fig 4.4 PCA (with group ellipses) =======================
x <- readRDS("results/main_min10/main_de.rds")
vsd <- vst(x$dds, blind = TRUE)
pd <- plotPCA(vsd, intgroup = "Letter", returnData = TRUE, ntop = 500)
pv <- round(100 * attr(pd, "percentVar"))
pd$Group <- factor(GRP[as.character(pd$Letter)], levels = GRP)
p <- ggplot(pd, aes(PC1, PC2, colour = Group)) +
  stat_ellipse(aes(fill = Group), geom = "polygon", type = "norm", level = 0.95, alpha = 0.08, linewidth = 0.5) +
  geom_point(size = 3.5, alpha = 0.9) +
  geom_label_repel(aes(label = name), size = 3, box.padding = 0.35, min.segment.length = 0, alpha = 0.7,
                   max.overlaps = Inf, show.legend = FALSE, seed = 1) +
  grp_scale() + scale_fill_manual(values = COLS, name = NULL) +
  labs(x = paste0("PC1: ", pv[1], "% variance"), y = paste0("PC2: ", pv[2], "% variance"),
       caption = "500 most variable genes (VST). Ellipses: 95% normal-theory ellipse per group. Labels: mare ID.") +
  theme_bw(base_size = 14) + theme(legend.position = "top")
save_plot(p, fig("Fig4.04_PCA"), 11, 7.5)
mat <- assay(vsd)
top <- head(order(matrixStats::rowVars(mat), decreasing = TRUE), 500)
pr <- prcomp(t(mat[top, ])); ve <- round(100 * pr$sdev^2 / sum(pr$sdev^2), 1)
d3 <- data.frame(pr$x[, 1:3], Group = pd$Group[match(rownames(pr$x), pd$name)], ID = rownames(pr$x))
p3 <- plotly::plot_ly(d3, x = ~PC1, y = ~PC2, z = ~PC3, color = ~Group, colors = COLS, text = ~paste("Mare", ID, "<br>", Group),
                      hoverinfo = "text", type = "scatter3d", mode = "markers", marker = list(size = 5)) |>
  plotly::layout(scene = list(xaxis = list(title = paste0("PC1 (", ve[1], "%)")), yaxis = list(title = paste0("PC2 (", ve[2], "%)")),
                              zaxis = list(title = paste0("PC3 (", ve[3], "%)"))))
htmlwidgets::saveWidget(p3, normalizePath(fig("Fig4.04_PCA_3D_interactive.html"), mustWork = FALSE), selfcontained = TRUE, title = "PCA 3D")
unlink(fig("Fig4.04_PCA_3D_interactive_files"), recursive = TRUE)

# ======================= Fig 4.5 sample correlation heatmap =======================
ann <- data.frame(Group = as.character(pd$Group), row.names = pd$name)
save_base(function() print(pheatmap::pheatmap(
  cor(mat), clustering_distance_rows = "correlation", clustering_distance_cols = "correlation",
  color = colorRampPalette(c("skyblue", "white", "coral"))(100), annotation_col = ann, annotation_row = ann,
  annotation_colors = list(Group = COLS), annotation_names_row = FALSE, fontsize = 9,
  main = "Pearson correlation between samples (VST, all genes)", silent = TRUE)),
  fig("Fig4.05_correlation_heatmap"), 12, 11)

# ======================= Fig 4.6 DEG count matrix =======================
dc <- read.csv("results/main_min10/DEG_matrix_counts.csv")
L <- names(GRP)
tot <- matrix(NA, 5, 5, dimnames = list(L, L)); txt <- matrix("–", 5, 5, dimnames = list(L, L))
for (i in seq_len(nrow(dc))) { tot[dc$group[i], dc$relative_to[i]] <- dc$total[i]; txt[dc$group[i], dc$relative_to[i]] <- paste0(dc$up[i], "↑\n", dc$down[i], "↓") }
dimnames(tot) <- list(GRP, GRP)
col_fun <- colorRamp2(c(0, max(tot, na.rm = TRUE)), c("white", "red"))   # original colours (white to red, grey diagonal)
ht <- Heatmap(tot, name = "Total DEGs", col = col_fun, na_col = "grey85", cluster_rows = FALSE, cluster_columns = FALSE,
              column_names_side = "top", row_names_side = "left", column_names_rot = 0, column_names_centered = TRUE,
              rect_gp = gpar(col = "black", lwd = 0.75),
              row_names_gp = gpar(col = COLS, fontface = "bold"), column_names_gp = gpar(col = COLS, fontface = "bold"),
              heatmap_legend_param = list(at = c(0, max(tot, na.rm = TRUE))),
              cell_fun = function(j, i, xx, yy, ww, hh, f) grid.text(txt[i, j], xx, yy, gp = gpar(fontsize = 12)))
save_base(function() draw(ht, column_title = "DEGs (padj ≤ 0.05, |log2FC| ≥ 2): row group relative to column group",
                          column_title_gp = gpar(fontsize = 12, fontface = "bold"), padding = unit(c(2, 5, 2, 5), "mm")),
          fig("Fig4.06_DEG_matrix"), 8.5, 7)

# ======================= Figs 4.7-4.10 GSEA top sets =======================
gsea_fig <- function(nm, num, figname) {
  d <- openxlsx::read.xlsx(file.path("results/pathways_min10", paste0("pathways_", nm, ".xlsx")), "GSEA_all_sets_with_LOC")
  d <- d[d$collection != "WP" & !is.na(d$padj) & d$padj <= 0.05, ]
  d <- rbind(head(d[d$NES > 0, ][order(d$padj[d$NES > 0]), ], 10), head(d[d$NES < 0, ][order(d$padj[d$NES < 0]), ], 10))
  d$label <- paste0(substr(d$pathway, 1, 70), " [", d$collection, "]")
  d$label <- factor(d$label, levels = d$label[order(d$NES)])
  p <- ggplot(d, aes(NES, label, size = size, colour = -log10(padj))) + geom_point() +
    geom_vline(xintercept = 0, colour = "grey60") + scale_colour_viridis_c(end = 0.9) +
    labs(title = paste(GRP[num], "vs N-CONT"), subtitle = "Top 10 gene sets each way (GSEA; GO BP, Reactome, Hallmark)",
         x = paste0("Normalised enrichment score (NES > 0: higher in ", GRP[num], ")"), y = NULL,
         size = "Set size", colour = expression(-log[10] ~ padj)) +
    theme_bw(base_size = 10) + theme(plot.title = element_text(colour = COLS[GRP[num]], face = "bold"))
  save_plot(p, fig(figname), 11, 1.5 + 0.3 * nrow(d))
}
gsea_fig("G_vs_A", "G", "Fig4.07_GSEA_PCONT_vs_NCONT")
gsea_fig("F_vs_A", "F", "Fig4.08_GSEA_VD_vs_NCONT")
gsea_fig("E_vs_A", "E", "Fig4.09_GSEA_UD_vs_NCONT")
gsea_fig("C_vs_A", "C", "Fig4.10_GSEA_UPA_vs_NCONT")

# ======================= Fig 4.11 Hallmark scores per mare =======================
hs <- openxlsx::read.xlsx("results/pathway_drivers_min10/pathway_drivers.xlsx", "Hallmark_scores_per_mare", check.names = FALSE)
KEY <- c("TNFA_SIGNALING_VIA_NFKB", "INFLAMMATORY_RESPONSE", "INTERFERON_GAMMA_RESPONSE", "IL6_JAK_STAT3_SIGNALING",
         "COMPLEMENT", "ALLOGRAFT_REJECTION", "EPITHELIAL_MESENCHYMAL_TRANSITION", "E2F_TARGETS", "G2M_CHECKPOINT")
ids <- setdiff(colnames(hs), "set")
long <- do.call(rbind, lapply(KEY, function(s) data.frame(set = gsub("_", " ", tolower(s)), ID = ids,
                                                          score = as.numeric(hs[hs$set == s, ids]))))
long$Group <- sc$Group[match(long$ID, sc$ID)]
stopifnot(!anyNA(long$Group))
long$set <- factor(long$set, levels = gsub("_", " ", tolower(KEY)))
set.seed(1); long$xj <- as.numeric(long$Group) + runif(nrow(long), -0.15, 0.15)
long$bold <- long$ID %in% placlike
sig11 <- group_tests(long, "set", "score"); stats$hallmark_tests <- sig11[, c("set", "Group", "n", "p", "padj", "label")]
p <- ggplot(long, aes(Group, score)) + geom_hline(yintercept = 0, colour = "grey60") +
  geom_boxplot(outlier.shape = NA, colour = "grey45", width = 0.6) +
  geom_point(aes(x = xj, colour = Group), size = 1.8) +
  geom_text_repel(aes(x = xj, label = ID, fontface = ifelse(bold, "bold", "plain")), size = 2.1, colour = "grey15", seed = 1,
                  max.overlaps = Inf, min.segment.length = 0.2, segment.colour = "grey60", segment.size = 0.2, box.padding = 0.1) +
  geom_text(data = sig11, aes(Group, y, label = label), size = 3.2, colour = "black", vjust = 0) +
  facet_wrap(~ set, scales = "free_y", ncol = 3) + grp_scale(guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  labs(x = NULL, y = "Per-mare pathway score\n(mean z-score; 0 = average N-CONT)", title = "Hallmark pathway scores per mare",
       subtitle = sprintf("Numbers: mare ID. Bold: mares whose placentitis signature score is above every N-CONT (%s)", paste(placlike, collapse = ", ")),
       caption = sig_caption(sig11$label)) +
  theme_bw(base_size = 11)
save_plot(p, fig("Fig4.11_hallmark_scores_per_mare"), 12, 11)

# ======================= Fig 4.12 CTUP (treated groups only, n = 25) =======================
cx <- openxlsx::read.xlsx("results/ctup_min10/main_groups_only/CTUP_main_groups_only.xlsx", "All_Genes")
cm <- openxlsx::read.xlsx("results/ctup_min10/main_groups_only/CTUP_main_groups_only.xlsx", "Mares")
cm$ID <- as.character(cm$ID); cm$Group <- factor(GRP[cm$Letter], levels = GRP)
stopifnot(nrow(cm) == 25)
d <- cx[!is.na(cx$padj), ]; d$logp <- -log10(d$padj)
n_pos <- sum(d$Class == "Positive"); n_neg <- sum(d$Class == "Negative")
d$label <- ifelse(d$Class != "Not-significant" & !grepl("^LOC", d$gene), d$gene, "")
pa <- ggplot(d, aes(log2FoldChange, logp, colour = Class)) + geom_point(size = 1.8, alpha = 0.75, shape = 16) +
  scale_colour_manual(values = c(Positive = "#C0392B", Negative = "#3B6FB6", "Not-significant" = "grey75"),
                      labels = c(Positive = sprintf("Higher with higher CTUP (%d)", n_pos), Negative = sprintf("Lower with higher CTUP (%d)", n_neg),
                                 "Not-significant" = "Not significant"), name = NULL) +
  geom_hline(yintercept = -log10(PADJ), linetype = "dashed") + geom_vline(xintercept = 0, colour = "grey60") +
  geom_label_repel(data = d[d$label != "", ], aes(label = label), size = 3, colour = "black", min.segment.length = 0,
                   fill = alpha("white", 0.8), max.overlaps = Inf, show.legend = FALSE, seed = 1) +
  labs(title = "Gene expression vs CTUP (UPA, UD and VD mares, n = 25)",
       x = expression(Log[2] ~ "fold change per 10% increase in CTUP"), y = expression(-log[10] ~ "(adj. p-value)")) +
  theme_classic(base_size = 12) + theme(legend.position = "top")
save_plot(pa, fig("Fig4.12A_CTUP_volcano"), 7.5, 6.5)
counts_all <- read_counts("../RAWCOUNTS.csv")
cnt <- filter_genes(counts_all[, cm$ID], counts_all, "min10", min_n = 4)
vm <- assay(vst(DESeqDataSetFromMatrix(cnt, data.frame(row.names = cm$ID, x = rep(1, nrow(cm))), ~ 1), blind = TRUE))
pick <- head(cx$gene[cx$Class != "Not-significant" & !grepl("^LOC", cx$gene)][order(cx$padj[cx$Class != "Not-significant" & !grepl("^LOC", cx$gene)])], 9)
lg <- do.call(rbind, lapply(pick, function(g) data.frame(gene = g, ID = cm$ID, expr = vm[g, cm$ID], CTUP = cm$CTUP_pct, Group = cm$Group)))
lg$gene <- factor(lg$gene, levels = pick)
pb <- ggplot(lg, aes(CTUP, expr)) + geom_smooth(method = "lm", formula = y ~ x, colour = "black", linewidth = 0.6) +
  geom_point(aes(colour = Group), size = 2.2) + facet_wrap(~ gene, scales = "free_y") + grp_scale() +
  labs(title = "CTUP vs expression: significant named genes", x = "CTUP increase over reference (%)", y = "Expression (VST)") +
  theme_bw(base_size = 11) + theme(legend.position = "top")
save_plot(pb, fig("Fig4.12B_CTUP_gene_scatter"), 9, 7)

# ======================= Fig 4.13 signature score by group =======================
set.seed(1); sc$xj <- as.numeric(sc$Group) + runif(nrow(sc), -0.15, 0.15)
p <- ggplot(sc, aes(Group, Score)) + geom_blank() +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = max_A, fill = "grey92") +
  geom_hline(yintercept = c(0, 1), linetype = "dashed", colour = "grey50") +
  geom_point(aes(xj, colour = Group), size = 3) +
  geom_text_repel(aes(xj, label = ID), size = 3, seed = 1, max.overlaps = Inf, min.segment.length = 0.2, segment.size = 0.2) +
  grp_scale(guide = "none") +
  labs(x = NULL, y = "Placentitis signature score\n(0 = median N-CONT, 1 = median P-CONT)",
       caption = sprintf("Grey band: at or below the highest N-CONT (%.2f). N-CONT and P-CONT scored leave-one-out. Labels: mare ID.", max_A)) +
  theme_bw(base_size = 13)
save_plot(p, fig("Fig4.13_signature_score_by_group"), 9, 6.5)

# ======================= Fig 4.14 signature heatmap =======================
md <- read_metadata("../raw/Placentitis worksheet - for UC Davis.xlsx")
md <- md[colnames(counts_all), ]
cnt_f <- filter_genes(counts_all, counts_all, "min10", min_n = 4)     # as in 05_signature.R (all samples, then subset)
vmat <- assay(vst(DESeqDataSetFromMatrix(cnt_f, md, design = ~ 1), blind = TRUE))
sg <- openxlsx::read.xlsx("results/signature_min10/signature_results.xlsx", "Signature_genes")
top_genes <- function(v) { v <- v[order(sg$padj[match(v, sg$gene)])]; head(c(v[!grepl("^LOC", v)], v[grepl("^LOC", v)]), 30) }
hg_up <- top_genes(sg$gene[grepl("^Up", sg$direction)]); hg <- c(hg_up, top_genes(sg$gene[grepl("^Down", sg$direction)]))
A_ids <- sc$ID[sc$Letter == "A"]
sh <- sc[order(sc$Group, sc$Score), ]
hm <- vmat[hg, sh$ID] - rowMeans(vmat[hg, A_ids]); hm[hm > 6] <- 6; hm[hm < -6] <- -6
gaps <- cumsum(table(sh$Group)); gaps <- gaps[gaps < ncol(hm)]
ann <- data.frame(Group = as.character(sh$Group), ABX = ifelse(is.na(sh$ABX), "Not recorded", sh$ABX),
                  `Cervical lesions` = sh$C_Total_lesions, Score = sh$Score, row.names = sh$ID, check.names = FALSE)
save_base(function() print(pheatmap::pheatmap(    # annotation colours as in the original (05_signature.R)
  hm, cluster_cols = FALSE, cluster_rows = FALSE, annotation_col = ann,
  annotation_colors = list(Group = COLS, ABX = c(No = "#F8766D", Yes = "#00BFC4", `Not recorded` = "grey80"),
                           `Cervical lesions` = colorRampPalette(c("white", "#7B3294"))(50),
                           Score = colorRampPalette(c("white", "black"))(50)),
  gaps_row = length(hg_up), gaps_col = gaps, angle_col = "0",
  color = colorRampPalette(c("#3B6FB6", "white", "#C0392B"))(101), breaks = seq(-6, 6, length.out = 102),
  fontsize = 9, fontsize_row = 7, fontsize_col = 7, border_color = NA,
  main = "Top 30 up / 30 down placentitis signature genes\n(VST expression minus N-CONT mean; mares ordered by score within group)",
  silent = TRUE)), fig("Fig4.14_signature_heatmap"), 12, 11)

# ======================= Fig 4.15 score vs inflammation (A) and CTUP (B) =======================
st <- sc[sc$Letter %in% STUDY & !is.na(sc$C_Inflammation), ]
r1 <- rho_ci(st$Score, st$C_Inflammation); r2 <- rho_ci(st$Score[st$ID != "46"], st$C_Inflammation[st$ID != "46"])
rp <- rho_ci(sc$Score, sc$C_Inflammation)
stats$inflammation <- rbind(cbind(set = "Study mares", r1), cbind(set = "Study mares without 46", r2), cbind(set = "With P-CONT (secondary)", rp))
dd <- sc[!is.na(sc$C_Inflammation), ]; dd$pos <- dd$Letter == "G"; dd$xj <- jit(dd$C_Inflammation)
p <- ggplot(dd, aes(xj, Score)) +
  geom_smooth(data = dd[!dd$pos, ], aes(C_Inflammation, Score), method = "lm", formula = y ~ x, se = FALSE, colour = "black", linetype = "dashed", linewidth = 0.5) +
  geom_point(aes(colour = Group, shape = pos), size = 2.8) +
  geom_text_repel(aes(label = ID), size = 2.6, colour = "grey20", seed = 1, max.overlaps = Inf, min.segment.length = 0.2, segment.size = 0.2) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.03, vjust = 1.3, size = 3.3, label = paste(rtxt(r1, "Study mares"), rtxt(r2, "Without mare 46"), sep = "\n")) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 2), labels = c("Study mare", "P-CONT (reference, not in ρ)"), name = NULL) +
  grp_scale() + scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
  labs(x = "Cervical pole inflammation score (histology, 0–20)", y = "Placentitis signature score\n(0 = typical N-CONT, 1 = typical P-CONT)",
       caption = "Labels: mare ID. Dashed line: linear fit, study mares only.") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom", legend.box = "vertical")
save_plot(p, fig("Fig4.15A_score_vs_inflammation"), 9, 7)
ct <- sc[sc$Letter %in% c("C", "E", "F") & !is.na(sc$CTUP_pct), ]
c1 <- rho_ci(ct$Score, ct$CTUP_pct); c2 <- rho_ci(ct$Score[ct$CTUP_pct > 0], ct$CTUP_pct[ct$CTUP_pct > 0])
stats$ctup <- rbind(cbind(set = "All with CTUP", c1), cbind(set = "Raised CTUP only", c2))
p <- ggplot(ct, aes(CTUP_pct, Score)) + geom_hline(yintercept = max_A, linetype = "dotted", colour = "grey40") +
  geom_point(aes(colour = Group), size = 2.8) +
  geom_text_repel(aes(label = ID), size = 2.8, colour = "grey20", seed = 1, max.overlaps = Inf, min.segment.length = 0.2, segment.size = 0.2) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.04, vjust = 1.3, size = 3.3,
           label = paste(rtxt(c1, "All mares with CTUP"), rtxt(c2, "Raised CTUP only (> 0)"), sep = "\n")) +
  grp_scale() + scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  labs(x = "CTUP increase (%; 0 = within normal limits)", y = "Placentitis signature score\n(0 = typical N-CONT, 1 = typical P-CONT)",
       caption = "Labels: mare ID. Dotted line: highest N-CONT score. CTUP was not measured in N-CONT or P-CONT.") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom")
save_plot(p, fig("Fig4.15B_score_vs_CTUP"), 9, 6.5)

# ======================= Fig 4.16 foal outcome (study mares) =======================
col <- function(pattern) { m <- grep(pattern, colnames(w), value = TRUE); stopifnot(length(m) >= 1); m[1] }
yn <- function(v, yes) ifelse(is.na(v) | v %in% c("na", "NA", "unknown", "Unknown", "n/a", "N/A"), NA, as.integer(v %in% yes))
o <- data.frame(ID = w$ID)
o$Poor_outcome <- ifelse(w[[col("^Outcome$")]] %in% c("Yes", "No"), as.integer(w[[col("^Outcome$")]] == "No"), NA)
o$Hospitalised <- num(w[[col("known.hospitalisation|known hospitalisation")]])
o$Foal_antibiotics_28d <- yn(w[[col("^Foal.Atbx|^Foal Atbx")]], "Yes")
o$Low_IgG <- ifelse(is.na(num(w[[col("^IgG.\\(1=low")]])), NA, as.integer(num(w[[col("^IgG.\\(1=low")]]) < 3))
fq <- w[[col("^Foaling.quality|^Foaling quality")]]
o$Abnormal_foaling <- ifelse(is.na(fq), NA, as.integer(fq != "Straightforward"))
o$Placental_abnormality <- yn(w[[col("^Placental.abnormalities|^Placental abnormalities")]], "Abnormal")
BIN <- c(Poor_outcome = "Poor foal outcome (dead, stillborn or unhealthy)", Hospitalised = "Foal hospitalised",
         Foal_antibiotics_28d = "Foal received antibiotics < 28 d", Low_IgG = "IgG not high (< 800)",
         Abnormal_foaling = "Assisted delivery, dystocia or red bag", Placental_abnormality = "Gross placental abnormality")
fo <- merge(sc[sc$Letter %in% STUDY, c("ID", "Group", "Score")], o, by = "ID")
auc <- function(s, y) { r <- rank(s); n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
res <- do.call(rbind, lapply(names(BIN), function(v) {
  ok <- !is.na(fo[[v]]); s <- fo$Score[ok]; y <- fo[[v]][ok]; n1 <- sum(y == 1); n0 <- sum(y == 0)
  set.seed(123); bt <- replicate(B, { i1 <- sample(which(y == 1), n1, TRUE); i0 <- sample(which(y == 0), n0, TRUE); auc(s[c(i1, i0)], y[c(i1, i0)]) })
  data.frame(outcome = BIN[[v]], n = length(y), affected = n1, AUC = auc(s, y), lo = quantile(bt, 0.025)[[1]], hi = quantile(bt, 0.975)[[1]],
             p = wilcox.test(s[y == 1], s[y == 0], exact = FALSE)$p.value, affected_IDs = paste(sort(as.integer(fo$ID[ok][y == 1])), collapse = ", "))
}))
res$padj_BH <- p.adjust(res$p, "BH"); stats$foal <- res
lf <- do.call(rbind, lapply(names(BIN), function(v) { ok <- !is.na(fo[[v]])
  data.frame(ID = fo$ID[ok], Group = fo$Group[ok], Score = fo$Score[ok], status = ifelse(fo[[v]][ok] == 1, "Yes", "No"), outcome = BIN[[v]]) }))
lf$outcome <- factor(lf$outcome, levels = BIN); lf$status <- factor(lf$status, levels = c("No", "Yes"))
set.seed(1); lf$xj <- as.numeric(lf$status) + runif(nrow(lf), -0.18, 0.18)
lab <- res; lab$outcome <- factor(lab$outcome, levels = BIN)
lab$text <- sprintf("AUC %.2f (95%% CI %.2f to %.2f)\nWilcoxon p = %s, padj = %s %s\nyes: n = %d of %d", lab$AUC, lab$lo, lab$hi,
                    formatC(lab$p, digits = 2, format = "g"), formatC(lab$padj_BH, digits = 2, format = "g"), stars(lab$padj_BH),
                    lab$affected, lab$n)
p <- ggplot(lf, aes(status, Score)) + geom_hline(yintercept = max_A, linetype = "dotted", colour = "grey40") +
  geom_boxplot(outlier.shape = NA, width = 0.5, colour = "grey50") + geom_point(aes(xj, colour = Group), size = 2.2) +
  geom_text_repel(aes(xj, label = ID), size = 2.2, colour = "grey20", seed = 1, max.overlaps = Inf, min.segment.length = 0.2, segment.size = 0.2, box.padding = 0.12) +
  geom_text(data = lab, aes(x = 0.45, y = Inf, label = text), hjust = 0, vjust = 1.2, size = 3) +
  facet_wrap(~ outcome, ncol = 3) + grp_scale() + scale_y_continuous(expand = expansion(mult = c(0.05, 0.42))) +
  labs(x = NULL, y = "Placentitis signature score\n(0 = typical N-CONT, 1 = typical P-CONT)",
       title = "Signature score and foal outcome (study mares: N-CONT, UPA, UD, VD)",
       caption = paste0("Labels: mare ID. Dotted line: highest N-CONT score. AUC 0.5 = no separation; 1 = affected foals always have higher scores.\n",
                        sprintf("Wilcoxon rank-sum, Yes vs No; padj: BH across the six outcomes (%s).", star_key(stars(res$padj_BH))))) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
save_plot(p, fig("Fig4.16_score_vs_foal_outcome"), 13, 9)

# ======================= Figs 4.17-4.18 cell types =======================
cp <- openxlsx::read.xlsx("results/cell_types_min10/cell_types.xlsx", "Panels")
cs <- openxlsx::read.xlsx("results/cell_types_min10/cell_types.xlsx", "Scores_per_mare", check.names = FALSE, sep.names = " ")
cs$ID <- as.character(cs$ID)
keep_ct <- cp$cell_type[cp$coherent %in% TRUE]
lc <- do.call(rbind, lapply(keep_ct, function(k) data.frame(ID = cs$ID, cell_type = k, value = cs[[k]])))
lc$Group <- sc$Group[match(lc$ID, sc$ID)]; lc <- lc[!is.na(lc$Group), ]
lc$cell_type <- factor(lc$cell_type, levels = keep_ct)
set.seed(1); lc$xj <- as.numeric(lc$Group) + runif(nrow(lc), -0.18, 0.18)
sig17 <- group_tests(lc, "cell_type", "value"); stats$cell_type_tests <- sig17[, c("cell_type", "Group", "n", "p", "padj", "label")]
p <- ggplot(lc, aes(Group, value)) + geom_hline(yintercept = 0, colour = "grey60") +
  geom_boxplot(outlier.shape = NA, width = 0.6, colour = "grey50") + geom_point(aes(xj, colour = Group), size = 1.8) +
  geom_text_repel(aes(xj, label = ID), size = 2.1, colour = "grey20", seed = 1, max.overlaps = Inf, min.segment.length = 0.2, segment.size = 0.2) +
  geom_text(data = sig17, aes(Group, y, label = label), size = 3.4, colour = "black", vjust = 0) +
  facet_wrap(~ cell_type, scales = "free_y", ncol = 3) + grp_scale(guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  labs(x = NULL, y = "Cell-type marker score (z vs N-CONT)", title = "Cell-type marker scores by group",
       caption = paste0("0 = average N-CONT. Compare mares within a panel, not panels with each other. Labels: mare ID.\n", sig_caption(sig17$label))) +
  theme_bw(base_size = 11)
save_plot(p, fig("Fig4.17_cell_type_scores"), 13, 10)
nd <- data.frame(ID = cs$ID, neut = cs$Neutrophils)
nd$Group <- sc$Group[match(nd$ID, sc$ID)]; nd$histo <- num(w$C_neutrophil[match(nd$ID, w$ID)])
nd <- nd[!is.na(nd$Group) & !is.na(nd$histo), ]; nd$pos <- nd$Group == "P-CONT"
n1 <- rho_ci(nd$neut[!nd$pos], nd$histo[!nd$pos]); n2 <- rho_ci(nd$neut, nd$histo)
stats$neutrophil <- rbind(cbind(set = "Study mares", n1), cbind(set = "With P-CONT", n2))
set.seed(1); nd$xj <- nd$histo + runif(nrow(nd), -0.12, 0.12)
p <- ggplot(nd, aes(xj, neut)) + geom_point(aes(colour = Group, shape = pos), size = 2.8) +
  geom_text_repel(aes(label = ID), size = 2.5, colour = "grey20", seed = 1, max.overlaps = Inf, min.segment.length = 0.2, segment.size = 0.2) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 2), labels = c("Study mare", "P-CONT"), name = NULL) + grp_scale() +
  annotate("text", x = -Inf, y = Inf, hjust = -0.04, vjust = 1.3, size = 3.3, label = paste(rtxt(n1, "Study mares"), rtxt(n2, "With P-CONT"), sep = "\n")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
  labs(x = "Cervical neutrophil score (histology, 0–4)", y = "Neutrophil marker score (z vs N-CONT)",
       title = "Expression-based neutrophil score vs histology", caption = "Labels: mare ID.") +
  theme_bw(base_size = 11) + theme(legend.position = "right")
save_plot(p, fig("Fig4.18_neutrophil_score_vs_histology"), 10, 6.5)

# ======================= Fig 4.19 natural vs induced fold changes =======================
nv <- "../261113_results/18_Natural_vs_induced_reprocessed/natural_vs_induced_reprocessed.xlsx"
both <- openxlsx::read.xlsx(nv, "Genes_both"); stopifnot(nrow(both) == 18834)
xx <- both$log2FoldChange_natural; yy <- both$log2FoldChange_induced
de_n <- both$padj_natural <= PADJ & abs(xx) >= 1; de_i <- both$padj_induced <= PADJ & abs(yy) >= 1
both$cls <- factor(ifelse(de_n & de_i, ifelse(sign(xx) == sign(yy), "DE in both, same direction", "DE in both, opposite"),
                   ifelse(de_n, "Natural only", ifelse(de_i, "Induced only", "Neither"))),
                   levels = c("Neither", "Natural only", "Induced only", "DE in both, same direction", "DE in both, opposite"))
# Viridis (4 colours, end = 0.85): colours differ in lightness as well as hue, so they stay distinct
# for colour-blind readers and in greyscale. Opposite = darkest, so the 10 Table 4.14 genes stand out.
VIR <- viridisLite::viridis(4, end = 0.85)
CL <- c(Neither = "grey90", `Natural only` = VIR[2], `Induced only` = VIR[4],
        `DE in both, same direction` = VIR[3], `DE in both, opposite` = VIR[1])
opp <- both[which(both$padj_natural <= PADJ & both$padj_induced <= PADJ & abs(xx) >= 2 & abs(yy) >= 2 & sign(xx) != sign(yy)), ]
stopifnot(nrow(opp) == 10)
opp$label <- ifelse(opp$gene == "LOC111768185", "LOC111768185 (IL1B-like)", opp$gene)
same <- both[(de_n | de_i) & sign(xx) == sign(yy) & !grepl("^LOC", both$gene), ]
same$dist <- sqrt(same$log2FoldChange_natural^2 + same$log2FoldChange_induced^2)
same <- do.call(rbind, lapply(split(same, same$log2FoldChange_natural > 0), function(d) head(d[order(-d$dist), ], 10)))
same$label <- same$gene
lab <- rbind(opp[, c("gene", "log2FoldChange_natural", "log2FoldChange_induced", "label")],
             same[, c("gene", "log2FoldChange_natural", "log2FoldChange_induced", "label")])
eith <- de_n | de_i
p <- ggplot(both[order(both$cls), ], aes(log2FoldChange_natural, log2FoldChange_induced, colour = cls)) +
  geom_hline(yintercept = 0, colour = "grey50") + geom_vline(xintercept = 0, colour = "grey50") +
  geom_hline(yintercept = c(-1, 1), colour = "grey60", linetype = "dotted", linewidth = 0.4) +
  geom_vline(xintercept = c(-1, 1), colour = "grey60", linetype = "dotted", linewidth = 0.4) +
  geom_point(size = 0.7, alpha = 0.75) +
  geom_point(data = lab, shape = 21, size = 1.6, colour = "black", fill = NA, stroke = 0.4) +
  geom_text_repel(data = lab, aes(label = label), size = 2.6, colour = "black", max.overlaps = Inf, seed = 1, min.segment.length = 0,
                  segment.colour = "grey40", segment.size = 0.25, box.padding = 0.35, fontface = "italic") +
  scale_colour_manual(values = CL, name = "padj ≤ 0.05 and |log2FC| ≥ 1") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.4, size = 3.5,
           label = sprintf("All %s genes: Spearman ρ %.2f\nDE in either study (n = %s): ρ %.2f", format(nrow(both), big.mark = ","),
                           rho(xx, yy), format(sum(eith), big.mark = ","), rho(xx[eith], yy[eith]))) +
  labs(x = "log2 fold change, natural placentitis (P-CONT vs N-CONT)",
       y = "log2 fold change, induced placentitis\n(El-Sheikh Ali et al., 2021, reprocessed)",
       caption = paste0("Dotted lines: the 2-fold cut-off used for the colours. Labelled: the 10 genes DE in opposite directions at 4-fold (Table 4.14),\n",
                        "and the 10 named genes furthest from the origin in each same-direction quadrant.")) +
  theme_bw(base_size = 11) + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)))
save_plot(p, fig("Fig4.19_foldchange_natural_vs_induced"), 11, 8)

# ======================= Fig 4.20 Hallmark NES, both studies =======================
hb <- openxlsx::read.xlsx(nv, "Hallmark_both")
hb$agreement <- factor(hb$agreement, levels = c("Neither", "Natural only", "Induced only", "Both, same direction", "Both, opposite"))
hb$label <- gsub("_", " ", tolower(hb$pathway))
CL2 <- setNames(CL, levels(hb$agreement))   # same grey as Fig 4.19
p <- ggplot(hb, aes(NES_natural, NES_induced, colour = agreement)) +
  geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") + geom_abline(linetype = "dotted", colour = "grey60") +
  geom_point(size = 2.6) +
  geom_text_repel(data = hb[hb$agreement != "Neither", ], aes(label = label), size = 2.6, colour = "grey20", max.overlaps = Inf, seed = 1, min.segment.length = 0.2) +
  scale_colour_manual(values = CL2, name = "GSEA padj ≤ 0.05", drop = TRUE) +
  labs(x = "Normalised enrichment score, natural placentitis (P-CONT vs N-CONT)",
       y = "Normalised enrichment score, induced placentitis\n(El-Sheikh Ali et al., 2021, reprocessed)",
       caption = "Labels: Hallmark pathways significant in at least one study. Dotted line: equal NES.") +
  theme_bw(base_size = 11)
save_plot(p, fig("Fig4.20_hallmark_NES_natural_vs_induced"), 10, 8)

# ---- Numbers for the captions ----
fmt <- function(d) { for (k in names(d)) if (is.numeric(d[[k]])) d[[k]] <- signif(d[[k]], 3); d }
openxlsx::write.xlsx(c(lapply(stats, fmt), list(Mares_used = sc[, c("ID", "Group", "Score", "C_Inflammation", "CTUP_pct")])),
                     fig("thesis_figure_statistics.xlsx"))
for (k in names(stats)) { cat("\n==", k, "\n"); print(fmt(stats[[k]]), row.names = FALSE) }
writeLines(capture.output(sessionInfo()), fig("sessionInfo.txt"))
message("Done.")
