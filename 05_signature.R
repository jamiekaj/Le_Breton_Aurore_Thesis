# Step 3: placentitis signature score per mare, its relation to cervical-pole histology and
# clinical data, gene-level histology association, and age/parity/foal-sex covariates.
# Usage: Rscript 05_signature.R COUNTS META HISTO_XLSX GENE_FILTER THREADS OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 6)
counts_path <- args[1]; meta_path <- args[2]; histo_path <- args[3]
gene_filter <- args[4]; threads <- as.integer(args[5]); outdir <- args[6]
source("scripts/common.R")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
MIN_BASEMEAN <- 10   # signature genes must be expressed

counts_all <- read_counts(counts_path)
md <- read_metadata(meta_path)
check_groups(md, counts_all)
md <- md[md$ID %in% colnames(counts_all), ]

# ---- Worksheet variables ----
num <- function(x) suppressWarnings(as.numeric(x))
w <- as.data.frame(readxl::read_excel(histo_path, sheet = "Sheet2"))
w <- w[!is.na(w$ID), ]
w$ID <- as.character(as.integer(w$ID))
parity_cat <- function(p) {
  p <- trimws(tolower(as.character(p)))
  n <- num(p)
  ifelse(!is.na(n), ifelse(n == 0, "Nulliparous", "Multiparous"),
         ifelse(grepl("multiparous|≥|>", p), "Multiparous", NA))
}
vars <- data.frame(
  ID = w$ID,
  C_Total_lesions = num(w$C_Total_lesions),
  C_Inflammation = num(w$C_INFLAMMATION_TOTAL),
  C_Epithelial = num(w$C_Epithelial_Changes_TOTAL),
  C_Vascular = num(w$C_Vascular_lesions_TOTAL),
  PH_Total_lesions = num(w$PH_Total_lesions),
  NPH_Total_lesions = num(w$NPH_Total_lesions),
  CTUP_pct = num(w$CTUP),
  Placenta_weight = num(w$Whole_weight),
  Birth_weight = num(w$Birth_Weight),
  Placental_efficiency = num(w$Placental_efficiency),
  GA_parturition = num(w$GA_parturition),
  Age = num(w$Age),
  Parity = parity_cat(w$Parity),
  Foal_sex = ifelse(w$Foal_Sex %in% c("Male", "Female"), w$Foal_Sex, NA),
  Placental_separation = ifelse(w$`Placental separation` %in% c("Yes", "No"), w$`Placental separation`, NA),
  Worksheet_group = w$Group
)
md <- merge(md, vars, by = "ID", all.x = TRUE, sort = FALSE)
rownames(md) <- md$ID
md <- md[colnames(counts_all), ]

LABELS <- c(A = "(A) Neg. ctrl.", B = "(B) UPA -ABX", C = "(C) UPA +ABX", D = "(D) UD -ABX",
            E = "(E) UD +ABX", F = "(F) Vulvar discharge", G = "(G) Pos. ctrl.",
            M56 = "Mare 56 (not a pos. ctrl. on histology)", Prophylactic = "Prophylactic")
md$Set <- ifelse(md$ID == "56", "M56", md$Letter)
md$SetLabel <- factor(LABELS[md$Set], levels = LABELS)
md$ABX <- ifelse(md$Antibiotic_treatment == 1, "Yes", "No")

A_ids <- md$ID[md$Set == "A"]
G_ids <- md$ID[md$Set == "G"]          # 55 57 59 60 (56 excluded)
stopifnot(length(A_ids) == 11, length(G_ids) == 4)

# ---- VST of all samples (unsupervised; used only to read expression levels) ----
cnt_f <- filter_genes(counts_all, counts_all, gene_filter, min_n = 4)
dds_all <- DESeqDataSetFromMatrix(cnt_f, md, design = ~ 1)
vmat <- assay(vst(dds_all, blind = TRUE))

# ---- Signature: DESeq2 on negative (A) vs positive (G) controls only ----
fit_signature <- function(ids) {
  cd <- md[ids, ]
  cd$Status <- factor(ifelse(cd$Set == "G", "G", "A"), levels = c("A", "G"))
  dds <- DESeqDataSetFromMatrix(cnt_f[, ids], cd, design = ~ Status)
  dds <- DESeq(dds, parallel = threads > 1, BPPARAM = MulticoreParam(threads), quiet = TRUE)
  r <- as.data.frame(results(dds, contrast = c("Status", "G", "A"), alpha = PADJ))
  r$gene <- rownames(r)
  ok <- !is.na(r$padj) & r$padj <= PADJ & abs(r$log2FoldChange) >= LFC & r$baseMean >= MIN_BASEMEAN
  list(res = r, up = r$gene[ok & r$log2FoldChange > 0], down = r$gene[ok & r$log2FoldChange < 0])
}

# Raw score = mean shift of up genes minus mean shift of down genes, each relative to the
# negative-control mean of that gene (VST, roughly log2 scale).
raw_score <- function(sig, ref_ids, target_ids, which = c("both", "up", "down")) {
  which <- match.arg(which)
  ref_mean <- rowMeans(vmat[, ref_ids, drop = FALSE])
  shift <- vmat[, target_ids, drop = FALSE] - ref_mean
  up <- if (length(sig$up)) colMeans(shift[sig$up, , drop = FALSE]) else 0
  down <- if (length(sig$down)) colMeans(shift[sig$down, , drop = FALSE]) else 0
  switch(which, both = up - down, up = up, down = -down)
}

message("Fitting full signature (A vs G)...")
sig_full <- fit_signature(c(A_ids, G_ids))
message(sprintf("Signature: %d up, %d down", length(sig_full$up), length(sig_full$down)))

scores <- data.frame(ID = md$ID, raw = NA_real_, raw_up = NA_real_, raw_down = NA_real_,
                     loo = md$ID %in% c(A_ids, G_ids), n_up = NA_integer_, n_down = NA_integer_)
rownames(scores) <- scores$ID
others <- setdiff(md$ID, c(A_ids, G_ids))
for (k in c("both", "up", "down")) {
  col <- c(both = "raw", up = "raw_up", down = "raw_down")[k]
  scores[others, col] <- raw_score(sig_full, A_ids, others, k)
}
scores[others, "n_up"] <- length(sig_full$up); scores[others, "n_down"] <- length(sig_full$down)

# Leave-one-out for the mares used to build the signature
loo_sigs <- list()
for (m in c(A_ids, G_ids)) {
  message("Leave-one-out: mare ", m)
  sg <- fit_signature(setdiff(c(A_ids, G_ids), m))
  loo_sigs[[m]] <- sg
  ref <- setdiff(A_ids, m)
  scores[m, "raw"] <- raw_score(sg, ref, m, "both")
  scores[m, "raw_up"] <- raw_score(sg, ref, m, "up")
  scores[m, "raw_down"] <- raw_score(sg, ref, m, "down")
  scores[m, "n_up"] <- length(sg$up); scores[m, "n_down"] <- length(sg$down)
}

# Scale: 0 = median negative control, 1 = median positive control
rescale <- function(x) { a <- median(x[A_ids]); g <- median(x[G_ids]); (x - a) / (g - a) }
for (col in c("raw", "raw_up", "raw_down")) scores[[paste0(col, "_scaled")]] <- rescale(setNames(scores[[col]], scores$ID))
scores$Score <- scores$raw_scaled
max_A <- max(scores[A_ids, "Score"])
scores$Above_all_neg_ctrl <- scores$Score > max_A
scores$Placentitis_like <- scores$Score >= 0.5

sc <- merge(md[, c("ID", "Set", "SetLabel", "Letter", "ABX", setdiff(colnames(vars), "ID"))],
            scores, by = "ID")
sc <- sc[order(-sc$Score), ]

# Stability: how often each signature gene is selected across leave-one-out fits
all_sig <- unique(c(sig_full$up, sig_full$down))
stab <- data.frame(gene = all_sig,
                   direction = ifelse(all_sig %in% sig_full$up, "Up in Pos. ctrl.", "Down in Pos. ctrl."),
                   selected_in_LOO = vapply(all_sig, function(g) sum(vapply(loo_sigs, function(s) g %in% c(s$up, s$down), logical(1))), integer(1)),
                   of_LOO = length(loo_sigs))
stab <- merge(stab, sig_full$res[, c("gene", "baseMean", "log2FoldChange", "padj")], by = "gene")
stab <- stab[order(stab$padj), ]

# ---- Figures: score by group, heatmap ----
p <- ggplot(sc, aes(SetLabel, Score)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = max_A, fill = "grey92") +
  geom_hline(yintercept = c(0, 1), linetype = "dashed", colour = "grey50") +
  geom_point(aes(colour = ABX), size = 3, position = position_jitter(width = 0.15, height = 0, seed = 1)) +
  geom_text_repel(aes(label = ID), size = 3, seed = 1, max.overlaps = Inf, show.legend = FALSE,
                  position = position_jitter(width = 0.15, height = 0, seed = 1)) +
  scale_colour_manual(values = c(No = "#F8766D", Yes = "#00BFC4"), na.value = "grey50") +
  labs(x = NULL, y = "Placentitis signature score\n(0 = median neg. ctrl., 1 = median pos. ctrl.)",
       colour = "Antibiotics",
       caption = sprintf("Grey band: at or below the highest negative control (%.2f). Pos./neg. controls scored leave-one-out.", max_A)) +
  theme_bw(base_size = 13) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top")
save_plot(p, file.path(outdir, "signature_score_by_group"), width = 12, height = 7)

top_genes <- function(v, n) { v <- v[order(sig_full$res[v, "padj"])]; head(c(v[!grepl("^LOC", v)], v[grepl("^LOC", v)]), n) }
N_HM <- 30
hg_up <- top_genes(sig_full$up, N_HM)
hg <- c(hg_up, top_genes(sig_full$down, N_HM))
# Columns in story order (controls at the ends), mares sorted by score within each group
HM_ORDER <- c("A", "B", "C", "D", "E", "F", "Prophylactic", "M56", "G")
sc_hm <- sc[order(match(sc$Set, HM_ORDER), sc$Score), ]
ord <- sc_hm$ID
gaps <- cumsum(table(factor(sc_hm$Set, levels = HM_ORDER)))
gaps <- unique(gaps[gaps > 0 & gaps < length(ord)])
hm <- vmat[hg, ord] - rowMeans(vmat[hg, A_ids])
hm[hm > 6] <- 6; hm[hm < -6] <- -6
ann <- data.frame(Group = as.character(sc_hm$SetLabel), ABX = ifelse(is.na(sc_hm$ABX), "Not recorded", sc_hm$ABX),
                  `Cervical lesions` = sc_hm$C_Total_lesions, Score = sc_hm$Score,
                  row.names = ord, check.names = FALSE)
grp_cols <- setNames(scales::hue_pal()(length(LABELS)), LABELS)
save_base(function() print(pheatmap::pheatmap(
  hm, cluster_cols = FALSE, cluster_rows = FALSE, annotation_col = ann,
  annotation_colors = list(Group = grp_cols[unique(ann$Group)],
                           ABX = c(No = "#F8766D", Yes = "#00BFC4", `Not recorded` = "grey80"),
                           `Cervical lesions` = colorRampPalette(c("white", "#7B3294"))(50),
                           Score = colorRampPalette(c("white", "black"))(50)),
  gaps_row = length(hg_up), gaps_col = gaps, angle_col = "0",
  color = colorRampPalette(c("#3B6FB6", "white", "#C0392B"))(101), breaks = seq(-6, 6, length.out = 102),
  fontsize = 9, fontsize_row = 7, fontsize_col = 7, border_color = NA,
  main = sprintf("Top %d up / %d down placentitis signature genes\n(VST expression minus negative-control mean)", N_HM, N_HM),
  silent = TRUE)), file.path(outdir, "signature_heatmap"), 13, 11)

# Data-driven version: cluster mares on ALL signature genes (Ward, Euclidean), cut into K clusters.
# Clusters are numbered by mean signature score (Cluster 1 = lowest).
K <- 4
sig_all <- c(sig_full$up, sig_full$down)
cm <- vmat[sig_all, ] - rowMeans(vmat[sig_all, A_ids])
hc <- hclust(dist(t(cm)), method = "ward.D2")
cl_raw <- cutree(hc, k = K)
ms <- tapply(scores[names(cl_raw), "Score"], cl_raw, mean)
rel <- setNames(seq_len(K), names(sort(ms)))
cl <- setNames(paste0("Cluster ", rel[as.character(cl_raw)]), names(cl_raw))
sc$Cluster <- unname(cl[sc$ID])

hm2 <- vmat[hg, hc$labels] - rowMeans(vmat[hg, A_ids])
hm2[hm2 > 6] <- 6; hm2[hm2 < -6] <- -6
sc2 <- sc[match(hc$labels, sc$ID), ]
ann2 <- data.frame(Cluster = sc2$Cluster, Group = as.character(sc2$SetLabel),
                   ABX = ifelse(is.na(sc2$ABX), "Not recorded", sc2$ABX),
                   `Cervical lesions` = sc2$C_Total_lesions, Score = sc2$Score,
                   row.names = hc$labels, check.names = FALSE)
save_base(function() print(pheatmap::pheatmap(
  hm2, cluster_cols = hc, cutree_cols = K, cluster_rows = FALSE, annotation_col = ann2,
  annotation_colors = list(Cluster = setNames(c("#D9D9D9", "#A6A6A6", "#5E5E5E", "#1A1A1A")[seq_len(K)], paste("Cluster", seq_len(K))),
                           Group = grp_cols[unique(ann2$Group)],
                           ABX = c(No = "#F8766D", Yes = "#00BFC4", `Not recorded` = "grey80"),
                           `Cervical lesions` = colorRampPalette(c("white", "#7B3294"))(50),
                           Score = colorRampPalette(c("white", "black"))(50)),
  gaps_row = length(hg_up), angle_col = "0", treeheight_col = 40,
  color = colorRampPalette(c("#3B6FB6", "white", "#C0392B"))(101), breaks = seq(-6, 6, length.out = 102),
  fontsize = 9, fontsize_row = 7, fontsize_col = 7, border_color = NA,
  main = sprintf("Mares clustered on all %d signature genes (%d clusters); top %d up / %d down genes shown",
                 length(sig_all), K, N_HM, N_HM),
  silent = TRUE)), file.path(outdir, "signature_heatmap_clustered"), 13, 11)
cluster_tab <- as.data.frame.matrix(table(sc$SetLabel, sc$Cluster))
cluster_tab <- cbind(Group = rownames(cluster_tab), cluster_tab,
                     Mares = vapply(rownames(cluster_tab), function(g) paste(sprintf("%s (%s)", sc$ID[sc$SetLabel == g], sub("Cluster ", "", sc$Cluster[sc$SetLabel == g])), collapse = ", "), ""))
cluster_tab <- rbind(cluster_tab, c(Group = "Mean score", round(tapply(sc$Score, sc$Cluster, mean), 2), Mares = ""))

# ---- Score vs histology and clinical variables ----
NUMVARS <- c("C_Total_lesions", "C_Inflammation", "C_Epithelial", "C_Vascular", "PH_Total_lesions",
             "NPH_Total_lesions", "CTUP_pct", "Placenta_weight", "Birth_weight", "Placental_efficiency",
             "GA_parturition", "Age")
CATVARS <- c("Parity", "Foal_sex", "Placental_separation", "ABX")
assoc <- function(d, set_name) {
  rows <- list()
  for (v in NUMVARS) {
    ok <- !is.na(d[[v]]) & !is.na(d$Score)
    if (sum(ok) < 6) next
    ct <- suppressWarnings(cor.test(d$Score[ok], d[[v]][ok], method = "spearman", exact = FALSE))
    rows[[v]] <- data.frame(mares = set_name, variable = v, test = "Spearman", n = sum(ok),
                            effect = round(unname(ct$estimate), 3), effect_meaning = "rho", p = ct$p.value)
  }
  for (v in CATVARS) {
    ok <- !is.na(d[[v]]) & !is.na(d$Score)
    lv <- sort(unique(d[[v]][ok]))
    if (length(lv) != 2 || min(table(d[[v]][ok])) < 3) next
    wt <- suppressWarnings(wilcox.test(d$Score[ok] ~ d[[v]][ok], exact = FALSE))
    med <- tapply(d$Score[ok], d[[v]][ok], median)
    rows[[v]] <- data.frame(mares = set_name, variable = v, test = "Wilcoxon", n = sum(ok),
                            effect = round(med[lv[2]] - med[lv[1]], 3),
                            effect_meaning = sprintf("median score %s minus %s (n=%d vs %d)", lv[2], lv[1],
                                                     sum(d[[v]][ok] == lv[2]), sum(d[[v]][ok] == lv[1])),
                            p = wt$p.value)
  }
  out <- do.call(rbind, rows)
  out$padj_BH <- p.adjust(out$p, "BH")
  out
}
has_ws <- !is.na(sc$Worksheet_group)
assoc_tab <- rbind(
  assoc(sc[has_ws, ], "All mares with worksheet data (incl. pos. ctrl.)"),
  assoc(sc[has_ws & sc$Worksheet_group != "Positive control", ], "Excluding positive controls (incl. mare 56)"),
  assoc(sc[sc$Letter %in% c("A", "C", "E", "F"), ], "Main-study groups A, C, E, F only"))
rownames(assoc_tab) <- NULL

ps <- ggplot(sc[!is.na(sc$C_Total_lesions), ], aes(C_Total_lesions, Score)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", linewidth = 0.6, se = FALSE, linetype = "dashed") +
  geom_point(aes(colour = SetLabel), size = 3) +
  geom_text_repel(aes(label = ID), size = 3, max.overlaps = Inf, seed = 1) +
  scale_colour_manual(values = grp_cols) +
  labs(x = "Cervical pole total lesion score", y = "Placentitis signature score", colour = NULL) +
  theme_bw(base_size = 13) + theme(legend.position = "right")
save_plot(ps, file.path(outdir, "score_vs_cervical_lesions"), width = 11, height = 7)

# ---- Gene-level association with cervical total lesion score ----
lesion_fit <- function(ids, label, use_rank = FALSE) {
  cd <- md[ids, ]
  cd <- cd[!is.na(cd$C_Total_lesions), ]
  # Rank version: lesion score replaced by its rank scaled to 0-1, so one extreme mare cannot dominate
  cd$Lesion <- if (use_rank) (rank(cd$C_Total_lesions) - 1) / (nrow(cd) - 1) else cd$C_Total_lesions
  dds <- DESeqDataSetFromMatrix(cnt_f[, cd$ID], cd, design = ~ Lesion)
  dds <- DESeq(dds, parallel = threads > 1, BPPARAM = MulticoreParam(threads), quiet = TRUE)
  r <- results(dds, name = "Lesion", alpha = PADJ)
  df <- data.frame(gene = rownames(r), as.data.frame(r), row.names = NULL)
  nc <- counts(dds, normalized = TRUE)
  df$top_mare <- colnames(nc)[apply(nc, 1, which.max)]
  df$top_mare_share <- round(apply(nc, 1, function(v) if (sum(v) > 0) max(v) / sum(v) else NA), 3)
  df$Class <- ifelse(!is.na(df$padj) & df$padj <= PADJ, ifelse(df$log2FoldChange > 0, "Higher with more lesions", "Lower with more lesions"), "Not-significant")
  df$Robust <- df$Class != "Not-significant" & df$baseMean >= MIN_BASEMEAN & df$top_mare_share < 0.5
  df$Signature_gene <- ifelse(df$gene %in% sig_full$up, "Up in Pos. ctrl.", ifelse(df$gene %in% sig_full$down, "Down in Pos. ctrl.", ""))
  df <- df[order(df$padj, df$pvalue), ]
  list(df = df, n = nrow(cd), label = label)
}
ACEF <- md$ID[md$Letter %in% c("A", "C", "E", "F")]
lesion <- list(
  main_groups = lesion_fit(ACEF, "Groups A, C, E, F (main study, no pos. ctrl.)"),
  main_groups_no46 = lesion_fit(setdiff(ACEF, "46"), "Groups A, C, E, F without mare 46 (highest lesion score, 35)"),
  main_groups_rank = lesion_fit(ACEF, "Groups A, C, E, F, lesion score as rank", use_rank = TRUE),
  all_non_aborted = lesion_fit(md$ID[md$Letter %in% c("A", "B", "C", "D", "E", "F")], "Groups A-F (all non-aborted, incl. untreated B/D)"))
lesion_summary <- do.call(rbind, lapply(names(lesion), function(k) {
  d <- lesion[[k]]$df; rb <- d[d$Robust %in% TRUE, ]
  data.frame(model = k, description = lesion[[k]]$label, n_mares = lesion[[k]]$n,
             significant = sum(d$Class != "Not-significant"), robust = nrow(rb),
             robust_higher = sum(rb$log2FoldChange > 0), robust_lower = sum(rb$log2FoldChange < 0),
             robust_same_direction_as_PosCtrl = sum((rb$Signature_gene == "Up in Pos. ctrl." & rb$log2FoldChange > 0) |
                                                    (rb$Signature_gene == "Down in Pos. ctrl." & rb$log2FoldChange < 0)),
             robust_opposite_to_PosCtrl = sum((rb$Signature_gene == "Up in Pos. ctrl." & rb$log2FoldChange < 0) |
                                              (rb$Signature_gene == "Down in Pos. ctrl." & rb$log2FoldChange > 0)),
             robust_genes_where_mare46_is_top = sum(rb$top_mare == "46"))
}))

# ---- Covariates: do age, parity and foal sex change the group comparisons? ----
# Parity is not modelled: only 2 mares in groups A/C/E/F are nulliparous, too few to estimate.
cov_ids <- md$ID[md$Letter %in% c("A", "C", "E", "F") & !is.na(md$Age) & !is.na(md$Foal_sex)]
cd <- md[cov_ids, ]
cd$Letter <- factor(cd$Letter, levels = c("A", "C", "E", "F"))
cd$Parity <- factor(cd$Parity, levels = c("Nulliparous", "Multiparous"))
cd$Foal_sex <- factor(cd$Foal_sex, levels = c("Female", "Male"))
cd$Age_c <- as.numeric(scale(cd$Age, scale = FALSE))
fit_cov <- function(design) {
  dds <- DESeqDataSetFromMatrix(cnt_f[, cov_ids], cd, design = as.formula(design))
  DESeq(dds, parallel = threads > 1, BPPARAM = MulticoreParam(threads), quiet = TRUE)
}
dds_plain <- fit_cov("~ Letter")
dds_adj <- fit_cov("~ Age_c + Foal_sex + Letter")
cmp_rows <- list(); cmp_genes <- list()
for (g in c("C", "E", "F")) {
  a <- get_res(dds_plain, "Letter", g, "A"); b <- get_res(dds_adj, "Letter", g, "A")
  da <- a$gene[a$Class != "Not-significant"]; db <- b$gene[b$Class != "Not-significant"]
  cmp_rows[[g]] <- data.frame(comparison = paste(g, "vs A"), DEGs_unadjusted = length(da), DEGs_adjusted = length(db),
                              shared = length(intersect(da, db)),
                              LFC_correlation = round(cor(a$log2FoldChange, b$log2FoldChange[match(a$gene, b$gene)], use = "complete.obs"), 3))
}
cov_effects <- do.call(rbind, lapply(c("Age_c", "Foal_sex_Male_vs_Female"), function(nm) {
  r <- results(dds_adj, name = nm, alpha = PADJ)
  data.frame(covariate = nm, genes_padj05 = sum(r$padj <= PADJ, na.rm = TRUE),
             genes_padj05_baseMean10 = sum(r$padj <= PADJ & r$baseMean >= MIN_BASEMEAN, na.rm = TRUE),
             top_genes = paste(head(rownames(r)[order(r$padj)][!grepl("^LOC", rownames(r)[order(r$padj)])], 10), collapse = ", "))
}))
cov_summary <- do.call(rbind, cmp_rows)
cov_mares <- as.data.frame(table(cd$Letter, cd$Parity, cd$Foal_sex))
colnames(cov_mares) <- c("Group", "Parity", "Foal_sex", "n")

# ---- Write workbook ----
wb <- createWorkbook()
add <- function(name, x) { addWorksheet(wb, name); writeData(wb, name, x); freezePane(wb, name, firstRow = TRUE) }
add("Scores", sc[, c("ID", "SetLabel", "ABX", "Score", "Cluster", "Above_all_neg_ctrl", "Placentitis_like",
                     "raw_up_scaled", "raw_down_scaled", "raw", "loo", "n_up", "n_down",
                     setdiff(colnames(vars), c("ID", "Worksheet_group")))])
add("Score_associations", assoc_tab)
add("Clusters", cluster_tab)
add("Signature_genes", stab)
add("Lesions_genes_ACEF", lesion$main_groups$df)
add("Lesions_genes_ACEF_no46", lesion$main_groups_no46$df)
add("Lesions_genes_ACEF_rank", lesion$main_groups_rank$df)
add("Lesions_genes_AtoF", lesion$all_non_aborted$df)
add("Lesions_summary", lesion_summary)
add("Covariates_DEG_change", cov_summary)
add("Covariate_effects", cov_effects)
add("Covariate_mares", cov_mares)
add("Methods", data.frame(Item = c(
  "Signature genes", "Score", "Scaling", "Leave-one-out", "Up / down sub-scores", "Calls",
  "Clusters", "Associations", "Lesion gene models", "Robust", "Covariate models", "Parity", "Gene filter"),
  Detail = c(
  sprintf("DESeq2 on negative controls (A, n=11) vs positive controls (G, n=4, mare 56 excluded) only. Genes with padj <= %.2f, |log2FC| >= %g and baseMean >= %d: %d up, %d down.", PADJ, LFC, MIN_BASEMEAN, length(sig_full$up), length(sig_full$down)),
  "VST of all samples (blind). For each signature gene, subtract the mean of the negative controls. Raw score = mean of that shift over up genes minus mean over down genes.",
  "Score = (raw - median raw of neg. ctrl.) / (median raw of pos. ctrl. - median raw of neg. ctrl.): 0 = typical negative control, 1 = typical positive control.",
  "Each negative and positive control is scored with a signature (and negative-control reference) built without that mare, so its score is not inflated by its own data. All other mares, including mare 56, were never used to build the signature.",
  "raw_up_scaled uses only genes up in positive controls; raw_down_scaled only genes down. Both scaled as above.",
  sprintf("Above_all_neg_ctrl: score > highest negative control (%.2f). Placentitis_like: score >= 0.5.", max_A),
  sprintf("Unsupervised: hierarchical clustering (Ward.D2, Euclidean) of all mares on all %d signature genes (VST minus negative-control mean), tree cut into %d clusters, numbered by mean score (1 = lowest). Group labels are not used.", length(sig_all), K),
  "Spearman correlation (numeric) or Wilcoxon test (two-level), BH-adjusted within each set of mares.",
  "DESeq2 ~ C_Total_lesions (continuous, effect per 1 lesion point).",
  sprintf("Significant, baseMean >= %d and no single mare contributing >= 50%% of normalised counts.", MIN_BASEMEAN),
  sprintf("Groups A, C, E, F with age and foal sex recorded (n=%d). ~ Letter vs ~ Age + Foal_sex + Letter, same mares. Positive controls have none of these recorded, so G cannot be adjusted.", length(cov_ids)),
  sprintf("Nulliparous (0) vs multiparous (>= 1, or recorded as 'multiparous'/'>= 3'); 'unknown' = missing. Only %d nulliparous mares in A/C/E/F, so parity was not used as a covariate (tested against the score only).", sum(md$Parity[md$Letter %in% c("A", "C", "E", "F")] == "Nulliparous", na.rm = TRUE)),
  gene_filter)))
saveWorkbook(wb, file.path(outdir, "signature_results.xlsx"), overwrite = TRUE)

summary_lines <- c(
  sprintf("Signature: %d up, %d down genes", length(sig_full$up), length(sig_full$down)),
  sprintf("Highest negative control score: %.2f", max_A),
  sprintf("Mare 56 score: %.2f", scores["56", "Score"]),
  "Scores by group (median [min, max]):",
  capture.output(print(aggregate(Score ~ SetLabel, sc, function(x) sprintf("%.2f [%.2f, %.2f]", median(x), min(x), max(x))))),
  "Mares above all negative controls:",
  paste(sprintf("%s (%s, %.2f)", sc$ID[sc$Above_all_neg_ctrl], sc$Set[sc$Above_all_neg_ctrl], sc$Score[sc$Above_all_neg_ctrl]), collapse = "; "),
  "Associations with p < 0.1:",
  capture.output(print(assoc_tab[assoc_tab$p < 0.1, ], row.names = FALSE)),
  "Lesion gene models:", capture.output(print(lesion_summary[, -2], row.names = FALSE)),
  "Covariates:", capture.output(print(cov_summary, row.names = FALSE)), capture.output(print(cov_effects[, 1:3], row.names = FALSE)))
writeLines(summary_lines, file.path(outdir, "summary.txt"))
writeLines(summary_lines)
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
message("Done.")
