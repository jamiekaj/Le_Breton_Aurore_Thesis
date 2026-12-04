# Gestational age and labour in healthy chorioallantois, reprocessed from raw reads like our samples
# (Aurore's request, 20 November 2026; follows the published-table flag check in 19_gestation_flag.R).
#   GSE108279: 45 d, 4, 6, 10 months (n = 4 each; stage not recorded in GEO, checked here)
#   GSE188621: 330 d not in labour vs term labour postpartum (n = 4 each)
# Same genome and counting as ours, so every gene can be compared. Reference contrasts:
#   R1 10 vs 4 months, R2 10 vs 6 months (same study), R3 term labour vs 330 d not in labour (same
#   study), R4 330 d vs 10 months (across studies: gestation and batch cannot be separated).
# Then: does our placentitis comparison look like a younger placenta (direction tests, a per-mare
# gestation score, incl. one built only from gestation genes that placentitis does not change)?
# Usage: Rscript 20_gestation_reference.R REF_DIR MAIN_RDS IND_RDS COMB_DDS UNIQUE_XLSX LOUX_S2 META THREADS OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 9)
ref_dir <- args[1]; main_rds <- args[2]; ind_rds <- args[3]; comb_rds <- args[4]; uniq_xlsx <- args[5]
s2_xlsx <- args[6]; meta <- args[7]; threads <- as.integer(args[8]); outdir <- args[9]
source("scripts/common.R")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
REF_LFC <- 1          # reference DEGs: padj <= 0.05 and |log2FC| >= 1
de <- function(p, l, cut) !is.na(p) & p <= PADJ & abs(l) >= cut
bp <- if (threads > 1) MulticoreParam(threads) else SerialParam()

# ---- Reference counts ----
smp <- read.delim(file.path(ref_dir, "meta/samples.tsv"), colClasses = "character")
fc <- file.path(ref_dir, "counts", paste0(smp$run, ".featurecounts"))
stopifnot(all(file.exists(fc)))
rc <- do.call(cbind, lapply(fc, function(f) { d <- read.delim(f, comment.char = "#", check.names = FALSE); setNames(d[[7]], d$Geneid) }))
colnames(rc) <- smp$run; storage.mode(rc) <- "integer"
dep <- data.frame(run = smp$run, sample = smp$sample, dataset = smp$dataset, stage = smp$stage, reads_counted = colSums(rc))
print(dep)

# ---- 1. Check the GSE108279 stages (not recorded in GEO; assumed from series order) ----
g1 <- smp$dataset == "GSE108279"
v1 <- assay(vst(DESeqDataSetFromMatrix(rc[, g1], data.frame(row.names = smp$run[g1], x = factor(rep(1, sum(g1)))), ~ 1), blind = TRUE))
pc <- prcomp(t(v1[order(-apply(v1, 1, var))[1:500], ]))
hc <- cutree(hclust(dist(pc$x[, 1:4])), k = 4)
# Loux et al. 2019 S2: relative mean expression at 4, 6, 10 months for their gestation genes
s2 <- openxlsx::read.xlsx(s2_xlsx, sheet = "Cluster IDs", startRow = 2, cols = 1:8)
names(s2) <- c("ensembl", "symbol", "m4", "m6", "m10", "m11", "cluster", "distance")
s2 <- s2[!is.na(s2$symbol) & s2$symbol %in% rownames(v1) & !duplicated(s2$symbol), ]
pat <- log2(as.matrix(s2[, c("m4", "m6", "m10")]) + 0.01); rownames(pat) <- s2$symbol
pat <- pat - rowMeans(pat)
not45 <- smp$stage[g1] != "45d"
x <- v1[rownames(pat), not45]; x <- x - rowMeans(x)
cors <- cor(x, pat, method = "spearman")
pred <- c("4m", "6m", "10m")[apply(cors, 1, which.max)]
stage_check <- data.frame(run = smp$run[g1], sample = smp$sample[g1], assumed_stage = smp$stage[g1], PCA_cluster = hc,
                          predicted_from_Loux_patterns = NA_character_, rho_4m = NA, rho_6m = NA, rho_10m = NA)
stage_check$predicted_from_Loux_patterns[not45] <- pred
stage_check[not45, c("rho_4m", "rho_6m", "rho_10m")] <- round(cors, 3)
print(stage_check)
clust_ok <- all(tapply(stage_check$PCA_cluster, stage_check$assumed_stage, function(v) length(unique(v)) == 1)) && length(unique(hc)) == 4
pred_ok <- all(stage_check$predicted_from_Loux_patterns[not45] == stage_check$assumed_stage[not45])
message(sprintf("Stage check: PCA clusters match assumed groups: %s; Loux patterns agree: %s", clust_ok, pred_ok))
n_agree <- sum(stage_check$predicted_from_Loux_patterns[not45] == stage_check$assumed_stage[not45])
best_rho <- apply(cors, 1, max)
weak <- stage_check$run[not45][best_rho < 0.2]
stage_check$weak_match <- stage_check$run %in% weak
message(sprintf("Loux pattern agrees for %d of %d samples; weak matches (best rho < 0.2): %s", n_agree, sum(not45), paste(weak, collapse = ", ")))
# Keep the assumed labels when every disagreement is a weak match (no clear evidence of a mislabel)
mism <- stage_check$run[not45][stage_check$predicted_from_Loux_patterns[not45] != stage_check$assumed_stage[not45]]
if (!pred_ok && all(mism %in% weak)) {
  message("Keeping the assumed stages: the only disagreements are weak matches")
} else if (!pred_ok) {
  if (all(table(pred) == 4)) {
    message("Relabelling the 4-10 month samples from the Loux patterns (clean 4/4/4 split)")
    smp$stage[g1][not45] <- pred
  } else stop("Stage assignment unclear; inspect stage_check before continuing")
}
smp$stage_used <- smp$stage

# ---- 2. Reference contrasts ----
keep_min <- function(m, n) rowSums(m >= 10) >= n
fit_ref <- function(cols, grp, levels) {
  m <- rc[, cols]; m <- m[keep_min(m, 4), ]
  d <- DESeqDataSetFromMatrix(m, data.frame(row.names = cols, g = factor(grp, levels = levels)), ~ g)
  DESeq(d, quiet = TRUE, parallel = threads > 1, BPPARAM = bp)
}
a <- smp$dataset == "GSE108279" & smp$stage != "45d"
d1 <- fit_ref(smp$run[a], smp$stage[a], c("4m", "6m", "10m"))
b <- smp$dataset == "GSE188621"
d3 <- fit_ref(smp$run[b], smp$stage[b], c("330d_not_in_labour", "term_labour_postpartum"))
cc <- (smp$dataset == "GSE108279" & smp$stage == "10m") | smp$stage == "330d_not_in_labour"
d4 <- fit_ref(smp$run[cc], smp$stage[cc], c("10m", "330d_not_in_labour"))
tidy <- function(r, tag) { r <- as.data.frame(r); data.frame(gene = rownames(r), lfc = r$log2FoldChange, padj = r$padj, row.names = NULL) |> setNames(c("gene", paste0(tag, "_log2FC"), paste0(tag, "_padj"))) }
REF <- list(
  R1 = list(name = "R1: 10 vs 4 months (GSE108279)", res = tidy(results(d1, contrast = c("g", "10m", "4m")), "R1"), younger = -1),
  R2 = list(name = "R2: 10 vs 6 months (GSE108279)", res = tidy(results(d1, contrast = c("g", "10m", "6m")), "R2"), younger = -1),
  R3 = list(name = "R3: term labour (postpartum) vs 330 d not in labour (GSE188621)", res = tidy(results(d3, contrast = c("g", "term_labour_postpartum", "330d_not_in_labour")), "R3"), younger = -1),
  R4 = list(name = "R4: 330 d vs 10 months (across studies; batch-confounded)", res = tidy(results(d4, contrast = c("g", "330d_not_in_labour", "10m")), "R4"), younger = -1))
ref_n <- do.call(rbind, lapply(REF, function(r) { l <- r$res[[2]]; p <- r$res[[3]]
  data.frame(Contrast = r$name, Genes_tested = nrow(r$res), Up = sum(de(p, l, REF_LFC) & l > 0), Down = sum(de(p, l, REF_LFC) & l < 0)) }))
print(ref_n)

# ---- 3. Our comparisons ----
x_main <- readRDS(main_rds); ou <- x_main$res$G_vs_A; ou <- ou[!duplicated(ou$gene) & !is.na(ou$padj), ]
ind <- readRDS(ind_rds); th <- ind$res; th <- th[!duplicated(th$gene) & !is.na(th$padj), ]
dds_c <- readRDS(comb_rds)
ctrl <- as.data.frame(results(dds_c, name = "study_Natural_vs_Induced", alpha = PADJ)); ctrl$gene <- rownames(ctrl)
un <- openxlsx::read.xlsx(uniq_xlsx, sheet = "Natural_only_genes")
g <- data.frame(gene = ou$gene, nat = ou$log2FoldChange, nat_padj = ou$padj)
g <- merge(g, data.frame(gene = th$gene, ind = th$log2FoldChange, ind_padj = th$padj), by = "gene", all.x = TRUE)
g <- merge(g, data.frame(gene = ctrl$gene, ctl = ctrl$log2FoldChange, ctl_padj = ctrl$padj), by = "gene", all.x = TRUE)
g <- merge(g, un[, c("gene", "step_reached")], by = "gene", all.x = TRUE); g$step_reached[is.na(g$step_reached)] <- 0
for (r in REF) g <- merge(g, r$res, by = "gene", all.x = TRUE)
g$nat_DEG <- de(g$nat_padj, g$nat, LFC); g$ind_DEG <- de(g$ind_padj, g$ind, LFC)
g$controls_differ <- de(g$ctl_padj, g$ctl, 1)
g$placentitis_any <- de(g$nat_padj, g$nat, 1) | de(g$ind_padj, g$ind, 1)   # changed by placentitis in either study (>= 2-fold)

# Direction tests: for each reference contrast, over its DEGs
cmp <- list(
  list(name = "Natural placentitis vs controls", col = "nat", sel = rep(TRUE, nrow(g)), expect = -1, why = "aborted (younger) vs term: expect opposite sign to the gestation change"),
  list(name = "Induced placentitis vs controls", col = "ind", sel = !is.na(g$ind), expect = -1, why = "both ~290 days: no age gap; any agreement reflects disease"),
  list(name = "Natural vs induced controls", col = "ctl", sel = !is.na(g$ctl), expect = 1, why = "term vs ~290 days: expect same sign as the gestation change"))
dtests <- do.call(rbind, lapply(names(REF), function(k) do.call(rbind, lapply(cmp, function(cm) {
  rl <- g[[paste0(k, "_log2FC")]]; rp <- g[[paste0(k, "_padj")]]; y <- g[[cm$col]]
  ok <- cm$sel & de(rp, rl, REF_LFC) & !is.na(y)
  okc <- ok & !g$placentitis_any
  ag <- sign(y) == cm$expect * sign(rl)
  f <- function(o) if (sum(o) >= 5) c(round(cor(y[o], rl[o], method = "spearman"), 3), round(100 * mean(ag[o]), 1), signif(binom.test(sum(ag[o]), sum(o))$p.value, 3)) else c(NA, NA, NA)
  r_all <- f(ok); r_cln <- f(okc)
  data.frame(Reference = REF[[k]]$name, Our_comparison = cm$name, Expectation = cm$why, Reference_DEGs = sum(ok),
             rho = r_all[1], Pct_expected_direction = r_all[2], Binomial_p = r_all[3],
             Reference_DEGs_not_changed_by_placentitis = sum(okc), rho_clean = r_cln[1], Pct_expected_clean = r_cln[2], Binomial_p_clean = r_cln[3])
}))))
print(dtests[, c(1, 2, 4:11)])

# ---- 4. Per-mare gestation score ----
# Score = mean centred vst of the reference's up genes minus that of its down genes, centred on each
# study's controls (0 = average control of that study). Positive = "older / later" than its controls.
vst_our <- assay(vst(x_main$dds, blind = TRUE)); vst_ind <- assay(vst(ind$dds, blind = TRUE))
cd_our <- as.data.frame(colData(x_main$dds))
grp_col <- intersect(c("Letter", "group", "COMPARISON"), names(cd_our))[1]
our_grp <- as.character(cd_our[[grp_col]]); our_id <- colnames(vst_our)
ind_grp <- as.character(colData(ind$dds)[[intersect(c("group", "g", "condition"), names(colData(ind$dds)))[1]]])
vst_ref <- assay(vst(DESeqDataSetFromMatrix(rc[keep_min(rc, 4), ], data.frame(row.names = smp$run, x = factor(rep(1, nrow(smp)))), ~ 1), blind = TRUE))
score_fun <- function(v, ctrl_cols, up, dn) {
  up <- intersect(up, rownames(v)); dn <- intersect(dn, rownames(v))
  z <- v[c(up, dn), , drop = FALSE] - rowMeans(v[c(up, dn), ctrl_cols, drop = FALSE])
  colMeans(z[up, , drop = FALSE]) - colMeans(z[dn, , drop = FALSE])
}
gene_sets <- list()
for (k in c("R1", "R4", "R3")) {
  rl <- g[[paste0(k, "_log2FC")]]; rp <- g[[paste0(k, "_padj")]]; sig <- de(rp, rl, REF_LFC) & !is.na(g$ind)
  gene_sets[[paste0(k, "_all")]] <- list(up = g$gene[sig & rl > 0], dn = g$gene[sig & rl < 0])
  gene_sets[[paste0(k, "_clean")]] <- list(up = g$gene[sig & rl > 0 & !g$placentitis_any], dn = g$gene[sig & rl < 0 & !g$placentitis_any])
}
sc <- do.call(rbind, lapply(names(gene_sets), function(nm) {
  s <- gene_sets[[nm]]
  rbind(data.frame(set = nm, study = "This study", id = our_id, group = our_grp, score = score_fun(vst_our, our_id[our_grp == "A"], s$up, s$dn)),
        data.frame(set = nm, study = "Induced (El-Sheikh Ali 2021)", id = colnames(vst_ind), group = ind_grp, score = score_fun(vst_ind, colnames(vst_ind)[ind_grp == "Control"], s$up, s$dn)),
        data.frame(set = nm, study = "Reference", id = smp$sample, group = smp$stage_used,
                   score = score_fun(vst_ref, smp$run[smp$stage_used %in% c("4m", "330d_not_in_labour")], s$up, s$dn)))
}))
sc$n_up <- vapply(sc$set, function(s) length(gene_sets[[s]]$up), 1L); sc$n_down <- vapply(sc$set, function(s) length(gene_sets[[s]]$dn), 1L)
sc_test <- do.call(rbind, lapply(names(gene_sets), function(nm) {
  a <- sc[sc$set == nm & sc$study == "This study", ]; i <- sc[sc$set == nm & sc$study != "This study" & sc$study != "Reference", ]
  w1 <- wilcox.test(a$score[a$group == "G"], a$score[a$group == "A"], exact = FALSE)
  w2 <- wilcox.test(i$score[i$group == "Placentitis"], i$score[i$group == "Control"], exact = FALSE)
  data.frame(Gene_set = nm, Genes_up = length(gene_sets[[nm]]$up), Genes_down = length(gene_sets[[nm]]$dn),
             Natural_pos_ctrl_median = round(median(a$score[a$group == "G"]), 3), Natural_neg_ctrl_median = round(median(a$score[a$group == "A"]), 3),
             Natural_Wilcoxon_p = signif(w1$p.value, 3),
             Induced_placentitis_median = round(median(i$score[i$group == "Placentitis"]), 3), Induced_control_median = round(median(i$score[i$group == "Control"]), 3),
             Induced_Wilcoxon_p = signif(w2$p.value, 3))
}))
print(sc_test)

# ---- 5. Gene flags (natural-only genes, all genes now comparable) ----
younger <- function(k) { rl <- g[[paste0(k, "_log2FC")]]; rp <- g[[paste0(k, "_padj")]]; de(rp, rl, REF_LFC) & sign(g$nat) == -sign(rl) }
g$flag_R1_younger <- younger("R1"); g$flag_R4_younger <- younger("R4"); g$flag_R3_labour <- de(g$R3_padj, g$R3_log2FC, REF_LFC)
g$possible_gestation_effect <- g$flag_R1_younger | g$flag_R4_younger
cnt <- function(nm, s) data.frame(Gene_set = nm, Genes = sum(s), Testable_in_reference = sum(s & !is.na(g$R1_log2FC)),
  Younger_R1 = sum(s & g$flag_R1_younger), Younger_R4 = sum(s & g$flag_R4_younger), Either = sum(s & g$possible_gestation_effect),
  Labour_gene_R3 = sum(s & g$flag_R3_labour), Remaining_without_gestation_flag = sum(s & !g$possible_gestation_effect))
flags <- rbind(cnt("Natural DEGs", g$nat_DEG), cnt("Natural only (step 1)", g$step_reached >= 1), cnt("Steps 1-4", g$step_reached >= 4),
               cnt("All 5 steps", g$step_reached >= 5), cnt("Steps 1-4, failed step 5", g$step_reached == 4))
ctl_expl <- data.frame(Item = c("Genes where the two control groups differ (step 5 definition)",
                                "  also DE late in gestation, same direction (R1 or R4)", "  also DE with term labour, same direction (R3)", "  either"),
  Genes = c(sum(g$controls_differ),
            sum(g$controls_differ & ((de(g$R1_padj, g$R1_log2FC, REF_LFC) & sign(g$ctl) == sign(g$R1_log2FC)) | (de(g$R4_padj, g$R4_log2FC, REF_LFC) & sign(g$ctl) == sign(g$R4_log2FC))), na.rm = TRUE),
            sum(g$controls_differ & de(g$R3_padj, g$R3_log2FC, REF_LFC) & sign(g$ctl) == sign(g$R3_log2FC), na.rm = TRUE),
            sum(g$controls_differ & (((de(g$R1_padj, g$R1_log2FC, REF_LFC) & sign(g$ctl) == sign(g$R1_log2FC)) | (de(g$R4_padj, g$R4_log2FC, REF_LFC) & sign(g$ctl) == sign(g$R4_log2FC))) |
                                     (de(g$R3_padj, g$R3_log2FC, REF_LFC) & sign(g$ctl) == sign(g$R3_log2FC))), na.rm = TRUE)))
print(flags); print(ctl_expl)

# ---- Figures ----
lab_set <- c(R1_all = "Gestation genes 4 to 10 months (all)", R1_clean = "Gestation genes 4 to 10 months,\nnot changed by placentitis",
             R4_all = "Gestation genes 10 months to 330 d (all)", R4_clean = "Gestation genes 10 months to 330 d,\nnot changed by placentitis",
             R3_all = "Term labour genes (all)", R3_clean = "Term labour genes,\nnot changed by placentitis")
grp_lab <- c(A = "Neg. ctrl. (A)", C = "UPA +ABX (C)", E = "UD +ABX (E)", F = "Vulvar discharge (F)", G = "Pos. ctrl. (G)",
             Control = "Induced: control", Placentitis = "Induced: placentitis")
ps <- sc[sc$study != "Reference" & sc$set %in% c("R1_all", "R1_clean", "R4_all", "R4_clean"), ]
ps$group_lab <- factor(grp_lab[ps$group], levels = grp_lab); ps$set_lab <- factor(lab_set[ps$set], levels = lab_set)
ps$id_lab <- sub("^X", "", ps$id)
set.seed(1); ps$xj <- as.numeric(ps$group_lab) + runif(nrow(ps), -0.13, 0.13)
p1 <- ggplot(ps, aes(x = as.numeric(group_lab), y = score)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_boxplot(aes(group = group_lab), outlier.shape = NA, width = 0.55, colour = "grey55") +
  geom_point(aes(x = xj, colour = study), size = 1.8) +
  ggrepel::geom_text_repel(aes(x = xj, label = id_lab), size = 2.1, colour = "grey30", max.overlaps = 30, min.segment.length = 0.1, seed = 1) +
  scale_x_continuous(breaks = seq_along(levels(ps$group_lab)), labels = levels(ps$group_lab)) +
  scale_colour_viridis_d(end = 0.7, name = NULL) +
  facet_wrap(~ set_lab, nrow = 2, scales = "free_y") +
  labs(x = NULL, y = "Gestation score (0 = average control of the same study; higher = later gestation)",
       title = "Do the aborted placentas look younger?",
       caption = "Score from healthy chorioallantois reprocessed like ours (GSE108279, GSE188621). 'Not changed by placentitis': genes not DE (padj <= 0.05, |log2FC| >= 1)\nin either placentitis study, so the score cannot be driven by the disease itself. Labels: horse ID / mare.") +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom",
                                   plot.caption.position = "plot", plot.caption = element_text(hjust = 0))
save_plot(p1, file.path(outdir, "gestation_score_by_mare"), 13, 9)

pr <- sc[sc$study == "Reference" & sc$set %in% c("R1_all", "R4_all", "R3_all"), ]
pr$group <- factor(pr$group, levels = c("45d", "4m", "6m", "10m", "330d_not_in_labour", "term_labour_postpartum"))
pr$set_lab <- factor(lab_set[pr$set], levels = lab_set)
p2 <- ggplot(pr, aes(group, score)) + geom_point(size = 2.4, colour = viridisLite::viridis(1, begin = 0.35)) +
  facet_wrap(~ set_lab, scales = "free_y") +
  labs(x = "Reference samples (stage)", y = "Score (0 = 4 months / 330 d reference mean)",
       title = "Reference samples on each score (sanity check)", caption = "45-day and 4/6/10-month samples: GSE108279; 330 d and term labour: GSE188621 (different study and sequencing run).") +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 30, hjust = 1), plot.caption.position = "plot", plot.caption = element_text(hjust = 0))
save_plot(p2, file.path(outdir, "reference_samples_on_scores"), 11, 4.5)

pcd <- data.frame(pc$x[, 1:2], sample = smp$sample[g1], assumed = smp$stage[g1], used = smp$stage_used[g1])
p3 <- ggplot(pcd, aes(PC1, PC2, colour = factor(used, levels = c("45d", "4m", "6m", "10m")))) + geom_point(size = 3) +
  ggrepel::geom_text_repel(aes(label = sample), size = 2.8, colour = "grey30", seed = 1) +
  scale_colour_viridis_d(end = 0.85, name = "Stage") +
  labs(title = "GSE108279: do the samples group by stage?", caption = "Stage is not recorded in GEO; assumed from the series description order and checked against Loux et al. 2019 stage patterns.") +
  theme_bw(base_size = 11) + theme(plot.caption.position = "plot", plot.caption = element_text(hjust = 0))
save_plot(p3, file.path(outdir, "reference_stage_check_PCA"), 8, 6)

# ---- Workbook ----
rnd <- function(d) { for (v in names(d)) if (is.numeric(d[[v]]) && !grepl("padj|_p$|p_clean", v)) d[[v]] <- round(d[[v]], 3); d }
gout <- g[g$step_reached >= 1, ]; gout <- gout[order(-gout$step_reached, gout$nat_padj), ]
meth <- data.frame(Item = c("Reference data", "Processing", "Stage check", "Reference contrasts", "Direction tests", "Gestation score", "Gene flags", "Limitations"),
  Detail = c("GSE108279 (University of Kentucky; healthy chorioallantois at 45 d, 4, 6 and 10 months, n = 4 each, post-mortem; HiSeq 4000). GSE188621 (El-Sheikh Ali et al. 2022; chorioallantois from 4 mares at 330 d not in labour and 4 after normal term labour, collected postpartum; NovaSeq 6000).",
             "Raw reads downloaded from SRA and processed exactly like our samples: Trimmomatic 0.40, STAR 2.7.11b on TB-T2T, featureCounts 2.1.1 (-p -t exon -g gene_id). DESeq2 per contrast; genes with >= 10 reads in >= 4 samples.",
             "Stage is not recorded in the GEO entry of GSE108279; it was assumed from the order in the series description (four samples per stage) and checked by PCA clustering and by correlating each sample with the stage patterns published by Loux et al. 2019 (S2 Table). See Stage_check.",
             "R1 = 10 vs 4 months and R2 = 10 vs 6 months (same study). R3 = term labour postpartum vs 330 d not in labour (same study; labour, ~10 days of gestation and collection differ together). R4 = 330 d vs 10 months across the two studies (gestation and batch cannot be separated). Reference DEGs: padj <= 0.05 and |log2FC| >= 1.",
             "Over each reference contrast's DEGs: Spearman correlation with our log2FC and % of genes in the expected direction (binomial test vs 50%). 'Clean' = excluding genes changed by placentitis (padj <= 0.05 and |log2FC| >= 1 in natural or induced placentitis).",
             "Per sample: vst expression centred on its own study's controls (ours: negative controls; induced: its controls; reference: 4 months or 330 d), mean over the reference's up genes minus mean over its down genes. Positive = later gestation than its controls. Groups compared with Wilcoxon tests.",
             "flag_R1_younger / flag_R4_younger: reference DEG and our natural change opposite to the gestation change (as expected if the aborted placentas were younger). flag_R3_labour: DE with term labour (either direction).",
             "Gestational age at abortion is known for only one positive control. Our negative controls are term placentas expelled after labour; positive controls are aborted placentas (labour status unknown). R4 mixes gestation with batch. n = 4 per reference stage."))
openxlsx::write.xlsx(list(Reference_samples = dep, Stage_check = stage_check, Reference_contrasts = ref_n, Direction_tests = dtests,
                          Score_tests = sc_test, Scores_per_sample = rnd(sc), Gene_flags_summary = flags, Step5_explained = ctl_expl,
                          Natural_only_genes = rnd(gout), Methods = meth), file.path(outdir, "gestation_reference.xlsx"))
saveRDS(list(g = g, sc = sc, REF = REF), file.path(outdir, "gestation_reference.rds"))
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
message("Done.")
