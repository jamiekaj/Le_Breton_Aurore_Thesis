# Robustness checks for the gestation / labour results (script 20) and the claims built on them.
# Each check asks whether a claim is supported by a second, independent line of evidence.
# Args: REF_RDS LOUX_S2 OPT1_XLSX OUTDIR
suppressPackageStartupMessages({ library(openxlsx) })
a <- commandArgs(TRUE); ref_rds <- a[1]; s2_xlsx <- a[2]; opt1_xlsx <- a[3]; outdir <- a[4]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
r <- readRDS(ref_rds); g <- r$g; sc <- r$sc
de <- function(p, l, cut = 1) !is.na(p) & p <= 0.05 & abs(l) >= cut
out <- list()

# 1. Do the two independent pipelines agree? Loux published FPKM pattern (10 vs 4 m) vs our reprocessed R1
s2 <- read.xlsx(s2_xlsx, sheet = "Cluster IDs", startRow = 2, cols = 1:8)
names(s2) <- c("ensembl", "symbol", "m4", "m6", "m10", "m11", "cluster", "distance")
s2 <- s2[!is.na(s2$symbol) & !duplicated(s2$symbol), ]
s2$loux_10v4 <- log2((s2$m10 + 0.01) / (s2$m4 + 0.01))
m <- merge(s2, g[, c("gene", "R1_log2FC", "R1_padj")], by.x = "symbol", by.y = "gene")
m <- m[!is.na(m$R1_log2FC), ]
big <- abs(m$loux_10v4) >= 1
out$Pipeline_agreement <- data.frame(
  Genes = c("All Loux gestation genes matched", "Loux change >= 2-fold"),
  n = c(nrow(m), sum(big)),
  rho = round(c(cor(m$loux_10v4, m$R1_log2FC, method = "spearman"), cor(m$loux_10v4[big], m$R1_log2FC[big], method = "spearman")), 3),
  Pct_same_direction = round(100 * c(mean(sign(m$loux_10v4) == sign(m$R1_log2FC)), mean(sign(m$loux_10v4[big]) == sign(m$R1_log2FC[big]))), 1))

# 2. Option 1 vs option 2 flags on the same genes
o1 <- tryCatch(read.xlsx(opt1_xlsx, sheet = "Natural_DEGs"), error = function(e) NULL)
if (!is.null(o1)) {
  o2 <- g[, c("gene", "R1_log2FC", "R1_padj", "R4_log2FC", "R4_padj", "nat")]
  o2$flag2 <- (de(o2$R1_padj, o2$R1_log2FC) & sign(o2$nat) == -sign(o2$R1_log2FC)) | (de(o2$R4_padj, o2$R4_log2FC) & sign(o2$nat) == -sign(o2$R4_log2FC))
  mm <- merge(o1[!is.na(o1$gestation_gene) & o1$gestation_gene %in% TRUE, c("gene", "possible_gestation_effect")], o2, by = "gene")
  mm <- mm[!is.na(mm$R1_padj), ]
  out$Flag_agreement <- as.data.frame.matrix(table(Option1_flag = mm$possible_gestation_effect, Option2_flag = mm$flag2))
  out$Flag_agreement <- cbind(Option1_flag = rownames(out$Flag_agreement), out$Flag_agreement)
}

# 3. Is step 5 mostly labour? Enrichment vs background, labour compared with gestation
bg <- !is.na(g$R3_padj) & !is.na(g$R1_padj) & !is.na(g$ctl)
sets <- list("All checkable genes" = bg, "Controls differ" = bg & g$controls_differ %in% TRUE,
             "Failed step 5 (passed 1-4)" = bg & g$step_reached == 4, "Passed all 5 steps" = bg & g$step_reached >= 5,
             "Steps 1-4" = bg & g$step_reached >= 4)
lab <- de(g$R3_padj, g$R3_log2FC); ges <- de(g$R1_padj, g$R1_log2FC) | de(g$R4_padj, g$R4_log2FC)
out$Step5_enrichment <- do.call(rbind, lapply(names(sets), function(k) {
  s <- sets[[k]]
  fl <- if (k == "All checkable genes") NA else fisher.test(table(s[bg], lab[bg]))$p.value
  fg <- if (k == "All checkable genes") NA else fisher.test(table(s[bg], ges[bg]))$p.value
  data.frame(Set = k, n = sum(s), Pct_labour_genes = round(100 * mean(lab[s]), 1), Fisher_p_labour = signif(fl, 3),
             Pct_gestation_genes = round(100 * mean(ges[s]), 1), Fisher_p_gestation = signif(fg, 3))
}))

# 4. Does the control difference follow labour more than gestation? Same metric on each reference
cmpref <- function(k) { rl <- g[[paste0(k, "_log2FC")]]; ok <- de(g[[paste0(k, "_padj")]], rl) & !is.na(g$ctl)
  okc <- ok & !g$placentitis_any
  data.frame(Reference = k, n = sum(ok), rho = round(cor(g$ctl[ok], rl[ok], method = "spearman"), 3),
             Pct_same_sign = round(100 * mean(sign(g$ctl[ok]) == sign(rl[ok])), 1),
             n_clean = sum(okc), rho_clean = round(cor(g$ctl[okc], rl[okc], method = "spearman"), 3)) }
out$Control_difference_by_reference <- do.call(rbind, lapply(c("R1", "R2", "R4", "R3"), cmpref))
out$Control_difference_by_reference$Reference <- c("R1 10 vs 4 m", "R2 10 vs 6 m", "R4 330 d vs 10 m (cross-study)", "R3 term labour vs 330 d")

# 5. Score tests: leave-one-mare-out and a second test (Welch t)
ours <- sc[sc$study == "This study" & sc$group %in% c("A", "G"), ]
out$Score_robustness <- do.call(rbind, lapply(unique(ours$set), function(k) {
  d <- ours[ours$set == k, ]
  pw <- function(x) wilcox.test(x$score[x$group == "G"], x$score[x$group == "A"], exact = FALSE)$p.value
  loo <- sapply(seq_len(nrow(d)), function(i) pw(d[-i, ]))
  data.frame(Score = k, n_G = sum(d$group == "G"), n_A = sum(d$group == "A"),
             Median_G_minus_A = round(median(d$score[d$group == "G"]) - median(d$score[d$group == "A"]), 3),
             Wilcoxon_p = signif(pw(d), 3), Welch_t_p = signif(t.test(score ~ group, d)$p.value, 3),
             LOO_max_p = signif(max(loo), 3), LOO_dropped_at_max = d$id[which.max(loo)],
             Pct_G_above_all_A = round(100 * mean(d$score[d$group == "G"] > max(d$score[d$group == "A"])), 0),
             Pct_G_below_all_A = round(100 * mean(d$score[d$group == "G"] < min(d$score[d$group == "A"])), 0))
}))

# 6. Named genes: the NRF2 lead, LTF/LCN2 (term vs preterm claim), labour/parturition markers, immediate-early genes
genes <- c(NRF2_lead = "HMOX1", NRF2_lead = "GCLM", NRF2_lead = "FTH1", NRF2_lead = "NQO1", NRF2_lead = "TXNRD1", NRF2_lead = "SLC7A11",
           term_vs_preterm_claim = "LTF", term_vs_preterm_claim = "LCN2",
           parturition = "PTGS2", parturition = "OXTR", parturition = "IL6", parturition = "CXCL8", parturition = "IL1B", parturition = "MMP9",
           immediate_early = "FOS", immediate_early = "EGR1", immediate_early = "JUNB", immediate_early = "ATF3", immediate_early = "NR4A1")
gg <- g[match(genes, g$gene), ]
nd <- data.frame(Category = names(genes), Gene = genes, Step_reached = gg$step_reached,
                 Natural_log2FC = round(gg$nat, 2), Natural_padj = signif(gg$nat_padj, 2),
                 Induced_log2FC = round(gg$ind, 2), Induced_padj = signif(gg$ind_padj, 2),
                 Controls_log2FC = round(gg$ctl, 2), Controls_padj = signif(gg$ctl_padj, 2),
                 R1_10v4m = round(gg$R1_log2FC, 2), R1_padj = signif(gg$R1_padj, 2),
                 R4_330dv10m = round(gg$R4_log2FC, 2), R4_padj = signif(gg$R4_padj, 2),
                 R3_labour = round(gg$R3_log2FC, 2), R3_padj = signif(gg$R3_padj, 2))
out$Named_genes <- nd

# 7. Immediate-early genes overall: how much of R3 looks like acute stress (delivery / handling) rather than labour?
ieg <- c("FOS", "FOSB", "JUN", "JUNB", "EGR1", "EGR2", "EGR3", "ATF3", "IER2", "IER3", "NR4A1", "NR4A2", "DUSP1", "KLF2", "KLF4", "ZFP36")
x <- g[g$gene %in% ieg & !is.na(g$R3_log2FC), ]
out$Immediate_early_genes <- data.frame(n = nrow(x), Up_in_labour_DE = sum(de(x$R3_padj, x$R3_log2FC) & x$R3_log2FC > 0),
  Down_in_labour_DE = sum(de(x$R3_padj, x$R3_log2FC) & x$R3_log2FC < 0), Median_R3_log2FC = round(median(x$R3_log2FC), 2),
  Up_in_control_diff = sum(de(x$ctl_padj, x$ctl) & x$ctl > 0, na.rm = TRUE))

for (k in names(out)) { cat("\n==", k, "==\n"); print(out[[k]], row.names = FALSE) }
write.xlsx(out, file.path(outdir, "robustness_checks.xlsx"), overwrite = TRUE)
cat("\nDone.\n")
