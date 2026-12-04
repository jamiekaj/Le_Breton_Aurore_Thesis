# Flag gestational age-related genes (Aurore's request, 20 November 2026), option 1: published tables.
# Loux et al. 2019 (PLoS ONE 14:e0224497): chorioallantois at 4, 6, 10, 11 months (n = 4; 3 at 10 m),
# one-way ANOVA on FPKM, BH. S1 = p/FDR for every gene; S2 = relative mean expression per stage for
# the gestation genes (max = 1), so log2(11 m / 10 m) is the late-gestation fold change.
# Our positive controls aborted (preterm) and our negative controls are term deliveries, so a pure
# gestation effect predicts natural log2FC ~ -late change. The model's groups are both ~290 days
# (no gestation gap: a check on whether the pattern is disease rather than age); natural vs induced
# controls (term vs ~290 days) predict a difference ~ +late change.
# Usage: Rscript 19_gestation_flag.R MAIN_RDS IND_RDS GENE_TSV UNIQUE_XLSX COMB_DDS LOUX_S1 LOUX_S2 ENS_ENTREZ OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 9)
main_rds <- args[1]; ind_rds <- args[2]; gene_tsv <- args[3]; uniq_xlsx <- args[4]; comb_rds <- args[5]
s1_xlsx <- args[6]; s2_xlsx <- args[7]; ens_entrez <- args[8]; outdir <- args[9]
source("scripts/common.R")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
GEST_FDR <- 0.05
PSEUDO <- 0.01   # added to the relative means before the 11 m / 10 m ratio

# ---- Our results ----
ou <- readRDS(main_rds)$res$G_vs_A; ou <- ou[!duplicated(ou$gene) & !is.na(ou$padj), ]
ind <- readRDS(ind_rds)$res; ind <- ind[!duplicated(ind$gene) & !is.na(ind$padj), ]
dds_c <- readRDS(comb_rds)
ctrl <- as.data.frame(results(dds_c, name = "study_Natural_vs_Induced", alpha = PADJ)); ctrl$gene <- rownames(ctrl)
un <- openxlsx::read.xlsx(uniq_xlsx, sheet = "Natural_only_genes")
de <- function(p, l) !is.na(p) & p <= PADJ & abs(l) >= LFC
both_genes <- intersect(ou$gene, ind$gene)

# ---- Loux et al. tables ----
s1 <- openxlsx::read.xlsx(s1_xlsx, sheet = "CA"); names(s1) <- c("ensembl", "p", "fdr", "symbol", "locus")
s1$p <- as.numeric(s1$p); s1$fdr <- as.numeric(s1$fdr)
s2 <- openxlsx::read.xlsx(s2_xlsx, sheet = "Cluster IDs", startRow = 2, cols = 1:8)
names(s2) <- c("ensembl", "symbol_s2", "m4", "m6", "m10", "m11", "cluster", "distance")
s2 <- s2[!is.na(s2$ensembl) & grepl("^ENSECAG", s2$ensembl), ]
for (v in c("m4", "m6", "m10", "m11")) s2[[v]] <- as.numeric(s2[[v]])
s2$late_change_log2 <- log2((s2$m11 + PSEUDO) / (s2$m10 + PSEUDO))
s2$mid_to_term_log2 <- log2((s2$m11 + PSEUDO) / (s2$m4 + PSEUDO))
lx <- merge(s1, s2[, c("ensembl", "m4", "m6", "m10", "m11", "cluster", "late_change_log2", "mid_to_term_log2")], by = "ensembl", all.x = TRUE)
lx$gestation_gene <- !is.na(lx$fdr) & lx$fdr < GEST_FDR
message(sprintf("Loux CA genes: %d; gestation genes (FDR < %.2f): %d; with stage means (S2): %d",
                nrow(lx), GEST_FDR, sum(lx$gestation_gene), sum(!is.na(lx$late_change_log2))))

# ---- Map Ensembl (EquCab3, release 95) to our TB-T2T genes ----
ann <- read.delim(gene_tsv); ann <- ann[!is.na(ann$ncbi_gene_id), c("gene", "ncbi_gene_id")]
ez <- read.delim(gzfile(ens_entrez)); ez <- unique(ez[ez$db_name == "EntrezGene", c("gene_stable_id", "xref")])
m1 <- merge(ez, ann, by.x = "xref", by.y = "ncbi_gene_id")
m1 <- unique(data.frame(ensembl = m1$gene_stable_id, gene = m1$gene, method = "Ensembl -> NCBI GeneID"))
sym <- lx[!is.na(lx$symbol) & lx$symbol != "-" & !lx$ensembl %in% m1$ensembl & lx$symbol %in% ann$gene, c("ensembl", "symbol")]
m2 <- if (nrow(sym)) data.frame(ensembl = sym$ensembl, gene = sym$symbol, method = "Same gene symbol") else NULL
map <- rbind(m1, m2)
map <- map[map$ensembl %in% lx$ensembl, ]
mp <- merge(map, lx, by = "ensembl")
# One row per our gene: if several Ensembl genes map to it, keep the one with the lowest FDR (flags more, conservative)
mp <- mp[order(mp$gene, mp$fdr), ]
n_ens <- table(mp$gene)
mp <- mp[!duplicated(mp$gene), ]; mp$n_ensembl_mapped <- as.integer(n_ens[mp$gene])
mapping <- data.frame(
  Item = c("Chorioallantois genes tested by Loux et al. (S1)", "Of which gestation genes (FDR < 0.05)",
           "Gestation genes with stage means (S2; late-gestation change available)",
           "Loux genes mapped to a TB-T2T gene: via Ensembl -> NCBI GeneID", "Loux genes mapped: via identical gene symbol",
           "Loux genes not mapped", "Our genes tested in positive vs negative controls", "Of which matched to a Loux gene",
           "Our genes matched to more than one Loux gene (lowest FDR kept)"),
  Value = c(nrow(lx), sum(lx$gestation_gene), sum(!is.na(lx$late_change_log2)),
            length(unique(map$ensembl[map$method == "Ensembl -> NCBI GeneID"])), length(unique(map$ensembl[map$method == "Same gene symbol"])),
            sum(!lx$ensembl %in% map$ensembl), nrow(ou), sum(ou$gene %in% mp$gene), sum(mp$n_ensembl_mapped > 1)))
print(mapping)

# ---- One table of all our genes with flags ----
g <- data.frame(gene = ou$gene, log2FC_natural = ou$log2FoldChange, padj_natural = ou$padj)
g <- merge(g, data.frame(gene = ind$gene, log2FC_induced = ind$log2FoldChange, padj_induced = ind$padj), by = "gene", all.x = TRUE)
g <- merge(g, data.frame(gene = ctrl$gene, log2FC_controls_nat_vs_ind = ctrl$log2FoldChange, padj_controls = ctrl$padj), by = "gene", all.x = TRUE)
g <- merge(g, un[, c("gene", "step_reached")], by = "gene", all.x = TRUE)
g <- merge(g, mp[, c("gene", "ensembl", "method", "n_ensembl_mapped", "symbol", "fdr", "gestation_gene", "m4", "m6", "m10", "m11", "cluster", "late_change_log2", "mid_to_term_log2")],
           by = "gene", all.x = TRUE)
names(g)[names(g) == "fdr"] <- "loux_FDR"; names(g)[names(g) == "symbol"] <- "loux_symbol"
g$in_loux <- !is.na(g$ensembl)
g$gestation_gene[is.na(g$gestation_gene)] <- FALSE
g$natural_DEG <- de(g$padj_natural, g$log2FC_natural)
g$induced_DEG <- de(g$padj_induced, g$log2FC_induced)
g$tested_both <- g$gene %in% both_genes
g$shared_DEG <- g$natural_DEG & g$induced_DEG & sign(g$log2FC_natural) == sign(g$log2FC_induced)
g$step_reached[is.na(g$step_reached)] <- 0
g$controls_differ <- !is.na(g$padj_controls) & g$padj_controls <= PADJ & abs(g$log2FC_controls_nat_vs_ind) >= 1   # as step 5
has_d <- !is.na(g$late_change_log2)
# Direction expected if the change came from gestational age
g$natural_change_fits_preterm <- ifelse(has_d & g$gestation_gene, sign(g$log2FC_natural) == -sign(g$late_change_log2), NA)
g$controls_diff_fits_term_vs_290d <- ifelse(has_d & g$gestation_gene, sign(g$log2FC_controls_nat_vs_ind) == sign(g$late_change_log2), NA)
g$possible_gestation_effect <- g$gestation_gene & has_d & g$natural_change_fits_preterm %in% TRUE
g$flag <- ifelse(!g$in_loux, "Not in Loux et al. (cannot be checked)",
          ifelse(!g$gestation_gene, "Not a gestation gene",
          ifelse(!has_d, "Gestation gene, direction unknown",
          ifelse(g$natural_change_fits_preterm, "Gestation gene, direction fits preterm vs term", "Gestation gene, opposite direction"))))

# ---- Gene sets: share of gestation genes ----
fisher_row <- function(name, inset, universe) {
  u <- universe & g$in_loux; s <- inset & u
  ft <- fisher.test(table(factor(s[u], c(TRUE, FALSE)), factor(g$gestation_gene[u], c(TRUE, FALSE))))
  data.frame(Gene_set = name, Genes = sum(inset & universe), In_Loux = sum(s), Gestation_genes = sum(s & g$gestation_gene),
             Pct_gestation = round(100 * mean(g$gestation_gene[s]), 1),
             Background_pct = round(100 * mean(g$gestation_gene[u & !s]), 1),
             Odds_ratio = round(unname(ft$estimate), 2), Fisher_p = signif(ft$p.value, 3),
             Direction_fits_preterm = sum(s & g$possible_gestation_effect))
}
U_nat <- rep(TRUE, nrow(g)); U_both <- g$tested_both
gsets <- rbind(
  fisher_row("Natural DEGs, up", g$natural_DEG & g$log2FC_natural > 0, U_nat),
  fisher_row("Natural DEGs, down", g$natural_DEG & g$log2FC_natural < 0, U_nat),
  fisher_row("Induced DEGs (both studies tested)", g$induced_DEG, U_both),
  fisher_row("Shared DEGs, same direction", g$shared_DEG, U_both),
  fisher_row("Natural only (step 1)", g$step_reached >= 1, U_both),
  fisher_row("Steps 1-4", g$step_reached >= 4, U_both),
  fisher_row("All 5 steps", g$step_reached >= 5, U_both),
  fisher_row("Control groups differ (natural vs induced controls)", g$controls_differ, U_both))
print(gsets)

# ---- Direction tests over gestation genes with a late-gestation change ----
dir_test <- function(name, y, sel, expect_sign, note) {
  x <- g$late_change_log2; ok <- sel & g$gestation_gene & has_d & !is.na(y)
  ct <- suppressWarnings(cor.test(y[ok], x[ok], method = "spearman", exact = FALSE))
  big <- ok & abs(x) >= 1
  agree <- sign(y) == expect_sign * sign(x)
  bt <- binom.test(sum(agree[ok]), sum(ok), 0.5)
  data.frame(Comparison = name, Genes = sum(ok), Spearman_rho_with_late_change = round(unname(ct$estimate), 3), p = signif(ct$p.value, 3),
             Expected_sign_of_rho = ifelse(expect_sign > 0, "positive", "negative"),
             Pct_in_expected_direction = round(100 * mean(agree[ok]), 1), Binomial_p = signif(bt$p.value, 3),
             Pct_expected_direction_late_change_2fold = round(100 * mean(agree[big]), 1), Genes_late_change_2fold = sum(big), Note = note)
}
dtests <- rbind(
  dir_test("Natural placentitis vs controls, all gestation genes", g$log2FC_natural, U_nat, -1, "Aborted (preterm) vs term: gestation predicts negative rho"),
  dir_test("Natural placentitis vs controls, natural DEGs", g$log2FC_natural, g$natural_DEG, -1, ""),
  dir_test("Natural placentitis vs controls, steps 1-4 genes", g$log2FC_natural, g$step_reached >= 4, -1, ""),
  dir_test("Induced placentitis vs controls, all gestation genes", g$log2FC_induced, U_both, -1, "Both groups ~290 days: no gestation gap, so any rho reflects disease, not age"),
  dir_test("Induced placentitis vs controls, induced DEGs", g$log2FC_induced, g$induced_DEG, -1, ""),
  dir_test("Natural vs induced controls, all gestation genes", g$log2FC_controls_nat_vs_ind, U_both, 1, "Term vs ~290 days: gestation predicts positive rho"),
  dir_test("Natural vs induced controls, genes where controls differ", g$log2FC_controls_nat_vs_ind, g$controls_differ, 1, ""))
print(dtests)

# ---- Natural-only steps with and without the flag ----
cnt_row <- function(name, s) data.frame(Gene_set = name, Genes = sum(s), Checkable_in_Loux = sum(s & g$in_loux),
  Gestation_genes = sum(s & g$gestation_gene), Possible_gestation_effect = sum(s & g$possible_gestation_effect),
  Remaining_after_removing_flagged = sum(s & !g$possible_gestation_effect))
steps_tab <- rbind(cnt_row("Natural DEGs (positive vs negative controls)", g$natural_DEG),
                   cnt_row("Natural only (step 1)", g$step_reached >= 1), cnt_row("Steps 1-2", g$step_reached >= 2),
                   cnt_row("Steps 1-3", g$step_reached >= 3), cnt_row("Steps 1-4", g$step_reached >= 4), cnt_row("All 5 steps", g$step_reached >= 5))
s4_fail5 <- g$step_reached == 4
ctrl_gest <- data.frame(
  Item = c("Steps 1-4 genes that fail step 5 (control groups differ)", "  checkable in Loux et al.", "  gestation genes",
           "  control difference in the direction expected for term vs ~290 days"),
  Genes = c(sum(s4_fail5), sum(s4_fail5 & g$in_loux), sum(s4_fail5 & g$gestation_gene), sum(s4_fail5 & g$controls_diff_fits_term_vs_290d %in% TRUE)))
print(steps_tab); print(ctrl_gest)

# ---- Figures ----
pd <- rbind(
  data.frame(panel = "Natural placentitis vs controls\n(preterm vs term: expect negative)", x = g$late_change_log2, y = g$log2FC_natural, keep = U_nat),
  data.frame(panel = "Induced placentitis vs controls\n(both ~290 days: no age gap)", x = g$late_change_log2, y = g$log2FC_induced, keep = U_both),
  data.frame(panel = "Natural vs induced controls\n(term vs ~290 days: expect positive)", x = g$late_change_log2, y = g$log2FC_controls_nat_vs_ind, keep = U_both))
pd <- pd[pd$keep & g$gestation_gene[rep(seq_len(nrow(g)), 3)] & !is.na(pd$x) & !is.na(pd$y), ]
pd$panel <- factor(pd$panel, levels = unique(pd$panel))
lab <- do.call(rbind, lapply(levels(pd$panel), function(p) { d <- pd[pd$panel == p, ]
  data.frame(panel = p, txt = sprintf("ρ = %.2f\nn = %s", cor(d$x, d$y, method = "spearman"), format(nrow(d), big.mark = ","))) }))
lab$panel <- factor(lab$panel, levels = levels(pd$panel))
clip <- function(v, m) pmax(pmin(v, m), -m)
p1 <- ggplot(pd, aes(clip(x, 4), clip(y, 8))) +
  geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
  geom_point(size = 0.6, alpha = 0.35, colour = viridisLite::viridis(1, begin = 0.3)) +
  geom_smooth(method = "lm", se = FALSE, colour = viridisLite::viridis(1, begin = 0.75), linewidth = 0.8) +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = txt), hjust = -0.1, vjust = 1.2, size = 3.2, inherit.aes = FALSE) +
  facet_wrap(~ panel, nrow = 1) +
  labs(x = "Late-gestation change in healthy chorioallantois, log2(11 months / 10 months) (Loux et al. 2019)",
       y = "log2 fold change in this comparison",
       title = "Do placentitis changes follow late-gestation changes?",
       caption = "Gestation genes only (Loux et al. 2019, FDR < 0.05, with stage means). Values beyond ±4 (x) and ±8 (y) drawn at the edge.\nIf aborted placentas differed mainly by being younger, the left panel would slope down; the right panel is the check that late-gestation genes are detectable at all.") +
  theme_bw(base_size = 11) + theme(plot.caption.position = "plot", plot.caption = element_text(hjust = 0))
save_plot(p1, file.path(outdir, "gestation_vs_placentitis_changes"), 13, 5.5)

gs <- gsets; gs$Gene_set <- factor(gs$Gene_set, levels = rev(gs$Gene_set))
p2 <- ggplot(gs, aes(Pct_gestation, Gene_set)) +
  geom_col(fill = viridisLite::viridis(1, begin = 0.35), width = 0.7) +
  geom_point(aes(x = Background_pct), shape = 124, size = 6, colour = "grey20") +
  geom_text(aes(label = sprintf("%d of %d", Gestation_genes, In_Loux)), hjust = -0.1, size = 3) +
  scale_x_continuous(limits = c(0, max(gs$Pct_gestation) * 1.3), expand = c(0, 0)) +
  labs(x = "Gestation-related genes (% of genes that could be checked)", y = NULL,
       title = "How many genes in each set change with gestational age?",
       caption = "Gestation-related = changes between 4, 6, 10 and 11 months in healthy chorioallantois (Loux et al. 2019, FDR < 0.05).\nBlack tick: the same percentage among all other checkable genes.") +
  theme_bw(base_size = 11) + theme(plot.caption.position = "plot", plot.caption = element_text(hjust = 0))
save_plot(p2, file.path(outdir, "gestation_share_by_gene_set"), 10, 5)

# ---- Workbook ----
rnd <- function(d) { for (v in names(d)) if (is.numeric(d[[v]]) && !grepl("padj|FDR|_p$|^p$", v)) d[[v]] <- round(d[[v]], 3); d }
gcols <- c("gene", "flag", "step_reached", "log2FC_natural", "padj_natural", "log2FC_induced", "padj_induced",
           "log2FC_controls_nat_vs_ind", "padj_controls", "loux_symbol", "ensembl", "method", "loux_FDR", "gestation_gene",
           "late_change_log2", "mid_to_term_log2", "m4", "m6", "m10", "m11", "cluster",
           "natural_change_fits_preterm", "controls_diff_fits_term_vs_290d", "possible_gestation_effect")
nat_only <- g[g$step_reached >= 1, gcols]; nat_only <- nat_only[order(-nat_only$step_reached, nat_only$padj_natural), ]
nat_deg <- g[g$natural_DEG, gcols]; nat_deg <- nat_deg[order(nat_deg$padj_natural), ]
summ <- data.frame(Point = c(
  "Gestation genes among natural DEGs vs background", "Direction test, natural DEGs", "Same test in the model (no age gap)",
  "Control-group check", "Steps 1-4 genes flagged", "All 5 steps flagged"),
  Result = c(
    sprintf("%s%% of up and %s%% of down natural DEGs vs %s%% background", gsets$Pct_gestation[1], gsets$Pct_gestation[2], gsets$Background_pct[1]),
    sprintf("%s%% in the direction expected for preterm vs term (rho %s)", dtests$Pct_in_expected_direction[2], dtests$Spearman_rho_with_late_change[2]),
    sprintf("%s%% in the same direction (rho %s)", dtests$Pct_in_expected_direction[5], dtests$Spearman_rho_with_late_change[5]),
    sprintf("Natural vs induced controls: rho %s with the late-gestation change (positive expected)", dtests$Spearman_rho_with_late_change[6]),
    sprintf("%d of %d (%d checkable)", steps_tab$Possible_gestation_effect[5], steps_tab$Genes[5], steps_tab$Checkable_in_Loux[5]),
    sprintf("%d of %d (%d checkable)", steps_tab$Possible_gestation_effect[6], steps_tab$Genes[6], steps_tab$Checkable_in_Loux[6])))
meth <- data.frame(Item = c("Reference data", "Gestation gene", "Late-gestation change", "Gene matching", "Expected directions",
                            "Flag", "Direction tests", "Gene-set test", "Limitations"),
  Detail = c("Loux SC et al. 2019, PLoS ONE 14:e0224497. Healthy chorioallantois collected post-mortem (uterine body, ~10 cm from the cervix) at 4, 6, 10 and 11 months (n = 4 per stage; 3 at 10 months after one outlier). EquCab3, Ensembl 95, Cufflinks FPKM; genes with mean FPKM > 1 at one stage or more.",
             "S1 Table: one-way ANOVA across the four stages, BH FDR < 0.05 (as published).",
             sprintf("S2 Table gives each gestation gene's mean FPKM per stage scaled to its maximum (= 1). log2((11 m + %.2f) / (10 m + %.2f)) is therefore the 10 to 11 month fold change; mid_to_term_log2 is 11 vs 4 months. Only available for gestation genes.", PSEUDO, PSEUDO),
             "Ensembl gene ID -> NCBI GeneID (Ensembl 95 EntrezGene cross-references) -> TB-T2T gene; otherwise identical gene symbol. Where several Ensembl genes match one of ours, the lowest FDR is kept. Genes new in TB-T2T cannot be matched.",
             "Our positive controls aborted (preterm) and our negative controls are term deliveries, so a gestation effect predicts natural log2FC opposite in sign to the late-gestation change. Induced placentitis and its controls are both ~290 days (no gestation gap). Natural controls (term) vs induced controls (~290 days) predict the same sign as the late-gestation change.",
             "possible_gestation_effect = gestation gene with a late-gestation change, and our natural change in the direction expected for preterm vs term. A flag, not proof: placentitis itself may shift the same genes.",
             "Spearman correlation between each comparison's log2FC and the late-gestation change over gestation genes; and the share of genes in the expected direction (binomial test against 50%), also for genes changing at least 2-fold between 10 and 11 months.",
             "Fisher's exact test: gestation genes in the set vs all other checkable genes (natural sets: genes tested in our positive vs negative controls; inter-study sets: genes tested in both studies).",
             "Gestational age at abortion is known for only one positive control, so the size of the expected effect cannot be estimated. Loux placentas were collected before labour; ours after delivery or abortion, so labour effects are not covered. n = 3-4 per stage: absence from their list does not mean a gene is unaffected by gestation. FPKM/ANOVA vs counts/DESeq2."))
openxlsx::write.xlsx(list(Summary = summ, Gene_sets = gsets, Direction_tests = dtests, Steps_flagged = steps_tab,
                          Step5_vs_gestation = ctrl_gest, Natural_only_genes = rnd(nat_only), Natural_DEGs = rnd(nat_deg),
                          Mapping = mapping, Methods = meth), file.path(outdir, "gestation_flags.xlsx"))
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
message("Done.")
