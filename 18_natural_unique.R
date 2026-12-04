# Which genes are genuinely unique to natural placentitis? (for the 1 December 2026 meeting)
# Natural placentitis (our G vs A) changes ~3x as many genes as the induced model (El-Sheikh Ali
# et al. 2021, reprocessed), but "significant here, not there" can also come from cut-offs,
# milder disease in the model, study design (stage, site, lab) or group sizes. Each natural-only
# gene is put through a series of checks; a gene's "step" is the last check it passes in order:
#   1. Natural only at the usual cut-off (padj <= 0.05, |log2FC| >= 2 in natural, not in induced)
#   2. The difference between studies is itself significant (study x disease interaction)
#   3. Not explained by milder disease: induced change clearly below a severity-scaled expectation
#   4. Robust to equal group sizes (natural-only in >= 50% of 4 vs 4 subsamples of both studies)
#   5. The two control groups do not differ for that gene (flag for stage/site/lab effects)
# Plus pathway level: GSEA on the interaction statistic, and ORA of the genes at each step.
# Usage: Rscript 18_natural_unique.R OUR_COUNTS META MAIN_RDS IND_COUNTS_DIR IND_SAMPLES IND_RDS
#        REPRO_XLSX GENE_TSV ORTHOLOGS HUMAN_INFO LOC_XLSX GENESET_DIR THREADS NDRAWS OUTDIR SIGNATURE_XLSX
# Follow-up checks A-D (2026-11-19): equivalence at |log2FC| < 0.5, severity mare by mare (O73),
# read depth matched by thinning, and one category per Hallmark pathway.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 16)
our_counts <- args[1]; meta <- args[2]; main_rds <- args[3]; ind_dir <- args[4]; ind_samples <- args[5]
ind_rds <- args[6]; repro_xlsx <- args[7]; gene_tsv <- args[8]; orth <- args[9]; info <- args[10]
loc_xlsx <- args[11]; gs_dir <- args[12]; threads <- as.integer(args[13]); ndraws <- as.integer(args[14]); outdir <- args[15]; sig_xlsx <- args[16]
source("scripts/common.R"); source("scripts/enrich_common.R")
library(parallel)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
cache <- file.path(outdir, "cache"); dir.create(cache, showWarnings = FALSE)
CTRL_LFC <- 1        # control groups "differ" if padj <= 0.05 and |log2FC| >= 1
DIFF_LFC <- 1        # step 2: natural minus induced log2FC at least 1 (2-fold)
SUB_N <- 4           # mares per group in the subsamples (we have 4 natural cases)
SUB_FRAC <- 0.5      # step 4: natural-only in at least this fraction of subsamples

# ---- Per-study results (the same fits as all earlier deliverables) ----
ou <- readRDS(main_rds)$res$G_vs_A; ou <- ou[!duplicated(ou$gene), ]
ind <- readRDS(ind_rds); th <- ind$res
cols <- c("gene", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")
both <- merge(ou[, cols], th[, cols], by = "gene", suffixes = c("_nat", "_ind"))
both <- both[!is.na(both$padj_nat) & !is.na(both$padj_ind), ]
N <- nrow(both); message("Genes tested in both studies: ", N)
de <- function(p, l, cut) !is.na(p) & p <= PADJ & abs(l) >= cut
nat_de <- de(both$padj_nat, both$log2FoldChange_nat, LFC)
ind_de <- de(both$padj_ind, both$log2FoldChange_ind, LFC)
both$direction <- ifelse(both$log2FoldChange_nat > 0, "Up", "Down")
s1 <- nat_de & !ind_de

# Check against the round-5 Venn counts
vv <- openxlsx::read.xlsx(repro_xlsx, sheet = "Venn_counts_matched")
vv <- vv[vv$cutoff == "|log2FC| >= 2", ]
stopifnot(sum(s1 & both$direction == "Up") == vv$natural_only_up, sum(s1 & both$direction == "Down") == vv$natural_only_down)
message(sprintf("Step 1 (natural only): %d (matches the round-5 Venn)", sum(s1)))

# ---- Combined fit: ~ study + study:disease ----
our_cnt <- read_counts(our_counts)
md <- read_metadata(meta); check_groups(md, our_cnt)
nat_a <- as.character(EXPECTED$A); nat_g <- as.character(setdiff(EXPECTED$G, 56))
smp <- read.delim(ind_samples)
ind_cnt <- do.call(cbind, lapply(smp$run, function(r) {
  d <- read.delim(file.path(ind_dir, paste0(r, ".featurecounts")), comment.char = "#", check.names = FALSE)
  setNames(d[[7]], d$Geneid)
}))
colnames(ind_cnt) <- smp$mare
genes <- both$gene
stopifnot(all(genes %in% rownames(our_cnt)), all(genes %in% rownames(ind_cnt)))
cnt <- cbind(our_cnt[genes, c(nat_a, nat_g)], ind_cnt[genes, smp$mare]); storage.mode(cnt) <- "integer"
cd <- data.frame(sample = colnames(cnt),
                 study = factor(c(rep("Natural", length(nat_a) + length(nat_g)), rep("Induced", nrow(smp))), levels = c("Induced", "Natural")),
                 disease = factor(c(rep("Control", length(nat_a)), rep("Placentitis", length(nat_g)), smp$group), levels = c("Control", "Placentitis")),
                 row.names = colnames(cnt))
print(table(cd$study, cd$disease))
f_comb <- file.path(cache, "combined_dds.rds")
if (file.exists(f_comb)) dds_c <- readRDS(f_comb) else {
  dds_c <- DESeqDataSetFromMatrix(cnt, cd, design = ~ study + study:disease)
  dds_c <- DESeq(dds_c, parallel = threads > 1, BPPARAM = MulticoreParam(min(threads, 8)), quiet = TRUE)
  saveRDS(dds_c, f_comb)
}
print(resultsNames(dds_c))
stopifnot(all(c("study_Natural_vs_Induced", "studyNatural.diseasePlacentitis", "studyInduced.diseasePlacentitis") %in% resultsNames(dds_c)))
inter <- results(dds_c, contrast = list("studyNatural.diseasePlacentitis", "studyInduced.diseasePlacentitis"), alpha = PADJ)
ctrl <- results(dds_c, name = "study_Natural_vs_Induced", alpha = PADJ)
inter <- as.data.frame(inter)[genes, ]; ctrl <- as.data.frame(ctrl)[genes, ]
both$diff_log2FC <- inter$log2FoldChange; both$diff_stat <- inter$stat; both$diff_padj <- inter$padj
both$ctrl_log2FC <- ctrl$log2FoldChange; both$ctrl_padj <- ctrl$padj

# Same difference from the two separate fits (sensitivity check)
zd <- (both$log2FoldChange_nat - both$log2FoldChange_ind) / sqrt(both$lfcSE_nat^2 + both$lfcSE_ind^2)
both$diff_padj_separate_fits <- p.adjust(2 * pnorm(-abs(zd)), "BH")

# ---- Step 2: the difference between studies is significant ----
s2 <- de(both$diff_padj, both$diff_log2FC, DIFF_LFC) & sign(both$diff_log2FC) == sign(both$log2FoldChange_nat)
s2[is.na(s2)] <- FALSE
s2_sep <- !is.na(both$diff_padj_separate_fits) & both$diff_padj_separate_fits <= PADJ &
  abs(both$log2FoldChange_nat - both$log2FoldChange_ind) >= DIFF_LFC & sign(both$log2FoldChange_nat - both$log2FoldChange_ind) == sign(both$log2FoldChange_nat)

# ---- Step 3: not explained by milder disease in the model ----
# If the model were the same disease at lower intensity, each gene's induced change would be about
# k x its natural change. k = median ratio over all natural DEGs (natural-only genes included, which
# pulls k down and makes this step harder to pass, i.e. conservative).
k <- median(both$log2FoldChange_ind[nat_de] / both$log2FoldChange_nat[nat_de])
shared <- nat_de & ind_de & sign(both$log2FoldChange_nat) == sign(both$log2FoldChange_ind)
k_shared <- median(both$log2FoldChange_ind[shared] / both$log2FoldChange_nat[shared])
k_lm <- unname(coef(lm(log2FoldChange_ind ~ 0 + log2FoldChange_nat, data = both[nat_de, ])))
both$expected_induced_log2FC <- k * both$log2FoldChange_nat
zs <- sign(both$log2FoldChange_nat) * (both$log2FoldChange_ind - both$expected_induced_log2FC) / sqrt(both$lfcSE_ind^2 + k^2 * both$lfcSE_nat^2)
both$severity_padj <- NA
both$severity_padj[nat_de] <- p.adjust(pnorm(zs[nat_de]), "BH")       # family: natural DEGs
s3 <- !is.na(both$severity_padj) & both$severity_padj <= PADJ
# Extra: is the induced change demonstrably small (|log2FC| < 1, DESeq2 equivalence test)?
eq <- as.data.frame(results(ind$dds, lfcThreshold = 1, altHypothesis = "lessAbs"))
both$induced_flat_padj <- eq[both$gene, "padj"]
sig <- openxlsx::read.xlsx(repro_xlsx, sheet = "Signature_in_induced")
sev <- data.frame(
  Measure = c("k: median induced/natural log2FC ratio, all natural DEGs (used)",
              "k: same, DEGs shared in the same direction only",
              "k: regression through the origin, all natural DEGs",
              "Median signature score, induced placentitis mares (our scale: 1 = typical natural positive control)",
              "Natural-only genes changing in the same direction in the model (any size)",
              "Natural-only genes with induced change of the same sign and at least half the expected size"),
  Value = c(round(k, 2), round(k_shared, 2), round(k_lm, 2),
            round(median(sig$Score_on_our_scale[sig$group == "Placentitis"]), 2),
            sprintf("%d of %d", sum(s1 & sign(both$log2FoldChange_ind) == sign(both$log2FoldChange_nat)), sum(s1)),
            sprintf("%d of %d", sum(s1 & sign(both$log2FoldChange_nat) * both$log2FoldChange_ind >= 0.5 * abs(both$expected_induced_log2FC)), sum(s1))))
print(sev)

# ---- Step 4: equal group sizes (4 vs 4 in both studies) ----
f_sub <- file.path(cache, sprintf("subsample_%d.rds", ndraws))
if (file.exists(f_sub)) sub <- readRDS(f_sub) else {
  set.seed(20261201)
  ind_c <- smp$mare[smp$group == "Control"]; ind_p <- smp$mare[smp$group == "Placentitis"]
  draws <- lapply(seq_len(ndraws), function(i) list(nat_a = sample(nat_a, SUB_N), ind_c = sample(ind_c, SUB_N), ind_p = sample(ind_p, SUB_N)))
  fit2 <- function(m, case) {
    d <- DESeqDataSetFromMatrix(m, data.frame(g = factor(ifelse(case, "P", "C"), levels = c("C", "P"))), ~ g)
    r <- results(DESeq(d, quiet = TRUE), alpha = PADJ)
    cbind(lfc = r$log2FoldChange, padj = r$padj)
  }
  sgn <- sign(both$log2FoldChange_nat)
  one <- function(dr) {
    a <- fit2(cnt[, c(dr$nat_a, nat_g)], c(rep(FALSE, SUB_N), rep(TRUE, length(nat_g))))
    b <- fit2(cnt[, c(dr$ind_c, dr$ind_p)], rep(c(FALSE, TRUE), each = SUB_N))
    nat <- de(a[, "padj"], a[, "lfc"], LFC) & sign(a[, "lfc"]) == sgn
    ind_same <- !is.na(b[, "padj"]) & b[, "padj"] <= PADJ & sign(b[, "lfc"]) == sgn
    cbind(nat = nat, nat_only = nat & !ind_same)
  }
  res_l <- mclapply(draws, one, mc.cores = threads, mc.preschedule = FALSE)
  bad <- vapply(res_l, function(x) inherits(x, "try-error") || is.null(x), TRUE)
  if (any(bad)) stop("Subsample fits failed: ", sum(bad), "; first error: ", as.character(res_l[[which(bad)[1]]]))
  sub <- list(draws = draws,
              frac_nat = Reduce(`+`, lapply(res_l, function(x) x[, "nat"])) / ndraws,
              frac_nat_only = Reduce(`+`, lapply(res_l, function(x) x[, "nat_only"])) / ndraws)
  saveRDS(sub, f_sub)
}
both$subsample_frac_natural_DE <- sub$frac_nat
both$subsample_frac_natural_only <- sub$frac_nat_only
s4 <- both$subsample_frac_natural_only >= SUB_FRAC

# ---- Step 5: the two control groups are similar for this gene ----
ctrl_flag <- de(both$ctrl_padj, both$ctrl_log2FC, CTRL_LFC)
s5 <- !ctrl_flag

# ---- Steps, cumulatively ----
STEPS <- c("1. Natural only at the usual cut-off",
           "2. + Difference between studies significant",
           "3. + Not explained by milder disease in the model",
           "4. + Holds with equal group sizes (4 vs 4)",
           "5. + Control groups similar for the gene")
cum <- cbind(s1, s1 & s2, s1 & s2 & s3, s1 & s2 & s3 & s4, s1 & s2 & s3 & s4 & s5)
both$step_reached <- rowSums(cum)          # columns are already cumulative
alone <- cbind(s1, s1 & s2, s1 & s3, s1 & s4, s1 & s5)
summ <- data.frame(Step = STEPS,
  Up = colSums(cum & both$direction == "Up"), Down = colSums(cum & both$direction == "Down"), Total = colSums(cum),
  Natural_only_genes_passing_this_check_alone = colSums(alone),
  Criterion = c(sprintf("Natural: padj <= %.2f and |log2FC| >= %g; induced: not (padj <= %.2f and |log2FC| >= %g)", PADJ, LFC, PADJ, LFC),
                sprintf("Study x disease interaction (combined DESeq2 fit): padj <= %.2f, |difference| >= %g, natural change larger", PADJ, DIFF_LFC),
                sprintf("Induced change significantly below k x natural change (k = %.2f; one-sided, BH over natural DEGs, padj <= %.2f)", k, PADJ),
                sprintf("Natural only in >= %.0f%% of %d subsamples with %d vs %d mares in both studies", 100 * SUB_FRAC, ndraws, SUB_N, SUB_N),
                sprintf("Natural controls vs induced controls: not (padj <= %.2f and |log2FC| >= %g)", PADJ, CTRL_LFC)),
  row.names = NULL)
summ$Natural_only_genes_passing_this_check_alone[1] <- NA
print(summ[, 1:5])
checks <- data.frame(
  Check = c("Step 2 agreement: separate-fit z-test also significant (of genes at step 2)",
            "All genes: control groups differ (padj <= 0.05, |log2FC| >= 1)",
            "Natural-only genes with induced change demonstrably small (|log2FC| < 1, equivalence padj <= 0.05)"),
  Value = c(sprintf("%d of %d", sum(s1 & s2 & s2_sep), sum(s1 & s2)),
            sprintf("%d of %d genes (%d higher in our controls, %d higher in theirs)", sum(ctrl_flag), N,
                    sum(ctrl_flag & both$ctrl_log2FC > 0), sum(ctrl_flag & both$ctrl_log2FC < 0)),
            sprintf("%d of %d", sum(s1 & !is.na(both$induced_flat_padj) & both$induced_flat_padj <= PADJ), sum(s1))))
print(checks)

# ---- Pathways ----
colls <- load_collections(gs_dir)
hmap <- build_human_map(gene_tsv, orth, info, loc_xlsx)
both$human <- human_for(both$gene, hmap, "with_LOC")
set.seed(1)
gd <- run_gsea(ranked_stats(data.frame(gene = both$gene, stat = both$diff_stat), hmap, "with_LOC"), colls)
gd$direction <- ifelse(gd$NES > 0, "Higher in natural than in the model", "Lower in natural than in the model")
gd <- gd[order(gd$collection, gd$padj), ]
hb <- openxlsx::read.xlsx(repro_xlsx, sheet = "Hallmark_both")
hall <- merge(hb, setNames(gd[gd$collection == "HALLMARK", c("pathway", "NES", "padj")], c("pathway", "NES_difference", "padj_difference")), by = "pathway", all = TRUE)
hall <- hall[order(hall$padj_difference), ]
univ <- unique(na.omit(both$human))
ora <- do.call(rbind, lapply(2:ncol(cum), function(j) do.call(rbind, lapply(c("Up", "Down"), function(dn) {
  r <- run_ora(both$human[cum[, j] & both$direction == dn], univ, colls)
  r <- if (is.null(r)) NULL else r[r$padj <= PADJ, ]
  if (is.null(r) || nrow(r) == 0) NULL else data.frame(step = STEPS[j], direction = dn, r)
}))))
if (is.null(ora)) ora <- data.frame(note = "No step had enough mapped genes or no significant sets")

# ---- Figures (British English) ----
BLUE <- "#2a78d6"; ORANGE <- "#eb6834"
fd <- rbind(data.frame(Step = STEPS, Direction = "Up in natural", n = summ$Up),
            data.frame(Step = STEPS, Direction = "Down in natural", n = summ$Down))
fd$Step <- factor(fd$Step, levels = rev(STEPS))
fd$Direction <- factor(fd$Direction, levels = c("Down in natural", "Up in natural"))   # dodge draws the first level lowest
p1 <- ggplot(fd, aes(n, Step, fill = Direction)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = format(n, big.mark = ",")), position = position_dodge(width = 0.75), hjust = -0.15, size = 3.4) +
  scale_fill_manual(values = c(`Up in natural` = COL_UP, `Down in natural` = COL_DOWN), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Genes", y = NULL, title = "How many natural-only genes survive each check?",
       caption = sprintf("Each step keeps the genes that passed all earlier steps. Natural: our positive vs negative controls (4 vs 11).\nInduced: El-Sheikh Ali et al. 2021, reprocessed (6 vs 6). Severity factor k = %.2f.", k)) +
  guides(fill = guide_legend(reverse = TRUE)) +
  theme_bw(base_size = 11) + theme(legend.position = "top")
save_plot(p1, file.path(outdir, "unique_genes_by_step"), 10, 5.5)

sc <- both[s1, ]
sc$Step <- factor(STEPS[sc$step_reached], levels = STEPS)
lab <- sc[sc$step_reached >= 4 & !grepl("^LOC", sc$gene), ]
lab <- head(lab[order(-abs(lab$log2FoldChange_nat)), ], 25)
lim <- c(-10, 10)
p2 <- ggplot() +
  geom_point(data = both[!s1, ], aes(log2FoldChange_nat, log2FoldChange_ind), colour = "grey85", size = 0.4) +
  geom_hline(yintercept = 0, colour = "grey50") + geom_vline(xintercept = 0, colour = "grey50") +
  geom_abline(slope = 1, linetype = "dotted", colour = "grey40") +
  geom_abline(slope = k, linetype = "dashed", colour = "grey20") +
  geom_point(data = sc[order(sc$step_reached), ], aes(log2FoldChange_nat, log2FoldChange_ind, colour = Step), size = 0.9) +
  ggrepel::geom_text_repel(data = lab, aes(log2FoldChange_nat, log2FoldChange_ind, label = gene), size = 2.6, max.overlaps = Inf, seed = 1, min.segment.length = 0.1) +
  scale_colour_viridis_d(name = "Last check passed", drop = FALSE, end = 0.95) +
  scale_x_continuous(limits = lim, oob = scales::squish) + scale_y_continuous(limits = lim, oob = scales::squish) +
  coord_equal() +
  labs(x = "log2 fold change, natural placentitis", y = "log2 fold change, induced placentitis",
       title = "Natural-only genes: same response but smaller, or genuinely different?",
       caption = sprintf("Grey: all other genes. Dotted line: equal change. Dashed line: change expected if the model were milder disease (k = %.2f).\nLabels: named genes reaching step 4 or 5 with the largest natural change. Values beyond ±10 drawn at the edge.", k)) +
  theme_bw(base_size = 11) + theme(plot.caption.position = "plot", plot.caption = element_text(hjust = 0)) +
  guides(colour = guide_legend(override.aes = list(size = 3), ncol = 1))
save_plot(p2, file.path(outdir, "natural_only_genes_by_step"), 11, 9)
pl <- plotly::plot_ly(sc, x = ~log2FoldChange_nat, y = ~log2FoldChange_ind, color = ~Step, colors = viridisLite::viridis(5, end = 0.95),
                      text = ~sprintf("%s<br>natural log2FC %.2f (padj %.2g)<br>induced log2FC %.2f (padj %.2g)<br>%s", gene, log2FoldChange_nat, padj_nat, log2FoldChange_ind, padj_ind, Step),
                      hoverinfo = "text", type = "scatter", mode = "markers", marker = list(size = 5)) |>
  plotly::layout(xaxis = list(title = "log2 fold change, natural placentitis"), yaxis = list(title = "log2 fold change, induced placentitis"),
                 title = "Natural-only genes by last check passed (hover for gene)")
htmlwidgets::saveWidget(pl, normalizePath(file.path(outdir, "natural_only_genes_by_step.html"), mustWork = FALSE), selfcontained = TRUE)
unlink(file.path(outdir, "natural_only_genes_by_step_files"), recursive = TRUE)

hp <- gd[gd$collection == "HALLMARK", ]
hp <- head(hp[order(hp$padj), ], 20)
hp$label <- gsub("_", " ", tolower(hp$pathway))
hp$label <- factor(hp$label, levels = hp$label[order(hp$NES)])
p3 <- ggplot(hp, aes(NES, label, fill = -log10(padj))) +
  geom_col(width = 0.7) + geom_vline(xintercept = 0, colour = "grey40") +
  scale_fill_viridis_c(name = "−log10 padj", end = 0.95) +
  labs(x = "Normalised enrichment score of the difference (natural minus induced)", y = NULL,
       title = "Hallmark pathways that differ between natural and induced placentitis",
       caption = "Genes ranked by the study x disease interaction. NES > 0: higher in natural disease than in the model,\nrelative to each study's own controls. The 20 pathways with the smallest padj are shown.") +
  theme_bw(base_size = 11)
save_plot(p3, file.path(outdir, "hallmark_difference_natural_vs_induced"), 10, 7)

# ==== Follow-up checks (added 2026-11-19) ====
# A. Equivalence at |log2FC| < 0.5 in the model, as a stricter alternative to step 3
eq05 <- as.data.frame(results(ind$dds, lfcThreshold = 0.5, altHypothesis = "lessAbs"))
both$induced_flat05_padj <- eq05[both$gene, "padj"]
flat05 <- !is.na(both$induced_flat05_padj) & both$induced_flat05_padj <= PADJ
flat1 <- !is.na(both$induced_flat_padj) & both$induced_flat_padj <= PADJ
eqtab <- data.frame(
  Variant = c("Natural-only genes (step 1)",
              "Model change shown to be under 2-fold (|log2FC| < 1)", "Model change shown to be under 1.4-fold (|log2FC| < 0.5)",
              "Steps 1 + 2 + flat (|log2FC| < 0.5) in the model", "Steps 1 + 2 + flat (< 0.5) + equal group sizes (step 4)",
              "Steps 1 + 2 + flat (< 0.5) + steps 4 and 5",
              "Overlap: steps 1-4 with severity test AND flat (< 0.5)"),
  Genes = c(sum(s1), sum(s1 & flat1), sum(s1 & flat05), sum(s1 & s2 & flat05), sum(s1 & s2 & flat05 & s4),
            sum(s1 & s2 & flat05 & s4 & s5), sum(cum[, 4] & flat05)))
print(eqtab)

# B. Severity mare by mare: does the model's most affected mare (O73) show the natural-only genes?
# Per mare: log2 normalised count minus its own study's control mean; summarised as the median
# ratio to the natural log2FC over each gene set (1 = as large as the natural group change).
x_main <- readRDS(main_rds)
ln_n <- log2(counts(x_main$dds, normalized = TRUE)[genes, c(nat_a, nat_g)] + 1)
ln_i <- log2(counts(ind$dds, normalized = TRUE)[genes, smp$mare] + 1)
sh_n <- ln_n[, nat_g] - rowMeans(ln_n[, nat_a])
ind_ctl <- smp$mare[smp$group == "Control"]; ind_pl <- smp$mare[smp$group == "Placentitis"]
sh_i <- ln_i[, ind_pl] - rowMeans(ln_i[, ind_ctl])
gsets <- list(`Shared DEGs (same direction)` = shared, `Natural only (step 1)` = s1,
              `Steps 1-4` = cum[, 4], `All 5 steps` = cum[, 5])
sigsc <- openxlsx::read.xlsx(sig_xlsx, sheet = "Scores"); sigsc$ID <- as.character(sigsc$ID)
mare_tab <- do.call(rbind, lapply(names(gsets), function(gs) {
  g <- gsets[[gs]]; L <- both$log2FoldChange_nat[g]
  rbind(data.frame(study = "Natural", mare = nat_g, gene_set = gs,
                   signature_score = sigsc$Score[match(nat_g, sigsc$ID)],
                   median_ratio = apply(sh_n[g, , drop = FALSE], 2, function(v) median(v / L)),
                   pct_at_least_half = apply(sh_n[g, , drop = FALSE], 2, function(v) 100 * mean(v / L >= 0.5))),
        data.frame(study = "Induced", mare = ind_pl, gene_set = gs,
                   signature_score = sig$Score_on_our_scale[match(ind_pl, sig$mare)],
                   median_ratio = apply(sh_i[g, , drop = FALSE], 2, function(v) median(v / L)),
                   pct_at_least_half = apply(sh_i[g, , drop = FALSE], 2, function(v) 100 * mean(v / L >= 0.5))))
}))
mare_tab$median_ratio <- round(mare_tab$median_ratio, 2); mare_tab$pct_at_least_half <- round(mare_tab$pct_at_least_half, 1)
mare_tab$signature_score <- round(mare_tab$signature_score, 2)
print(mare_tab[mare_tab$study == "Induced" | mare_tab$gene_set == "Natural only (step 1)", ])
# Correlation with severity across the 6 induced mares, per gene set
sev_cor <- do.call(rbind, lapply(names(gsets), function(gs) {
  d <- mare_tab[mare_tab$study == "Induced" & mare_tab$gene_set == gs, ]
  data.frame(gene_set = gs, spearman_rho_with_signature_score = round(cor(d$signature_score, d$median_ratio, method = "spearman"), 2),
             O73_median_ratio = d$median_ratio[d$mare == "O73"], other_induced_median = median(d$median_ratio[d$mare != "O73"]))
}))
print(sev_cor)

# C. Read depth, and the comparison repeated with depth matched
dep <- data.frame(sample = colnames(cnt), study = cd$study, disease = cd$disease, reads_counted_to_genes = colSums(cnt))
dmed <- tapply(dep$reads_counted_to_genes, dep$study, median)
target <- min(dmed)
f_thin <- file.path(cache, "depth_matched.rds")
if (file.exists(f_thin)) dm <- readRDS(f_thin) else {
  set.seed(11)
  thin <- cnt
  for (j in seq_len(ncol(cnt))) { p <- min(1, target / sum(cnt[, j])); if (p < 1) thin[, j] <- rbinom(nrow(cnt), cnt[, j], p) }
  fit <- function(m, case) {
    d <- DESeqDataSetFromMatrix(m, data.frame(g = factor(ifelse(case, "P", "C"), levels = c("C", "P"))), ~ g)
    r <- results(DESeq(d, quiet = TRUE, parallel = threads > 1, BPPARAM = MulticoreParam(min(threads, 8))), alpha = PADJ)
    data.frame(lfc = r$log2FoldChange, padj = r$padj)
  }
  nat_cols <- c(nat_a, nat_g); nat_case <- nat_cols %in% nat_g
  ind_case <- smp$group == "Placentitis"
  dm <- list(nat_raw = fit(cnt[, nat_cols], nat_case), nat_thin = fit(thin[, nat_cols], nat_case),
             ind_raw = fit(cnt[, smp$mare], ind_case), ind_thin = fit(thin[, smp$mare], ind_case),
             depth_after = colSums(thin))
  saveRDS(dm, f_thin)
}
dep$reads_after_matching <- dm$depth_after
nonly <- function(a, b) de(a$padj, a$lfc, LFC) & !de(b$padj, b$lfc, LFC)
dtab <- data.frame(
  Comparison = c("Median reads counted to genes, natural study", "Median reads counted to genes, induced study",
                 "Target depth (lower median); deeper samples thinned to it",
                 "Natural-only genes, original depth (both studies fitted as 2-group models)",
                 "Natural-only genes, depth matched",
                 "Of the steps 1-4 genes, still natural-only after depth matching",
                 "Of the all-5-steps genes, still natural-only after depth matching"),
  Value = c(format(round(dmed[["Natural"]]), big.mark = ","), format(round(dmed[["Induced"]]), big.mark = ","),
            format(round(target), big.mark = ","),
            sum(nonly(dm$nat_raw, dm$ind_raw)), sum(nonly(dm$nat_thin, dm$ind_thin)),
            sprintf("%d of %d", sum(cum[, 4] & nonly(dm$nat_thin, dm$ind_thin)), sum(cum[, 4])),
            sprintf("%d of %d", sum(cum[, 5] & nonly(dm$nat_thin, dm$ind_thin)), sum(cum[, 5]))))
print(dtab)

# D. Hallmark pathways: one category each
hc <- hall
sig_n <- !is.na(hc$padj_natural) & hc$padj_natural <= PADJ; sig_i <- !is.na(hc$padj_induced) & hc$padj_induced <= PADJ
sig_d <- !is.na(hc$padj_difference) & hc$padj_difference <= PADJ
same <- sign(hc$NES_natural) == sign(hc$NES_induced)
hc$category <- ifelse(sig_n & sig_i & !same, "Opposite directions",
  ifelse(sig_n & sig_i & same & sig_d & sign(hc$NES_difference) == sign(hc$NES_natural), "Both, stronger in natural",
  ifelse(sig_n & sig_i & same & sig_d, "Both, stronger in the model",
  ifelse(sig_n & sig_i & same, "Both, similar",
  ifelse(sig_n & !sig_i & abs(hc$NES_induced) < 1, "Natural only (flat in the model)",
  ifelse(sig_n & !sig_i, "Natural only (weak trend in the model)",
  ifelse(sig_i & !sig_n & abs(hc$NES_natural) < 1, "Model only (flat in natural)",
  ifelse(sig_i & !sig_n, "Model only (weak trend in natural)", "Neither"))))))))
hc <- hc[order(hc$category, -abs(hc$NES_natural)), c("pathway", "category", "NES_natural", "padj_natural", "NES_induced", "padj_induced", "NES_difference", "padj_difference")]
print(table(hc$category)); print(hc[!hc$category %in% c("Both, similar", "Neither", "Both, stronger in natural"), 1:6])

# Figures for A-D
ms <- mare_tab[mare_tab$gene_set %in% c("Shared DEGs (same direction)", "Natural only (step 1)", "Steps 1-4"), ]
ms$gene_set <- factor(ms$gene_set, levels = c("Shared DEGs (same direction)", "Natural only (step 1)", "Steps 1-4"))
p5 <- ggplot(ms, aes(signature_score, median_ratio, colour = gene_set, shape = study)) +
  geom_hline(yintercept = c(0, 1), colour = "grey70", linetype = c("solid", "dashed")) +
  geom_line(data = ms[ms$study == "Induced", ], aes(group = gene_set), alpha = 0.4) +
  geom_point(size = 2.8) +
  ggrepel::geom_text_repel(data = ms[ms$gene_set == "Natural only (step 1)", ], aes(label = mare), size = 2.8, colour = "grey20", seed = 1, min.segment.length = 0.1) +
  scale_colour_viridis_d(end = 0.8, name = "Genes") + scale_shape_manual(values = c(Natural = 16, Induced = 17), name = "Mares") +
  labs(x = "Placentitis signature score (1 = typical natural positive control)",
       y = "Median change relative to the natural group change\n(1 = as large as in natural placentitis)",
       title = "Do the most affected induced mares show the natural-only genes?",
       caption = "Each point: one placentitis mare, change vs its own study's control mean, summarised over a gene set.\nIf natural-only genes were just stronger disease, they would rise with the score like the shared genes. Labels: horse ID / mare.") +
  theme_bw(base_size = 11) + theme(plot.caption.position = "plot", plot.caption = element_text(hjust = 0))
save_plot(p5, file.path(outdir, "severity_by_mare"), 10, 7)

hcp <- hc; hcp$label <- gsub("_", " ", tolower(hcp$pathway))
cat_cols <- c(`Both, similar` = "grey55", `Both, stronger in natural` = "#1b7a3e", `Both, stronger in the model` = "#7fbf7b",
              `Natural only (flat in the model)` = BLUE, `Natural only (weak trend in the model)` = "#9ec5f0",
              `Model only (flat in natural)` = ORANGE, `Model only (weak trend in natural)` = "#f5b08f",
              `Opposite directions` = "#b8235a", Neither = "grey85")
p6 <- ggplot(hcp, aes(NES_natural, NES_induced, colour = category)) +
  geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") + geom_abline(linetype = "dotted", colour = "grey60") +
  geom_point(size = 2.6) +
  ggrepel::geom_text_repel(data = hcp[hcp$category != "Neither", ], aes(label = label), size = 2.5, colour = "grey20", max.overlaps = Inf, seed = 1, min.segment.length = 0.2) +
  scale_colour_manual(values = cat_cols, name = NULL, drop = TRUE) +
  labs(x = "Normalised enrichment score, natural placentitis", y = "Normalised enrichment score, induced placentitis",
       title = "Hallmark pathways: shared, stronger, or specific?",
       caption = "Significant = GSEA padj <= 0.05. 'Stronger' = the difference between studies is also significant. 'Flat' = |NES| < 1 in the other study.") +
  theme_bw(base_size = 11) + theme(plot.caption.position = "plot", plot.caption = element_text(hjust = 0))
save_plot(p6, file.path(outdir, "hallmark_categories"), 11.5, 8.5)

# ---- Workbook ----
gcols <- c("gene", "human", "direction", "step_reached", "baseMean_nat", "log2FoldChange_nat", "padj_nat", "baseMean_ind", "log2FoldChange_ind", "padj_ind",
           "diff_log2FC", "diff_padj", "diff_padj_separate_fits", "expected_induced_log2FC", "severity_padj", "induced_flat_padj",
           "subsample_frac_natural_DE", "subsample_frac_natural_only", "ctrl_log2FC", "ctrl_padj", "induced_flat05_padj")
gt <- both[s1, gcols]; gt <- gt[order(-gt$step_reached, gt$padj_nat), ]
names(gt)[names(gt) == "human"] <- "human_symbol"
rnd <- function(d) { for (v in names(d)) if (is.numeric(d[[v]]) && !grepl("padj", v)) d[[v]] <- round(d[[v]], 3); d }
gt <- rnd(gt)
draws_tab <- data.frame(draw = seq_along(sub$draws),
  natural_controls = vapply(sub$draws, function(d) paste(d$nat_a, collapse = " "), ""),
  induced_controls = vapply(sub$draws, function(d) paste(d$ind_c, collapse = " "), ""),
  induced_placentitis = vapply(sub$draws, function(d) paste(d$ind_p, collapse = " "), ""))
meth <- data.frame(Item = c("Data", "Step 1", "Step 2", "Step 3", "Step 4", "Step 5", "Pathways (difference)", "Pathways (genes at each step)", "Not done", "A. Equivalence 0.5", "B. Severity by mare", "C. Read depth", "D. Hallmark categories"),
  Detail = c(sprintf("Natural: our positive (n = %d; mare 56 excluded) vs negative controls (n = %d), results of the main 5-group DESeq2 fit (min10 filter). Induced: El-Sheikh Ali et al. 2021 chorioallantois, reprocessed identically, O61/O62 labels corrected (6 vs 6). %s genes tested in both.", length(nat_g), length(nat_a), format(N, big.mark = ",")),
             summ$Criterion[1],
             sprintf("One DESeq2 fit of both studies' counts (%d samples), design ~ study + study:disease; contrast = natural disease effect minus induced disease effect. Sensitivity: z-test of the difference between the two separate fits' log2FC (SEs combined), BH over all genes; agreement in the Checks sheet.", ncol(cnt)),
             sprintf("If the model were the same disease at lower intensity, each gene's induced log2FC would be about k x its natural log2FC. k = median ratio over all natural DEGs (%.2f; natural-only genes included, which lowers k and makes the step harder to pass). Test: z = (induced log2FC - k x natural log2FC) / sqrt(SE_induced^2 + k^2 SE_natural^2), one-sided (induced smaller than expected), BH over natural DEGs. Also given: DESeq2 equivalence test that the induced change is under 2-fold (lfcThreshold = 1, altHypothesis = lessAbs).", k),
             sprintf("%d random draws: %d of our %d negative controls vs our %d positive controls, and %d vs %d of their mares; each study fitted separately (DESeq2 ~ group). A gene is natural-only in a draw if natural padj <= 0.05 and |log2FC| >= %g in the full-data direction, and induced is not significant in that direction at any fold change (strict). Passing = natural-only in >= %.0f%% of draws. Draws in the Subsample_draws sheet (seed 20261201).", ndraws, SUB_N, length(nat_a), length(nat_g), SUB_N, SUB_N, LFC, 100 * SUB_FRAC),
             "Natural controls vs induced controls from the combined fit (study coefficient). A difference here can come from stage of gestation, sampling site, breed/management or lab and library preparation, and they cannot be told apart. Treat as a caution flag rather than proof of a design effect.",
             "fgsea (fgseaMultilevel) on the interaction Wald statistic, human orthologs incl. LOC annotation, MSigDB Hallmark, GO BP, Reactome, WikiPathways; set size 15-500. NES > 0: higher in natural disease than in the model relative to each study's controls.",
             "fgsea::fora over-representation, up and down separately, universe = all genes tested in both studies with a human symbol; significant sets (padj <= 0.05) only.",
             "Adjusting for immune-cell scores: in our data, cell scores separate the 4 positive controls almost completely from the negative controls, so adjusting would remove the disease effect itself. Step 3 handles severity instead.",
             "DESeq2 equivalence test in the induced fit (lfcThreshold = 0.5, altHypothesis = lessAbs): the model's change is shown to be under 1.4-fold. Used as an alternative to the step 3 severity test.",
             "Per placentitis mare: log2(normalised count + 1) minus the mean of its own study's controls, divided by the natural group log2FC, median over each gene set. Induced mares compared by their signature score (our scale); Spearman correlation across the 6 induced mares.",
             "Reads counted to genes per sample. Samples above the lower study median were binomially thinned to it (seed 11), then each study was refitted as a 2-group DESeq2 model and natural-only genes recounted; compared with the same 2-group fits at original depth.",
             "From the per-study Hallmark GSEA and the GSEA of the difference: significant = padj <= 0.05; 'stronger' = the difference is also significant; 'flat' = |NES| < 1 in the other study."))
openxlsx::write.xlsx(list(Summary = summ, Checks = checks, Severity_scale = sev, Natural_only_genes = gt,
                          Unique_steps_1_to_4 = gt[gt$step_reached >= 4, ], Unique_all_5_steps = gt[gt$step_reached == 5, ],
                          Hallmark_three_way = rnd(hall), Pathways_difference = gd, ORA_by_step = ora,
                          Subsample_draws = draws_tab,
                          A_Equivalence_0.5 = eqtab, B_Severity_by_mare = mare_tab, B_Severity_correlation = sev_cor,
                          C_Read_depth = dtab, C_Depth_per_sample = dep, D_Hallmark_categories = rnd(hc), Methods = meth),
                     file.path(outdir, "natural_unique_genes.xlsx"))
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
message("Done.")
