# Independent recheck of the headline results (29 November 2026).
# Recomputes the reported numbers from the saved model fits and gene tables, not from the READMEs,
# and adds two checks not done before:
#   (1) a second test (per-gene Welch t-test on log2 normalised counts) for natural placentitis;
#   (2) leave-one-out over the four positive controls (refit without each case), for the main
#       comparison and for the natural-only gene lists. Subsampling could not test this (n = 4).
# Usage: Rscript 23_recheck.R PROJECT_DIR OUTDIR THREADS
suppressMessages({ library(DESeq2); library(openxlsx); library(BiocParallel) })
a <- commandArgs(TRUE); P <- a[1]; out <- a[2]; th <- as.integer(a[3]); dir.create(out, showWarnings = FALSE)
PADJ <- 0.05; LFC <- 2
de <- function(p, l, t = LFC) !is.na(p) & !is.na(l) & p <= PADJ & abs(l) >= t
rows <- list()
chk <- function(item, reported, recomputed) {
  rows[[length(rows) + 1]] <<- data.frame(Item = item, Reported = as.character(reported), Recomputed = as.character(recomputed))
  cat(sprintf("%-62s reported %-14s recomputed %s\n", item, reported, recomputed))
}
f2 <- function(x) formatC(x, format = "f", digits = 2)
pct <- function(x) paste0(formatC(100 * x, format = "f", digits = 1), "%")

# ---- 1. Main model ----
m <- readRDS(file.path(P, "261023_Update/results/main_min10/main_de.rds")); dds <- m$dds
grp <- as.character(dds$Letter)
chk("Mares per group A/C/E/F/G", "11/12/7/8/4", paste(table(factor(grp, c("A", "C", "E", "F", "G"))), collapse = "/"))
chk("min10 filter: every gene >= 10 reads in >= 4 mares", "yes", min(rowSums(counts(dds) >= 10)) >= 4)
res <- function(n, r) results(dds, contrast = c("Letter", n, r), alpha = PADJ)
for (n in c("G", "F", "C", "E")) {
  r <- res(n, "A"); d <- de(r$padj, r$log2FoldChange)
  rep <- c(G = "3862 (2281 up)", F = "287 (272 up)", C = "10 (9 up)", E = "3 (2 up)")[n]
  chk(paste0(n, " vs A DEGs (padj <= 0.05, |log2FC| >= 2)"), rep, sprintf("%d (%d up)", sum(d), sum(d & r$log2FoldChange > 0)))
}
rG <- as.data.frame(res("G", "A")); rG$gene <- rownames(rG); dG <- de(rG$padj, rG$log2FoldChange)
chk("G vs A DEGs with baseMean >= 10, main 5-group model (for reference)", "-",
    sprintf("%d / %d", sum(dG & rG$baseMean >= 10 & rG$log2FoldChange > 0), sum(dG & rG$baseMean >= 10 & rG$log2FoldChange < 0)))

# Signature genes come from a separate fit of the A and G mares only (05_signature.R)
dag <- dds[, grp %in% c("A", "G")]; dag$Letter <- droplevels(dag$Letter); design(dag) <- ~ Letter
dag <- DESeq(dag, quiet = TRUE); ra <- results(dag, contrast = c("Letter", "G", "A"), alpha = PADJ)
da <- de(ra$padj, ra$log2FoldChange) & ra$baseMean >= 10
chk("Signature genes up / down (A vs G-only fit, baseMean >= 10)", "2029 / 1323", sprintf("%d / %d", sum(da & ra$log2FoldChange > 0), sum(da & ra$log2FoldChange < 0)))

# ---- 2. Second test for G vs A: Welch t-test on log2 normalised counts ----
ln <- log2(counts(dds, normalized = TRUE) + 1); g1 <- ln[, grp == "G"]; g0 <- ln[, grp == "A"]
md <- rowMeans(g1) - rowMeans(g0); se <- sqrt(apply(g1, 1, var) / ncol(g1) + apply(g0, 1, var) / ncol(g0))
v1 <- apply(g1, 1, var) / ncol(g1); v0 <- apply(g0, 1, var) / ncol(g0)
dfw <- (v1 + v0)^2 / (v1^2 / (ncol(g1) - 1) + v0^2 / (ncol(g0) - 1))
pw <- 2 * pt(-abs(md / se), dfw); pw[!is.finite(pw)] <- NA; qw <- p.adjust(pw, "BH")
agree <- dG & !is.na(qw) & qw <= PADJ & sign(md) == sign(rG$log2FoldChange)
chk("DESeq2 G vs A DEGs also significant by Welch t (BH <= 0.05), same sign", "(new check)", sprintf("%d of %d (%s)", sum(agree), sum(dG), pct(mean(agree[dG]))))
chk("Same sign by Welch, any p (DESeq2 DEGs)", "(new check)", pct(mean(sign(md[dG]) == sign(rG$log2FoldChange[dG]))))
chk("Spearman, Welch mean difference vs DESeq2 log2FC (all genes)", "(new check)", f2(cor(md, rG$log2FoldChange, method = "spearman", use = "complete.obs")))

# ---- 3. Natural vs induced ----
ind <- readRDS(file.path(P, "261023_Update/results/inter_study_reprocessed_min10/induced_de.rds")); ri <- ind$res
ri <- ri[!duplicated(ri$gene), ]; rn <- rG[!duplicated(rG$gene), ]
b <- merge(rn[, c("gene", "log2FoldChange", "lfcSE", "padj")], ri[, c("gene", "log2FoldChange", "lfcSE", "padj")], by = "gene", suffixes = c("_n", "_i"))
chk("Genes in both before dropping NA padj (for reference)", "-", nrow(b))
b <- b[!is.na(b$padj_n) & !is.na(b$padj_i), ]   # as in 18_natural_unique.R: genes tested in both
chk("Genes tested in both studies", "18834", nrow(b))
nd <- de(b$padj_n, b$log2FoldChange_n); idd <- de(b$padj_i, b$log2FoldChange_i); sh <- nd & idd
same <- sh & sign(b$log2FoldChange_n) == sign(b$log2FoldChange_i)
chk("Natural DEGs / induced DEGs (genes in both)", "3120 / 1042", sprintf("%d / %d", sum(nd), sum(idd)))
chk("% of induced DEGs also DE in natural", "74%", pct(sum(sh) / sum(idd)))
chk("% same direction among shared DEGs", "98.7%", pct(sum(same) / sum(sh)))
chk("Spearman log2FC, all genes in both", "0.63", f2(cor(b$log2FoldChange_n, b$log2FoldChange_i, method = "spearman", use = "complete.obs")))
e1 <- de(b$padj_n, b$log2FoldChange_n, 1) | de(b$padj_i, b$log2FoldChange_i, 1)
chk("Spearman log2FC, genes DE in either (|log2FC| >= 1)", "0.74 (n = 6992)", sprintf("%s (n = %d)", f2(cor(b$log2FoldChange_n[e1], b$log2FoldChange_i[e1], method = "spearman")), sum(e1)))
k <- median(b$log2FoldChange_i[nd] / b$log2FoldChange_n[nd])
chk("Severity factor k (median induced/natural, natural DEGs)", "0.40", f2(k))
chk("k from shared DEGs only / regression through origin", "(alternatives)", sprintf("%s / %s", f2(median(b$log2FoldChange_i[sh] / b$log2FoldChange_n[sh])),
    f2(coef(lm(log2FoldChange_i ~ 0 + log2FoldChange_n, data = b[nd, ])))))

# ---- 4. The five steps ----
s1 <- nd & !idd
chk("Step 1: natural-only genes (up / down)", "2339 (1113 / 1226)", sprintf("%d (%d / %d)", sum(s1), sum(s1 & b$log2FoldChange_n > 0), sum(s1 & b$log2FoldChange_n < 0)))
dc <- readRDS(file.path(P, "261201_meeting_output/cache/combined_dds.rds"))
it <- as.data.frame(results(dc, contrast = list("studyNatural.diseasePlacentitis", "studyInduced.diseasePlacentitis"), alpha = PADJ)); it$gene <- rownames(it)
ct <- as.data.frame(results(dc, name = "study_Natural_vs_Induced", alpha = PADJ)); ct$gene <- rownames(ct)
b$diff <- it$log2FoldChange[match(b$gene, it$gene)]; b$diff_padj <- it$padj[match(b$gene, it$gene)]
s2 <- s1 & de(b$diff_padj, b$diff, 1) & sign(b$diff) == sign(b$log2FoldChange_n)
chk("Step 2: + interaction significant, >= 2-fold, natural direction", "1394", sum(s2))
sev <- function(kk) { z <- sign(b$log2FoldChange_n) * (b$log2FoldChange_i - kk * b$log2FoldChange_n) / sqrt(b$lfcSE_i^2 + kk^2 * b$lfcSE_n^2)
  q <- rep(NA, nrow(b)); q[nd] <- p.adjust(pnorm(z[nd]), "BH"); !is.na(q) & q <= PADJ }
s3 <- s2 & sev(k)
chk("Step 3: + not explained by severity (k as computed)", "199", sum(s3))
x <- read.xlsx(file.path(P, "261201_meeting_output/natural_unique_genes.xlsx"), sheet = "Natural_only_genes")
st <- x$step_reached; names(st) <- x$gene
chk("Steps reached in saved table (>=1/2/3/4/5)", "2339/1394/199/188/44", paste(sapply(1:5, function(i) sum(st >= i, na.rm = TRUE)), collapse = "/"))
chk("Step-3 gene set identical to saved table", "yes", identical(sort(b$gene[s3]), sort(names(st)[st >= 3])))
chk("Controls differ (study coefficient, padj <= 0.05, |log2FC| >= 1)", "3887 of 18834", sprintf("%d of %d", sum(de(ct$padj, ct$log2FoldChange, 1)), nrow(ct)))
g44 <- names(st)[st >= 5]; g188 <- names(st)[st >= 4]
for (kk in c(0.30, 0.35, 0.40, 0.45, 0.50)) {
  p3 <- sev(kk); s3k <- s2 & p3
  chk(sprintf("k sensitivity, k = %.2f: steps 1-3 genes; of the 44, still pass step 3", kk), "(new check)",
      sprintf("%d; %d of 44", sum(s3k), sum(b$gene[s3k] %in% g44)))
}

# ---- 5. Leave one positive control out ----
bp <- MulticoreParam(th); ids <- colnames(dds)[grp == "G"]; full <- rG; fullDE <- dG
loo <- do.call(rbind, lapply(ids, function(id) {
  d <- dds[, colnames(dds) != id]; d$Letter <- droplevels(d$Letter)
  d <- DESeq(d, parallel = TRUE, BPPARAM = bp, quiet = TRUE)
  r <- as.data.frame(results(d, contrast = c("Letter", "G", "A"), alpha = PADJ)); r <- r[rownames(full), ]
  dl <- de(r$padj, r$log2FoldChange); sig_same <- !is.na(r$padj) & r$padj <= PADJ & sign(r$log2FoldChange) == sign(full$log2FoldChange)
  keep44 <- rownames(full) %in% g44; keep188 <- rownames(full) %in% g188
  data.frame(left_out = id, DEGs = sum(dl), full_DEGs_still_DE = sum(dl & fullDE & sign(r$log2FoldChange) == sign(full$log2FoldChange)),
             full_DEGs_still_padj05_same_sign = sum(sig_same & fullDE),
             rho_log2FC_vs_full = round(cor(r$log2FoldChange, full$log2FoldChange, method = "spearman", use = "complete.obs"), 3),
             of44_still_DE = sum(dl[keep44] & sign(r$log2FoldChange[keep44]) == sign(full$log2FoldChange[keep44])),
             of44_padj05_same_sign = sum(sig_same[keep44]),
             of188_still_DE = sum(dl[keep188] & sign(r$log2FoldChange[keep188]) == sign(full$log2FoldChange[keep188])),
             of188_padj05_same_sign = sum(sig_same[keep188]))
}))
cat("\nLeave-one-out (positive controls):\n"); print(loo, row.names = FALSE)
for (i in seq_len(nrow(loo))) chk(paste("Leave out mare", loo$left_out[i], ": DEGs; full DEGs kept; 44 kept (DE / padj<=0.05)"), "(new check)",
  sprintf("%d; %d of %d; %d / %d of 44", loo$DEGs[i], loo$full_DEGs_still_DE[i], sum(fullDE), loo$of44_still_DE[i], loo$of44_padj05_same_sign[i]))

# ---- 6. Gestation and delivery ----
gr <- readRDS(file.path(P, "261201_meeting_output/flag/reprocessed_reference/gestation_reference.rds")); g <- gr$g
for (kx in c("R1", "R2", "R4", "R3")) {
  l <- g[[paste0(kx, "_log2FC")]]; p <- g[[paste0(kx, "_padj")]]; s <- de(p, l, 1) & !is.na(g$ctl)
  rep <- c(R1 = "0.04 / 0.25", R2 = "0.24 / 0.38", R4 = "-0.02 / -0.16", R3 = "0.88 / 0.81")[kx]
  chk(paste("rho, control difference vs", kx, "(all / clean genes)"), rep,
      sprintf("%s / %s", f2(cor(g$ctl[s], l[s], method = "spearman")), f2(cor(g$ctl[s & !g$placentitis_any], l[s & !g$placentitis_any], method = "spearman"))))
}
s <- de(g$R3_padj, g$R3_log2FC, 1) & !is.na(g$ctl)
chk("R3 DEGs: control difference in the same direction", "95% (95.2% of 2,748)", sprintf("%s of %d", pct(mean(sign(g$ctl[s]) == sign(g$R3_log2FC[s]))), sum(s)))
s <- de(g$R3_padj, g$R3_log2FC, 1) & de(g$ctl_padj, g$ctl, 1)
chk("R3 DEGs where controls also differ significantly: % same direction", "(new check)", pct(mean(sign(g$ctl[s]) == sign(g$R3_log2FC[s]))))
sc <- gr$sc
for (st_ in c("R1_clean", "R4_clean")) {
  a_ <- sc[sc$set == st_ & sc$study == "This study", ]
  chk(paste("Clean gestation score, G vs A Wilcoxon,", st_), c(R1_clean = "0.65", R4_clean = "0.56")[st_],
      f2(wilcox.test(a_$score[a_$group == "G"], a_$score[a_$group == "A"], exact = FALSE)$p.value))
}

write.xlsx(list(Recheck = do.call(rbind, rows), Leave_one_out = loo), file.path(out, "recheck_results.xlsx"))
cat("\nWritten:", file.path(out, "recheck_results.xlsx"), "\n")
