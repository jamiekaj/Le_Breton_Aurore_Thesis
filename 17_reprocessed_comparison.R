# Natural (this study) vs induced (El-Sheikh Ali et al.) placentitis, with the 2021 raw reads
# reprocessed exactly like ours (follow-up ideas 1 and 2, 2026-11-13). Same genome (TB-T2T),
# same trimming/alignment/counting, same gene IDs, same DESeq2 settings and cut-offs, so the two
# caveats of the earlier comparison (different annotations, different DEG cut-offs) disappear.
#  1. DESeq2 on their chorioallantois samples (6 induced placentitis vs 6 controls)
#  2. Check: does the reprocessing reproduce their published DEG list?
#  3. Overlap with our positive vs negative controls at identical cut-offs; fold-change agreement
#  4. Rank-rank hypergeometric overlap (RRHO2-style, four quadrants): threshold-free comparison
#  5. Our placentitis signature score applied to their samples
#  6. Hallmark GSEA in both studies side by side
#  7. Cell-type marker scores (panels from 16_cell_types) in their samples
# Usage: Rscript 17_reprocessed_comparison.R COUNTS_DIR SAMPLES_TSV MAIN_RDS SIGNATURE_XLSX SUPP_XLSX CELLTYPE_XLSX
#                                            GENE_TSV ORTHOLOGS HUMAN_INFO LOC_XLSX GENESET_DIR THREADS OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 13)
counts_dir <- args[1]; samples_tsv <- args[2]; main_rds <- args[3]; sig_xlsx <- args[4]; supp <- args[5]
ct_xlsx <- args[6]; gene_tsv <- args[7]; orth <- args[8]; info <- args[9]; loc_xlsx <- args[10]
gs_dir <- args[11]; threads <- as.integer(args[12]); outdir <- args[13]
source("scripts/common.R"); source("scripts/enrich_common.R")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
BLUE <- "#2a78d6"; ORANGE <- "#eb6834"

# ---- 1. Their counts and DESeq2 ----
smp <- read.delim(samples_tsv)
fc <- lapply(smp$run, function(r) {
  d <- read.delim(file.path(counts_dir, paste0(r, ".featurecounts")), comment.char = "#", check.names = FALSE)
  setNames(d[[7]], d$Geneid)
})
stopifnot(all(sapply(fc, function(v) identical(names(v), names(fc[[1]])))))
cnt <- do.call(cbind, fc); colnames(cnt) <- smp$mare
smp$group <- factor(smp$group, levels = c("Control", "Placentitis"))
rownames(smp) <- smp$mare
keep <- rowSums(cnt >= 10) >= min(table(smp$group))     # same rule as our min10 filter
cnt_f <- cnt[keep, ]
dds <- DESeqDataSetFromMatrix(cnt_f, smp, design = ~ group)
dds <- DESeq(dds, parallel = threads > 1, BPPARAM = BiocParallel::MulticoreParam(threads), quiet = TRUE)
th <- as.data.frame(results(dds, contrast = c("group", "Placentitis", "Control"), alpha = PADJ))
th$gene <- rownames(th)
th$Class <- classify(th, LFC)
assign_qc <- data.frame(sample = smp$sample, run = smp$run, group = smp$group, total_reads_counted = colSums(cnt),
                        size_factor = round(sizeFactors(dds), 2))

# Our positive vs negative controls
x <- readRDS(main_rds); ou <- x$res$G_vs_A
ou <- ou[!duplicated(ou$gene), ]

# ---- 2. Reproduces their published list? ----
ch <- openxlsx::read.xlsx(supp, sheet = 1, startRow = 3)
sym <- grep("Sumbol|Symbol", colnames(ch), value = TRUE)[1]; lfc <- grep("^Log2", colnames(ch), value = TRUE)[1]
ch[[lfc]] <- suppressWarnings(as.numeric(ch[[lfc]]))
ch <- ch[!is.na(ch[[sym]]) & !is.na(ch[[lfc]]) & !duplicated(ch[[sym]]), ]
pub <- data.frame(gene = ch[[sym]], pub_lfc = ch[[lfc]])
m <- merge(pub, th[, c("gene", "log2FoldChange", "padj")], by = "gene")
repro <- data.frame(
  published_DEGs = nrow(pub), found_in_reprocessed_data = nrow(m),
  significant_here_padj05 = sum(!is.na(m$padj) & m$padj <= 0.05),
  significant_here_same_direction = sum(!is.na(m$padj) & m$padj <= 0.05 & sign(m$log2FoldChange) == sign(m$pub_lfc)),
  same_direction_any_p = sum(sign(m$log2FoldChange) == sign(m$pub_lfc), na.rm = TRUE),
  spearman_log2FC_published_vs_reprocessed = round(cor(m$pub_lfc, m$log2FoldChange, method = "spearman", use = "complete.obs"), 2),
  reprocessed_DEGs_padj05_no_FC_cutoff = sum(!is.na(th$padj) & th$padj <= 0.05),
  reprocessed_DEGs_padj05_absLFC2 = sum(th$Class != "Not-significant"))

# ---- 3. Overlap at identical cut-offs ----
both <- merge(ou[, c("gene", "log2FoldChange", "stat", "pvalue", "padj")], th[, c("gene", "log2FoldChange", "stat", "pvalue", "padj")],
              by = "gene", suffixes = c("_natural", "_induced"))
both <- both[!is.na(both$padj_natural) & !is.na(both$padj_induced), ]
sets <- function(d, s, l) list(up = d$gene[d[[paste0("padj_", s)]] <= PADJ & d[[paste0("log2FoldChange_", s)]] >= l],
                               dn = d$gene[d[[paste0("padj_", s)]] <= PADJ & d[[paste0("log2FoldChange_", s)]] <= -l])
ov <- do.call(rbind, lapply(c(2, 1, 0.5, 0), function(l) {
  a <- sets(both, "natural", l); b <- sets(both, "induced", l)
  same <- length(intersect(a$up, b$up)) + length(intersect(a$dn, b$dn))
  opp <- length(intersect(a$up, b$dn)) + length(intersect(a$dn, b$up))
  na <- length(c(a$up, a$dn)); nb <- length(c(b$up, b$dn)); N <- nrow(both)
  data.frame(cutoff_both_studies = sprintf("padj <= 0.05, |log2FC| >= %g", l), genes_tested_in_both = N,
             DEGs_natural = na, DEGs_induced = nb, shared_same_direction = same, shared_opposite = opp,
             natural_only = na - same - opp, induced_only = nb - same - opp,
             pct_of_natural_shared = round(100 * same / na, 1), pct_of_induced_shared = round(100 * same / nb, 1),
             jaccard_pct = round(100 * same / (na + nb - same - opp), 1),
             fold_over_chance = round((same + opp) / (na * nb / N), 1),
             pct_same_direction_among_shared = round(100 * same / (same + opp), 1))
}))
fc_cor <- data.frame(
  genes = c("All genes tested in both", "DE in either study (padj <= 0.05, |log2FC| >= 1)"),
  n = c(nrow(both), NA), spearman_log2FC = NA)
fc_cor$spearman_log2FC[1] <- round(cor(both$log2FoldChange_natural, both$log2FoldChange_induced, method = "spearman"), 2)
eith <- both$gene %in% unlist(c(sets(both, "natural", 1), sets(both, "induced", 1)))
fc_cor$n[2] <- sum(eith)
fc_cor$spearman_log2FC[2] <- round(cor(both$log2FoldChange_natural[eith], both$log2FoldChange_induced[eith], method = "spearman"), 2)

# Fold-change scatter
both$cls <- with(both, ifelse(padj_natural <= PADJ & abs(log2FoldChange_natural) >= 1 & padj_induced <= PADJ & abs(log2FoldChange_induced) >= 1,
                              ifelse(sign(log2FoldChange_natural) == sign(log2FoldChange_induced), "DE in both, same direction", "DE in both, opposite"),
                              ifelse(padj_natural <= PADJ & abs(log2FoldChange_natural) >= 1, "Natural only",
                                     ifelse(padj_induced <= PADJ & abs(log2FoldChange_induced) >= 1, "Induced only", "Neither"))))
both$cls <- factor(both$cls, levels = c("Neither", "Natural only", "Induced only", "DE in both, same direction", "DE in both, opposite"))
cl_cols <- c(Neither = "grey80", `Natural only` = BLUE, `Induced only` = ORANGE, `DE in both, same direction` = "#1b7a3e", `DE in both, opposite` = "#b8235a")
lab_g <- both[both$cls == "DE in both, opposite", ]
lab_g <- head(lab_g[order(-abs(lab_g$log2FoldChange_natural - lab_g$log2FoldChange_induced)), ], 15)
p1 <- ggplot(both[order(both$cls), ], aes(log2FoldChange_natural, log2FoldChange_induced, colour = cls)) +
  geom_hline(yintercept = 0, colour = "grey50") + geom_vline(xintercept = 0, colour = "grey50") +
  geom_point(size = 0.7, alpha = 0.7) +
  ggrepel::geom_text_repel(data = lab_g, aes(label = gene), size = 2.6, colour = "black", max.overlaps = Inf, seed = 1) +
  scale_colour_manual(values = cl_cols, name = "padj <= 0.05 and |log2FC| >= 1") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.4, size = 3.5,
           label = sprintf("All %s genes: Spearman ρ %.2f\nDE in either study (n = %s): ρ %.2f", format(nrow(both), big.mark = ","), fc_cor$spearman_log2FC[1],
                           format(fc_cor$n[2], big.mark = ","), fc_cor$spearman_log2FC[2])) +
  labs(x = "log2 fold change, natural placentitis (this study: pos. vs neg. controls)",
       y = "log2 fold change, induced placentitis\n(El-Sheikh Ali et al., reprocessed)",
       title = "Natural vs induced placentitis: gene-by-gene fold changes",
       caption = "Both data sets processed identically (TB-T2T, STAR, featureCounts, DESeq2).\nLabels: opposite-direction genes with the largest differences.") +
  theme_bw(base_size = 11) + guides(colour = guide_legend(override.aes = list(size = 3)))
save_plot(p1, file.path(outdir, "foldchange_natural_vs_induced"), 11, 8)

# Matched-cut-off Venn counts (for redrawing the sketch)
vv <- do.call(rbind, lapply(c(2, 1), function(l) {
  a <- sets(both, "natural", l); b <- sets(both, "induced", l)
  data.frame(cutoff = sprintf("|log2FC| >= %g", l),
             natural_only_up = length(setdiff(a$up, c(b$up, b$dn))), natural_only_down = length(setdiff(a$dn, c(b$up, b$dn))),
             shared_up = length(intersect(a$up, b$up)), shared_down = length(intersect(a$dn, b$dn)),
             opposite = length(intersect(a$up, b$dn)) + length(intersect(a$dn, b$up)),
             induced_only_up = length(setdiff(b$up, c(a$up, a$dn))), induced_only_down = length(setdiff(b$dn, c(a$up, a$dn))))
}))

# ---- 4. RRHO2-style rank-rank overlap ----
metric <- function(l, p) sign(l) * -log10(pmax(p, 1e-300))
ra <- rank(-metric(both$log2FoldChange_natural, both$pvalue_natural), ties.method = "first")
rb <- rank(-metric(both$log2FoldChange_induced, both$pvalue_induced), ties.method = "first")
N <- nrow(both); G <- 100; step <- ceiling(N / G); brk <- pmin(seq(step, N + step - 1, by = step), N); nb <- length(brk)
splitA <- sum(metric(both$log2FoldChange_natural, both$pvalue_natural) > 0)
splitB <- sum(metric(both$log2FoldChange_induced, both$pvalue_induced) > 0)
# counts[i, j] = genes with rank_a <= brk[i] and rank_b <= brk[j]
bi <- findInterval(ra - 1, brk) + 1; bj <- findInterval(rb - 1, brk) + 1
tab <- matrix(0, nb, nb); for (k in seq_len(N)) tab[bi[k], bj[k]] <- tab[bi[k], bj[k]] + 1
cum <- apply(apply(tab, 2, cumsum), 1, cumsum); cum <- t(cum)          # cum[i, j] = top-brk[i] (a) & top-brk[j] (b)
rr <- matrix(NA, nb, nb)
for (i in seq_len(nb)) for (j in seq_len(nb)) {
  ia <- brk[i]; jb <- brk[j]
  topA <- ia <= splitA; topB <- jb <= splitB
  # Quadrant: top (up) or bottom (down) of each list, measured from that end
  nA <- if (topA) ia else N - (if (i > 1) brk[i - 1] else 0)
  nB <- if (topB) jb else N - (if (j > 1) brk[j - 1] else 0)
  i0 <- if (i > 1) i - 1 else 0; j0 <- if (j > 1) j - 1 else 0
  ov_tt <- cum[i, j]
  ovl <- if (topA && topB) ov_tt
        else if (!topA && !topB) N - (if (i0 > 0) cum[i0, nb] else 0) - (if (j0 > 0) cum[nb, j0] else 0) + (if (i0 > 0 && j0 > 0) cum[i0, j0] else 0)
        else if (topA && !topB) cum[i, nb] - (if (j0 > 0) cum[i, j0] else 0)
        else cum[nb, j] - (if (i0 > 0) cum[i0, j] else 0)
  rr[i, j] <- -phyper(ovl - 1, nA, N - nA, nB, lower.tail = FALSE, log.p = TRUE) / log(10)
}
rrd <- expand.grid(i = seq_len(nb), j = seq_len(nb)); rrd$val <- as.vector(rr)
lo <- c(0, brk[-nb]); rrd$x <- (lo[rrd$i] + brk[rrd$i]) / 2; rrd$y <- (lo[rrd$j] + brk[rrd$j]) / 2
rrd$w <- (brk - lo)[rrd$i]; rrd$h <- (brk - lo)[rrd$j]
best <- c(up_up = max(rr[brk <= splitA, brk <= splitB]), down_down = max(rr[brk > splitA, brk > splitB]),
          up_down = max(rr[brk <= splitA, brk > splitB]), down_up = max(rr[brk > splitA, brk <= splitB]))
p2 <- ggplot(rrd, aes(x, y, fill = val)) + geom_tile(aes(width = w, height = h)) +
  geom_vline(xintercept = splitA, colour = "white", linewidth = 0.6) + geom_hline(yintercept = splitB, colour = "white", linewidth = 0.6) +
  scale_fill_viridis_c(name = "−log10 p\n(overlap)", end = 1) +
  scale_x_continuous(expand = c(0, 0), breaks = c(splitA / 2, splitA + (N - splitA) / 2), labels = c("Up in natural", "Down in natural")) +
  scale_y_continuous(expand = c(0, 0), breaks = c(splitB / 2, splitB + (N - splitB) / 2), labels = c("Up in induced", "Down in induced")) +
  coord_equal() +
  labs(x = sprintf("Natural placentitis: %s genes ranked from most up to most down", format(N, big.mark = ",")),
       y = "Induced placentitis: same genes ranked", title = "Rank-rank overlap (RRHO2)",
       caption = sprintf("Peak −log10 p: up/up %.0f, down/down %.0f, up/down %.0f, down/up %.0f.\nBright bottom-left and top-right = the two diseases change the same genes in the same direction.",
                         best[["up_up"]], best[["down_down"]], best[["up_down"]], best[["down_up"]])) +
  theme_minimal(base_size = 11) + theme(axis.text.y = element_text(angle = 90, hjust = 0.5))
save_plot(p2, file.path(outdir, "rrho_natural_vs_induced"), 8.5, 8)

# ---- 5. Our signature score in their samples ----
sg <- openxlsx::read.xlsx(sig_xlsx, sheet = "Signature_genes")
our_sc <- openxlsx::read.xlsx(sig_xlsx, sheet = "Scores")
vth <- assay(vst(dds, blind = TRUE))
up <- intersect(sg$gene[grepl("^Up", sg$direction)], rownames(vth)); dn <- intersect(sg$gene[grepl("^Down", sg$direction)], rownames(vth))
ctl <- smp$group == "Control"
shift <- vth - rowMeans(vth[, ctl])
raw_th <- colMeans(shift[up, ]) - colMeans(shift[dn, ])
# Put on our scale: our raw score uses the same definition (shift vs negative-control mean);
# 1 = distance from median negative control to median positive control in our data
den <- median(our_sc$raw[our_sc$SetLabel == "(G) Pos. ctrl."]) - median(our_sc$raw[our_sc$SetLabel == "(A) Neg. ctrl."])
th_sc <- data.frame(mare = smp$mare, group = smp$group, raw = round(raw_th, 3), Score_on_our_scale = round((raw_th - median(raw_th[ctl])) / den, 2))
sigcov <- data.frame(signature_genes_up = sum(grepl("^Up", sg$direction)), found_up = length(up),
                     signature_genes_down = sum(grepl("^Down", sg$direction)), found_down = length(dn))
pd <- rbind(data.frame(study = "Natural (this study)", group = our_sc$SetLabel, ID = our_sc$ID, Score = our_sc$Score),
            data.frame(study = "Induced (El-Sheikh Ali, reprocessed)", group = paste("Induced:", th_sc$group), ID = th_sc$mare, Score = th_sc$Score_on_our_scale))
pd <- pd[pd$ID != "56", ]
lvl <- c(sort(unique(our_sc$SetLabel[our_sc$ID != "56"])), "Induced: Control", "Induced: Placentitis")
pd$group <- factor(pd$group, levels = lvl)
set.seed(1); pd$xj <- as.numeric(pd$group) + runif(nrow(pd), -0.17, 0.17)
p3 <- ggplot(pd, aes(group, Score)) + geom_hline(yintercept = c(0, 1), colour = "grey70", linetype = c("solid", "dashed")) +
  geom_boxplot(outlier.shape = NA, width = 0.55, colour = "grey50") +
  geom_point(aes(xj, colour = study), size = 2) +
  ggrepel::geom_text_repel(aes(xj, label = ID), size = 2.2, colour = "grey20", seed = 1, max.overlaps = Inf, min.segment.length = 0.2, segment.size = 0.2) +
  scale_colour_manual(values = c(`Natural (this study)` = BLUE, `Induced (El-Sheikh Ali, reprocessed)` = ORANGE), name = NULL) +
  labs(x = NULL, y = "Placentitis signature score\n(0 = typical neg. ctrl., 1 = typical pos. ctrl.)",
       title = "Does induced placentitis carry the natural-placentitis signature?",
       caption = "Numbers: horse ID / mare. Induced-study scores use their own controls as 0 and our scale for 1. Mare 56 not shown.") +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom")
save_plot(p3, file.path(outdir, "signature_score_both_studies"), 12, 7)

# ---- 6. Hallmark GSEA, both studies ----
colls <- load_collections(gs_dir)
hmap <- build_human_map(gene_tsv, orth, info, loc_xlsx)
rk <- function(d) { d <- d[!is.na(d$stat), c("gene", "stat")]; d$human <- human_for(d$gene, hmap, "with_LOC")
  d <- d[!is.na(d$human), ]; d <- d[order(-abs(d$stat)), ]; d <- d[!duplicated(d$human), ]; setNames(d$stat, d$human) }
set.seed(1)
gs_n <- as.data.frame(fgsea::fgseaMultilevel(colls$HALLMARK, rk(ou), minSize = MIN_SIZE, maxSize = MAX_SIZE))[, c("pathway", "NES", "padj")]
set.seed(1)
gs_i <- as.data.frame(fgsea::fgseaMultilevel(colls$HALLMARK, rk(th), minSize = MIN_SIZE, maxSize = MAX_SIZE))[, c("pathway", "NES", "padj")]
hg <- merge(gs_n, gs_i, by = "pathway", suffixes = c("_natural", "_induced"))
hg$agreement <- with(hg, ifelse(padj_natural <= 0.05 & padj_induced <= 0.05, ifelse(sign(NES_natural) == sign(NES_induced), "Both, same direction", "Both, opposite"),
                         ifelse(padj_natural <= 0.05, "Natural only", ifelse(padj_induced <= 0.05, "Induced only", "Neither"))))
hg <- hg[order(-(hg$NES_natural + hg$NES_induced)), ]
hg$label <- gsub("_", " ", tolower(hg$pathway))
p4 <- ggplot(hg, aes(NES_natural, NES_induced, colour = agreement)) +
  geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") + geom_abline(linetype = "dotted", colour = "grey60") +
  geom_point(size = 2.4) + ggrepel::geom_text_repel(data = hg[hg$agreement != "Neither", ], aes(label = label), size = 2.5, colour = "grey20", max.overlaps = Inf, seed = 1, min.segment.length = 0.2) +
  scale_colour_manual(values = c(`Both, same direction` = "#1b7a3e", `Both, opposite` = "#b8235a", `Natural only` = BLUE, `Induced only` = ORANGE, Neither = "grey70"), name = "GSEA padj <= 0.05") +
  labs(x = "Normalised enrichment score, natural placentitis", y = "Normalised enrichment score, induced placentitis",
       title = "Hallmark pathways in natural vs induced placentitis", caption = "Labels: pathways significant in at least one study.") +
  theme_bw(base_size = 11)
save_plot(p4, file.path(outdir, "hallmark_NES_natural_vs_induced"), 11, 8.5)

# ---- 7. Cell-type marker scores in their samples ----
mk <- openxlsx::read.xlsx(ct_xlsx, sheet = "Markers"); pn <- openxlsx::read.xlsx(ct_xlsx, sheet = "Panels")
coh <- pn$cell_type[pn$coherent %in% TRUE]
zt <- (vth - rowMeans(vth[, ctl])) / pmax(apply(vth[, ctl], 1, sd), 0.1)
cth <- t(sapply(coh, function(p) { g <- intersect(mk$horse_gene[mk$cell_type == p], rownames(zt)); if (length(g) < 3) rep(NA, ncol(zt)) else colMeans(zt[g, , drop = FALSE]) }))
colnames(cth) <- smp$mare
ct_tests <- do.call(rbind, lapply(coh, function(p) data.frame(cell_type = p, median_control = round(median(cth[p, ctl]), 2), median_placentitis = round(median(cth[p, !ctl]), 2),
                                                                p = signif(suppressWarnings(wilcox.test(cth[p, !ctl], cth[p, ctl], exact = FALSE)$p.value), 2))))
ct_tests$padj_BH <- signif(p.adjust(ct_tests$p, "BH"), 2)
our_ct <- openxlsx::read.xlsx(ct_xlsx, sheet = "Groups_vs_negctrl")
our_g <- our_ct[our_ct$group == "(G) Pos. ctrl.", c("cell_type", "median_group")]
names(our_g)[2] <- "median_natural_pos_ctrl"
ct_tests <- merge(ct_tests, our_g, by = "cell_type", all.x = TRUE)

meth <- data.frame(Item = c("Their data", "Processing", "Their DE", "Our DE", "Genes compared", "Cut-offs", "Fold-change agreement", "RRHO2",
                            "Signature score", "Hallmark GSEA", "Cell types"),
  Detail = c("El-Sheikh Ali et al. (Biol Reprod 2021; 104:638-656), BioProject PRJNA613228 / GEO GSE147161: chorioallantois from 6 mares with experimentally induced placentitis and 6 gestation-matched controls (~290 days); paired-end 150 bp NovaSeq. Endometrium samples not used. GEO labels of O61 (Placentitis) and O62 (Control) are swapped here: only with the swap does the reprocessing reproduce the published DEG list (log2FC vs published: rho 0.99, slope 0.98, against 0.91 and 0.51 with the GEO labels; 2,417 vs 30 published DEGs significant). See 261113_ElSheikhAli_reanalysis/meta/LABEL_CORRECTION.txt",
             "Identical to our samples: Trimmomatic 0.40 (same adapters and settings), STAR 2.7.11b on TB-T2T, featureCounts 2.1.1 (-p -t exon -g gene_id). See 261113_ElSheikhAli_reanalysis/process_sample.sbatch",
             sprintf("DESeq2, ~ group, placentitis vs control; genes with >= 10 reads in >= %d samples", min(table(smp$group))),
             "Positive vs negative controls (G vs A), min10 filter, as in all our deliverables",
             "Genes tested in both data sets (same TB-T2T gene IDs, so no symbol matching is needed)",
             "The same cut-offs in both studies: padj <= 0.05 and |log2FC| >= 2 (our usual), 1, 0.5 or 0",
             "Spearman correlation of log2 fold changes",
             sprintf("Genes ranked by sign(log2FC) x -log10(p) in each study; hypergeometric overlap of the top/bottom of both lists on a %d x %d grid, four quadrants as in RRHO2 (Cahill et al. 2018). Implemented directly, not with the RRHO2 package", G, G),
             "Our signature genes (positive vs negative controls); raw score = mean shift of up genes minus mean shift of down genes relative to their controls' mean (VST); scaled with our positive-negative distance so 1 = typical natural positive control",
             "fgsea on the Wald statistic, MSigDB Hallmark, human orthologs, same settings as 08_pathways",
             "Coherent marker panels from 16_cell_types, z-scores relative to their controls"))
openxlsx::write.xlsx(list(Reproduces_published = repro, Overlap_same_cutoffs = ov, Venn_counts_matched = vv, Foldchange_agreement = fc_cor,
                          RRHO_peaks = data.frame(quadrant = names(best), peak_minus_log10_p = round(best)),
                          Signature_in_induced = th_sc, Signature_genes_found = sigcov,
                          Hallmark_both = hg[, c("pathway", "NES_natural", "padj_natural", "NES_induced", "padj_induced", "agreement")],
                          Cell_types_induced = ct_tests, Genes_both = both[, setdiff(colnames(both), "cls")],
                          Induced_DE_all_genes = th, Samples = assign_qc, Methods = meth),
                     file.path(outdir, "natural_vs_induced_reprocessed.xlsx"))
saveRDS(list(dds = dds, res = th), file.path(outdir, "induced_de.rds"))
print(repro); print(ov); print(fc_cor); print(best); print(th_sc); print(table(hg$agreement)); print(ct_tests)
message("Done.")
