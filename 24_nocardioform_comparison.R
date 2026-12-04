# A second naturally occurring placentitis: El-Sheikh Ali et al. 2021 nocardioform placentitis
# (GSE154637), raw reads reprocessed exactly like ours (261201_nocardioform_reanalysis/).
# 12 term chorioallantois samples: 4 normal postpartum controls (CRL), and from 4 mares with
# nocardioform placentitis, the lesion margin (NPL) and a normal-looking region (NPN).
# Both groups are delivered at term, like ours, so delivery does not confound NPL vs CRL
# (unlike the induced study, whose placentas were collected before labour).
#  1. DESeq2: NPL vs CRL (main) and NPN vs CRL, same filter and cut-offs as ours
#  2. Our signature score in their samples
#  3. Gene-by-gene agreement with our natural placentitis, next to the induced study
#  4. The natural-only gene lists (step 1, steps 1-4, all 5 steps): do they also change in
#     nocardioform placentitis? Also the 10 opposite-direction (delivery) genes
#  5. Hallmark GSEA: natural vs nocardioform
# Usage (from 261023_Update/): Rscript scripts/24_nocardioform_comparison.R COUNTS_DIR SAMPLES_TSV OUTDIR THREADS
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4)
counts_dir <- args[1]; samples_tsv <- args[2]; outdir <- args[3]; threads <- as.integer(args[4])
source("scripts/common.R"); source("scripts/enrich_common.R")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
NV <- "../261113_results/18_Natural_vs_induced_reprocessed/natural_vs_induced_reprocessed.xlsx"
GRP <- c(A = "N-CONT", C = "UPA", E = "UD", F = "VD", G = "P-CONT")
GCOL <- setNames(scales::hue_pal()(5), GRP)
out <- list()

# ---- 1. Counts and DESeq2 ----
smp <- read.delim(samples_tsv)
fc <- lapply(smp$sample, function(s) {
  d <- read.delim(file.path(counts_dir, paste0(s, ".featurecounts")), comment.char = "#", check.names = FALSE)
  setNames(d[[7]], d$Geneid)
})
stopifnot(all(sapply(fc, function(v) identical(names(v), names(fc[[1]])))))
cnt <- do.call(cbind, fc); colnames(cnt) <- smp$sample
smp$group <- factor(smp$group, levels = c("CRL", "NPL", "NPN")); rownames(smp) <- smp$sample
qc <- data.frame(sample = smp$sample, group = smp$group, reads_counted = colSums(cnt))
assign_files <- file.path(counts_dir, paste0(smp$sample, ".featurecounts.summary"))
qc$assigned_pct <- sapply(assign_files, function(f) { d <- read.delim(f); round(100 * d[d$Status == "Assigned", 2] / sum(d[, 2]), 1) })
print(qc)
keep <- rowSums(cnt >= 10) >= 4                               # same rule as our min10 filter (smallest group = 4)
dds <- DESeqDataSetFromMatrix(cnt[keep, ], smp, design = ~ group)
dds <- DESeq(dds, parallel = threads > 1, BPPARAM = BiocParallel::MulticoreParam(threads), quiet = TRUE)
res_np <- function(num) { r <- as.data.frame(results(dds, contrast = c("group", num, "CRL"), alpha = PADJ)); r$gene <- rownames(r)
  r$Class <- classify(r, LFC); r$Class_fc1 <- classify(r, LFC_LOOSE); r[order(r$padj), c("gene", setdiff(names(r), "gene"))] }
npl <- res_np("NPL"); npn <- res_np("NPN")
deg_tab <- data.frame(comparison = c("NPL vs CRL", "NPN vs CRL"),
  up_4fold = c(sum(npl$Class == "Up-regulated"), sum(npn$Class == "Up-regulated")),
  down_4fold = c(sum(npl$Class == "Down-regulated"), sum(npn$Class == "Down-regulated")),
  up_2fold = c(sum(npl$Class_fc1 == "Up-regulated"), sum(npn$Class_fc1 == "Up-regulated")),
  down_2fold = c(sum(npl$Class_fc1 == "Down-regulated"), sum(npn$Class_fc1 == "Down-regulated")),
  published_DEGs_Cuffdiff = c(2892, NA))
print(deg_tab)
vsd <- vst(dds, blind = TRUE)
pp <- plotPCA(vsd, intgroup = "group", returnData = TRUE, ntop = 500); pv <- round(100 * attr(pp, "percentVar"))
p <- ggplot(pp, aes(PC1, PC2, colour = group)) +
  stat_ellipse(aes(fill = group), geom = "polygon", type = "norm", level = 0.95, alpha = 0.08) +
  geom_point(size = 3.5) + ggrepel::geom_text_repel(aes(label = name), size = 3, seed = 1, show.legend = FALSE) +
  scale_colour_viridis_d(end = 0.85, name = NULL, labels = c("Control (postpartum)", "Nocardioform: lesion margin", "Nocardioform: normal-looking")) +
  scale_fill_viridis_d(end = 0.85, guide = "none") +
  labs(x = paste0("PC1: ", pv[1], "% variance"), y = paste0("PC2: ", pv[2], "% variance"),
       title = "Nocardioform placentitis samples (GSE154637, reprocessed)", caption = "500 most variable genes (VST). Ellipses: 95% per group.") +
  theme_bw(base_size = 12) + theme(legend.position = "top")
save_plot(p, file.path(outdir, "nocardioform_PCA"), 8.5, 6.5)

# ---- 2. Our signature score in their samples (same method as for the induced study) ----
sg <- openxlsx::read.xlsx("results/signature_min10/signature_results.xlsx", "Signature_genes")
our <- openxlsx::read.xlsx("results/signature_min10/signature_results.xlsx", "Scores")
v <- assay(vsd)
up <- intersect(sg$gene[grepl("^Up", sg$direction)], rownames(v)); dn <- intersect(sg$gene[grepl("^Down", sg$direction)], rownames(v))
ctl <- smp$group == "CRL"
shift <- v - rowMeans(v[, ctl])
raw_np <- colMeans(shift[up, ]) - colMeans(shift[dn, ])
den <- median(our$raw[our$SetLabel == "(G) Pos. ctrl."]) - median(our$raw[our$SetLabel == "(A) Neg. ctrl."])
np_sc <- data.frame(sample = smp$sample, group = as.character(smp$group), Score = (raw_np - median(raw_np[ctl])) / den)
out$signature_score <- cbind(np_sc, signature_genes_found_up = length(up), of_up = sum(grepl("^Up", sg$direction)),
                             found_down = length(dn), of_down = sum(grepl("^Down", sg$direction)))
ind_sc <- openxlsx::read.xlsx(NV, "Signature_in_induced")
print(names(ind_sc))
our$Letter <- ifelse(grepl("^\\([A-G]\\)", our$SetLabel), substr(our$SetLabel, 2, 2), NA)
our <- our[our$Letter %in% names(GRP) & our$ID != 56, ]
scol <- intersect(c("Score_on_our_scale", "Score"), names(ind_sc))[1]; gcol <- intersect(c("group", "Group"), names(ind_sc))[1]
idcol <- intersect(c("mare", "ID", "sample"), names(ind_sc))[1]
pd <- rbind(data.frame(set = paste0("This study: ", GRP[our$Letter]), ID = as.character(our$ID), Score = our$Score, study = "Natural ascending (this study)"),
            data.frame(set = paste0("Induced: ", ind_sc[[gcol]]), ID = as.character(ind_sc[[idcol]]), Score = ind_sc[[scol]], study = "Induced ascending (El-Sheikh Ali 2021)"),
            data.frame(set = c(CRL = "Nocardioform study: control", NPL = "Nocardioform: lesion margin", NPN = "Nocardioform: normal-looking")[np_sc$group],
                       ID = np_sc$sample, Score = np_sc$Score, study = "Natural nocardioform (El-Sheikh Ali 2021)"))
lv <- c(paste0("This study: ", GRP), paste0("Induced: ", sort(unique(ind_sc[[gcol]]))), "Nocardioform study: control", "Nocardioform: normal-looking", "Nocardioform: lesion margin")
pd$set <- factor(pd$set, levels = lv)
set.seed(1); pd$xj <- as.numeric(pd$set) + runif(nrow(pd), -0.16, 0.16)
SCOL <- c(`Natural ascending (this study)` = "#3B528B", `Induced ascending (El-Sheikh Ali 2021)` = "#21908C", `Natural nocardioform (El-Sheikh Ali 2021)` = "#B8A400")
p <- ggplot(pd, aes(set, Score)) + geom_blank() + geom_hline(yintercept = c(0, 1), colour = "grey70", linetype = c("solid", "dashed")) +
  geom_boxplot(outlier.shape = NA, width = 0.55, colour = "grey50") + geom_point(aes(xj, colour = study), size = 2.2) +
  ggrepel::geom_text_repel(aes(xj, label = ID), size = 2.2, colour = "grey20", seed = 1, max.overlaps = Inf, min.segment.length = 0.2, segment.size = 0.2) +
  scale_colour_manual(values = SCOL, name = NULL) +
  labs(x = NULL, y = "Placentitis signature score\n(0 = each study's own controls, 1 = typical P-CONT)",
       title = "Does nocardioform placentitis carry the natural ascending-placentitis signature?",
       caption = "Other studies: 0 = their own controls; 1 = the distance from N-CONT to P-CONT in this study. Labels: mare / sample ID.") +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom")
save_plot(p, file.path(outdir, "signature_score_three_studies"), 13, 7.5)

# ---- 3. Gene-by-gene agreement ----
nat <- openxlsx::read.xlsx("results/main_min10/G_vs_A/261023_G_vs_A.xlsx", "All_Genes")
gb <- openxlsx::read.xlsx(NV, "Genes_both")
m <- merge(nat[, c("gene", "log2FoldChange", "padj", "stat")], npl[, c("gene", "log2FoldChange", "padj", "stat")], by = "gene", suffixes = c("_nat", "_noc"))
m <- merge(m, gb[, c("gene", "log2FoldChange_induced", "padj_induced")], by = "gene", all.x = TRUE)
m <- m[!is.na(m$padj_nat) & !is.na(m$padj_noc), ]
de <- function(p, l, k = 1) !is.na(p) & p <= PADJ & abs(l) >= k
rho <- function(a, b) suppressWarnings(cor(a, b, method = "spearman", use = "complete.obs"))
three <- !is.na(m$log2FoldChange_induced)
eith_n <- de(m$padj_nat, m$log2FoldChange_nat) | de(m$padj_noc, m$log2FoldChange_noc)
eith_i <- de(m$padj_nat, m$log2FoldChange_nat) | de(m$padj_induced, m$log2FoldChange_induced)
agree <- data.frame(
  comparison = c("Natural ascending vs nocardioform (lesion)", "Natural ascending vs induced ascending", "Induced ascending vs nocardioform (lesion)"),
  genes_all3 = sum(three),
  rho_all_genes = c(rho(m$log2FoldChange_nat[three], m$log2FoldChange_noc[three]), rho(m$log2FoldChange_nat[three], m$log2FoldChange_induced[three]),
                    rho(m$log2FoldChange_induced[three], m$log2FoldChange_noc[three])),
  rho_DE_in_either = c(rho(m$log2FoldChange_nat[eith_n & three], m$log2FoldChange_noc[eith_n & three]),
                       rho(m$log2FoldChange_nat[eith_i & three], m$log2FoldChange_induced[eith_i & three]), NA))
ov <- function(pa, la, pb, lb) { a <- de(pa, la, LFC); b <- de(pb, lb, LFC); data.frame(DE_first = sum(a), DE_second = sum(b),
  DE_both = sum(a & b), pct_of_second_DE_in_first = round(100 * sum(a & b) / sum(b), 1),
  pct_same_direction = round(100 * mean(sign(la[a & b]) == sign(lb[a & b])), 1)) }
agree <- cbind(agree, rbind(ov(m$padj_nat, m$log2FoldChange_nat, m$padj_noc, m$log2FoldChange_noc),
                            ov(m$padj_nat[three], m$log2FoldChange_nat[three], m$padj_induced[three], m$log2FoldChange_induced[three]),
                            ov(m$padj_induced[three], m$log2FoldChange_induced[three], m$padj_noc[three], m$log2FoldChange_noc[three])))
agree$slope_second_on_first_DE_both <- NA
print(agree); out$agreement <- agree
xx <- m$log2FoldChange_nat; yy <- m$log2FoldChange_noc
dn_ <- de(m$padj_nat, xx); dc_ <- de(m$padj_noc, yy)
m$cls <- factor(ifelse(dn_ & dc_, ifelse(sign(xx) == sign(yy), "DE in both, same direction", "DE in both, opposite"),
                ifelse(dn_, "This study only", ifelse(dc_, "Nocardioform only", "Neither"))),
                levels = c("Neither", "This study only", "Nocardioform only", "DE in both, same direction", "DE in both, opposite"))
VIR <- viridisLite::viridis(4, end = 0.85)
CL <- c(Neither = "grey90", `This study only` = VIR[2], `Nocardioform only` = VIR[4], `DE in both, same direction` = VIR[3], `DE in both, opposite` = VIR[1])
p <- ggplot(m[order(m$cls), ], aes(log2FoldChange_nat, log2FoldChange_noc, colour = cls)) +
  geom_hline(yintercept = 0, colour = "grey50") + geom_vline(xintercept = 0, colour = "grey50") +
  geom_hline(yintercept = c(-1, 1), colour = "grey60", linetype = "dotted", linewidth = 0.4) +
  geom_vline(xintercept = c(-1, 1), colour = "grey60", linetype = "dotted", linewidth = 0.4) +
  geom_point(size = 0.7, alpha = 0.75) + scale_colour_manual(values = CL, name = "padj ≤ 0.05 and |log2FC| ≥ 1") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.4, size = 3.5,
           label = sprintf("All %s genes: Spearman ρ %.2f\nDE in either study (n = %s): ρ %.2f", format(nrow(m), big.mark = ","),
                           rho(xx, yy), format(sum(eith_n), big.mark = ","), rho(xx[eith_n], yy[eith_n]))) +
  labs(x = "log2 fold change, natural ascending placentitis (this study: P-CONT vs N-CONT)",
       y = "log2 fold change, nocardioform placentitis\n(lesion margin vs postpartum controls; GSE154637, reprocessed)") +
  theme_bw(base_size = 11) + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)))
save_plot(p, file.path(outdir, "foldchange_natural_vs_nocardioform"), 11, 8)

# ---- 4. Natural-only genes: do they also change in nocardioform placentitis? ----
nu <- "../261201_meeting_output/natural_unique_genes.xlsx"
sets <- list(`Natural only (step 1)` = openxlsx::read.xlsx(nu, "Natural_only_genes")$gene,
             `Steps 1-4` = openxlsx::read.xlsx(nu, "Unique_steps_1_to_4")$gene,
             `All 5 steps (final list)` = openxlsx::read.xlsx(nu, "Unique_all_5_steps")$gene)
shared <- m$gene[de(m$padj_nat, m$log2FoldChange_nat, LFC) & de(m$padj_induced, m$log2FoldChange_induced, LFC) &
                 sign(m$log2FoldChange_nat) == sign(m$log2FoldChange_induced)]
sets <- c(list(`Shared with induced (reference)` = shared), sets)
OPP10 <- c("SPINK9", "SDR9C7", "TMPRSS11E", "HHIPL2", "LTF", "RBP4", "SDCBP2", "PADI2", "LOC111768185", "TPPP2")
sets$`10 opposite-direction genes (Table 4.14)` <- OPP10
set.seed(1); sets$`Random genes (background)` <- sample(m$gene[de(m$padj_nat, m$log2FoldChange_nat, LFC)], 500)
gs_tab <- do.call(rbind, lapply(names(sets), function(s) {
  d <- m[m$gene %in% sets[[s]], ]
  r_noc <- d$log2FoldChange_noc / d$log2FoldChange_nat; r_ind <- d$log2FoldChange_induced / d$log2FoldChange_nat
  data.frame(gene_set = s, genes = length(sets[[s]]), testable = nrow(d),
             noc_same_direction_pct = round(100 * mean(sign(d$log2FoldChange_noc) == sign(d$log2FoldChange_nat)), 1),
             noc_significant_same_dir_pct = round(100 * mean(d$padj_noc <= PADJ & sign(d$log2FoldChange_noc) == sign(d$log2FoldChange_nat), na.rm = TRUE), 1),
             noc_median_ratio = round(median(r_noc), 2),
             ind_same_direction_pct = round(100 * mean(sign(d$log2FoldChange_induced) == sign(d$log2FoldChange_nat), na.rm = TRUE), 1),
             ind_median_ratio = round(median(r_ind, na.rm = TRUE), 2),
             sign_test_p_noc = signif(binom.test(sum(sign(d$log2FoldChange_noc) == sign(d$log2FoldChange_nat)), nrow(d))$p.value, 2))
}))
print(gs_tab); out$natural_only_genes <- gs_tab
fin <- m[m$gene %in% sets$`All 5 steps (final list)`, c("gene", "log2FoldChange_nat", "padj_nat", "log2FoldChange_induced", "padj_induced", "log2FoldChange_noc", "padj_noc")]
fin$noc_same_direction <- sign(fin$log2FoldChange_noc) == sign(fin$log2FoldChange_nat)
out$final_44_genes <- fin[order(-abs(fin$log2FoldChange_noc)), ]
o10 <- m[m$gene %in% OPP10, c("gene", "log2FoldChange_nat", "padj_nat", "log2FoldChange_induced", "padj_induced", "log2FoldChange_noc", "padj_noc")]
out$opposite_10_genes <- o10; print(o10)
PLOT_SETS <- setdiff(names(sets), c("Random genes (background)", "10 opposite-direction genes (Table 4.14)"))   # only 1 of the 10 is testable here
lr <- do.call(rbind, lapply(PLOT_SETS, function(s) {
  d <- m[m$gene %in% sets[[s]], ]
  rbind(data.frame(gene_set = s, study = "Induced ascending", ratio = d$log2FoldChange_induced / d$log2FoldChange_nat),
        data.frame(gene_set = s, study = "Nocardioform (lesion margin)", ratio = d$log2FoldChange_noc / d$log2FoldChange_nat))
}))
lr <- lr[is.finite(lr$ratio), ]
lr$gene_set <- factor(lr$gene_set, levels = PLOT_SETS)
p <- ggplot(lr, aes(gene_set, pmax(pmin(ratio, 2), -1.5), fill = study)) +
  geom_hline(yintercept = c(0, 1), colour = "grey50", linetype = c("solid", "dashed")) +
  geom_boxplot(outlier.size = 0.4, width = 0.7, position = position_dodge(0.8)) +
  scale_fill_manual(values = c(`Induced ascending` = "#21908C", `Nocardioform (lesion margin)` = "#B8A400"), name = NULL) +
  labs(x = NULL, y = "Change relative to natural ascending placentitis\n(log2FC other study / log2FC this study; 1 = as large)",
       title = "Do the natural-only genes also change in a second natural placentitis?",
       caption = "Values capped at -1.5 and 2 for display. Natural-only lists from the 5-step analysis (genes changed in this study but not in the induced model).") +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "top")
save_plot(p, file.path(outdir, "natural_only_genes_in_nocardioform"), 11, 7)

# ---- 5. Hallmark GSEA: natural vs nocardioform ----
colls <- load_collections("resources/genesets")
hmap <- build_human_map("results/gene_annotation.tsv", "resources/ncbi/horse_human_orthologs.tsv",
                        "resources/ncbi/Homo_sapiens.gene_info.gz", "results/final_min10/LOC_annotation_all_genes.xlsx")
rk <- function(d) { d <- d[!is.na(d$stat), c("gene", "stat")]; d$human <- human_for(d$gene, hmap, "with_LOC")
  d <- d[!is.na(d$human), ]; d <- d[order(-abs(d$stat)), ]; d <- d[!duplicated(d$human), ]; setNames(d$stat, d$human) }
set.seed(1); gn <- as.data.frame(fgsea::fgseaMultilevel(colls$HALLMARK, rk(nat), minSize = MIN_SIZE, maxSize = MAX_SIZE))[, c("pathway", "NES", "padj")]
set.seed(1); gc <- as.data.frame(fgsea::fgseaMultilevel(colls$HALLMARK, rk(npl), minSize = MIN_SIZE, maxSize = MAX_SIZE))[, c("pathway", "NES", "padj")]
hb <- openxlsx::read.xlsx(NV, "Hallmark_both")[, c("pathway", "NES_induced", "padj_induced")]
hg <- merge(merge(gn, gc, by = "pathway", suffixes = c("_natural", "_nocardioform")), hb, by = "pathway", all.x = TRUE)
hg$agreement <- with(hg, ifelse(padj_natural <= 0.05 & padj_nocardioform <= 0.05, ifelse(sign(NES_natural) == sign(NES_nocardioform), "Both, same direction", "Both, opposite"),
                     ifelse(padj_natural <= 0.05, "This study only", ifelse(padj_nocardioform <= 0.05, "Nocardioform only", "Neither"))))
hg$agreement <- factor(hg$agreement, levels = c("Neither", "This study only", "Nocardioform only", "Both, same direction", "Both, opposite"))
hg$label <- gsub("_", " ", tolower(hg$pathway))
out$hallmark <- hg[order(-hg$NES_natural), ]
CL2 <- setNames(CL, levels(hg$agreement))
p <- ggplot(hg, aes(NES_natural, NES_nocardioform, colour = agreement)) +
  geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") + geom_abline(linetype = "dotted", colour = "grey60") +
  geom_point(size = 2.6) + ggrepel::geom_text_repel(data = hg[hg$agreement != "Neither", ], aes(label = label), size = 2.6, colour = "grey20", max.overlaps = Inf, seed = 1, min.segment.length = 0.2) +
  scale_colour_manual(values = CL2, name = "GSEA padj ≤ 0.05", drop = TRUE) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.4, size = 3.4,
           label = sprintf("NES correlation (Pearson): natural vs nocardioform r = %.2f; natural vs induced r = %.2f",
                           cor(hg$NES_natural, hg$NES_nocardioform), cor(hg$NES_natural, hg$NES_induced, use = "complete.obs"))) +
  labs(x = "Normalised enrichment score, natural ascending placentitis (P-CONT vs N-CONT)",
       y = "Normalised enrichment score, nocardioform placentitis\n(lesion margin vs controls)", caption = "Labels: Hallmark pathways significant in at least one study.") +
  theme_bw(base_size = 11)
save_plot(p, file.path(outdir, "hallmark_NES_natural_vs_nocardioform"), 10, 8)

# ---- Workbook ----
fmt <- function(d) { for (k in names(d)) if (is.numeric(d[[k]])) d[[k]] <- signif(d[[k]], 3); d }
openxlsx::write.xlsx(c(list(Samples_QC = qc, DEG_counts = deg_tab), lapply(out, fmt),
                       list(NPL_vs_CRL_all_genes = fmt(npl), NPN_vs_CRL_all_genes = fmt(npn),
                            Methods = data.frame(Item = c("Data", "Processing", "DE", "Signature score", "Natural-only genes", "Caveats"),
  Detail = c("GSE154637 / PRJNA646932 (El-Sheikh Ali et al. 2021, Veterinary Research): term chorioallantois, 4 postpartum controls (CRL), 4 nocardioform mares sampled at the lesion margin (NPL) and a normal-looking region (NPN). NextSeq 500, 2x150, 4 lanes per sample (concatenated)",
             "Same as this study: Trimmomatic 0.40, STAR 2.7.11b (TB-T2T), featureCounts 2.1.1",
             "DESeq2 ~ group; genes with >= 10 reads in >= 4 samples; padj <= 0.05 and |log2FC| >= 2 (as in this study). Lesion and normal-looking samples come from the same 4 mares but GEO does not give the pairing, so samples are treated as independent",
             "Same signature genes and method as for the induced study: VST shift from their own controls, scaled so 1 = the N-CONT to P-CONT distance in this study",
             "Ratio = nocardioform log2FC / natural log2FC per gene (1 = as large as in this study); the same ratio for the induced study for comparison",
             "Nocardioform placentitis is a different disease (Amycolatopsis and related actinomycetes; lesions on the placental body, not the cervical star), so agreement shows a shared natural-placentitis response, not the same disease. n = 4 per group")))),
  file.path(outdir, "nocardioform_comparison.xlsx"))
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
message("Done.")
