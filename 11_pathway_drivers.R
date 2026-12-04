# Follow-up to 08_pathways (Aurore, 2026-11-06):
#  1. Is the GSEA signal in C vs A and E vs A driven by a few mares?
#     Per-mare Hallmark scores: mean VST z-score of the set's genes, z relative to the negative
#     controls (0 = average neg. ctrl., 1 = one neg.-ctrl. SD higher). Groups are then compared
#     with a mare-level Wilcoxon test, which (unlike preranked GSEA) treats mares, not genes,
#     as the unit, so it is not inflated by gene-gene correlation.
#  2. One overview of the over-representation (ORA) results, which were only in the
#     per-comparison workbooks.
# Usage: Rscript 11_pathway_drivers.R MAIN_RDS GENE_TSV ORTHOLOGS HUMAN_INFO LOC_XLSX GENESET_DIR PATHWAY_DIR SIGNATURE_XLSX OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 9)
main_rds <- args[1]; gene_tsv <- args[2]; orth <- args[3]; info <- args[4]; loc_xlsx <- args[5]
gs_dir <- args[6]; pw_dir <- args[7]; sig_xlsx <- args[8]; outdir <- args[9]
source("scripts/common.R"); source("scripts/enrich_common.R")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

x <- readRDS(main_rds)
hmap <- build_human_map(gene_tsv, orth, info, loc_xlsx)
hall <- read_gmt(file.path(gs_dir, "HALLMARK.gmt"))
LABELS <- c(A = "(A) Neg. ctrl.", C = "(C) UPA +ABX", E = "(E) UD +ABX", F = "(F) Vulvar discharge", G = "(G) Pos. ctrl.")

# ---- 1. Per-mare Hallmark scores ----
vsd <- assay(vst(x$dds, blind = TRUE))
grp <- as.character(colData(x$dds)$Letter)
A <- grp == "A"
z <- (vsd - rowMeans(vsd[, A])) / pmax(apply(vsd[, A], 1, sd), 0.1)   # floor avoids huge z for flat genes
hum <- human_for(rownames(vsd), hmap, "with_LOC")
scores <- t(vapply(hall, function(s) {
  g <- !is.na(hum) & hum %in% s
  if (sum(g) < MIN_SIZE) return(rep(NA_real_, ncol(z)))
  colMeans(z[g, , drop = FALSE])
}, numeric(ncol(z))))
colnames(scores) <- colnames(vsd)
scores <- scores[rowSums(is.na(scores)) == 0, ]

sig <- openxlsx::read.xlsx(sig_xlsx, sheet = "Scores")
placlike <- sig$ID[sig$Above_all_neg_ctrl %in% TRUE]

tests <- do.call(rbind, lapply(rownames(scores), function(s) do.call(rbind, lapply(c("C", "E", "F", "G"), function(g) {
  a <- scores[s, A]; b <- scores[s, grp == g]
  bb <- scores[s, grp == g & !(colnames(scores) %in% placlike)]
  data.frame(set = s, group = g, n = length(b), median_group = round(median(b), 2), median_negctrl = round(median(a), 2),
             mares_above_all_negctrl = paste(sort(as.integer(colnames(scores)[grp == g][b > max(a)])), collapse = " "),
             p_mare_level = suppressWarnings(wilcox.test(b, a, exact = FALSE)$p.value),
             n_without_placentitis_like = length(bb),
             p_without_placentitis_like = if (length(bb) >= 3) suppressWarnings(wilcox.test(bb, a, exact = FALSE)$p.value) else NA)
}))))
tests$padj_mare_level <- p.adjust(tests$p_mare_level, "BH")
tests$padj_without_placentitis_like <- p.adjust(tests$p_without_placentitis_like, "BH")
for (k in c("p_mare_level", "padj_mare_level", "p_without_placentitis_like", "padj_without_placentitis_like")) tests[[k]] <- signif(tests[[k]], 2)

# Compare with the preranked GSEA (gene-level) result
gsea <- do.call(rbind, lapply(c("C_vs_A", "E_vs_A", "F_vs_A", "G_vs_A"), function(nm) {
  d <- openxlsx::read.xlsx(file.path(pw_dir, paste0("pathways_", nm, ".xlsx")), sheet = "GSEA_all_sets_with_LOC")
  d <- d[d$collection == "HALLMARK", ]
  data.frame(set = d$pathway, group = substr(nm, 1, 1), GSEA_NES = d$NES, GSEA_padj = signif(d$padj, 2))
}))
tests <- merge(tests, gsea, by = c("set", "group"), all.x = TRUE)
tests <- tests[order(tests$group, tests$p_mare_level), ]

summ <- do.call(rbind, lapply(c("C", "E", "F", "G"), function(g) {
  d <- tests[tests$group == g, ]
  data.frame(group = LABELS[g], hallmark_sets_GSEA_padj05 = sum(d$GSEA_padj <= 0.05, na.rm = TRUE),
             hallmark_sets_mare_level_padj05 = sum(d$padj_mare_level <= 0.05),
             mare_level_padj05_without_placentitis_like = if (all(is.na(d$padj_without_placentitis_like))) NA else sum(d$padj_without_placentitis_like <= 0.05, na.rm = TRUE))
}))

KEY <- c("TNFA_SIGNALING_VIA_NFKB", "INFLAMMATORY_RESPONSE", "INTERFERON_GAMMA_RESPONSE", "IL6_JAK_STAT3_SIGNALING",
         "COMPLEMENT", "ALLOGRAFT_REJECTION", "EPITHELIAL_MESENCHYMAL_TRANSITION", "E2F_TARGETS", "G2M_CHECKPOINT")
long <- do.call(rbind, lapply(intersect(KEY, rownames(scores)), function(s)
  data.frame(set = gsub("_", " ", tolower(s)), ID = colnames(scores), Group = LABELS[grp], score = scores[s, ],
             placlike = colnames(scores) %in% placlike)))
long$set <- factor(long$set, levels = gsub("_", " ", tolower(KEY)))
set.seed(1); long$xj <- as.numeric(factor(long$Group, levels = LABELS[LABELS %in% long$Group])) + runif(nrow(long), -0.15, 0.15)
p <- ggplot(long, aes(Group, score, colour = Group)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_boxplot(outlier.shape = NA, colour = "grey40", width = 0.6) +
  geom_point(aes(x = xj), size = 1.8) +
  geom_text_repel(aes(x = xj, label = ID, fontface = ifelse(placlike & Group != LABELS["G"], "bold", "plain")),
                  size = 2.1, colour = "grey15", seed = 1, max.overlaps = Inf, min.segment.length = 0.2,
                  segment.colour = "grey60", segment.size = 0.2, box.padding = 0.1, point.padding = 0.05) +
  facet_wrap(~ set, scales = "free_y", ncol = 3) +
  labs(x = NULL, y = "Per-mare pathway score\n(mean z-score; 0 = average negative control)",
       title = "Hallmark pathway scores per mare",
       subtitle = "Numbers: horse ID. Bold: non-control mares whose placentitis signature score is above every negative control") +
  theme_bw(base_size = 11) + theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))
save_plot(p, file.path(outdir, "hallmark_scores_per_mare"), 13, 11)

# ---- 2. ORA overview ----
ora <- do.call(rbind, lapply(names(x$res), function(nm) do.call(rbind, lapply(c("Up", "Down"), function(dir) {
  d <- openxlsx::read.xlsx(file.path(pw_dir, paste0("pathways_", nm, ".xlsx")), sheet = paste0("ORA_", dir, "_with_LOC"))
  if (!"pathway" %in% colnames(d)) return(NULL)
  cbind(comparison = nm, direction = dir, d)
}))))
cols <- unique(paste(ora$comparison, ora$direction))
h <- ora[ora$collection == "HALLMARK", ]
h$col <- factor(paste0(sub("_vs_", " vs ", h$comparison), "\n", h$direction), levels = unique(paste0(sub("_vs_", " vs ", ora$comparison), "\n", ora$direction)))
h$set <- gsub("_", " ", tolower(h$pathway))
if (nrow(h) > 0) {
  p2 <- ggplot(h, aes(col, set, size = overlap, colour = -log10(padj))) + geom_point() +
    scale_colour_viridis_c(end = 0.9) +
    scale_x_discrete(drop = FALSE) +
    labs(x = NULL, y = NULL, size = "DEGs in set", colour = "-log10 padj",
         title = "Over-representation of Hallmark sets among DEGs (padj <= 0.05 shown)",
         subtitle = "Only comparisons/directions with >= 10 mapped DEGs; DEGs = padj <= 0.05, |log2FC| >= 2") +
    theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 0))
  save_plot(p2, file.path(outdir, "ORA_hallmark_overview"), 2.5 + 0.75 * nlevels(h$col), 1.5 + 0.25 * length(unique(h$set)))
}

openxlsx::write.xlsx(list(
  Summary = summ,
  Hallmark_per_mare_tests = tests,
  Hallmark_scores_per_mare = data.frame(set = rownames(scores), round(scores, 3), check.names = FALSE),
  ORA_all_comparisons = ora,
  Methods = data.frame(Item = c("Per-mare score", "Mare-level test", "Placentitis-like mares", "ORA"),
    Detail = c("VST expression of each gene is centred and scaled on the 11 negative controls (z-score); a mare's pathway score is the mean z-score of the genes in the Hallmark set (horse genes mapped to human symbols, named + LOC version)",
               "Wilcoxon rank-sum test of per-mare scores, each group vs negative controls; BH across all sets and groups. Mares, not genes, are the unit, so this is not inflated by correlation between genes the way preranked GSEA is",
               paste0("Mares whose placentitis signature score (05_Signature_score) is above every negative control: ", paste(sort(as.integer(placlike)), collapse = ", "), ". The *_without_placentitis_like columns repeat the test without them"),
               "Copied from the 08_Pathways workbooks (ORA_*_with_LOC sheets): all comparisons in one sheet"))),
  file.path(outdir, "pathway_drivers.xlsx"))
print(summ)
print(tests[tests$set %in% KEY & tests$group %in% c("C", "E"), ])
message("Done.")
