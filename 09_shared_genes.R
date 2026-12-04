# Genes shared between natural placentitis (this study, G vs A) and induced placentitis
# (El-Sheikh Ali 2021, chorioallantois): what functions do they represent?
#  - ORA on shared-up and shared-down genes. Background = genes testable in both studies:
#    tested here (adjusted p-value in G vs A) AND present in the EquCab3 annotation they used.
#    Their full tested-gene list is not published, so their own expression filter can't be applied.
#  - The genes that change in opposite directions: one table and one heatmap, for inspection by hand.
# Usage: Rscript 09_shared_genes.R MAIN_RDS SUPP_XLSX GENE_TSV ORTHOLOGS HUMAN_INFO LOC_XLSX GENESET_DIR OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 8)
main_rds <- args[1]; supp <- args[2]; gene_tsv <- args[3]; orth <- args[4]; info <- args[5]
loc_xlsx <- args[6]; gs_dir <- args[7]; outdir <- args[8]
source("scripts/common.R"); source("scripts/enrich_common.R")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

x <- readRDS(main_rds)
ga <- x$res$G_vs_A
colls <- load_collections(gs_dir)
hmap <- build_human_map(gene_tsv, orth, info, loc_xlsx)

# Same gene sets as 02_venn.R
ours_up <- unique(ga$gene[ga$Class == "Up-regulated"])
ours_down <- unique(ga$gene[ga$Class == "Down-regulated"])
ch <- openxlsx::read.xlsx(supp, sheet = 1, startRow = 3)
sym <- grep("Sumbol|Symbol", colnames(ch), value = TRUE)[1]
lfc <- grep("^Log2", colnames(ch), value = TRUE)[1]
qcol <- grep("^q_value", colnames(ch), value = TRUE)[1]
ch[[lfc]] <- suppressWarnings(as.numeric(ch[[lfc]]))
their_up <- unique(na.omit(ch[[sym]][ch[[lfc]] > 0]))
their_down <- unique(na.omit(ch[[sym]][ch[[lfc]] < 0]))
shared_up <- intersect(ours_up, their_up)
shared_down <- intersect(ours_down, their_down)
opp <- c(intersect(ours_up, their_down), intersect(ours_down, their_up))
message(sprintf("Shared up %d, shared down %d, opposite %d", length(shared_up), length(shared_down), length(opp)))
stopifnot(length(shared_up) == 926, length(shared_down) == 297, length(opp) == 25)   # numbers already sent

ec3 <- readLines(file.path(gs_dir, "equcab3_gene_symbols.txt"))
tested <- ga$gene[!is.na(ga$padj)]
bg <- intersect(tested, ec3)
miss <- setdiff(c(shared_up, shared_down), bg)   # shared by definition, so testable in both
if (length(miss)) message("Shared genes missing from the EquCab3 list (added to background): ", paste(miss, collapse = " "))
bg <- union(bg, miss)
message(sprintf("Background: %d genes tested here, %d of them testable in both studies", length(tested), length(bg)))

# ---- ORA on shared genes, both annotation versions ----
ora <- list(); summ <- list()
for (v in names(VERSIONS)) {
  uni <- unique(na.omit(human_for(bg, hmap, v)))
  for (dir in c("Up", "Down")) {
    g <- if (dir == "Up") shared_up else shared_down
    q <- unique(na.omit(human_for(g, hmap, v)))
    r <- run_ora(q, uni, colls)
    summ[[paste(v, dir)]] <- data.frame(version = v, direction = dir, shared_genes = length(g),
                                       mapped_to_human = length(q), background_genes = length(bg),
                                       background_mapped = length(uni),
                                       sets_padj05 = if (is.null(r)) NA else sum(r$padj <= 0.05))
    if (!is.null(r)) ora[[paste(v, dir)]] <- cbind(version = v, direction = dir, r)
  }
}
ora <- do.call(rbind, ora); summ <- do.call(rbind, summ); rownames(ora) <- rownames(summ) <- NULL
ora <- ora[order(ora$version, ora$direction, ora$collection, ora$pval), ]

# Sensitivity: background = all genes tested here (ignores the reference-genome difference)
sens <- do.call(rbind, lapply(c("Up", "Down"), function(dir) {
  uni <- unique(na.omit(human_for(tested, hmap, "with_LOC")))
  q <- unique(na.omit(human_for(if (dir == "Up") shared_up else shared_down, hmap, "with_LOC")))
  r <- run_ora(q, uni, colls)
  if (is.null(r)) NULL else cbind(direction = dir, r)
}))
sens_cmp <- merge(ora[ora$version == "with_LOC", c("direction", "collection", "pathway", "padj")],
                  sens[, c("direction", "collection", "pathway", "padj")],
                  by = c("direction", "collection", "pathway"), suffixes = c(".both_studies_bg", ".this_study_bg"))
sens_tab <- aggregate(cbind(sig_both_studies_bg = padj.both_studies_bg <= 0.05,
                            sig_this_study_bg = padj.this_study_bg <= 0.05,
                            sig_in_both = padj.both_studies_bg <= 0.05 & padj.this_study_bg <= 0.05) ~ direction + collection,
                      sens_cmp, sum)

# ---- Opposite-direction genes ----
dds <- x$dds
nc <- counts(dds, normalized = TRUE)
grp <- as.character(colData(dds)$Letter)
gmeans <- t(apply(nc[opp, , drop = FALSE], 1, function(r) round(tapply(r, grp, mean), 1)))
colnames(gmeans) <- paste0("mean_norm_count_", colnames(gmeans))
ann <- read.delim(gene_tsv, quote = "", colClasses = "character")
ann$description <- vapply(ann$description, utils::URLdecode, "")
locx <- openxlsx::read.xlsx(loc_xlsx, sheet = "All_LOC_genes")
G <- nc[opp, grp == "G", drop = FALSE]
opp_tab <- data.frame(
  gene = opp,
  pattern = ifelse(opp %in% ours_up, "Up here (natural), down in induced", "Down here (natural), up in induced"),
  description = ann$description[match(opp, ann$gene)],
  human_symbol = human_for(opp, hmap, "with_LOC"),
  this_study_log2FC = round(ga$log2FoldChange[match(opp, ga$gene)], 2),
  this_study_padj = signif(ga$padj[match(opp, ga$gene)], 3),
  this_study_baseMean = round(ga$baseMean[match(opp, ga$gene)], 1),
  ElSheikhAli_log2FC = round(ch[[lfc]][match(opp, ch[[sym]])], 2),
  ElSheikhAli_qvalue = signif(suppressWarnings(as.numeric(ch[[qcol]][match(opp, ch[[sym]])])), 3),
  PosCtrl_mares_above_all_NegCtrl = vapply(opp, function(g) sum(G[g, ] > max(nc[g, grp == "A"])), 0L),
  PosCtrl_mares_below_all_NegCtrl = vapply(opp, function(g) sum(G[g, ] < min(nc[g, grp == "A"])), 0L),
  gmeans, check.names = FALSE, row.names = NULL)
opp_tab <- opp_tab[order(opp_tab$pattern, -abs(opp_tab$this_study_log2FC)), ]

# Heatmap: VST, row-scaled, mares ordered by group
vsd <- assay(vst(dds, blind = TRUE))
ord <- order(factor(grp, levels = c("A", "C", "E", "F", "G")))
m <- t(scale(t(vsd[opp_tab$gene, ord])))
rownames(m) <- ifelse(!is.na(opp_tab$human_symbol) & opp_tab$human_symbol != opp_tab$gene,
                      paste0(opp_tab$gene, " (", opp_tab$human_symbol, ")"), opp_tab$gene)
annc <- data.frame(Group = grp[ord], row.names = colnames(m))
annr <- data.frame(Pattern = sub(",.*", "", opp_tab$pattern), row.names = rownames(m))
save_base(function() print(pheatmap::pheatmap(
  m, cluster_cols = FALSE, cluster_rows = FALSE, annotation_col = annc, annotation_row = annr,
  gaps_col = cumsum(table(factor(grp, levels = c("A", "C", "E", "F", "G"))))[1:4],
  gaps_row = sum(opp_tab$pattern == opp_tab$pattern[1]),
  color = colorRampPalette(c("#3B6FB6", "white", "#C0392B"))(101), breaks = seq(-3, 3, length.out = 102),
  fontsize_row = 8, fontsize_col = 7, border_color = NA,
  main = "Genes changing in opposite directions in natural vs induced placentitis (VST, row z-score)",
  silent = TRUE)), file.path(outdir, "opposite_genes_heatmap"), 13, 7)

# Bar chart: top shared-gene sets (with_LOC; Hallmark, GO BP, Reactome)
top <- ora[ora$version == "with_LOC" & ora$padj <= 0.05 & ora$collection != "WP", ]
if (nrow(top) > 0) {
  top <- do.call(rbind, lapply(split(top, top$direction), function(d) head(d[order(d$padj), ], 12)))
  top$label <- paste0(substr(top$pathway, 1, 70), " [", top$collection, "]")
  top$label <- factor(top$label, levels = rev(unique(top$label[order(top$direction, top$padj)])))
  p <- ggplot(top, aes(-log10(padj), label, fill = direction)) + geom_col() +
    facet_grid(direction ~ ., scales = "free_y", space = "free_y") +
    geom_text(aes(label = paste0(overlap, "/", set_size)), hjust = -0.1, size = 3) +
    scale_fill_manual(values = c(Up = COL_UP, Down = COL_DOWN), guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(title = "Functions of genes shared by natural and induced placentitis",
         subtitle = "Over-representation vs genes testable in both studies\nLabel = shared genes / set size",
         x = "-log10 adjusted p-value", y = NULL) +
    theme_bw(base_size = 10)
  save_plot(p, file.path(outdir, "shared_genes_top_sets"), 11, 1.5 + 0.3 * nrow(top))
}

meth <- methods_sheet(c(
  "Shared genes" = sprintf("DEGs in both studies with the same direction: this study G vs A (padj <= %.2f, |log2FC| >= %g) and El-Sheikh Ali 2021 supplementary table 2, chorioallantois (as published). %d up, %d down", PADJ, LFC, length(shared_up), length(shared_down)),
  "Background" = sprintf("Genes testable in both studies: %d genes with an adjusted p-value in G vs A that also exist in the NCBI EquCab3.0 annotation (GCF_002863925.1), out of %d tested here. Genes that only exist in the T2T annotation could never be shared, so leaving them in the background would bias the test. El-Sheikh Ali's own expression filter is not published", length(bg), length(tested)),
  "Sensitivity" = "Background_sensitivity sheet: the same test with all genes tested here as background"))
openxlsx::write.xlsx(list(
  Summary = summ,
  Shared_Up_sets = ora[ora$version == "with_LOC" & ora$direction == "Up" & ora$padj <= 0.05, -(1:2)],
  Shared_Down_sets = ora[ora$version == "with_LOC" & ora$direction == "Down" & ora$padj <= 0.05, -(1:2)],
  Shared_Up_named_only = ora[ora$version == "named_only" & ora$direction == "Up" & ora$padj <= 0.05, -(1:2)],
  Shared_Down_named_only = ora[ora$version == "named_only" & ora$direction == "Down" & ora$padj <= 0.05, -(1:2)],
  Opposite_direction_genes = opp_tab,
  Background_sensitivity = sens_tab,
  Methods = meth), file.path(outdir, "shared_genes_enrichment.xlsx"))
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
print(summ); print(sens_tab); print(opp_tab[, 1:11])
message("Done.")
