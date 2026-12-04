# Inter-study comparison, all Venn regions (Aurore, 2026-11-06):
#  - ORA for genes changed only here, only in El-Sheikh Ali 2021, and shared, up and down
#    separately (the 25 opposite-direction genes are kept apart). Background = genes testable
#    in both studies, as in 09_shared_genes.R.
#  - How big is the overlap really? The two DEG lists use different cut-offs: here padj <= 0.05
#    AND |log2FC| >= 2; El-Sheikh Ali q <= 0.05 with no fold-change cut-off (smallest |log2FC| 0.55).
#    So the overlap is recomputed with matched cut-offs, and their "only in 2021" genes are
#    looked up in our data (same direction? significant at a lower fold change?).
# Usage: Rscript 12_inter_study.R MAIN_RDS SUPP_XLSX GENE_TSV ORTHOLOGS HUMAN_INFO LOC_XLSX GENESET_DIR OUTDIR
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
hs_symbols <- read.delim(gzfile(info), quote = "", colClasses = "character")$Symbol

ch <- openxlsx::read.xlsx(supp, sheet = 1, startRow = 3)
sym <- grep("Sumbol|Symbol", colnames(ch), value = TRUE)[1]
lfc <- grep("^Log2", colnames(ch), value = TRUE)[1]
ch[[lfc]] <- suppressWarnings(as.numeric(ch[[lfc]]))
ch <- ch[!is.na(ch[[sym]]) & !is.na(ch[[lfc]]), ]
ch <- ch[!duplicated(ch[[sym]]), ]
their_up <- ch[[sym]][ch[[lfc]] > 0]; their_down <- ch[[sym]][ch[[lfc]] < 0]

ec3 <- readLines(file.path(gs_dir, "equcab3_gene_symbols.txt"))
tested <- ga$gene[!is.na(ga$padj)]
bg <- union(intersect(tested, ec3), intersect(c(their_up, their_down), tested))

sets_at <- function(lfc_min) {
  up <- ga$gene[!is.na(ga$padj) & ga$padj <= PADJ & ga$log2FoldChange >= lfc_min]
  dn <- ga$gene[!is.na(ga$padj) & ga$padj <= PADJ & ga$log2FoldChange <= -lfc_min]
  list(up = up, down = dn)
}

# ---- Regions at the original cut-off (|log2FC| >= 2, as in the Venn) ----
o <- sets_at(LFC)
opp <- c(intersect(o$up, their_down), intersect(o$down, their_up))
R <- list(
  Shared_Up = intersect(o$up, their_up),
  Shared_Down = intersect(o$down, their_down),
  ThisStudy_only_Up = setdiff(o$up, c(their_up, their_down)),
  ThisStudy_only_Down = setdiff(o$down, c(their_up, their_down)),
  ElSheikhAli_only_Up = setdiff(their_up, c(o$up, o$down)),
  ElSheikhAli_only_Down = setdiff(their_down, c(o$up, o$down)))
stopifnot(length(R$Shared_Up) == 926, length(R$Shared_Down) == 297, length(opp) == 25)

# Human symbols for every gene name (ours via the mapping; theirs by symbol when not in T2T)
to_human <- function(g) {
  h <- human_for(g, hmap, "with_LOC")
  miss <- is.na(h) & g %in% hs_symbols
  h[miss] <- g[miss]
  h
}
uni <- unique(na.omit(to_human(bg)))
region_tab <- list(); ora <- list()
for (r in names(R)) {
  g <- R[[r]]
  g_bg <- intersect(g, bg)
  q <- unique(na.omit(to_human(g_bg)))
  res <- run_ora(q, uni, colls)
  region_tab[[r]] <- data.frame(region = r, genes = length(g), testable_in_both = length(g_bg),
                                not_testable_in_both = length(g) - length(g_bg),
                                mapped_to_human = length(q), sets_padj05 = if (is.null(res)) NA else sum(res$padj <= 0.05))
  if (!is.null(res)) ora[[r]] <- cbind(region = r, res)
}
region_tab <- do.call(rbind, region_tab); ora <- do.call(rbind, ora); rownames(region_tab) <- rownames(ora) <- NULL
ora <- ora[order(ora$region, ora$collection, ora$pval), ]

# Why are "El-Sheikh Ali only" genes not DEGs here? Look them up in our G vs A results.
why <- do.call(rbind, lapply(c("Up", "Down"), function(dir) {
  g <- R[[paste0("ElSheikhAli_only_", dir)]]
  d <- ga[match(g, ga$gene), ]
  same <- if (dir == "Up") d$log2FoldChange > 0 else d$log2FoldChange < 0
  sig <- !is.na(d$padj) & d$padj <= PADJ
  data.frame(direction_in_2021 = dir, genes = length(g),
             not_in_T2T_annotation_or_filtered_out = sum(is.na(d$gene)),
             tested_but_padj_NA = sum(!is.na(d$gene) & is.na(d$padj)),
             tested_here = sum(!is.na(d$padj)),
             same_direction_here = sum(same & !is.na(d$padj), na.rm = TRUE),
             same_direction_padj05_any_FC = sum(same & sig, na.rm = TRUE),
             same_direction_padj05_FC_1_to_2 = sum(same & sig & abs(d$log2FoldChange) >= 1, na.rm = TRUE),
             same_direction_padj05_FC_below_1 = sum(same & sig & abs(d$log2FoldChange) < 1, na.rm = TRUE),
             opposite_direction_padj05 = sum(!same & sig, na.rm = TRUE))
}))

# ---- Overlap at several cut-offs ----
ov <- do.call(rbind, lapply(c(2, 1, 0.5, 0), function(l) {
  s <- sets_at(l)
  ours <- intersect(c(s$up, s$down), bg); theirs <- intersect(c(their_up, their_down), bg)
  same <- length(intersect(s$up, their_up)) + length(intersect(s$down, their_down))
  oppn <- length(intersect(s$up, their_down)) + length(intersect(s$down, their_up))
  expct <- length(ours) * length(theirs) / length(bg)
  data.frame(our_cutoff = sprintf("padj <= 0.05, |log2FC| >= %g", l), our_DEGs = length(c(s$up, s$down)),
             our_DEGs_testable_in_both = length(ours), their_DEGs_testable_in_both = length(theirs),
             shared_same_direction = same, shared_opposite = oppn,
             pct_of_our_DEGs_shared = round(100 * same / length(ours), 1),
             pct_of_their_DEGs_shared = round(100 * same / length(theirs), 1),
             expected_by_chance = round(expct), fold_over_chance = round((same + oppn) / expct, 1),
             pct_same_direction_among_shared = round(100 * same / (same + oppn), 1),
             pct_of_testable_genes_DE_here = round(100 * length(ours) / length(bg), 1),
             pct_of_testable_genes_DE_2021 = round(100 * length(theirs) / length(bg), 1))
}))

# ---- Figure: top sets per region side by side ----
top <- ora[ora$padj <= 0.05 & ora$collection %in% c("HALLMARK", "GO_BP", "REAC"), ]
pick <- unique(unlist(lapply(split(top, top$region), function(d) head(d$pathway[order(d$padj)], 6))))
d <- ora[ora$pathway %in% pick & ora$padj <= 0.05, ]
lvl <- c("ThisStudy_only_Up", "Shared_Up", "ElSheikhAli_only_Up", "ThisStudy_only_Down", "Shared_Down", "ElSheikhAli_only_Down")
nice <- c("Only here\nUp", "Shared\nUp", "Only 2021\nUp", "Only here\nDown", "Shared\nDown", "Only 2021\nDown")
d$region <- factor(nice[match(d$region, lvl)], levels = nice)
d$label <- substr(paste0(d$pathway, " [", d$collection, "]"), 1, 75)
ordr <- d[order(match(as.character(d$region), nice), d$padj), ]
d$label <- factor(d$label, levels = rev(unique(ordr$label)))
p <- ggplot(d, aes(region, label, size = fold_enrichment, colour = -log10(padj))) + geom_point() +
  scale_x_discrete(drop = FALSE) +
  scale_colour_viridis_c(end = 0.9) +
  labs(x = NULL, y = NULL, size = "Fold enrichment", colour = "-log10 padj",
       title = "Functions in each part of the natural vs induced placentitis Venn",
       subtitle = sprintf("Top 6 sets per region (padj <= 0.05 shown). Background = %d genes testable in both studies", length(bg))) +
  theme_bw(base_size = 10)
save_plot(p, file.path(outdir, "venn_regions_top_sets"), 13, 2 + 0.24 * nlevels(d$label))

meth <- methods_sheet(c(
  "Regions" = "As in the Venn (this study: padj <= 0.05 and |log2FC| >= 2, G vs A; El-Sheikh Ali 2021: chorioallantois DEGs as published). 'Only' regions exclude genes changed in the opposite direction in the other study (25 genes, see 09_Shared_genes)",
  "Background" = sprintf("%d genes testable in both studies (tested here and present in EquCab3). Genes outside it (e.g. LOC IDs that exist only in T2T, or 2021 genes not expressed / not annotated here) are counted in Region_sizes but not tested", length(bg)),
  "2021 genes mapped to human" = "Via our horse-human mapping when the gene exists in T2T, otherwise by identical official symbol",
  "Different cut-offs" = "El-Sheikh Ali 2021 used q <= 0.05 with no fold-change cut-off (their smallest |log2FC| is 0.55; only 24% have |log2FC| >= 2). Our list used |log2FC| >= 2, so it is much stricter. Overlap_by_cutoff shows the overlap when our cut-off is relaxed"))
openxlsx::write.xlsx(c(list(Region_sizes = region_tab, Overlap_by_cutoff = ov, ElSheikhAli_only_in_our_data = why),
                       setNames(lapply(names(R)[3:6], function(r) { z <- ora[ora$region == r & ora$padj <= 0.05, -1]; if (is.null(z) || nrow(z) == 0) data.frame(note = "no sets with padj <= 0.05") else z }),
                                paste0(names(R)[3:6], "_sets")),
                       list(Methods = meth)),
                     file.path(outdir, "inter_study_regions.xlsx"))
print(region_tab); print(ov); print(why)
message("Done.")
