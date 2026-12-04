# Pathway analysis for the 10 pairwise comparisons of the main model (groups A, C, E, F, G).
#  - GSEA (rank-based, all genes) for every comparison: works even when there are few DEGs.
#  - ORA (DEG lists, up and down separately) where a direction has enough DEGs.
#  - Each run twice: named horse genes only, and with the LOC genes added (see enrich_common.R).
# Usage: Rscript 08_pathways.R MAIN_RDS GENE_TSV ORTHOLOGS HUMAN_INFO LOC_XLSX GENESET_DIR THREADS OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 8)
main_rds <- args[1]; gene_tsv <- args[2]; orth <- args[3]; info <- args[4]; loc_xlsx <- args[5]
gs_dir <- args[6]; threads <- as.integer(args[7]); outdir <- args[8]
source("scripts/common.R"); source("scripts/enrich_common.R")
suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
BiocParallel::register(BiocParallel::MulticoreParam(threads))

x <- readRDS(main_rds)
colls <- load_collections(gs_dir)
hmap <- build_human_map(gene_tsv, orth, info, loc_xlsx)
LABELS <- c(A = "Neg. ctrl.", C = "UPA +ABX", E = "UD +ABX", F = "Vulvar discharge", G = "Pos. ctrl.")
pretty <- function(nm) { p <- strsplit(nm, "_vs_")[[1]]; sprintf("(%s) %s vs (%s) %s", p[1], LABELS[p[1]], p[2], LABELS[p[2]]) }

gsea_all <- list(); ora_all <- list(); summ <- list()
for (nm in names(x$res)) {
  df <- x$res[[nm]]
  tested <- df[!is.na(df$padj), ]
  for (v in names(VERSIONS)) {
    set.seed(123)
    st <- ranked_stats(df, hmap, v)
    g <- run_gsea(st, colls)
    g <- cbind(comparison = nm, version = v, g)
    gsea_all[[paste(nm, v)]] <- g

    uni <- unique(na.omit(human_for(tested$gene, hmap, v)))
    o <- list()
    for (dir in c("Up", "Down")) {
      deg <- tested$gene[tested$Class == paste0(dir, "-regulated")]
      q <- unique(na.omit(human_for(deg, hmap, v)))
      r <- run_ora(q, uni, colls)
      if (!is.null(r)) o[[dir]] <- cbind(comparison = nm, version = v, direction = dir, r)
      summ[[paste(nm, v, dir)]] <- data.frame(
        comparison = nm, version = v, direction = dir, DEGs = length(deg), DEGs_mapped = length(q),
        ORA_run = !is.null(r), ORA_sets_padj05 = if (is.null(r)) NA else sum(r$padj <= 0.05),
        GSEA_genes_ranked = length(st), GSEA_universe_ORA = length(uni),
        GSEA_sets_padj05 = sum(g$padj <= 0.05 & (if (dir == "Up") g$NES > 0 else g$NES < 0), na.rm = TRUE))
    }
    ora_all[[paste(nm, v)]] <- do.call(rbind, o)
  }
  message(nm, " done")
}
gsea <- do.call(rbind, gsea_all); ora <- do.call(rbind, ora_all); summ <- do.call(rbind, summ)
rownames(gsea) <- rownames(ora) <- rownames(summ) <- NULL
gsea <- gsea[order(gsea$comparison, gsea$version, gsea$collection, gsea$pval), ]
if (!is.null(ora)) ora <- ora[order(ora$comparison, ora$version, ora$direction, ora$collection, ora$pval), ]

# ---- How much does adding the LOC genes change things? ----
agree <- do.call(rbind, lapply(split(gsea, list(gsea$comparison, gsea$collection), drop = TRUE), function(d) {
  a <- d[d$version == "named_only", ]; b <- d[d$version == "with_LOC", ]
  m <- merge(a, b, by = "pathway", suffixes = c(".named", ".loc"))
  sa <- m$pathway[which(m$padj.named <= 0.05)]; sb <- m$pathway[which(m$padj.loc <= 0.05)]
  data.frame(comparison = d$comparison[1], collection = d$collection[1], sets_tested_both = nrow(m),
             NES_correlation = round(cor(m$NES.named, m$NES.loc, use = "complete.obs"), 3),
             sig_named_only = length(setdiff(sa, sb)), sig_both = length(intersect(sa, sb)),
             sig_with_LOC_only = length(setdiff(sb, sa)))
}))
rownames(agree) <- NULL
write.csv(summ, file.path(outdir, "summary.csv"), row.names = FALSE)
write.csv(agree, file.path(outdir, "named_vs_withLOC_agreement.csv"), row.names = FALSE)

# ---- Workbooks: one per comparison, plus one overview ----
for (nm in names(x$res)) {
  wb <- openxlsx::createWorkbook()
  add <- function(sheet, d) {
    openxlsx::addWorksheet(wb, sheet)
    if (is.null(d) || nrow(d) == 0) d <- data.frame(note = "no gene sets with padj <= 0.05")
    openxlsx::writeData(wb, sheet, d); openxlsx::freezePane(wb, sheet, firstRow = TRUE)
  }
  for (v in names(VERSIONS)) {
    g <- gsea[gsea$comparison == nm & gsea$version == v, -(1:2)]
    add(paste0("GSEA_", v), g[which(g$padj <= 0.05), ])
    for (dir in c("Up", "Down")) {
      o <- if (is.null(ora)) NULL else ora[ora$comparison == nm & ora$version == v & ora$direction == dir, -(1:3)]
      s <- summ[summ$comparison == nm & summ$version == v & summ$direction == dir, ]
      add(paste0("ORA_", dir, "_", v),
          if (!s$ORA_run) data.frame(note = sprintf("Not run: %d %s DEGs map to a human symbol (minimum %d). Use the GSEA sheet.",
                                                     s$DEGs_mapped, tolower(dir), MIN_ORA)) else o[o$padj <= 0.05, ])
    }
  }
  add("GSEA_all_sets_with_LOC", gsea[gsea$comparison == nm & gsea$version == "with_LOC", -(1:2)])
  add("Methods", rbind(data.frame(Item = "Comparison", Detail = paste0(pretty(nm), " (reference). Up = higher in the first group")),
                       methods_sheet()))
  openxlsx::saveWorkbook(wb, file.path(outdir, paste0("pathways_", nm, ".xlsx")), overwrite = TRUE)
}
openxlsx::write.xlsx(list(Summary = summ, Named_vs_withLOC = agree, Methods = methods_sheet()),
                     file.path(outdir, "pathways_overview.xlsx"))

# ---- Figure 1: Hallmark NES across all comparisons (with_LOC) ----
hm_plot <- function(v, file_stem) {
  h <- gsea[gsea$collection == "HALLMARK" & gsea$version == v, ]
  keep <- unique(h$pathway[which(h$padj <= 0.05)])
  if (length(keep) == 0) return(invisible())
  cmp <- names(x$res)
  nes <- matrix(NA_real_, length(keep), length(cmp), dimnames = list(keep, cmp))
  pad <- nes
  for (i in seq_len(nrow(h))) if (h$pathway[i] %in% keep) { nes[h$pathway[i], h$comparison[i]] <- h$NES[i]; pad[h$pathway[i], h$comparison[i]] <- h$padj[i] }
  colnames(nes) <- vapply(cmp, function(c) sub("_vs_", " vs ", c), "")
  rownames(nes) <- gsub("_", " ", tolower(rownames(nes)))
  ht <- Heatmap(nes, name = "NES", col = colorRamp2(c(-3, 0, 3), c("#3B6FB6", "white", "#C0392B")),
                cluster_columns = FALSE, row_names_gp = gpar(fontsize = 9), column_names_rot = 45,
                na_col = "grey90",
                cell_fun = function(j, i, xx, yy, w, hh, f) {
                  p <- pad[i, j]
                  if (!is.na(p)) grid.text(ifelse(p <= 0.001, "***", ifelse(p <= 0.01, "**", ifelse(p <= 0.05, "*", ""))), xx, yy, gp = gpar(fontsize = 8))
                },
                column_title = sprintf("Hallmark GSEA, all pairwise comparisons (%s)\nNES > 0: higher in first group. * padj <= 0.05, ** <= 0.01, *** <= 0.001",
                                       VERSIONS[v]),
                column_title_gp = gpar(fontsize = 10))
  save_base(function() draw(ht), file.path(outdir, file_stem), 9, 2 + 0.22 * length(keep))
}
hm_plot("with_LOC", "hallmark_NES_heatmap")
hm_plot("named_only", "hallmark_NES_heatmap_named_only")

# ---- Figure 2: top GSEA sets per comparison (with_LOC, GO BP + Reactome + Hallmark) ----
dir.create(file.path(outdir, "top_sets"), showWarnings = FALSE)
for (nm in names(x$res)) {
  d <- gsea[gsea$comparison == nm & gsea$version == "with_LOC" & gsea$collection != "WP" & !is.na(gsea$padj) & gsea$padj <= 0.05, ]
  if (nrow(d) == 0) next
  d <- rbind(head(d[d$NES > 0, ][order(d$padj[d$NES > 0]), ], 10), head(d[d$NES < 0, ][order(d$padj[d$NES < 0]), ], 10))
  d$label <- paste0(substr(d$pathway, 1, 70), " [", d$collection, "]")
  d$label <- factor(d$label, levels = d$label[order(d$NES)])
  p <- ggplot(d, aes(NES, label, size = size, colour = -log10(padj))) + geom_point() +
    geom_vline(xintercept = 0, colour = "grey60") +
    scale_colour_viridis_c(end = 0.9) +
    labs(title = pretty(nm), subtitle = "Top 10 gene sets each way (GSEA, named + LOC genes)",
         x = "Normalised enrichment score (NES > 0: higher in first group)", y = NULL, size = "Set size", colour = "-log10 padj") +
    theme_bw(base_size = 10)
  save_plot(p, file.path(outdir, "top_sets", paste0("top_sets_", nm)), 11, 1.5 + 0.3 * nrow(d))
}

writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
print(summ); print(agree)
message("Done.")
