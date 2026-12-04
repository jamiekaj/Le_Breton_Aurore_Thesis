# Figure 8 redrawn (1 December 2026): natural vs induced fold changes, gene by gene.
# Replaces the scatter from 17_reprocessed_comparison.R. Same data and categories, but:
#   - viridis colours for the four DE categories ("Neither" stays light grey);
#   - light dotted lines at log2FC = +/-1 on both axes, the cut-off behind the colours;
#   - the 10 named genes (not LOC) furthest from the origin in each quadrant are labelled,
#     among genes DE in at least one study.
# Reads the Genes_both sheet written by 17_reprocessed_comparison.R, so no refitting is needed.
# Usage (from 261023_Update/): Rscript scripts/17b_foldchange_figure.R RESULT_XLSX OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
xlsx <- args[1]; outdir <- args[2]
source("scripts/common.R")

both <- openxlsx::read.xlsx(xlsx, sheet = "Genes_both")
stopifnot(nrow(both) == 18834)
x <- both$log2FoldChange_natural; y <- both$log2FoldChange_induced
de_n <- both$padj_natural <= PADJ & abs(x) >= 1
de_i <- both$padj_induced <= PADJ & abs(y) >= 1
both$cls <- ifelse(de_n & de_i, ifelse(sign(x) == sign(y), "DE in both, same direction", "DE in both, opposite"),
                   ifelse(de_n, "Natural only", ifelse(de_i, "Induced only", "Neither")))
LEV <- c("Neither", "Natural only", "Induced only", "DE in both, same direction", "DE in both, opposite")
both$cls <- factor(both$cls, levels = LEV)
print(table(both$cls))

vir <- viridisLite::viridis(4, end = 0.85)
cl_cols <- c(Neither = "grey85", `Natural only` = vir[2], `Induced only` = vir[4],
             `DE in both, same direction` = vir[3], `DE in both, opposite` = vir[1])

rho_all <- cor(x, y, method = "spearman")
eith <- de_n | de_i
rho_de <- cor(x[eith], y[eith], method = "spearman")

# Labels: top 10 named genes per quadrant by distance from the origin, DE in at least one study
both$quadrant <- paste(ifelse(x >= 0, "natural up", "natural down"), ifelse(y >= 0, "induced up", "induced down"), sep = " / ")
cand <- both[eith & !grepl("^LOC", both$gene), ]
cand$dist <- sqrt(cand$log2FoldChange_natural^2 + cand$log2FoldChange_induced^2)
lab <- do.call(rbind, lapply(split(cand, cand$quadrant), function(d) head(d[order(-d$dist), ], 10)))
print(lab[, c("quadrant", "gene", "log2FoldChange_natural", "log2FoldChange_induced", "cls")], row.names = FALSE)

p <- ggplot(both[order(both$cls), ], aes(log2FoldChange_natural, log2FoldChange_induced, colour = cls)) +
  geom_hline(yintercept = 0, colour = "grey50") + geom_vline(xintercept = 0, colour = "grey50") +
  geom_hline(yintercept = c(-1, 1), colour = "grey60", linetype = "dotted", linewidth = 0.4) +
  geom_vline(xintercept = c(-1, 1), colour = "grey60", linetype = "dotted", linewidth = 0.4) +
  geom_point(size = 0.7, alpha = 0.75) +
  geom_point(data = lab, shape = 21, size = 1.6, colour = "black", fill = NA, stroke = 0.4) +
  ggrepel::geom_text_repel(data = lab, aes(label = gene), size = 2.6, colour = "black", max.overlaps = Inf,
                           seed = 1, min.segment.length = 0, segment.colour = "grey40", segment.size = 0.25,
                           box.padding = 0.35, fontface = "italic") +
  scale_colour_manual(values = cl_cols, name = "padj ≤ 0.05 and |log2FC| ≥ 1") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.4, size = 3.5,
           label = sprintf("All %s genes: Spearman ρ %.2f\nDE in either study (n = %s): ρ %.2f",
                           format(nrow(both), big.mark = ","), rho_all, format(sum(eith), big.mark = ","), rho_de)) +
  labs(x = "log2 fold change, natural placentitis (this study: pos. vs neg. controls)",
       y = "log2 fold change, induced placentitis\n(El-Sheikh Ali et al., reprocessed)",
       title = "Natural vs induced placentitis: gene-by-gene fold changes",
       caption = paste0("Both data sets processed identically (TB-T2T, STAR, featureCounts, DESeq2).\n",
                        "Dotted lines: the 2-fold cut-off (|log2FC| = 1) used for the colours.\n",
                        "Labels: per quadrant, the 10 named genes furthest from the origin (DE in at least one study; LOC genes excluded).")) +
  theme_bw(base_size = 11) + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)))
save_plot(p, file.path(outdir, "foldchange_natural_vs_induced"), 11, 8)

# Interactive version: hover for gene name and values
hov <- both[order(both$cls), ]
hov$text <- sprintf("%s<br>natural log2FC %.2f (padj %.2g)<br>induced log2FC %.2f (padj %.2g)<br>%s",
                    hov$gene, hov$log2FoldChange_natural, hov$padj_natural, hov$log2FoldChange_induced, hov$padj_induced, hov$cls)
pl <- plotly::plot_ly(hov, x = ~log2FoldChange_natural, y = ~log2FoldChange_induced, color = ~cls, colors = cl_cols,
                      text = ~text, hoverinfo = "text", type = "scattergl", mode = "markers",
                      marker = list(size = 4, opacity = 0.75))
dl <- function(v, axis) lapply(c(-1, 1), function(a) {
  if (axis == "x") list(type = "line", x0 = a, x1 = a, y0 = 0, y1 = 1, yref = "paper", line = list(dash = "dot", color = "grey", width = 1))
  else list(type = "line", y0 = a, y1 = a, x0 = 0, x1 = 1, xref = "paper", line = list(dash = "dot", color = "grey", width = 1))
})
pl <- plotly::layout(pl, title = "Natural vs induced placentitis: gene-by-gene fold changes",
                     xaxis = list(title = "log2 fold change, natural placentitis"),
                     yaxis = list(title = "log2 fold change, induced placentitis"),
                     shapes = c(dl(NULL, "x"), dl(NULL, "y")),
                     annotations = lapply(seq_len(nrow(lab)), function(i) list(x = lab$log2FoldChange_natural[i], y = lab$log2FoldChange_induced[i],
                                                                              text = lab$gene[i], showarrow = TRUE, arrowsize = 0.4, ax = 20, ay = -15, font = list(size = 10))))
htmlwidgets::saveWidget(pl, file.path(outdir, "foldchange_natural_vs_induced.html"), selfcontained = TRUE,
                        title = "Natural vs induced fold changes")
unlink(file.path(outdir, "foldchange_natural_vs_induced_files"), recursive = TRUE)
write.csv(lab[, c("quadrant", "gene", "log2FoldChange_natural", "padj_natural", "log2FoldChange_induced", "padj_induced", "cls")],
          file.path(outdir, "foldchange_labelled_genes.csv"), row.names = FALSE)
message(sprintf("rho all %.3f; rho DE either %.3f (n = %d)", rho_all, rho_de, sum(eith)))
