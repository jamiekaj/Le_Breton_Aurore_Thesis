# Aurore's question (2 Dec 2026): Figs 4.11 and 4.17 test each group vs N-CONT only. Here: every
# pairwise group comparison (10 pairs) per panel, plus Kruskal-Wallis per panel. Same data, groups and
# exclusions as 22_thesis_figures.R. Wilcoxon rank-sum per pair; BH across all pairs x panels of a figure.
# Output: one boxplot per panel with brackets for all 10 pairs, a pairs x panels overview grid per
# figure, and the workbook. PNGs at the top of OUTDIR (for sharing), SVGs in OUTDIR/svg.
# Usage (from 261023_Update/): Rscript scripts/25_all_pairwise_boxplots.R OUTDIR
args <- commandArgs(trailingOnly = TRUE); stopifnot(length(args) == 1)
outdir <- args[1]; dir.create(file.path(outdir, "svg"), recursive = TRUE, showWarnings = FALSE)
source("scripts/common.R")
COLS <- setNames(scales::hue_pal()(5), c("N-CONT", "UPA", "UD", "VD", "P-CONT"))
GRP <- c(A = "N-CONT", C = "UPA", E = "UD", F = "VD", G = "P-CONT")
sc <- openxlsx::read.xlsx("results/signature_min10/signature_results.xlsx", "Scores")
sc$ID <- as.character(sc$ID)
sc$Letter <- ifelse(grepl("^\\([A-G]\\)", sc$SetLabel), substr(sc$SetLabel, 2, 2), NA)
sc <- sc[sc$Letter %in% names(GRP) & sc$ID != "56", ]
sc$Group <- factor(GRP[sc$Letter], levels = GRP)
stopifnot(identical(as.vector(table(sc$Letter)), c(11L, 12L, 7L, 8L, 4L)))

hs <- openxlsx::read.xlsx("results/pathway_drivers_min10/pathway_drivers.xlsx", "Hallmark_scores_per_mare", check.names = FALSE)
KEY <- c("TNFA_SIGNALING_VIA_NFKB", "INFLAMMATORY_RESPONSE", "INTERFERON_GAMMA_RESPONSE", "IL6_JAK_STAT3_SIGNALING",
         "COMPLEMENT", "ALLOGRAFT_REJECTION", "EPITHELIAL_MESENCHYMAL_TRANSITION", "E2F_TARGETS", "G2M_CHECKPOINT")
ids <- setdiff(colnames(hs), "set")
h <- do.call(rbind, lapply(KEY, function(s) data.frame(panel = gsub("_", " ", tolower(s)), ID = ids, value = as.numeric(hs[hs$set == s, ids]))))
h$Group <- sc$Group[match(h$ID, sc$ID)]; h <- h[!is.na(h$Group), ]

cp <- openxlsx::read.xlsx("results/cell_types_min10/cell_types.xlsx", "Panels")
cs <- openxlsx::read.xlsx("results/cell_types_min10/cell_types.xlsx", "Scores_per_mare", check.names = FALSE, sep.names = " ")
cs$ID <- as.character(cs$ID)
keep_ct <- cp$cell_type[cp$coherent %in% TRUE]
ct <- do.call(rbind, lapply(keep_ct, function(k) data.frame(panel = k, ID = cs$ID, value = cs[[k]])))
ct$Group <- sc$Group[match(ct$ID, sc$ID)]; ct <- ct[!is.na(ct$Group), ]

stars <- function(p) ifelse(p <= 0.001, "***", ifelse(p <= 0.01, "**", ifelse(p <= 0.05, "*", "ns")))
pairs <- combn(GRP, 2, simplify = FALSE)
run <- function(d, fig) {
  pw <- do.call(rbind, lapply(split(d, factor(d$panel, levels = unique(d$panel))), function(x) {
    do.call(rbind, lapply(pairs, function(pr) {
      a <- x$value[x$Group == pr[1]]; b <- x$value[x$Group == pr[2]]
      data.frame(figure = fig, panel = x$panel[1], group1 = pr[1], group2 = pr[2], n1 = length(a), n2 = length(b),
                 median1 = median(a), median2 = median(b),
                 p = suppressWarnings(wilcox.test(a, b, exact = FALSE)$p.value))
    }))
  }))
  pw$padj_all_pairs <- p.adjust(pw$p, "BH"); pw$label <- stars(pw$padj_all_pairs)
  kw <- do.call(rbind, lapply(split(d, factor(d$panel, levels = unique(d$panel))), function(x)
    data.frame(figure = fig, panel = x$panel[1], KW_p = kruskal.test(value ~ Group, data = x)$p.value)))
  kw$KW_padj <- p.adjust(kw$KW_p, "BH")
  list(pw = pw, kw = kw)
}
r11 <- run(h, "Fig 4.11"); r17 <- run(ct, "Fig 4.17")
pw <- rbind(r11$pw, r17$pw); kw <- rbind(r11$kw, r17$kw)
num <- sapply(pw, is.numeric); pw[num] <- lapply(pw[num], signif, 3)
num <- sapply(kw, is.numeric); kw[num] <- lapply(kw[num], signif, 3)
openxlsx::write.xlsx(list(All_pairwise = pw, Kruskal_Wallis = kw), file.path(outdir, "all_pairwise_tests.xlsx"), overwrite = TRUE)

save2 <- function(p, name, w, h) {
  ggsave(file.path(outdir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, device = ragg::agg_png)
  ggsave(file.path(outdir, "svg", paste0(name, ".svg")), p, width = w, height = h, device = svglite::svglite)
}
star_key <- function(labs) {
  key <- c("*" = "* padj ≤ 0.05", "**" = "** padj ≤ 0.01", "***" = "*** padj ≤ 0.001")
  paste(c(key[intersect(names(key), labs)], if ("ns" %in% labs) "ns, not significant"), collapse = "; ")
}
slug <- function(x) gsub("[^A-Za-z0-9]+", "_", x)
# One panel: boxplot, labelled dots, a bracket for every pair (shortest spans lowest)
panel_plot <- function(d, pwp, fig, title, ylab, kwp) {
  d$Group <- factor(d$Group, levels = names(COLS)); d$x <- as.numeric(d$Group)
  set.seed(1); d$xj <- d$x + runif(nrow(d), -0.15, 0.15)
  pwp$x1 <- match(pwp$group1, names(COLS)); pwp$x2 <- match(pwp$group2, names(COLS))
  pwp <- pwp[order(pwp$x2 - pwp$x1, pwp$x1), ]
  rng <- diff(range(d$value)); top <- max(d$value); step <- 0.075 * rng
  pwp$y <- top + step * seq_len(nrow(pwp)); tick <- 0.02 * rng
  ggplot(d, aes(x, value)) + geom_hline(yintercept = 0, colour = "grey60") +
    geom_boxplot(aes(group = Group), outlier.shape = NA, colour = "grey45", width = 0.6) +
    geom_point(aes(xj, colour = Group), size = 2) +
    ggrepel::geom_text_repel(aes(xj, label = ID), size = 2.3, colour = "grey20", seed = 1, max.overlaps = Inf,
                             min.segment.length = 0.2, segment.size = 0.2, box.padding = 0.12) +
    geom_segment(data = pwp, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.3) +
    geom_segment(data = pwp, aes(x = x1, xend = x1, y = y, yend = y - tick), inherit.aes = FALSE, linewidth = 0.3) +
    geom_segment(data = pwp, aes(x = x2, xend = x2, y = y, yend = y - tick), inherit.aes = FALSE, linewidth = 0.3) +
    geom_text(data = pwp, aes(x = (x1 + x2) / 2, y = y, label = label), inherit.aes = FALSE, vjust = -0.15,
              size = ifelse(pwp$label == "ns", 2.6, 3.6)) +
    scale_x_continuous(breaks = 1:5, labels = names(COLS), limits = c(0.5, 5.5)) +
    scale_colour_manual(values = COLS, guide = "none") +
    labs(x = NULL, y = ylab, title = title,
         subtitle = sprintf("%s · Kruskal–Wallis across the five groups: padj = %s", fig, signif(kwp, 2)),
         caption = paste0("Labels: mare ID. Brackets: Wilcoxon rank-sum for every pair of groups,\nBH-adjusted across all 10 pairs × all panels of ",
                          fig, " (", star_key(pwp$label), ").")) +
    theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
                                     plot.caption = element_text(hjust = 0, size = 8))
}
for (f in list(list(d = h, r = r11, fig = "Fig 4.11", tag = "Fig4.11", ylab = "Pathway score (mean z; 0 = average N-CONT)"),
               list(d = ct, r = r17, fig = "Fig 4.17", tag = "Fig4.17", ylab = "Cell-type marker score (z vs N-CONT)"))) {
  for (pn in unique(f$d$panel)) {
    ttl <- if (f$tag == "Fig4.11") paste0("Hallmark ", pn) else pn
    p <- panel_plot(f$d[f$d$panel == pn, ], f$r$pw[f$r$pw$panel == pn, ], f$fig, ttl, f$ylab, f$r$kw$KW_padj[f$r$kw$panel == pn])
    save2(p, paste0(f$tag, "_pairwise_", slug(pn)), 7, 7.5)
  }
  # Overview: every pair x panel, colour = -log10 padj
  o <- f$r$pw; o$pair <- factor(paste(o$group1, "vs", o$group2), levels = rev(unique(paste(o$group1, "vs", o$group2))))
  o$panel <- factor(o$panel, levels = unique(f$d$panel)); o$ml <- -log10(o$padj_all_pairs)
  p <- ggplot(o, aes(panel, pair, fill = ml)) + geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = ifelse(label == "ns", "", label), colour = ml > 0.6 * max(ml)), size = 4, show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "white")) +
    scale_fill_viridis_c(name = "−log10 padj", option = "viridis") +
    scale_x_discrete(labels = function(x) stringr::str_wrap(x, 14)) +
    labs(x = NULL, y = NULL, title = paste0(f$fig, ": all pairwise group comparisons"),
         caption = paste0("Wilcoxon rank-sum, BH-adjusted across all 10 pairs × all panels. Blank = not significant (",
                          star_key(setdiff(o$label, "ns")), ").")) +
    theme_minimal(base_size = 11) + theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 0, size = 8),
                                          plot.caption = element_text(hjust = 0, size = 8))
  save2(p, paste0(f$tag, "_pairwise_overview"), 1.3 * length(unique(o$panel)) + 3, 5.5)
}
options(width = 200)
cat("\n== Kruskal-Wallis ==\n"); print(kw, row.names = FALSE)
cat("\n== Significant pairs (padj <= 0.05, BH across all pairs x panels per figure) ==\n")
print(pw[pw$padj_all_pairs <= 0.05, c("figure","panel","group1","group2","median1","median2","p","padj_all_pairs","label")], row.names = FALSE)
cat("\n== Best non-N-CONT pairs (p < 0.05 unadjusted) ==\n")
print(pw[pw$group1 != "N-CONT" & pw$p < 0.05, c("figure","panel","group1","group2","median1","median2","p","padj_all_pairs")], row.names = FALSE)
