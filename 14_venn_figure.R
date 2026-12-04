# Publication-style version of Aurore's natural vs induced placentitis Venn (2026-11-06 sketch):
# area-proportional circles, counts with up/down split, and the main functions of each region
# (from 09_shared_genes / 12_inter_study ORA). Counts are recomputed and checked against the sketch.
# Usage: Rscript 14_venn_figure.R MAIN_RDS SUPP_XLSX OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
main_rds <- args[1]; supp <- args[2]; outdir <- args[3]
source("scripts/common.R")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

x <- readRDS(main_rds)
ga <- x$res$G_vs_A
ours_up <- unique(ga$gene[ga$Class == "Up-regulated"]); ours_dn <- unique(ga$gene[ga$Class == "Down-regulated"])
ch <- openxlsx::read.xlsx(supp, sheet = 1, startRow = 3)
sym <- grep("Sumbol|Symbol", colnames(ch), value = TRUE)[1]; lfc <- grep("^Log2", colnames(ch), value = TRUE)[1]
ch[[lfc]] <- suppressWarnings(as.numeric(ch[[lfc]]))
th_up <- unique(na.omit(ch[[sym]][ch[[lfc]] > 0])); th_dn <- unique(na.omit(ch[[sym]][ch[[lfc]] < 0]))

n <- list(
  only_here = c(up = length(setdiff(ours_up, th_up)), down = length(setdiff(ours_dn, th_dn))),
  shared = c(up = length(intersect(ours_up, th_up)), down = length(intersect(ours_dn, th_dn))),
  only_2021 = c(up = length(setdiff(th_up, ours_up)), down = length(setdiff(th_dn, ours_dn))),
  opposite = length(intersect(ours_up, th_dn)) + length(intersect(ours_dn, th_up)))
tot <- sapply(n[1:3], sum)
stopifnot(tot[["only_here"]] == 2639, tot[["shared"]] == 1223, tot[["only_2021"]] == 1709, n$opposite == 25)

# Geometry: area-proportional circles from eulerr
fit <- eulerr::euler(c(A = tot[["only_here"]], B = tot[["only_2021"]], "A&B" = tot[["shared"]]), shape = "circle")
e <- fit$ellipses
circ <- function(h, k, r, id) { t <- seq(0, 2 * pi, length.out = 400); data.frame(x = h + r * cos(t), y = k + r * sin(t), id = id) }
cA <- circ(e["A", "h"], e["A", "k"], e["A", "a"], "A"); cB <- circ(e["B", "h"], e["B", "k"], e["B", "a"], "B")
# put A on the left
if (e["A", "h"] > e["B", "h"]) { cA$x <- -cA$x; cB$x <- -cB$x; e[, "h"] <- -e[, "h"] }
rA <- e["A", "a"]; rB <- e["B", "a"]; hA <- e["A", "h"]; hB <- e["B", "h"]; k0 <- e["A", "k"]
cB$y <- cB$y - (e["B", "k"] - k0)
xin <- (hA + rA + hB - rB) / 2                      # middle of the overlap lens
xA <- (hA - rA + hB - rB) / 2                       # middle of A-only crescent
xB <- (hA + rA + hB + rB) / 2                       # middle of B-only crescent

BLUE <- "#2a78d6"; ORANGE <- "#eb6834"; INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#8a8984"
fmt <- function(v) formatC(v, big.mark = ",", format = "d")
updown <- function(v) sprintf("↑ %s   ↓ %s", fmt(v[["up"]]), fmt(v[["down"]]))
R <- max(rA, rB)
ybot <- k0 - R * 1.22

lbl <- data.frame(
  x = c(xA, xin, xB), y = k0,
  big = fmt(tot), small = c(updown(n$only_here), updown(n$shared), updown(n$only_2021)))

# Function call-outs (top sets per region; see 13_Inter_study_regions / 09_Shared_genes)
fun <- data.frame(
  x = c(hA - rA * 1.06, xin, hB + rB * 1.06),
  y = c(k0 + R * 0.15, k0 + R * 1.42, k0 + R * 0.15),
  hjust = c(1, 0.5, 0),
  title = c("Only in natural placentitis", "Common to both", "Only in the induced model"),
  body = c(
    "↑ adaptive & lymphocyte-mediated immunity,\n   T-cell activation\n↓ no specific functions",
    "↑ interferon-γ & inflammatory response,\n   cytokine production, T-cell activation\n↓ anion & amino-acid transport, hormone metabolism",
    "↑ extracellular matrix organisation,\n   epithelial-mesenchymal transition, hypoxia\n↓ fatty-acid & amino-acid catabolism"))
seg <- data.frame(x = xin, xend = xin, y = k0 + R * 1.12, yend = k0 + R * 0.62)

p <- ggplot() +
  geom_polygon(data = cA, aes(x, y), fill = BLUE, alpha = 0.22, colour = BLUE, linewidth = 1) +
  geom_polygon(data = cB, aes(x, y), fill = ORANGE, alpha = 0.22, colour = ORANGE, linewidth = 1) +
  # set names: one row under both circles, split either side of the overlap, colour swatch first
  annotate("point", x = xin - R * 0.10 - R * 0.06, y = ybot, shape = 15, size = 5, colour = BLUE) +
  annotate("text", x = xin - R * 0.10 - R * 0.14, y = ybot, label = "Natural placentitis (this study)", fontface = "bold", size = 4.4, colour = INK, hjust = 1) +
  annotate("text", x = xin - R * 0.10 - R * 0.14, y = ybot - R * 0.14, label = sprintf("positive vs negative controls, %s DEGs", fmt(length(c(ours_up, ours_dn)))), size = 3.5, colour = INK2, hjust = 1) +
  annotate("point", x = xin + R * 0.10, y = ybot, shape = 15, size = 5, colour = ORANGE) +
  annotate("text", x = xin + R * 0.10 + R * 0.08, y = ybot, label = "Induced placentitis (El-Sheikh Ali et al., 2021)", fontface = "bold", size = 4.4, colour = INK, hjust = 0) +
  annotate("text", x = xin + R * 0.10 + R * 0.08, y = ybot - R * 0.14, label = sprintf("chorioallantois, %s DEGs", fmt(length(unique(c(th_up, th_dn))))), size = 3.5, colour = INK2, hjust = 0) +
  # identity swatches next to set names (so identity is not colour-alone; names carry it)
  geom_text(data = lbl, aes(x, y + R * 0.07, label = big), size = 8.5, fontface = "bold", colour = INK) +
  geom_text(data = lbl, aes(x, y - R * 0.13, label = small), size = 3.4, colour = INK2) +
  # opposite-direction genes, at the bottom of the lens
  annotate("text", x = xin, y = k0 - R * 0.50, label = sprintf("≠ %d", n$opposite), size = 4.6, fontface = "bold", colour = INK) +
  # call-outs
  geom_segment(data = seg, aes(x, y, xend = xend, yend = yend), colour = MUTED, linewidth = 0.4) +
  geom_text(data = fun, aes(x, y, label = title, hjust = hjust), fontface = "bold", size = 3.9, colour = INK, vjust = 0) +
  geom_text(data = fun, aes(x, y - R * 0.04, label = body, hjust = hjust), size = 3.3, colour = INK2, vjust = 1, lineheight = 1.05) +
  annotate("text", x = xin, y = k0 - R * 1.62,
           label = sprintf("≠ %d genes change in opposite directions (tissue maturation and remodelling, immune modulation, keratinisation)", n$opposite),
           size = 3.3, colour = INK2) +
  coord_equal(clip = "off") +
  scale_x_continuous(expand = expansion(mult = 0.45)) +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.04))) +
  labs(caption = paste0("Circle areas are proportional to gene numbers. ↑/↓ = up/down-regulated in placentitis vs controls. ",
                        "The 25 opposite-direction genes are counted in both outer regions.\n",
                        "Cut-offs differ: this study padj ≤ 0.05 and |log2FC| ≥ 2; El-Sheikh Ali q ≤ 0.05 with no fold-change cut-off. ",
                        "Functions: top over-represented gene sets per region (GO BP, Reactome, Hallmark).")) +
  theme_void(base_size = 12) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.caption = element_text(colour = INK2, size = 8.5, hjust = 0.5, lineheight = 1.1),
        plot.margin = margin(10, 10, 10, 10))
save_plot(p, file.path(outdir, "venn_natural_vs_induced"), 13, 7.5)
message("Done.")
