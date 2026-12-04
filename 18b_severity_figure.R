# Figure 12 redrawn (1 December 2026): severity mare by mare (check B of 18_natural_unique.R).
# Same data and design as the original, but every induced mare (triangle) is labelled in every
# gene set, and natural mares (circles) are labelled once, so it is clear that each mare appears
# once per colour at the same x. Reads the B_Severity_by_mare sheet, so no refitting is needed.
# Usage (from 261023_Update/): Rscript scripts/18b_severity_figure.R UNIQUE_XLSX OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
source("scripts/common.R")
mare_tab <- openxlsx::read.xlsx(args[1], sheet = "B_Severity_by_mare")
SETS <- c("Shared DEGs (same direction)", "Natural only (step 1)", "Steps 1-4")
ms <- mare_tab[mare_tab$gene_set %in% SETS, ]
ms$gene_set <- factor(ms$gene_set, levels = SETS)
stopifnot(nrow(ms) == 30)

lab_ind <- ms[ms$study == "Induced", ]
lab_nat <- ms[ms$study == "Natural" & ms$gene_set == "Natural only (step 1)", ]
labs_all <- rbind(lab_ind, lab_nat)   # one repel layer, so induced and natural labels avoid each other

p <- ggplot(ms, aes(signature_score, median_ratio, colour = gene_set, shape = study)) +
  geom_hline(yintercept = c(0, 1), colour = "grey70", linetype = c("solid", "dashed")) +
  geom_line(data = ms[ms$study == "Induced", ], aes(group = gene_set), alpha = 0.4) +
  geom_point(size = 2.8) +
  ggrepel::geom_text_repel(data = labs_all, aes(label = mare), size = 2.8, colour = "grey20", seed = 1,
                           min.segment.length = 0, segment.size = 0.25, box.padding = 0.35,
                           max.overlaps = Inf, show.legend = FALSE) +
  scale_colour_viridis_d(end = 0.8, name = "Genes") +
  scale_shape_manual(values = c(Natural = 16, Induced = 17), name = "Mares") +
  labs(x = "Placentitis signature score (1 = typical natural positive control)",
       y = "Median change relative to the natural group change\n(1 = as large as in natural placentitis)",
       title = "Do the most affected induced mares show the natural-only genes?",
       caption = paste0("Each point: one placentitis mare on one gene set (change vs her own study's control mean, median over the set).\n",
                        "Each mare appears once per colour, at the same x. Triangles: induced mares (O-numbers), all labelled; circles: natural positive controls, labelled once.\n",
                        "If natural-only genes were just stronger disease, they would rise with the score like the shared genes.")) +
  theme_bw(base_size = 11) + theme(plot.caption.position = "plot", plot.caption = element_text(hjust = 0))
save_plot(p, file.path(args[2], "severity_by_mare"), 10, 7)
message("Done.")
