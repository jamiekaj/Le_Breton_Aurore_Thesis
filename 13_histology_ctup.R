# Signature score vs cervical histology and CTUP, round 3 (Aurore, 2026-11-06):
#  - Score vs histology figures without mare 56 (with and without the positive controls drawn)
#  - Score vs CTUP figure (absence of association as a finding)
#  - Which cervical parameters agree best with the transcriptome? Each cervical parameter
#    separately, the existing sub-totals, and Aurore's composite of the parameters that
#    predicted a negative foal outcome. All with bootstrap 95% CIs; composites are compared
#    with the total lesion score using a paired bootstrap of the difference in rho.
#    No data-driven search for the "best" combination: with 47 mares and most parameters
#    zero in nearly all of them, that would overfit (see Methods sheet).
# Usage: Rscript 13_histology_ctup.R SIGNATURE_XLSX HISTO_XLSX OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
sig_xlsx <- args[1]; histo <- args[2]; outdir <- args[3]
source("scripts/common.R")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
B <- 5000

sc <- openxlsx::read.xlsx(sig_xlsx, sheet = "Scores")
sc$ID <- as.character(sc$ID)
w <- as.data.frame(readxl::read_excel(histo, sheet = "Sheet2", .name_repair = "unique_quiet"))
w <- w[!is.na(w$ID), ]; w$ID <- as.character(as.integer(w$ID))
num <- function(v) suppressWarnings(as.numeric(v))
PARAMS <- c("C_Lymphocyte", "C_plasma_cell", "C_neutrophil", "C_macrophage", "C_eosinophil",
            "C_Mineralisation", "C_Necrosis", "C_ulceration", "C_nuclear_debris", "C_Fibrin",
            "C_Hyperplasia", "C_Villous_atrophy", "C_Squamous_metaplasia", "C_oedema", "C_haemorrhage",
            "C_hemosiderophages", "C_vascultitis", "C_vascular_hypertrophy", "C_neovascularisation",
            "C_fibrosis", "C_allantoic_hyperplasia")
stopifnot(all(PARAMS %in% colnames(w)))
hp <- data.frame(ID = w$ID, lapply(w[, PARAMS], num), check.names = FALSE)
OUTCOME <- c("C_Fibrin", "C_Necrosis", "C_nuclear_debris", "C_ulceration", "C_vascultitis", "C_neovascularisation",
             "C_haemorrhage", "C_neutrophil", "C_macrophage", "C_Lymphocyte", "C_plasma_cell")
hp$Composite_foal_outcome <- rowSums(hp[, OUTCOME])
hp$Composite_inflammatory_cells <- rowSums(hp[, c("C_neutrophil", "C_macrophage", "C_Lymphocyte", "C_plasma_cell", "C_eosinophil")])
sc <- merge(sc, hp, by = "ID", all.x = TRUE, sort = FALSE)

is_pos <- sc$SetLabel == "(G) Pos. ctrl."
study <- !is_pos & sc$ID != 56          # groups A-F, n = 47 with histology (as in 10_signature_histology)
grp_cols <- setNames(c(scales::hue_pal()(8), "grey40"), sort(unique(sc$SetLabel)))

rho <- function(a, b) suppressWarnings(cor(a, b, method = "spearman"))
corr_row <- function(d, v, label) {
  ok <- !is.na(d[[v]]) & !is.na(d$Score); a <- d$Score[ok]; b <- d[[v]][ok]; n <- length(a)
  if (n < 6 || length(unique(b)) < 2) return(data.frame(variable = label, n = n, nonzero = sum(b > 0), rho = NA, CI95_low = NA, CI95_high = NA, p = NA))
  ct <- suppressWarnings(cor.test(a, b, method = "spearman", exact = FALSE))
  set.seed(123)
  bt <- replicate(B, { i <- sample.int(n, n, TRUE); rho(a[i], b[i]) })
  ci <- quantile(bt, c(0.025, 0.975), na.rm = TRUE)
  data.frame(variable = label, n = n, nonzero = sum(b > 0), rho = round(unname(ct$estimate), 2),
             CI95_low = round(ci[[1]], 2), CI95_high = round(ci[[2]], 2), p = signif(ct$p.value, 2))
}

# ---- Each cervical parameter and composite (study mares) ----
d <- sc[study, ]
VARS <- c(setNames(PARAMS, PARAMS),
          C_Inflammation = "Sub-total: inflammation", C_Epithelial = "Sub-total: epithelial change",
          C_Vascular = "Sub-total: vascular", C_Total_lesions = "Total lesion score",
          Composite_foal_outcome = "Composite: foal-outcome parameters (11)")
par_tab <- do.call(rbind, lapply(names(VARS), function(v) cbind(column = v, corr_row(d, v, VARS[[v]]))))
par_tab$type <- ifelse(par_tab$column %in% PARAMS, "Single parameter", "Total / composite")
par_tab$padj_BH_single_parameters <- NA
sp <- par_tab$type == "Single parameter" & !is.na(par_tab$p)
par_tab$padj_BH_single_parameters[sp] <- signif(p.adjust(par_tab$p[sp], "BH"), 2)
par_tab$sparse <- par_tab$nonzero < 5
par_tab <- par_tab[order(par_tab$type, -abs(par_tab$rho)), ]

# Paired bootstrap: is a composite better than the total lesion score?
cmp <- do.call(rbind, lapply(c("Composite_foal_outcome", "C_Inflammation", "C_Epithelial"), function(v) {
  ok <- !is.na(d[[v]]) & !is.na(d$C_Total_lesions); dd <- d[ok, ]; n <- nrow(dd)
  set.seed(123)
  diff <- replicate(B, { i <- sample.int(n, n, TRUE); rho(dd$Score[i], dd[[v]][i]) - rho(dd$Score[i], dd$C_Total_lesions[i]) })
  data.frame(score = VARS[[v]], vs = "Total lesion score", rho_difference = round(rho(dd$Score, dd[[v]]) - rho(dd$Score, dd$C_Total_lesions), 2),
             CI95_low = round(quantile(diff, 0.025, na.rm = TRUE), 2), CI95_high = round(quantile(diff, 0.975, na.rm = TRUE), 2),
             share_of_bootstraps_better = round(mean(diff > 0, na.rm = TRUE), 2))
}))

# Figure: ρ with CI per parameter
fp <- par_tab[!is.na(par_tab$rho), ]
fp$label <- ifelse(fp$sparse, paste0(fp$variable, " *"), fp$variable)
fp$label <- factor(fp$label, levels = fp$label[order(fp$type, fp$rho)])
p1 <- ggplot(fp, aes(rho, label, colour = type)) +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_errorbarh(aes(xmin = CI95_low, xmax = CI95_high), height = 0.25) + geom_point(size = 2.5) +
  facet_grid(type ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = c("Single parameter" = "grey30", "Total / composite" = "#C0392B"), guide = "none") +
  labs(x = "Spearman ρ with placentitis signature score (95% bootstrap CI)", y = NULL,
       title = "Cervical pole histology vs transcriptome (study mares, n = 47)",
       subtitle = "* = parameter scored > 0 in fewer than 5 study mares (estimate unreliable)") +
  theme_bw(base_size = 11)
save_plot(p1, file.path(outdir, "histology_parameters_vs_score"), 10, 1.5 + 0.3 * nrow(fp))

# ---- Score vs histology, mare 56 removed ----
plot_histo <- function(with_pos, stem) {
  keep <- study | (with_pos & is_pos)
  vv <- c(C_Inflammation = "Inflammation", C_Epithelial = "Epithelial change", Composite_foal_outcome = "Foal-outcome composite")
  long <- do.call(rbind, lapply(names(vv), function(v)
    data.frame(ID = sc$ID[keep], Score = sc$Score[keep], Group = sc$SetLabel[keep], pos = is_pos[keep],
               value = sc[[v]][keep], variable = vv[[v]])))
  long <- long[!is.na(long$value), ]
  long$variable <- factor(long$variable, levels = vv)
  set.seed(1); long$xj <- long$value + runif(nrow(long), -1, 1) * 0.025 * ave(long$value, long$variable, FUN = max)   # same jitter for dots and ID labels, scaled to each panel
  lab <- par_tab[par_tab$column %in% names(vv), ]
  lab$variable <- factor(vv[lab$column], levels = vv)
  lab$text <- sprintf("ρ %.2f (95%% CI %.2f to %.2f), n = %d", lab$rho, lab$CI95_low, lab$CI95_high, lab$n)
  p <- ggplot(long, aes(value, Score)) +
    geom_smooth(data = long[!long$pos, ], method = "lm", formula = y ~ x, se = FALSE, colour = "black", linetype = "dashed", linewidth = 0.5) +
    geom_point(aes(xj, colour = Group, shape = pos), size = 2.6) +
    geom_text_repel(aes(xj, label = ID), size = 2.4, colour = "grey20", seed = 1, max.overlaps = Inf,
                    min.segment.length = 0.2, segment.colour = "grey60", segment.size = 0.25, box.padding = 0.15, point.padding = 0.1) +
    geom_text(data = lab, aes(x = -Inf, y = Inf, label = text), hjust = -0.03, vjust = 1.4, size = 3.2) +
    facet_wrap(~ variable, scales = "free_x") +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 2), labels = c("Study mare", "Positive control (reference, not in ρ)"), name = NULL) +
    scale_colour_manual(values = grp_cols, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
    labs(x = "Cervical pole histology score", y = "Placentitis signature score\n(0 = typical neg. ctrl., 1 = typical pos. ctrl.)",
         caption = "Numbers: horse ID. ρ: study mares (groups A–F); positive controls and mare 56 not included") +
    theme_bw(base_size = 12) + theme(legend.position = "bottom", legend.box = "vertical")
  if (!with_pos) p <- p + guides(shape = "none")
  save_plot(p, file.path(outdir, stem), 15, 8.5)
}
plot_histo(TRUE, "score_vs_histology_no56_with_posctrl")
plot_histo(FALSE, "score_vs_histology_no56_study_mares_only")

# ---- Score vs CTUP ----
ct <- sc[study & !is.na(sc$CTUP_pct), ]
ctr <- corr_row(ct, "CTUP_pct", "CTUP % increase")
ctr_pos <- corr_row(ct[ct$CTUP_pct > 0, ], "CTUP_pct", "CTUP % increase, raised CTUP only")
p3 <- ggplot(ct, aes(CTUP_pct, Score)) +
  geom_hline(yintercept = max(sc$Score[sc$SetLabel == "(A) Neg. ctrl."]), linetype = "dotted", colour = "grey40") +
  geom_point(aes(colour = SetLabel), size = 2.8) +
  geom_text_repel(aes(label = ID), size = 2.8, colour = "grey20", seed = 1, max.overlaps = Inf,
                  min.segment.length = 0.2, segment.colour = "grey60", segment.size = 0.25) +
  scale_colour_manual(values = grp_cols, name = NULL) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.5, size = 3.5,
           label = sprintf("All mares with CTUP: ρ %.2f (95%% CI %.2f to %.2f), p = %.2g, n = %d\nRaised CTUP only (> 0): ρ %.2f (95%% CI %.2f to %.2f), n = %d",
                           ctr$rho, ctr$CI95_low, ctr$CI95_high, ctr$p, ctr$n, ctr_pos$rho, ctr_pos$CI95_low, ctr_pos$CI95_high, ctr_pos$n)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  labs(x = "CTUP increase (%; 0 = within normal limits)", y = "Placentitis signature score\n(0 = typical neg. ctrl., 1 = typical pos. ctrl.)",
       caption = "Numbers: horse ID. Dotted line: highest negative control score. CTUP was not measured in controls.") +
  theme_bw(base_size = 12) + theme(legend.position = "right")
save_plot(p3, file.path(outdir, "score_vs_CTUP"), 10, 6)

openxlsx::write.xlsx(list(
  Cervical_parameters = par_tab, Composite_vs_total = cmp,
  CTUP = rbind(ctr, ctr_pos),
  Mares = sc[study | is_pos, c("ID", "SetLabel", "Score", "CTUP_pct", "C_Inflammation", "C_Epithelial", "C_Vascular",
                               "C_Total_lesions", "Composite_foal_outcome", "Composite_inflammatory_cells", PARAMS)],
  Methods = data.frame(Item = c("Mares", "Correlation", "Composite: foal outcome", "Inflammation sub-total",
                                "Composite vs total", "Sparse parameters", "Why no data-driven 'best combination'"),
    Detail = c("Study mares = groups A-F (positive controls and mare 56 excluded), n = 47 with histology. CTUP: the 33 of them with a CTUP value (UPA, UD and VD mares; controls not measured)",
               sprintf("Spearman ρ, percentile bootstrap 95%% CI (%d resamples). BH correction across the single parameters", B),
               paste("Sum of", paste(OUTCOME, collapse = ", "), "(parameters Aurore found predictive of negative foal outcome; chosen before looking at the transcriptome)"),
               "In the 47 study mares, lymphocyte, plasma cell, macrophage and eosinophil scores are 0 in every mare, so the inflammation sub-total here reflects neutrophils only (scored in 5 mares)",
                              "Paired bootstrap of ρ(composite) minus ρ(total lesion score), same resampled mares for both. A CI including 0 means no evidence that one agrees better than the other",
               "Parameters scored > 0 in fewer than 5 study mares: their ρ rests on a handful of mares and should not be interpreted",
               "Searching all combinations of 21 parameters for the highest correlation with 47 mares (most parameters are 0 in nearly all mares) would pick combinations that fit these mares by chance and would not hold in new mares. A pre-specified composite (like the foal-outcome one) avoids this. A penalised regression with cross-validation is possible, but would be exploratory at this sample size"))),
  file.path(outdir, "histology_ctup.xlsx"))
print(par_tab); print(cmp); print(rbind(ctr, ctr_pos))
message("Done.")
