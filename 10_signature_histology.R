# Signature score vs cervical-pole histology: the numbers behind "modest association".
#  - Spearman rho with a bootstrap 95% CI, for the study mares (positive controls left out)
#  - The same without mare 46, and the range of rho when any single mare is dropped
#  - Positive controls shown separately as a reference, not pooled into the correlation
# Uses the per-mare scores from 05_signature.R; nothing is refitted.
# Usage: Rscript 10_signature_histology.R SIGNATURE_XLSX OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
sig_xlsx <- args[1]; outdir <- args[2]
source("scripts/common.R")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
B <- 5000

sc <- openxlsx::read.xlsx(sig_xlsx, sheet = "Scores")
sc$Letter <- sub("^\\(([A-G])\\).*", "\\1", sc$SetLabel)
sc$Letter[!grepl("^\\([A-G]\\)", sc$SetLabel)] <- NA
is_pos <- sc$SetLabel == "(G) Pos. ctrl."
# Mare 56 is a positive control in the worksheet but not on histology; she is left out of the study
# mares, as in 05_signature.R (whose set label "incl. mare 56" is wrong: 56 was excluded there, n = 47)
is_56 <- sc$ID == 56
VARS <- c(C_Inflammation = "Inflammation", C_Epithelial = "Epithelial change",
          C_Vascular = "Vascular change", C_Total_lesions = "Total lesion score")
SETS <- list(
  "Study mares (groups A-F; pos. ctrl. and mare 56 excluded)" = !is_pos & !is_56,
  "Study mares, without mare 46" = !is_pos & !is_56 & sc$ID != 46,
  "Study mares plus mare 56" = !is_pos,
  "Main-study groups A, C, E, F" = sc$Letter %in% c("A", "C", "E", "F"),
  "Main-study groups A, C, E, F, without mare 46" = sc$Letter %in% c("A", "C", "E", "F") & sc$ID != 46,
  "Non-control mares only (groups B-F)" = !is_pos & !is_56 & !(sc$Letter %in% "A"))

rho <- function(a, b) suppressWarnings(cor(a, b, method = "spearman"))
rows <- list()
for (s in names(SETS)) for (v in names(VARS)) {
  d <- sc[SETS[[s]] & !is.na(sc[[v]]) & !is.na(sc$Score), ]
  n <- nrow(d)
  ct <- suppressWarnings(cor.test(d$Score, d[[v]], method = "spearman", exact = FALSE))
  set.seed(123)
  boot <- replicate(B, { i <- sample.int(n, n, replace = TRUE); rho(d$Score[i], d[[v]][i]) })
  ci <- quantile(boot, c(0.025, 0.975), na.rm = TRUE)
  loo <- vapply(seq_len(n), function(i) rho(d$Score[-i], d[[v]][-i]), 0)
  rows[[paste(s, v)]] <- data.frame(
    mares = s, variable = VARS[[v]], n = n, rho = round(unname(ct$estimate), 2),
    CI95_low = round(ci[[1]], 2), CI95_high = round(ci[[2]], 2), p = signif(ct$p.value, 2),
    rho_drop_one_min = round(min(loo), 2), rho_drop_one_max = round(max(loo), 2),
    most_influential_mare = d$ID[which.max(abs(loo - ct$estimate))])
}
tab <- do.call(rbind, rows); rownames(tab) <- NULL
tab$padj_BH_within_set <- signif(ave(tab$p, tab$mares, FUN = function(p) p.adjust(p, "BH")), 2)

pos <- sc[is_pos | is_56, c("ID", "Score", names(VARS))]
pos[] <- lapply(pos, function(v) as.character(if (is.numeric(v)) round(v, 2) else v))
studyrange <- sapply(names(VARS), function(v) { r <- range(sc[[v]][!is_pos & !is_56], na.rm = TRUE); paste(r, collapse = "-") })
pos <- rbind(pos, data.frame(ID = "Study mares (range)", Score = paste(round(range(sc$Score[!is_pos & !is_56]), 2), collapse = " to "), t(studyrange), check.names = FALSE))

# ---- Figure: score vs inflammation and epithelial change, pos. ctrl. shown apart ----
long <- do.call(rbind, lapply(c("C_Inflammation", "C_Epithelial"), function(v)
  data.frame(ID = sc$ID, Score = sc$Score, Group = sc$SetLabel, pos = is_pos | is_56, value = sc[[v]], variable = VARS[[v]])))
long <- long[!is.na(long$value), ]
set.seed(1); long$xj <- long$value + runif(nrow(long), -1, 1) * 0.025 * ave(long$value, long$variable, FUN = max)   # same jitter for dots and ID labels, scaled to each panel
lab <- tab[tab$mares %in% names(SETS)[1:2] & tab$variable %in% VARS[c("C_Inflammation", "C_Epithelial")], ]
lab$text <- sprintf("%s: ρ %.2f (95%% CI %.2f to %.2f), n = %d",
                    ifelse(grepl("without", lab$mares), "without mare 46", "study mares"), lab$rho, lab$CI95_low, lab$CI95_high, lab$n)
lab <- aggregate(text ~ variable, lab, paste, collapse = "\n")
grp_cols <- setNames(c(scales::hue_pal()(8), "grey40"), sort(unique(sc$SetLabel)))
p <- ggplot(long, aes(value, Score)) +
  geom_smooth(data = long[!long$pos, ], method = "lm", formula = y ~ x, se = FALSE, colour = "black", linetype = "dashed", linewidth = 0.5) +
  geom_point(aes(xj, colour = Group, shape = pos), size = 2.6) +
  geom_text_repel(aes(xj, label = ID), size = 2.4, colour = "grey20", seed = 1, max.overlaps = Inf,
                  min.segment.length = 0.2, segment.colour = "grey60", segment.size = 0.25, box.padding = 0.15, point.padding = 0.1) +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = text), hjust = -0.03, vjust = 1.2, size = 3) +
  facet_wrap(~ variable, scales = "free_x") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 2), labels = c("Study mare", "Positive control or mare 56 (reference, not in ρ)"), name = NULL) +
  scale_colour_manual(values = grp_cols, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  labs(x = "Cervical pole histology score", y = "Placentitis signature score\n(0 = typical neg. ctrl., 1 = typical pos. ctrl.)") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom", legend.box = "vertical")
save_plot(p, file.path(outdir, "score_vs_histology_CI"), 13, 8.5)

openxlsx::write.xlsx(list(
  Correlations = tab, Positive_controls = pos,
  Methods = data.frame(Item = c("Score", "Correlation", "CI", "Drop-one", "Positive controls", "Multiple testing"),
    Detail = c("Placentitis signature score from 05_signature.R (signature built from the controls only; controls scored with a leave-out signature)",
               "Spearman rank correlation (histology scores are ordinal)",
               sprintf("Percentile bootstrap, %d resamples of mares", B),
               "ρ recomputed leaving out each mare in turn; min/max show how much one mare can move it",
               "Not included in the main correlations (mare 56 only in the 'plus mare 56' set): they sit at the extremes of both scales and would inflate ρ. Shown separately for reference",
               "BH across the 4 histology variables within each set of mares (the earlier summary corrected across all 16 variables tested)"))),
  file.path(outdir, "score_vs_histology.xlsx"))
print(tab)
message("Done.")
