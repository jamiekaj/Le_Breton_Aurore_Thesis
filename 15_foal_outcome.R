# Does the placentitis signature score relate to foal outcome? (follow-up idea 6, 2026-11-13)
# Study mares only (groups A-F; positive controls and mare 56 excluded; the prophylactic mares
# have no worksheet row). Outcomes come from Aurore's worksheet (Sheet2).
#  - Binary outcomes: score in affected vs unaffected foals, AUC with bootstrap 95% CI,
#    Wilcoxon p, BH across outcomes.
#  - Ordinal/continuous outcomes: Spearman rho with bootstrap 95% CI.
#  - "Placentitis-like" mares (score above every negative control) vs poor outcome: Fisher test.
# Few poor outcomes (6), so this is descriptive: no adjustment for group or treatment is possible.
# Usage: Rscript 15_foal_outcome.R SIGNATURE_XLSX HISTO_XLSX OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
sig_xlsx <- args[1]; histo <- args[2]; outdir <- args[3]
source("scripts/common.R")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
B <- 5000

sc <- openxlsx::read.xlsx(sig_xlsx, sheet = "Scores"); sc$ID <- as.character(sc$ID)
w <- as.data.frame(readxl::read_excel(histo, sheet = "Sheet2", .name_repair = "unique_quiet"))
w <- w[!is.na(w$ID), ]; w$ID <- as.character(as.integer(w$ID))
num <- function(v) suppressWarnings(as.numeric(v))
col <- function(pattern) { m <- grep(pattern, colnames(w), value = TRUE); stopifnot(length(m) >= 1); m[1] }
yn <- function(v, yes) ifelse(is.na(v) | v %in% c("na", "NA", "unknown", "Unknown", "n/a", "N/A"), NA, as.integer(v %in% yes))

o <- data.frame(ID = w$ID)
o$Poor_outcome          <- ifelse(w[[col("^Outcome$")]] %in% c("Yes", "No"), as.integer(w[[col("^Outcome$")]] == "No"), NA)
o$Dead_by_28d           <- yn(w[[col("^Outcome.at.28d$|^Outcome at 28d$")]], "Dead")
o$Not_healthy           <- yn(w[[col("Healthy")]], "No")
o$Hospitalised          <- num(w[[col("known.hospitalisation|known hospitalisation")]])
o$Foal_antibiotics_28d  <- yn(w[[col("^Foal.Atbx|^Foal Atbx")]], "Yes")
o$Low_IgG               <- ifelse(is.na(num(w[[col("^IgG.\\(1=low")]])), NA, as.integer(num(w[[col("^IgG.\\(1=low")]]) < 3))
fq <- w[[col("^Foaling.quality|^Foaling quality")]]
o$Abnormal_foaling      <- ifelse(is.na(fq), NA, as.integer(fq != "Straightforward"))
o$Placental_abnormality <- yn(w[[col("^Placental.abnormalities|^Placental abnormalities")]], "Abnormal")
o$Placental_separation  <- yn(w[[col("^Placental.separation|^Placental separation")]], "Yes")
o$Illness_episodes      <- num(w[[col("Total.episodes.of.illness|Total episodes of illness")]])
o$Birth_weight_kg       <- num(w[[col("^Birth_Weight")]])
o$Gestation_days        <- num(w[[col("^GA_parturition")]])

d <- merge(sc[, c("ID", "SetLabel", "Score")], o, by = "ID")
d <- d[d$SetLabel != "(G) Pos. ctrl." & d$ID != "56", ]
thr <- max(d$Score[d$SetLabel == "(A) Neg. ctrl."])
d$Placentitis_like <- d$Score > thr

BIN <- c(Poor_outcome = "Poor foal outcome (dead, stillborn or unhealthy)", Dead_by_28d = "Dead by 28 days",
         Not_healthy = "Alive but not healthy", Hospitalised = "Foal hospitalised",
         Foal_antibiotics_28d = "Foal received antibiotics < 28 d", Low_IgG = "IgG not high (< 800)",
         Abnormal_foaling = "Assisted delivery, dystocia or red bag", Placental_abnormality = "Gross placental abnormality",
         Placental_separation = "Placental separation (ultrasound)")
CONT <- c(Illness_episodes = "Episodes of illness < 28 d", Birth_weight_kg = "Birth weight (kg)", Gestation_days = "Gestation length (days)")

auc <- function(s, y) { r <- rank(s); n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
res_bin <- do.call(rbind, lapply(names(BIN), function(v) {
  ok <- !is.na(d[[v]]); s <- d$Score[ok]; y <- d[[v]][ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 < 2 || n0 < 2) return(data.frame(outcome = BIN[[v]], n = length(y), affected = n1, median_score_affected = NA, median_score_unaffected = NA, AUC = NA, CI95_low = NA, CI95_high = NA, p = NA, affected_IDs = paste(d$ID[ok][y == 1], collapse = ", ")))
  set.seed(123)
  bt <- replicate(B, { i1 <- sample(which(y == 1), n1, TRUE); i0 <- sample(which(y == 0), n0, TRUE); auc(s[c(i1, i0)], y[c(i1, i0)]) })
  data.frame(outcome = BIN[[v]], n = length(y), affected = n1,
             median_score_affected = round(median(s[y == 1]), 2), median_score_unaffected = round(median(s[y == 0]), 2),
             AUC = round(auc(s, y), 2), CI95_low = round(quantile(bt, 0.025)[[1]], 2), CI95_high = round(quantile(bt, 0.975)[[1]], 2),
             p = signif(wilcox.test(s[y == 1], s[y == 0], exact = FALSE)$p.value, 2),
             affected_IDs = paste(sort(as.integer(d$ID[ok][y == 1])), collapse = ", "))
}))
res_bin$padj_BH <- signif(p.adjust(res_bin$p, "BH"), 2)

res_cont <- do.call(rbind, lapply(names(CONT), function(v) {
  ok <- !is.na(d[[v]]); s <- d$Score[ok]; x <- d[[v]][ok]; n <- length(s)
  ct <- suppressWarnings(cor.test(s, x, method = "spearman", exact = FALSE))
  set.seed(123); bt <- replicate(B, { i <- sample.int(n, n, TRUE); suppressWarnings(cor(s[i], x[i], method = "spearman")) })
  data.frame(outcome = CONT[[v]], n = n, rho = round(unname(ct$estimate), 2),
             CI95_low = round(quantile(bt, 0.025, na.rm = TRUE)[[1]], 2), CI95_high = round(quantile(bt, 0.975, na.rm = TRUE)[[1]], 2),
             p = signif(ct$p.value, 2))
}))
res_cont$padj_BH <- signif(p.adjust(res_cont$p, "BH"), 2)

# Placentitis-like vs poor outcome
ok <- !is.na(d$Poor_outcome)
tab <- table(Placentitis_like = ifelse(d$Placentitis_like[ok], "Score above every neg. ctrl.", "Within neg. ctrl. range"),
             Foal_outcome = ifelse(d$Poor_outcome[ok] == 1, "Poor", "Good"))
ft <- fisher.test(tab)
cross <- as.data.frame.matrix(tab); cross$Placentitis_like <- rownames(cross); cross <- cross[, c("Placentitis_like", "Good", "Poor")]
cross$Fisher_p <- c(signif(ft$p.value, 2), NA)
cross$odds_ratio <- c(round(unname(ft$estimate), 1), NA)

# ---- Figures ----
grp_cols <- setNames(c(scales::hue_pal()(8), "grey40"), sort(unique(sc$SetLabel)))
key <- c("Poor_outcome", "Hospitalised", "Foal_antibiotics_28d", "Low_IgG", "Abnormal_foaling", "Placental_abnormality")
long <- do.call(rbind, lapply(key, function(v) {
  ok <- !is.na(d[[v]])
  data.frame(ID = d$ID[ok], Group = d$SetLabel[ok], Score = d$Score[ok],
             status = ifelse(d[[v]][ok] == 1, "Yes", "No"), outcome = BIN[[v]])
}))
long$outcome <- factor(long$outcome, levels = BIN[key])
long$status <- factor(long$status, levels = c("No", "Yes"))
set.seed(1); long$xj <- as.numeric(long$status) + runif(nrow(long), -0.18, 0.18)
lab <- res_bin[res_bin$outcome %in% BIN[key], ]
lab$outcome <- factor(lab$outcome, levels = BIN[key])
lab$text <- sprintf("AUC %.2f (95%% CI %.2f to %.2f)\nyes: n = %d", lab$AUC, lab$CI95_low, lab$CI95_high, lab$affected)
p <- ggplot(long, aes(status, Score)) +
  geom_hline(yintercept = thr, linetype = "dotted", colour = "grey40") +
  geom_boxplot(outlier.shape = NA, width = 0.5, colour = "grey50") +
  geom_point(aes(xj, colour = Group), size = 2.2) +
  ggrepel::geom_text_repel(aes(xj, label = ID), size = 2.2, colour = "grey20", seed = 1, max.overlaps = Inf,
                           min.segment.length = 0.2, segment.colour = "grey60", segment.size = 0.2, box.padding = 0.12) +
  geom_text(data = lab, aes(x = 0.45, y = Inf, label = text), hjust = 0, vjust = 1.2, size = 3) +
  facet_wrap(~ outcome, ncol = 3) +
  scale_colour_manual(values = grp_cols, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
  labs(x = NULL, y = "Placentitis signature score\n(0 = typical neg. ctrl., 1 = typical pos. ctrl.)",
       title = "Signature score and foal outcome (study mares, groups A–F)",
       caption = "Numbers: horse ID. Dotted line: highest negative control score. AUC 0.5 = no separation; 1 = affected foals always have higher scores.") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
save_plot(p, file.path(outdir, "score_vs_foal_outcome"), 13, 9)

fp <- rbind(data.frame(outcome = res_bin$outcome, est = res_bin$AUC - 0.5, lo = res_bin$CI95_low - 0.5, hi = res_bin$CI95_high - 0.5, n = res_bin$affected, type = "Binary: AUC − 0.5"),
            data.frame(outcome = res_cont$outcome, est = res_cont$rho, lo = res_cont$CI95_low, hi = res_cont$CI95_high, n = res_cont$n, type = "Continuous: Spearman ρ"))
fp$outcome <- factor(fp$outcome, levels = rev(fp$outcome))
p2 <- ggplot(fp[!is.na(fp$est), ], aes(est, outcome)) +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.25, orientation = "y", colour = "grey40") + geom_point(size = 2.6, colour = "#2a78d6") +
  facet_grid(type ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Association with signature score (95% bootstrap CI); right of 0 = higher score with the outcome", y = NULL,
       caption = "Study mares (groups A–F); positive controls and mare 56 not included") +
  theme_bw(base_size = 11)
save_plot(p2, file.path(outdir, "foal_outcome_associations"), 10, 5.5)

meth <- (function(x) data.frame(Item = names(x), Detail = unname(x)))(c(
  "Mares" = sprintf("Study mares (groups A–F) with a worksheet row: n = %d. Positive controls and mare 56 excluded; prophylactic mares (14, 22, 52) have no worksheet data", nrow(d)),
  "Poor foal outcome" = "Worksheet column 'Outcome' = No (dead, stillborn or alive but not healthy); 'na' treated as missing",
  "Binary outcomes" = sprintf("AUC = probability that an affected foal's mare has a higher signature score than an unaffected one; percentile bootstrap 95%% CI (%d resamples, stratified by outcome); Wilcoxon rank-sum p; BH across binary outcomes", B),
  "Continuous outcomes" = "Spearman ρ with percentile bootstrap 95% CI; BH across continuous outcomes",
  "Placentitis-like" = sprintf("Signature score above the highest negative control (%.2f)", thr),
  "Caveat" = "Few poor outcomes, and the groups differ in treatment, so these are unadjusted associations; they cannot show that the transcriptome causes, or predicts independently of clinical signs, a poor outcome"))
openxlsx::write.xlsx(list(Binary_outcomes = res_bin, Continuous_outcomes = res_cont, Placentitis_like_vs_outcome = cross,
                          Mares = d[order(-d$Score), ], Methods = meth),
                     file.path(outdir, "foal_outcome.xlsx"))
print(res_bin); print(res_cont); print(tab); print(ft$p.value)
message("Done.")
