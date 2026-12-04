# CTUP (% increase over reference) vs gene expression, using Aurore's updated worksheet
# (0 = "within normal limits"). Replaces the Oct 2025 Pearson-on-TPM analysis with DESeq2
# using CTUP as a continuous variable, which gives FDR-adjusted p-values.
# Usage: Rscript 04_ctup.R COUNTS META HISTO_XLSX MAIN_RDS GENE_FILTER THREADS OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 7)
counts_path <- args[1]; meta_path <- args[2]; histo_path <- args[3]; main_rds <- args[4]
gene_filter <- args[5]; threads <- as.integer(args[6]); outdir <- args[7]
source("scripts/common.R")
suppressPackageStartupMessages(library(eulerr))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

counts_all <- read_counts(counts_path)
md <- read_metadata(meta_path)
check_groups(md, counts_all)

# ---- New worksheet: CTUP and ABX ----
w <- as.data.frame(readxl::read_excel(histo_path, sheet = "Sheet2"))
w <- w[!is.na(w$ID), ]
w$ID <- as.character(as.integer(w$ID))
w$CTUP_pct <- suppressWarnings(as.numeric(w$CTUP))
w$ABX <- factor(ifelse(w$Antibiotics == "Yes", "Yes", "No"), levels = c("No", "Yes"))
w <- w[w$ID %in% colnames(counts_all), ]
w$Letter <- md[w$ID, "Letter"]

# The ABX status in the new worksheet must agree with the one used for the group letters
chk <- w[w$Letter %in% c("B", "C", "D", "E", "F"), ]
bad <- chk$ID[(chk$ABX == "Yes") != (md[chk$ID, "Antibiotic_treatment"] == 1)]
if (length(bad)) stop("ABX status differs between worksheets for mares: ", paste(bad, collapse = " "))

GROUP_LABEL <- c("Negative control" = "Neg. ctrl.", UPA = "UPA", UD = "UD", VD = "Vulvar discharge")
w$GroupLabel <- unname(GROUP_LABEL[w$Group])

measured <- w$Group %in% c("UPA", "UD", "VD") & !is.na(w$CTUP_pct)
neg0 <- w$Group == "Negative control"

# Each set: which mares, the design, and the expected n (stops if the data change under us)
SETS <- list(
  primary = list(keep = measured, design = "~ CTUP10", n = 33,
                 desc = "All UPA, UD and VD mares with a CTUP value (0 = within normal limits)"),
  abx_adjusted = list(keep = measured, design = "~ ABX + CTUP10", n = 33,
                      desc = "As primary, adjusted for antibiotic treatment"),
  main_groups_only = list(keep = measured & w$Letter %in% c("C", "E", "F"), design = "~ CTUP10", n = 25,
                          desc = "Only groups kept in the main study (C, E, F; untreated B and D removed)"),
  plus_negctrl0 = list(keep = measured | neg0, design = "~ CTUP10", n = 44,
                       desc = "As primary plus negative controls, assuming their CTUP increase is 0 (not measured)"),
  upa_only = list(keep = measured & w$Group == "UPA", design = "~ CTUP10", n = 14,
                  desc = "UPA mares only (same 14 mares as the Oct 2025 analysis)")
)

# Positive vs negative control DEGs from the main model (mare 56 excluded)
ga <- readRDS(main_rds)$res$G_vs_A
ga_up <- ga$gene[ga$Class == "Up-regulated"]
ga_down <- ga$gene[ga$Class == "Down-regulated"]

# ---- CTUP distribution figure ----
pw <- w[measured | neg0, ]
pw$CTUP_plot <- ifelse(neg0[measured | neg0], 0, pw$CTUP_pct)
pw$Shape <- ifelse(pw$Group == "Negative control", "Not measured (shown as 0)", "Measured")
p <- ggplot(pw, aes(GroupLabel, CTUP_plot, colour = ABX, shape = Shape)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_point(size = 3, position = position_jitter(width = 0.15, height = 0, seed = 1)) +
  geom_text_repel(aes(label = ID), size = 3, show.legend = FALSE, seed = 1, max.overlaps = Inf) +
  scale_shape_manual(values = c("Measured" = 16, "Not measured (shown as 0)" = 1)) +
  labs(x = NULL, y = "CTUP increase over reference (%)", colour = "Antibiotics", shape = NULL) +
  theme_bw(base_size = 13) + theme(legend.position = "top")
save_plot(p, file.path(outdir, "CTUP_by_group"), width = 9, height = 6)

# ---- Helpers ----
spearman_vst <- function(vmat, trait) {
  r <- t(apply(vmat, 1, rank))
  rt <- rank(trait)
  rho <- as.vector(cor(t(r), rt))
  n <- length(trait)
  tstat <- rho * sqrt((n - 2) / pmax(1 - rho^2, 1e-12))
  p <- 2 * pt(-abs(tstat), df = n - 2)
  data.frame(gene = rownames(vmat), spearman_rho = rho, spearman_p = p, spearman_padj = p.adjust(p, "BH"))
}

ctup_volcano <- function(df, title) {
  d <- df[!is.na(df$padj), ]
  d$logp <- -log10(d$padj)
  named <- !grepl("^LOC", d$gene)
  lab <- c(head(d$gene[d$Class == "Positive" & named], TOP_N), head(d$gene[d$Class == "Negative" & named], TOP_N))
  d$label <- ifelse(d$gene %in% lab, d$gene, "")
  n_pos <- sum(d$Class == "Positive"); n_neg <- sum(d$Class == "Negative")
  ggplot(d, aes(log2FoldChange, logp, colour = Class)) +
    geom_point(size = 2, alpha = 0.75, shape = 16) +
    scale_colour_manual(values = c(Positive = COL_UP, Negative = COL_DOWN, "Not-significant" = "grey"),
                        labels = c(Positive = paste0("Higher with higher CTUP (", n_pos, ")"),
                                   Negative = paste0("Lower with higher CTUP (", n_neg, ")"),
                                   "Not-significant" = "Not significant")) +
    geom_hline(yintercept = -log10(PADJ), linetype = "dashed") +
    geom_vline(xintercept = 0, colour = "grey60") +
    geom_label_repel(aes(label = label), data = d[d$label != "", ], size = 2.8, colour = "black",
                     box.padding = 0.4, min.segment.length = 0, segment.colour = "grey50",
                     fill = alpha("white", 0.7), max.overlaps = Inf, show.legend = FALSE) +
    labs(title = title, x = expression(Log[2] * " fold change per 10% increase in CTUP"),
         y = expression(-log[10] * "(adj. p-value)")) +
    theme_classic(base_size = 12) + theme(legend.position = "top", legend.title = element_blank())
}

top_scatter <- function(df, vmat, cd, title) {
  sig <- df[df$Class != "Not-significant" & !grepl("^LOC", df$gene), ]
  pick <- head(if (nrow(sig)) sig$gene else df$gene[!grepl("^LOC", df$gene) & !is.na(df$padj)], 9)
  long <- do.call(rbind, lapply(pick, function(g) data.frame(
    gene = g, ID = colnames(vmat), expr = vmat[g, ], CTUP = cd$CTUP_pct, Group = cd$GroupLabel)))
  long$gene <- factor(long$gene, levels = pick)
  sub <- if (nrow(sig)) "Top significant named genes" else "No significant genes; top 9 named genes by p-value shown"
  ggplot(long, aes(CTUP, expr)) +
    geom_smooth(method = "lm", formula = y ~ x, colour = "black", se = TRUE, linewidth = 0.6) +
    geom_point(aes(colour = Group), size = 2) +
    facet_wrap(~gene, scales = "free_y") +
    labs(title = title, subtitle = sub, x = "CTUP increase over reference (%)", y = "Expression (VST)", colour = NULL) +
    theme_bw(base_size = 11) + theme(legend.position = "top")
}

# ---- Run each set ----
summary_rows <- list()
for (nm in names(SETS)) {
  s <- SETS[[nm]]
  cd <- w[s$keep, ]
  cd$CTUP_pct[cd$Group == "Negative control"] <- 0
  if (nrow(cd) != s$n) stop(sprintf("Set %s: expected %d mares, got %d", nm, s$n, nrow(cd)))
  cd$CTUP10 <- cd$CTUP_pct / 10
  rownames(cd) <- cd$ID
  message(sprintf("\n=== %s (n=%d): %s", nm, nrow(cd), s$design))
  print(table(cd$GroupLabel, cd$ABX))

  cnt <- filter_genes(counts_all[, cd$ID], counts_all, gene_filter, min_n = 4)
  dds <- DESeqDataSetFromMatrix(cnt, cd, design = as.formula(s$design))
  dds <- DESeq(dds, parallel = threads > 1, BPPARAM = MulticoreParam(threads))
  r <- results(dds, name = "CTUP10", alpha = PADJ)
  df <- data.frame(gene = rownames(r), as.data.frame(r), row.names = NULL, check.names = FALSE)
  df$Class <- ifelse(!is.na(df$padj) & df$padj <= PADJ,
                     ifelse(df$log2FoldChange > 0, "Positive", "Negative"), "Not-significant")

  # Share of a gene's normalised counts coming from its single highest mare (flags one-mare genes)
  nc <- counts(dds, normalized = TRUE)
  df$top_mare <- colnames(nc)[apply(nc[df$gene, , drop = FALSE], 1, which.max)]
  df$top_mare_share <- round(apply(nc[df$gene, , drop = FALSE], 1, function(v) if (sum(v) > 0) max(v) / sum(v) else NA), 3)

  # Robust = significant, expressed (baseMean >= 10) and not dominated by one mare
  df$Robust <- df$Class != "Not-significant" & df$baseMean >= 10 & df$top_mare_share < 0.5

  vsd <- vst(dds, blind = TRUE)
  vmat <- assay(vsd)
  sp <- spearman_vst(vmat[rownames(vmat) %in% df$gene[df$baseMean >= 10], , drop = FALSE], cd$CTUP_pct)
  df <- merge(df, sp, by = "gene", all.x = TRUE)
  df$PosVsNeg_DEG <- ifelse(df$gene %in% ga_up, "Up in Pos. ctrl.", ifelse(df$gene %in% ga_down, "Down in Pos. ctrl.", ""))
  df <- df[order(df$padj, df$pvalue), ]

  pos <- df$gene[df$Class == "Positive"]; neg <- df$gene[df$Class == "Negative"]
  one_mare <- sum(df$Class != "Not-significant" & df$top_mare_share >= 0.5, na.rm = TRUE)
  summary_rows[[nm]] <- data.frame(
    set = nm, description = s$desc, design = s$design, n_mares = nrow(cd),
    n_treated = sum(cd$ABX == "Yes"), genes_tested = sum(!is.na(df$padj)),
    higher_with_CTUP = length(pos), lower_with_CTUP = length(neg),
    sig_genes_half_counts_from_one_mare = one_mare,
    robust_sig_genes = sum(df$Robust, na.rm = TRUE),
    spearman_padj05 = sum(df$spearman_padj <= PADJ, na.rm = TRUE),
    higher_and_up_in_PosCtrl = length(intersect(pos, ga_up)),
    lower_and_down_in_PosCtrl = length(intersect(neg, ga_down)),
    opposite_to_PosCtrl = length(intersect(pos, ga_down)) + length(intersect(neg, ga_up)))

  sd <- file.path(outdir, nm); dir.create(sd, showWarnings = FALSE)
  wb <- createWorkbook()
  add <- function(name, x) { addWorksheet(wb, name); writeData(wb, name, x); freezePane(wb, name, firstRow = TRUE) }
  add("All_Genes", df)
  add("Higher_with_CTUP", df[df$Class == "Positive", ])
  add("Lower_with_CTUP", df[df$Class == "Negative", ])
  add("Robust_only", df[df$Robust %in% TRUE, ])
  add("Mares", cd[, c("ID", "Group", "Letter", "ABX", "CTUP_pct")])
  add("Parameters", data.frame(
    Parameter = c("Set", "Mares", "Design", "Effect size", "Significance", "Spearman columns",
                  "top_mare_share", "Robust", "PosVsNeg_DEG", "Gene filter"),
    Value = c(s$desc, nrow(cd), s$design,
              "log2FoldChange = change in log2 expression per 10 percentage-point increase in CTUP",
              sprintf("padj <= %.2f (Benjamini-Hochberg); no fold-change cut-off for a continuous variable", PADJ),
              "Rank correlation of VST expression with CTUP %, genes with baseMean >= 10, BH-adjusted",
              "Fraction of the gene's normalised counts from its single highest mare; >= 0.5 means one mare dominates",
              "TRUE = significant, baseMean >= 10 and top_mare_share < 0.5 (not driven by a single mare or near-zero counts)",
              "Gene is a DEG in positive vs negative control (main model, mare 56 excluded, padj <= 0.05, |log2FC| >= 2)",
              gene_filter)))
  saveWorkbook(wb, file.path(sd, paste0("CTUP_", nm, ".xlsx")), overwrite = TRUE)

  save_plot(ctup_volcano(df, sprintf("Gene expression vs CTUP: %s (n=%d)", nm, nrow(cd))), file.path(sd, "volcano"))
  save_plot(top_scatter(df, vmat, cd, sprintf("CTUP vs expression: %s", nm)), file.path(sd, "top_genes_scatter"), 11, 9)

  if (nm == "primary") {
    sets4 <- list(`Higher with CTUP` = pos, `Lower with CTUP` = neg,
                  `Up in Pos. vs Neg. ctrl.` = ga_up, `Down in Pos. vs Neg. ctrl.` = ga_down)
    sets4 <- sets4[lengths(sets4) > 0]
    if (length(sets4) >= 2) {
      fit <- euler(sets4)
      save_base(function() print(plot(fit, quantities = TRUE, fills = list(fill = scales::hue_pal()(length(sets4)), alpha = 0.5),
                                      labels = list(fontsize = 11),
                                      main = "CTUP-associated genes vs positive vs negative control DEGs")),
                file.path(sd, "euler_CTUP_vs_PosNeg"), 9, 8)
    }
  }
}

summ <- do.call(rbind, summary_rows)
write.csv(summ, file.path(outdir, "summary.csv"), row.names = FALSE)
print(summ[, -2])
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
message("Done.")
