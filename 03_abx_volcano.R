# ABX volcano with the reference flipped: +ABX (C+E) vs -ABX (B+D, reference).
# Same model as 260326_script.R (A, B+D, C+E, F, G; prophylactic excluded); VARIANT decides mare 56.
# Usage: Rscript 03_abx_volcano.R COUNTS META FILTER VARIANT(with56|no56) THREADS OUTDIR GPROF MARCH_XLSX
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 8)
counts_path <- args[1]; meta_path <- args[2]; gene_filter <- args[3]; variant <- args[4]
threads <- as.integer(args[5]); outdir <- args[6]; gprof <- args[7] == "yes"; march_xlsx <- args[8]
source("scripts/common.R")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
stopifnot(variant %in% c("with56", "no56"))

counts_all <- read_counts(counts_path)
md <- read_metadata(meta_path)
check_groups(md, counts_all)

md$ABX_group <- dplyr::recode(md$Letter, B = "B+D", D = "B+D", C = "C+E", E = "C+E")
keep <- md$ID[md$Letter %in% c("A", "B", "C", "D", "E", "F", "G") & md$ID %in% colnames(counts_all)]
if (variant == "no56") keep <- setdiff(keep, "56")
cd <- md[keep, ]
cd$ABX_group <- relevel(factor(cd$ABX_group), ref = "B+D")
print(table(cd$ABX_group))
stopifnot(sum(cd$ABX_group == "B+D") == 9, sum(cd$ABX_group == "C+E") == 19)
write.csv(cd, file.path(outdir, "samples_used.csv"), row.names = FALSE)

cnt <- filter_genes(counts_all[, keep], counts_all, gene_filter, min(table(cd$ABX_group)))
dds <- run_deseq(cnt, cd, "ABX_group", threads)
df <- get_res(dds, "ABX_group", "C+E", "B+D")

GOI <- c("S100A7", "LILRA", "GAD2")
title <- paste0("+ABX (C+E, n=19) vs -ABX (B+D, n=9, reference)\nmare 56 ", ifelse(variant == "with56", "included", "excluded"),
                "; gene filter: ", gene_filter)
save_plot(volcano_plot(df, title, force_label = GOI), file.path(outdir, "volcano"))

# Raw counts per group for the genes named in the email (several rest on 1-3 mares)
goi_counts <- do.call(rbind, lapply(intersect(GOI, rownames(counts_all)), function(g)
  data.frame(gene = g, group = cd$ABX_group, mare = cd$ID, count = counts_all[g, cd$ID])))
goi_counts <- goi_counts[order(goi_counts$gene, goi_counts$group, -goi_counts$count), ]
write_de_xlsx(df, file.path(outdir, "261023_COMPARISON_abx_C.E_vs_B.D.xlsx"), "+ABX (C+E)", "-ABX (B+D)", gprof)

# Sanity checks against the email: S100A7, LILRA up and GAD2 down in +ABX
goi <- df[df$gene %in% GOI, c("gene", "baseMean", "log2FoldChange", "padj", "Class")]
print(goi)
expect <- c(S100A7 = 1, LILRA = 1, GAD2 = -1)
for (g in intersect(names(expect), goi$gene)) {
  if (sign(goi$log2FoldChange[goi$gene == g]) != expect[[g]]) warning("Unexpected direction for ", g)
}

# Compare with the March B+D vs C+E workbook: LFC should be exactly negated, padj the same
chk <- data.frame(check = character(), value = character())
if (file.exists(march_xlsx)) {
  old <- openxlsx::read.xlsx(march_xlsx, sheet = "All_Genes")
  m <- merge(df[, c("gene", "log2FoldChange", "padj")], old[, c("gene", "log2FoldChange", "padj")], by = "gene", suffixes = c("_new", "_march"))
  ok <- complete.cases(m)
  bm <- df$baseMean[match(m$gene, df$gene)]
  hi <- ok & !is.na(bm) & bm >= 10
  set_eq <- function(new_cls, old_cls) setequal(df$gene[df$Class == new_cls], old$gene[old$Group %in% old_cls])
  chk <- data.frame(
    check = c("genes compared", "cor(new LFC, -March LFC), all genes", "cor(new LFC, -March LFC), baseMean >= 10",
              "max |new LFC + March LFC|, baseMean >= 10", "max |new padj - March padj|, baseMean >= 10",
              "max |new LFC + March LFC|, all genes",
              "DEGs now (up/down)", "DEGs March (up/down, flipped)", "Same DEG genes as March (flipped)?"),
    value = c(nrow(m), signif(cor(m$log2FoldChange_new[ok], -m$log2FoldChange_march[ok]), 6),
              signif(cor(m$log2FoldChange_new[hi], -m$log2FoldChange_march[hi]), 6),
              signif(max(abs(m$log2FoldChange_new[hi] + m$log2FoldChange_march[hi])), 3),
              signif(max(abs(m$padj_new[hi] - m$padj_march[hi])), 3),
              signif(max(abs(m$log2FoldChange_new[ok] + m$log2FoldChange_march[ok])), 3),
              paste(sum(df$Class == "Up-regulated"), sum(df$Class == "Down-regulated"), sep = "/"),
              paste(sum(old$Group == "Down-regulated", na.rm = TRUE), sum(old$Group == "Up-regulated", na.rm = TRUE), sep = "/"),
              set_eq("Up-regulated", "Down-regulated") && set_eq("Down-regulated", "Up-regulated")))
  print(chk)
}
openxlsx::write.xlsx(list(Genes_of_interest = goi, GOI_raw_counts = goi_counts, Check_vs_March = chk),
                     file.path(outdir, "sanity_checks.xlsx"))
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
message("Done.")
