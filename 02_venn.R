# Natural (this study, G vs A, mare 56 excluded) vs experimentally induced placentitis
# (El-Sheikh Ali et al. 2021, Biol Reprod 104:638) — chorioallantois only.
# Usage: Rscript 02_venn.R MAIN_RDS SUPP_XLSX OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
rds <- args[1]; supp <- args[2]; outdir <- args[3]
source("scripts/common.R")
suppressPackageStartupMessages({ library(eulerr); library(UpSetR) })
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

x <- readRDS(rds)
ga <- x$res$G_vs_A
ours_up <- unique(ga$gene[ga$Class == "Up-regulated"])
ours_down <- unique(ga$gene[ga$Class == "Down-regulated"])

ch <- openxlsx::read.xlsx(supp, sheet = 1, startRow = 3)   # sheet 1 = chorioallantois
sym <- grep("Sumbol|Symbol", colnames(ch), value = TRUE)[1]
lfc <- grep("^Log2", colnames(ch), value = TRUE)[1]
stopifnot(!is.na(sym), !is.na(lfc))
ch[[lfc]] <- suppressWarnings(as.numeric(ch[[lfc]]))
their_up <- unique(na.omit(ch[[sym]][ch[[lfc]] > 0]))
their_down <- unique(na.omit(ch[[sym]][ch[[lfc]] < 0]))
message(sprintf("Ours: %d up, %d down | El-Sheikh Ali chorioallantois: %d up, %d down",
                length(ours_up), length(ours_down), length(their_up), length(their_down)))

OURS <- "Natural placentitis\n(this study, Pos. vs Neg. ctrl.)"
THEIRS <- "Induced placentitis\n(El-Sheikh Ali 2021)"
fills <- c(scales::hue_pal()(3)[1], scales::hue_pal()(3)[3])

for (dir in c("up", "down")) {
  sets <- setNames(list(if (dir == "up") ours_up else ours_down, if (dir == "up") their_up else their_down), c(OURS, THEIRS))
  fit <- euler(sets, shape = "circle")
  ttl <- paste0("DEGs ", ifelse(dir == "up", "up-regulated", "down-regulated"), " in placentitis (chorioallantois)")
  save_base(function() print(plot(fit, quantities = list(fontsize = 14), fills = list(fill = fills, alpha = 0.5),
                                  labels = list(fontsize = 12), main = list(label = ttl, fontsize = 15, fontface = "bold"))),
            file.path(outdir, paste0("euler_", dir)), 9, 8)
}

# 4-set UpSet: also shows genes that change direction between studies
four <- list(`This study up` = ours_up, `This study down` = ours_down,
             `El-Sheikh Ali up` = their_up, `El-Sheikh Ali down` = their_down)
four <- four[lengths(four) > 0]
if (length(four) >= 2) {
  save_base(function() print(upset(fromList(four), nsets = length(four), order.by = "freq", text.scale = 1.4)),
            file.path(outdir, "upset_4set"), 10, 6)
}

pad <- function(l) { m <- max(1, lengths(l)); as.data.frame(lapply(l, function(v) c(sort(v), rep("", m - length(v)))), check.names = FALSE) }
regions <- list(
  Up = pad(list(Shared = intersect(ours_up, their_up), This_study_only = setdiff(ours_up, their_up), ElSheikhAli_only = setdiff(their_up, ours_up))),
  Down = pad(list(Shared = intersect(ours_down, their_down), This_study_only = setdiff(ours_down, their_down), ElSheikhAli_only = setdiff(their_down, ours_down))),
  Opposite_direction = pad(list(Up_here_down_there = intersect(ours_up, their_down), Down_here_up_there = intersect(ours_down, their_up)))
)
ours_all <- c(ours_up, ours_down)
regions$Notes <- data.frame(Item = c(
  "This study", "El-Sheikh Ali 2021", "Thresholds (this study)",
  "This-study DEGs with unnamed LOC IDs (cannot match by symbol)", "Gene filter"),
  Value = c("Positive control (G, n=4; mare 56 excluded) vs negative control (A, n=11), DESeq2 on groups A/C/E/F/G",
            "Supplementary table 2, sheet 1 (chorioallantois), as published",
            sprintf("padj <= %.2f, |log2FC| >= %g", PADJ, LFC),
            sprintf("%d of %d", sum(grepl("^LOC", ours_all)), length(ours_all)), x$gene_filter))
openxlsx::write.xlsx(regions, file.path(outdir, "venn_regions.xlsx"))
message("Done.")
