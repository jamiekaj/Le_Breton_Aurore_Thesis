# Annotate LOC genes (no official symbol in TB-T2T) and write final copies of every deliverable
# workbook with an extra "LOC_annotation" sheet. Original workbooks are not modified.
# Usage: Rscript 07_annotate_loc.R GENE_TSV ORTHOLOGS_TSV HUMAN_INFO RESULTS_DIR GENE_FILTER ABX_VARIANT OUTDIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 7)
gene_tsv <- args[1]; orth_tsv <- args[2]; human_info <- args[3]; res_dir <- args[4]
gene_filter <- args[5]; abx_variant <- args[6]; outdir <- args[7]
suppressPackageStartupMessages({ library(openxlsx); library(GenomicRanges) })
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ---- Annotation table for every gene ----
ann <- read.delim(gene_tsv, quote = "", colClasses = "character")
ann$description <- vapply(ann$description, utils::URLdecode, "")
ann <- ann[ann$gene != "" & !duplicated(ann$gene), ]

orth <- read.delim(orth_tsv, colClasses = "character")
hs <- read.delim(gzfile(human_info), quote = "", colClasses = "character")
hs <- hs[hs$type_of_gene == "protein-coding", ]
orth$human_symbol <- hs$Symbol[match(orth$human_gene_id, hs$GeneID)]
orth$human_name <- hs$description[match(orth$human_gene_id, hs$GeneID)]
orth <- orth[!is.na(orth$human_symbol), ]
collapse <- function(x) paste(unique(x), collapse = "; ")
o_sym <- tapply(orth$human_symbol, orth$horse_gene_id, collapse)
o_name <- tapply(orth$human_name, orth$horse_gene_id, collapse)
ann$human_ortholog <- unname(o_sym[ann$ncbi_gene_id])
ann$human_ortholog_name <- unname(o_name[ann$ncbi_gene_id])
ann$human_match_method <- ifelse(is.na(ann$human_ortholog), NA, "NCBI ortholog")

# LOC genes rarely have NCBI orthologs (that is why they are LOC). For protein-coding genes,
# match the NCBI gene name to human gene / protein names (description, nomenclature full name,
# other designations). "X-like" names are matched on X and flagged as a gene-family match.
norm <- function(x) gsub("\\s+", " ", trimws(tolower(x)))
dict <- do.call(rbind, lapply(c("description", "Full_name_from_nomenclature_authority", "Other_designations"), function(cn) {
  v <- strsplit(hs[[cn]], "|", fixed = TRUE)
  data.frame(name = norm(unlist(v)), symbol = rep(hs$Symbol, lengths(v)), full = rep(hs$description, lengths(v)))
}))
dict <- dict[dict$name != "" & dict$name != "-" & !grepl("^LOC[0-9]+$", dict$symbol), ]   # human LOC symbols add nothing
d_sym <- tapply(dict$symbol, dict$name, collapse)
d_full <- tapply(dict$full, dict$name, collapse)
todo <- is.na(ann$human_ortholog) & ann$biotype == "protein_coding" & !grepl("^uncharacterized", ann$description)
nm <- norm(sub(",? partial$", "", ann$description))
is_like <- grepl("-like( protein)?$", nm)
key <- ifelse(is_like, sub("-like( protein)?$", "", nm), nm)
hit <- todo & key %in% names(d_sym)
ann$human_ortholog[hit] <- unname(d_sym[key[hit]])
ann$human_ortholog_name[hit] <- unname(d_full[key[hit]])
ann$human_match_method[hit] <- ifelse(is_like[hit], "name match, '-like' family member", "name match")
message(sprintf("Human symbol: %d NCBI ortholog, %d name match, %d '-like' family match",
                sum(ann$human_match_method == "NCBI ortholog", na.rm = TRUE),
                sum(ann$human_match_method == "name match", na.rm = TRUE),
                sum(ann$human_match_method == "name match, '-like' family member", na.rm = TRUE)))

# Nearest protein-coding gene (for non-coding genes); distance 0 = overlapping
gr <- GRanges(ann$chrom, IRanges(as.integer(ann$start), as.integer(ann$end)), gene = ann$gene)
pc <- gr[ann$biotype == "protein_coding"]
nc_idx <- which(ann$biotype != "protein_coding")
near <- distanceToNearest(gr[nc_idx], pc, ignore.strand = TRUE)
ann$nearest_protein_coding_gene <- NA_character_
ann$distance_to_nearest_bp <- NA_integer_
ann$nearest_protein_coding_gene[nc_idx[queryHits(near)]] <- pc$gene[subjectHits(near)]
ann$distance_to_nearest_bp[nc_idx[queryHits(near)]] <- mcols(near)$distance
nn <- ann$nearest_protein_coding_gene
ann$nearest_gene_human_ortholog <- ifelse(is.na(nn), NA, ann$human_ortholog[match(nn, ann$gene)])

# One readable label per gene
nearest_label <- ifelse(!is.na(ann$nearest_gene_human_ortholog) & grepl("^LOC", nn), ann$nearest_gene_human_ortholog, nn)
ann$label <- ifelse(!is.na(ann$human_ortholog),
  ifelse(ann$human_match_method == "NCBI ortholog", paste0("ortholog of human ", ann$human_ortholog),
  ifelse(ann$human_match_method == "name match", paste0("human ", ann$human_ortholog, " (", ann$description, ")"),
         paste0(ann$human_ortholog, " family member (", ann$description, ")"))),
  ifelse(ann$biotype == "protein_coding" & !grepl("^uncharacterized", ann$description), ann$description,
  ifelse(ann$biotype == "lncRNA" & !is.na(nn),
         sprintf("lncRNA %s %s", ifelse(ann$distance_to_nearest_bp == 0, "overlapping", "near"),
                 ifelse(ann$distance_to_nearest_bp == 0, nearest_label,
                        sprintf("%s (%.0f kb)", nearest_label, ann$distance_to_nearest_bp / 1000))),
         ann$description)))

loc <- ann[grepl("^LOC[0-9]+$", ann$gene), ]
COLS <- c("gene", "label", "biotype", "description", "ncbi_gene_id", "human_ortholog", "human_ortholog_name", "human_match_method",
          "nearest_protein_coding_gene", "nearest_gene_human_ortholog", "distance_to_nearest_bp")
loc <- loc[, COLS]
names(loc)[names(loc) == "description"] <- "ncbi_description"
message(sprintf("LOC genes: %d | with human ortholog: %d | lncRNA with nearest gene: %d",
                nrow(loc), sum(!is.na(loc$human_ortholog)),
                sum(loc$biotype == "lncRNA" & !is.na(loc$nearest_protein_coding_gene))))

# ---- Workbooks to annotate (path under OUTDIR mirrors the path under RESULTS_DIR) ----
books <- c(
  Sys.glob(file.path(res_dir, paste0("main_", gene_filter), "*_vs_*", "*.xlsx")),
  file.path(res_dir, paste0("venn_", gene_filter), "venn_regions.xlsx"),
  file.path(res_dir, sprintf("abx_%s_%s", gene_filter, abx_variant), "261023_COMPARISON_abx_C.E_vs_B.D.xlsx"),
  Sys.glob(file.path(res_dir, paste0("ctup_", gene_filter), "*", "CTUP_*.xlsx")),
  file.path(res_dir, paste0("signature_", gene_filter), "signature_results.xlsx"))
stopifnot(all(file.exists(books)))

# Sheets holding every gene tested, or no gene lists, are not scanned
SKIP <- "^(All_Genes|Lesions_genes|RawCounts|TPM|gprofiler|Parameters|Methods|Mares|Scores|Score_assoc|Covariate|Clusters|Notes)"
STAT_SHEETS <- c("All_Genes", "Signature_genes")

summary_rows <- list()
for (f in books) {
  sheets <- getSheetNames(f)
  found <- list()
  for (s in sheets[!grepl(SKIP, sheets)]) {
    d <- read.xlsx(f, sheet = s, check.names = FALSE)
    if (is.null(d) || !nrow(d)) next
    for (cn in names(d)) {
      v <- as.character(d[[cn]])
      hit <- unique(v[!is.na(v) & grepl("^LOC[0-9]+$", v)])
      if (length(hit)) found[[length(found) + 1]] <- data.frame(gene = hit, where = if (cn == "gene") s else paste0(s, ": ", cn))
    }
  }
  out <- sub(normalizePath(res_dir), normalizePath(outdir, mustWork = FALSE), normalizePath(f), fixed = TRUE)
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  wb <- loadWorkbook(f)
  if ("LOC_annotation" %in% sheets) removeWorksheet(wb, "LOC_annotation")
  if (length(found)) {
    fd <- do.call(rbind, found)
    where <- tapply(fd$where, fd$gene, function(x) paste(unique(x), collapse = "; "))
    tab <- data.frame(gene = names(where), found_in = unname(where))
    st <- intersect(STAT_SHEETS, sheets)[1]
    if (!is.na(st)) {
      sd <- read.xlsx(f, sheet = st, check.names = FALSE)
      keep <- intersect(c("gene", "baseMean", "log2FoldChange", "padj", "Class", "direction"), names(sd))
      tab <- merge(tab, sd[, keep, drop = FALSE], by = "gene", all.x = TRUE)
    }
    tab <- merge(tab, loc, by = "gene", all.x = TRUE)
    tab <- if ("padj" %in% names(tab)) tab[order(tab$padj), ] else tab[order(tab$gene), ]
  } else {
    tab <- data.frame(note = "No LOC genes in the gene-list sheets of this workbook")
  }
  addWorksheet(wb, "LOC_annotation")
  writeData(wb, "LOC_annotation", tab)
  freezePane(wb, "LOC_annotation", firstRow = TRUE)
  saveWorkbook(wb, out, overwrite = TRUE)
  n <- if ("gene" %in% names(tab)) nrow(tab) else 0
  summary_rows[[f]] <- data.frame(workbook = sub(paste0(normalizePath(outdir), "/"), "", out), loc_genes = n,
                                  with_human_ortholog = if (n) sum(!is.na(tab$human_ortholog)) else 0,
                                  lncRNA = if (n) sum(tab$biotype == "lncRNA", na.rm = TRUE) else 0)
}

# Reference table of every LOC gene in the genome, plus a summary of what was annotated
wb <- createWorkbook()
addWorksheet(wb, "All_LOC_genes"); writeData(wb, "All_LOC_genes", loc); freezePane(wb, "All_LOC_genes", firstRow = TRUE)
smry <- do.call(rbind, summary_rows)
addWorksheet(wb, "Workbooks_annotated"); writeData(wb, "Workbooks_annotated", smry)
addWorksheet(wb, "About")
writeData(wb, "About", data.frame(Column = c(
  "label", "biotype / ncbi_description / ncbi_gene_id", "human_ortholog / human_ortholog_name", "human_match_method",
  "nearest_protein_coding_gene / distance_to_nearest_bp", "nearest_gene_human_ortholog", "found_in", "Source files"),
  Meaning = c(
  "Best short description: human ortholog if one exists; otherwise the NCBI name for protein-coding genes; for lncRNAs the nearest protein-coding gene",
  "From the TB-T2T RefSeq annotation (GFF)",
  "Human gene symbol: from NCBI official orthologs where available, otherwise by matching the NCBI gene name to human gene/protein names",
  "'NCBI ortholog' = official 1:1 ortholog; 'name match' = identical gene/protein name; ''-like' family member' = homolog of that human gene, not necessarily its ortholog. Blank = no match (e.g. lncRNAs, uncharacterized proteins)",
  "For non-coding genes only: closest protein-coding gene in the genome; 0 = overlapping",
  "Human ortholog of that nearest gene, when the nearest gene is itself a LOC gene",
  "Sheet (and column) of the workbook where the LOC gene appears",
  paste(readLines(file.path(dirname(orth_tsv), "DOWNLOADED.txt")), collapse = " | "))))
saveWorkbook(wb, file.path(outdir, "LOC_annotation_all_genes.xlsx"), overwrite = TRUE)
print(smry, row.names = FALSE)
message("Done.")
