# Check recorded foal sex against X-chromosome genes that escape X inactivation (higher in females).
# The annotation has no XIST or Y genes, so these stand in. Small and fast; runs anywhere.
# Usage: Rscript scripts/06_foal_sex_check.R COUNTS HISTO_XLSX OUT_CSV
args <- commandArgs(trailingOnly = TRUE)
cnt <- as.matrix(read.csv(args[1], row.names = 1, check.names = FALSE))
lcpm <- log2(t(t(cnt) / colSums(cnt)) * 1e6 + 1)
g <- c("KDM6A", "EIF2S3", "ZFX", "KDM5C", "DDX3X", "TXLNG")
x <- colMeans(t(scale(t(lcpm[g, ]))))
w <- as.data.frame(readxl::read_excel(args[2], sheet = "Sheet2"))
w$ID <- as.character(as.integer(w$ID))
d <- data.frame(ID = names(x), X_escape_score = round(x, 2))
d$Recorded_foal_sex <- w$Foal_Sex[match(d$ID, w$ID)]
d$Worksheet_group <- w$Group[match(d$ID, w$ID)]
d$Predicted_from_RNA <- ifelse(d$X_escape_score > -0.13, "Female", ifelse(d$X_escape_score < -0.13, "Male", "Borderline"))
d$Agrees <- ifelse(is.na(d$Recorded_foal_sex) | d$Predicted_from_RNA == "Borderline", NA, d$Recorded_foal_sex == d$Predicted_from_RNA)
write.csv(d[order(d$X_escape_score), ], args[3], row.names = FALSE)
print(table(d$Recorded_foal_sex, d$Predicted_from_RNA, useNA = "ifany"))
