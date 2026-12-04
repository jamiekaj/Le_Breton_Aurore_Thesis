#!/bin/bash
# Gene table from the TB-T2T GFF: name, NCBI GeneID, location, biotype, description (URL-encoded as in the GFF).
# Usage: make_gene_annotation.sh GFF OUT_TSV
set -euo pipefail
awk -F'\t' 'BEGIN { OFS = "\t"; print "gene", "ncbi_gene_id", "chrom", "start", "end", "biotype", "description" }
  $3 == "gene" || $3 == "pseudogene" {
    n = ""; id = ""; b = ""; d = ""
    if (match($9, /;Name=[^;]+/))         n  = substr($9, RSTART + 6,  RLENGTH - 6)
    if (match($9, /GeneID:[0-9]+/))       id = substr($9, RSTART + 7,  RLENGTH - 7)
    if (match($9, /gene_biotype=[^;]+/))  b  = substr($9, RSTART + 13, RLENGTH - 13)
    if (match($9, /description=[^;]+/))   d  = substr($9, RSTART + 12, RLENGTH - 12)
    print n, id, $1, $4, $5, b, d
  }' "$1" > "$2"
