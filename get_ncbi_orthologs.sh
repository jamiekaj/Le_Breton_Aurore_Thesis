#!/bin/bash
# Download NCBI's ortholog table and human gene info; keep only horse (9796) <-> human (9606) pairs.
# NCBI updates these files daily, so the download date is recorded in DOWNLOADED.txt.
# Usage: get_ncbi_orthologs.sh OUTDIR
set -euo pipefail
out="$1"; mkdir -p "$out"
base=https://ftp.ncbi.nlm.nih.gov/gene/DATA
curl -fsSL "$base/gene_orthologs.gz" -o "$out/gene_orthologs.gz"
zcat "$out/gene_orthologs.gz" | awk -F'\t' 'BEGIN { OFS = "\t"; print "horse_gene_id", "human_gene_id", "relationship" }
  $1 == 9606 && $4 == 9796 { print $5, $2, $3 }
  $1 == 9796 && $4 == 9606 { print $2, $5, $3 }' > "$out/horse_human_orthologs.tsv"
rm "$out/gene_orthologs.gz"
curl -fsSL "$base/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz" -o "$out/Homo_sapiens.gene_info.gz"
{ echo "Downloaded: $(date -u '+%Y-%m-%d %H:%M UTC')"
  echo "Sources: $base/gene_orthologs.gz (filtered to horse-human), $base/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz"
  echo "Horse-human pairs: $(($(wc -l < "$out/horse_human_orthologs.tsv") - 1))"; } > "$out/DOWNLOADED.txt"
