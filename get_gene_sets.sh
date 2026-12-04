#!/bin/bash
# Gene sets for the pathway analyses, plus the EquCab3 gene list used to build the
# "testable in both studies" background for the shared-gene enrichment.
#  - g:Profiler human gene sets by gene name: GO biological process, Reactome, WikiPathways
#    (same database as the g:Profiler sheets in the DE workbooks; KEGG is not distributed).
#  - MSigDB Hallmark sets (50 broad, well-curated processes, e.g. inflammatory response).
#  - NCBI EquCab3.0 feature table (the annotation El-Sheikh Ali 2021 used: their loci are NC_0091xx).
# Usage: get_gene_sets.sh OUTDIR
set -euo pipefail
out="$1"; mkdir -p "$out"
gp=https://biit.cs.ut.ee/gprofiler/static/gprofiler_hsapiens.name.zip
hm=https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/h.all.v2025.1.Hs.symbols.gmt
ec3=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/002/863/925/GCF_002863925.1_EquCab3.0/GCF_002863925.1_EquCab3.0_feature_table.txt.gz

curl -fsSL "$gp" -o "$out/gprofiler.zip"
unzip -p "$out/gprofiler.zip" "hsapiens.GO:BP.name.gmt" > "$out/GO_BP.gmt"
unzip -p "$out/gprofiler.zip" hsapiens.REAC.name.gmt > "$out/REAC.gmt"
unzip -p "$out/gprofiler.zip" hsapiens.WP.name.gmt > "$out/WP.gmt"
rm "$out/gprofiler.zip"
curl -fsSL "$hm" -o "$out/HALLMARK.gmt"
curl -fsSL "$ec3" | zcat | awk -F'\t' '$1 == "gene" && $15 != "" { print $15 }' | sort -u > "$out/equcab3_gene_symbols.txt"

{ echo "Downloaded: $(date -u '+%Y-%m-%d %H:%M UTC')"
  echo "Sources: $gp (GO:BP, REAC, WP)"
  echo "         $hm"
  echo "         $ec3 (gene symbols only)"
  for f in GO_BP REAC WP HALLMARK; do echo "$f gene sets: $(wc -l < "$out/$f.gmt")"; done
  echo "EquCab3 gene symbols: $(wc -l < "$out/equcab3_gene_symbols.txt")"; } > "$out/DOWNLOADED.txt"
