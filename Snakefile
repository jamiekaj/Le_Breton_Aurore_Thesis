configfile: "config.yaml"

FILTERS = config["gene_filters"]
ABX = config["abx_variants"]
GPROF = "yes" if config.get("gprofiler", True) else "no"


rule all:
    input:
        expand("results/main_{f}/DEG_matrix.svg", f=FILTERS),
        expand("results/venn_{f}/euler_up.svg", f=FILTERS),
        expand("results/abx_{f}_{v}/volcano.svg", f=FILTERS, v=ABX),
        expand("results/ctup_{f}/summary.csv", f=FILTERS),
        expand("results/signature_{f}/summary.txt", f=FILTERS),
        expand("results/final_{f}/LOC_annotation_all_genes.xlsx", f=FILTERS),
        expand("results/pathways_{f}/pathways_overview.xlsx", f=FILTERS),
        expand("results/shared_genes_{f}/shared_genes_enrichment.xlsx", f=FILTERS),
        expand("results/signature_histology_{f}/score_vs_histology.xlsx", f=FILTERS),
        expand("results/pathway_drivers_{f}/pathway_drivers.xlsx", f=FILTERS),
        expand("results/inter_study_{f}/inter_study_regions.xlsx", f=FILTERS),
        expand("results/histology_ctup_{f}/histology_ctup.xlsx", f=FILTERS),
        expand("results/foal_outcome_{f}/foal_outcome.xlsx", f=FILTERS),
        expand("results/cell_types_{f}/cell_types.xlsx", f=FILTERS),
        expand("results/inter_study_reprocessed_{f}/natural_vs_induced_reprocessed.xlsx", f=FILTERS),


rule gene_lengths:
    input: config["gff"]
    output: "results/gene_lengths.tsv"
    log: "logs/gene_lengths.log"
    shell:
        r"""
        awk -F'\t' 'BEGIN{{OFS="\t"; print "gene","length"}}
             $3=="gene" && match($9, /ID=gene-[^;]+/) {{print substr($9, RSTART+8, RLENGTH-8), $5-$4+1}}' \
            "{input}" > {output} 2> {log}
        """


rule main_de:
    input:
        counts=config["counts"],
        meta=config["metadata"],
        lengths="results/gene_lengths.tsv",
        code=["scripts/01_main_de.R", "scripts/common.R"],
    output:
        matrix="results/main_{f}/DEG_matrix.svg",
        rds="results/main_{f}/main_de.rds",
    params: outdir="results/main_{f}", gprof=GPROF
    threads: 4
    log: "logs/main_de_{f}.log"
    shell:
        "Rscript scripts/01_main_de.R '{input.counts}' '{input.meta}' '{input.lengths}' "
        "{wildcards.f} {threads} {params.outdir} {params.gprof} > {log} 2>&1"


rule venn:
    input:
        rds="results/main_{f}/main_de.rds",
        supp=config["elsheikh_supp"],
        code=["scripts/02_venn.R", "scripts/common.R"],
    output: "results/venn_{f}/euler_up.svg"
    params: outdir="results/venn_{f}"
    log: "logs/venn_{f}.log"
    shell:
        "Rscript scripts/02_venn.R '{input.rds}' '{input.supp}' {params.outdir} > {log} 2>&1"


rule abx_volcano:
    input:
        counts=config["counts"],
        meta=config["metadata"],
        code=["scripts/03_abx_volcano.R", "scripts/common.R"],
    output: "results/abx_{f}_{v}/volcano.svg"
    params:
        outdir="results/abx_{f}_{v}",
        gprof=GPROF,
        march=config["abx_march_xlsx"],
    threads: 2
    log: "logs/abx_{f}_{v}.log"
    shell:
        "Rscript scripts/03_abx_volcano.R '{input.counts}' '{input.meta}' {wildcards.f} {wildcards.v} "
        "{threads} {params.outdir} {params.gprof} '{params.march}' > {log} 2>&1"


rule ctup:
    input:
        counts=config["counts"],
        meta=config["metadata"],
        histo=config["histo"],
        rds="results/main_{f}/main_de.rds",
        code=["scripts/04_ctup.R", "scripts/common.R"],
    output: "results/ctup_{f}/summary.csv"
    params: outdir="results/ctup_{f}"
    threads: 4
    log: "logs/ctup_{f}.log"
    shell:
        "Rscript scripts/04_ctup.R '{input.counts}' '{input.meta}' '{input.histo}' '{input.rds}' "
        "{wildcards.f} {threads} {params.outdir} > {log} 2>&1"


rule signature:
    input:
        counts=config["counts"],
        meta=config["metadata"],
        histo=config["histo"],
        code=["scripts/05_signature.R", "scripts/common.R"],
    output: "results/signature_{f}/summary.txt"
    params: outdir="results/signature_{f}"
    threads: 4
    log: "logs/signature_{f}.log"
    shell:
        "Rscript scripts/05_signature.R '{input.counts}' '{input.meta}' '{input.histo}' "
        "{wildcards.f} {threads} {params.outdir} > {log} 2>&1"


rule gene_annotation:
    input: gff=config["gff"], code="scripts/make_gene_annotation.sh"
    output: "results/gene_annotation.tsv"
    log: "logs/gene_annotation.log"
    shell: "bash scripts/make_gene_annotation.sh '{input.gff}' {output} 2> {log}"


rule ncbi_orthologs:
    input: code="scripts/get_ncbi_orthologs.sh"
    output:
        orth="resources/ncbi/horse_human_orthologs.tsv",
        info="resources/ncbi/Homo_sapiens.gene_info.gz",
    log: "logs/ncbi_orthologs.log"
    shell: "bash scripts/get_ncbi_orthologs.sh resources/ncbi > {log} 2>&1"


rule annotate_loc:
    input:
        genes="results/gene_annotation.tsv",
        orth="resources/ncbi/horse_human_orthologs.tsv",
        info="resources/ncbi/Homo_sapiens.gene_info.gz",
        main="results/main_{f}/DEG_matrix.svg",
        venn="results/venn_{f}/euler_up.svg",
        abx="results/abx_{f}_with56/volcano.svg",
        ctup="results/ctup_{f}/summary.csv",
        sig="results/signature_{f}/summary.txt",
        code="scripts/07_annotate_loc.R",
    output: "results/final_{f}/LOC_annotation_all_genes.xlsx"
    params: outdir="results/final_{f}"
    log: "logs/annotate_loc_{f}.log"
    shell:
        "Rscript scripts/07_annotate_loc.R {input.genes} {input.orth} {input.info} results "
        "{wildcards.f} with56 {params.outdir} > {log} 2>&1"


# ---- Additional analyses (Aurore's reply, 2026-11) ----
rule gene_sets:
    input: code="scripts/get_gene_sets.sh"
    output:
        expand("resources/genesets/{c}.gmt", c=["HALLMARK", "GO_BP", "REAC", "WP"]),
        "resources/genesets/equcab3_gene_symbols.txt",
    log: "logs/gene_sets.log"
    shell: "bash scripts/get_gene_sets.sh resources/genesets > {log} 2>&1"


GENESETS = expand("resources/genesets/{c}.gmt", c=["HALLMARK", "GO_BP", "REAC", "WP"])
MAP_INPUTS = dict(
    genes="results/gene_annotation.tsv",
    orth="resources/ncbi/horse_human_orthologs.tsv",
    info="resources/ncbi/Homo_sapiens.gene_info.gz",
)


rule pathways:
    input:
        rds="results/main_{f}/main_de.rds",
        loc="results/final_{f}/LOC_annotation_all_genes.xlsx",
        sets=GENESETS,
        code=["scripts/08_pathways.R", "scripts/enrich_common.R", "scripts/common.R"],
        **MAP_INPUTS,
    output: "results/pathways_{f}/pathways_overview.xlsx"
    params: outdir="results/pathways_{f}"
    threads: 4
    log: "logs/pathways_{f}.log"
    shell:
        "Rscript scripts/08_pathways.R {input.rds} {input.genes} {input.orth} {input.info} {input.loc} "
        "resources/genesets {threads} {params.outdir} > {log} 2>&1"


rule shared_genes:
    input:
        rds="results/main_{f}/main_de.rds",
        supp=config["elsheikh_supp"],
        loc="results/final_{f}/LOC_annotation_all_genes.xlsx",
        sets=GENESETS,
        ec3="resources/genesets/equcab3_gene_symbols.txt",
        code=["scripts/09_shared_genes.R", "scripts/enrich_common.R", "scripts/common.R"],
        **MAP_INPUTS,
    output: "results/shared_genes_{f}/shared_genes_enrichment.xlsx"
    params: outdir="results/shared_genes_{f}"
    log: "logs/shared_genes_{f}.log"
    shell:
        "Rscript scripts/09_shared_genes.R {input.rds} '{input.supp}' {input.genes} {input.orth} {input.info} "
        "{input.loc} resources/genesets {params.outdir} > {log} 2>&1"


rule signature_histology:
    input:
        xlsx="results/signature_{f}/signature_results.xlsx",
        code=["scripts/10_signature_histology.R", "scripts/common.R"],
    output: "results/signature_histology_{f}/score_vs_histology.xlsx"
    params: outdir="results/signature_histology_{f}"
    log: "logs/signature_histology_{f}.log"
    shell: "Rscript scripts/10_signature_histology.R {input.xlsx} {params.outdir} > {log} 2>&1"


# ---- Round 3 (Aurore, 2026-11-06) ----
rule pathway_drivers:
    input:
        rds="results/main_{f}/main_de.rds",
        loc="results/final_{f}/LOC_annotation_all_genes.xlsx",
        sets=GENESETS,
        pw="results/pathways_{f}/pathways_overview.xlsx",
        sig="results/signature_{f}/signature_results.xlsx",
        code=["scripts/11_pathway_drivers.R", "scripts/enrich_common.R", "scripts/common.R"],
        **MAP_INPUTS,
    output: "results/pathway_drivers_{f}/pathway_drivers.xlsx"
    params: outdir="results/pathway_drivers_{f}", pwdir="results/pathways_{f}"
    log: "logs/pathway_drivers_{f}.log"
    shell:
        "Rscript scripts/11_pathway_drivers.R {input.rds} {input.genes} {input.orth} {input.info} {input.loc} "
        "resources/genesets {params.pwdir} {input.sig} {params.outdir} > {log} 2>&1"


rule inter_study:
    input:
        rds="results/main_{f}/main_de.rds",
        supp=config["elsheikh_supp"],
        loc="results/final_{f}/LOC_annotation_all_genes.xlsx",
        sets=GENESETS,
        ec3="resources/genesets/equcab3_gene_symbols.txt",
        code=["scripts/12_inter_study.R", "scripts/enrich_common.R", "scripts/common.R"],
        **MAP_INPUTS,
    output: "results/inter_study_{f}/inter_study_regions.xlsx"
    params: outdir="results/inter_study_{f}"
    log: "logs/inter_study_{f}.log"
    shell:
        "Rscript scripts/12_inter_study.R {input.rds} '{input.supp}' {input.genes} {input.orth} {input.info} "
        "{input.loc} resources/genesets {params.outdir} > {log} 2>&1"


rule histology_ctup:
    input:
        sig="results/signature_{f}/signature_results.xlsx",
        histo=config["histo"],
        code=["scripts/13_histology_ctup.R", "scripts/common.R"],
    output: "results/histology_ctup_{f}/histology_ctup.xlsx"
    params: outdir="results/histology_ctup_{f}"
    log: "logs/histology_ctup_{f}.log"
    shell: "Rscript scripts/13_histology_ctup.R {input.sig} '{input.histo}' {params.outdir} > {log} 2>&1"


rule foal_outcome:
    input:
        sig="results/signature_{f}/signature_results.xlsx",
        histo=config["histo"],
        code=["scripts/15_foal_outcome.R", "scripts/common.R"],
    output: "results/foal_outcome_{f}/foal_outcome.xlsx"
    params: outdir="results/foal_outcome_{f}"
    log: "logs/foal_outcome_{f}.log"
    shell: "Rscript scripts/15_foal_outcome.R {input.sig} '{input.histo}' {params.outdir} > {log} 2>&1"


rule cell_types:
    input:
        counts=config["counts"],
        sig="results/signature_{f}/signature_results.xlsx",
        histo=config["histo"],
        loc="results/final_{f}/LOC_annotation_all_genes.xlsx",
        code=["scripts/16_cell_types.R", "scripts/enrich_common.R", "scripts/common.R"],
        **MAP_INPUTS,
    output: "results/cell_types_{f}/cell_types.xlsx"
    params: outdir="results/cell_types_{f}"
    log: "logs/cell_types_{f}.log"
    shell:
        "Rscript scripts/16_cell_types.R {input.counts} {input.sig} '{input.histo}' {input.genes} {input.orth} "
        "{input.info} {input.loc} {params.outdir} > {log} 2>&1"


# El-Sheikh Ali et al. raw data: processed outside this pipeline by
rule reprocessed_comparison:
    input:
        samples=config["elsheikh_samples"],
        rds="results/main_{f}/main_de.rds",
        sig="results/signature_{f}/signature_results.xlsx",
        supp=config["elsheikh_supp"],
        ct="results/cell_types_{f}/cell_types.xlsx",
        loc="results/final_{f}/LOC_annotation_all_genes.xlsx",
        sets=GENESETS,
        code=["scripts/17_reprocessed_comparison.R", "scripts/enrich_common.R", "scripts/common.R"],
        **MAP_INPUTS,
    output: "results/inter_study_reprocessed_{f}/natural_vs_induced_reprocessed.xlsx"
    params: outdir="results/inter_study_reprocessed_{f}", counts=config["elsheikh_counts"]
    threads: 4
    log: "logs/inter_study_reprocessed_{f}.log"
    shell:
        "Rscript scripts/17_reprocessed_comparison.R {params.counts} {input.samples} {input.rds} {input.sig} '{input.supp}' "
        "{input.ct} {input.genes} {input.orth} {input.info} {input.loc} resources/genesets {threads} {params.outdir} > {log} 2>&1"
