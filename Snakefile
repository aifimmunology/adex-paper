import os
import gzip

import polars as pl

# bulk rna dataset variables
METHODS=["deseq2", "limma", "edgeR"]
STUDIES=["airway", "sound-life-wb-rna-seq"]
ANALYSIS_CONFIG = pl.read_csv("config/analysis.csv")
EXP_DESIGNS = dict(zip(ANALYSIS_CONFIG["Study"], ANALYSIS_CONFIG["Design"]))

# atac dataset variables
ATAC_CONFIG = pl.read_csv("config/scatac_analysis.csv")
ATAC_METHODS = ["snapatac2", "archr"]
ATAC_STUDIES = ATAC_CONFIG["Study"].to_list()
TREATMENTS = ["dmso_24","lenalidomide_24","bortezomib_24","dexamethasone_24"]
CELLTYPES = ["t_cd4_naive", "t_cd4_cm", "t_cd8_naive", "t_cd4_em", "t_cd8_memory", "t_cd4_treg"]

# olink dataset variables
OLINK_CONFIG = pl.read_csv("config/olink_analysis.csv")
OLINK_DESIGNS = dict(zip(OLINK_CONFIG["Study"], OLINK_CONFIG["Design"]))

ADEX_GITHUB="git@github.com:aifimmunology/adex.git"

wildcard_constraints:
    study="|".join(STUDIES + ATAC_STUDIES),
    celltype="|".join(CELLTYPES),
    method="|".join(METHODS + ATAC_METHODS)

rule all:
    input:
        # miscellaneous -------------------------------------------------------
        ".adex-paper/gene-aliases.parquet",
        ".adex-paper/gene-sets/MSigDB_Hallmark_2020.gmt",

        # rna results ---------------------------------------------------------
        expand([
            "results/deseq2/{study}/{group1}-{group2}-{contrast}/differential.csv.gz",
            "results/deseq2/{study}/{group1}-{group2}-{contrast}/plotMA.pdf",
            "results/limma/{study}/{group1}-{group2}-{contrast}/differential.csv.gz",
            "results/limma/{study}/{group1}-{group2}-{contrast}/plotMA.pdf",
            "results/edgeR/{study}/{group1}-{group2}-{contrast}/differential.csv.gz",
            "results/edgeR/{study}/{group1}-{group2}-{contrast}/plotMA.pdf",
        ], zip,
            study=ANALYSIS_CONFIG.select(pl.col("Study")).to_series().to_list(),
            group1=ANALYSIS_CONFIG.select(pl.col("Group1")).to_series().to_list(),
            group2=ANALYSIS_CONFIG.select(pl.col("Group2")).to_series().to_list(),
            contrast=ANALYSIS_CONFIG.select(pl.col("Contrast")).to_series().to_list()
        ),

        # collate differential results into one file per DE method
        expand("results/{method}/{study}/all-differential-results.csv.gz",
            method=METHODS,
            study=STUDIES
        ),

        expand(
            "results/{method}/{study}/{group1}-{group2}-{contrast}/gsea/gsea-results.tsv.gz",
            zip,
            method=[method for method in METHODS for _ in range(ANALYSIS_CONFIG.height)],
            study=ANALYSIS_CONFIG["Study"].to_list() * len(METHODS),
            group1=ANALYSIS_CONFIG["Group1"].to_list() * len(METHODS),
            group2=ANALYSIS_CONFIG["Group2"].to_list() * len(METHODS),
            contrast=ANALYSIS_CONFIG["Contrast"].to_list() * len(METHODS),
        ),

        expand("results/{method}/{study}/all-gsea-results.tsv.gz", method=METHODS, study=STUDIES),

        # atac results --------------------------------------------------------

        # rvd dataset download
        expand("data/rvd_scatac/filtered/{celltype}_metadata.csv", celltype = CELLTYPES),
        expand("data/rvd_scatac/filtered/{celltype}_fragments.tsv.gz", celltype=CELLTYPES),
        expand("data/rvd_scatac/filtered/{celltype}_fragments.tsv.gz.tbi", celltype=CELLTYPES),

        # rvd snapatac input
        expand("data/rvd_scatac/snapatac/{celltype}_snap.h5ad", celltype=CELLTYPES),

        # rvd archr input
        expand("data/rvd_scatac/archr/{celltype}_ArchR", celltype = CELLTYPES),

        # snapatac outputs
        expand([
            "results/{method}/{scatac_study}/{celltype}-{group1}-{group2}-{contrast}/differential.csv",
            "results/{method}/{scatac_study}/{celltype}-{group1}-{group2}-{contrast}/plotMA.pdf"
        ],
            method=ATAC_METHODS,
            scatac_study=ATAC_STUDIES,
            celltype=CELLTYPES,
            group1=ATAC_CONFIG["Group1"].to_list(),
            group2=ATAC_CONFIG["Group2"].to_list(),
            contrast=ATAC_CONFIG["Contrast"].to_list()
        ),

        # collect atac differential results
        expand("results/{method}/{study}/all-atac-differential-results.csv.gz",
            method=ATAC_METHODS,
            study=ATAC_CONFIG["Study"].to_list()
        ),

        # olink results --------------------------------------------------------

        # altra download/input
        "data/altra_olink/olink_data.csv",

        # altra outputs
        expand(
            "results/olink_lm/{study}/{group1}-{group2}-{contrast}/differential.csv",
            zip,
            study=OLINK_CONFIG["Study"].to_list(),
            group1=OLINK_CONFIG["Group1"].to_list(),
            group2=OLINK_CONFIG["Group2"].to_list(),
            contrast=OLINK_CONFIG["Contrast"].to_list(),
        ),

        # collect altra results
        expand("results/olink_lm/{study}/all-olink-differential-results.csv.gz", study=OLINK_CONFIG["Study"].to_list()),

        # rename differential results files
        expand("results/{method}/{study}/{method}-{study}-all-differential-results.csv.gz", method=METHODS, study=STUDIES),
        # expand("results/{method}/{study}/{method}-{study}-all-atac-differential-results.csv.gz", method=ATAC_METHODS, study=ATAC_STUDIES),

        # adex ----------------------------------------------------------------
        expand("results/adex/{method}-{study}/.adex/differential/meta.parquet", method=METHODS, study=STUDIES),
        expand("results/adex/olink_lm-{study}/.adex/differential/meta.parquet", study=OLINK_CONFIG["Study"].unique().to_list()),
        expand("results/adex/{method}-{study}/.adex/differential/meta.parquet", method=ATAC_METHODS, study=ATAC_STUDIES),

        # hise deployment -----------------------------------------------------
        expand("results/hise/{method}-{study}", method=METHODS, study=STUDIES),
        expand("results/hise/olink_lm-{study}", study=["altra_olink"]),
        expand("results/hise/{method}-{study}", method=ATAC_METHODS, study=ATAC_STUDIES)

include: "src/download/download.smk"

rule deseq2:
    input:
        "data/{study}/metadata.csv",
        "data/{study}/counts.csv.gz"
    output:
        counts = "results/deseq2/{study}/{group1}-{group2}-{contrast}/differential.csv.gz",
        ma_plot = "results/deseq2/{study}/{group1}-{group2}-{contrast}/plotMA.pdf"
    params:
        design = lambda wildcards: EXP_DESIGNS[wildcards.study]
    conda:
        "envs/pydeseq2.yml"
    log:
        "logs/deseq2/{study}/{group1}-{group2}-{contrast}.log"
    threads: 4
    script:
        "src/differential/run_pydeseq2.py"

rule limma:
    input:
        "data/{study}/metadata.csv",
        "data/{study}/counts.csv.gz"
    output:
        counts = "results/limma/{study}/{group1}-{group2}-{contrast}/differential.csv.gz",
        ma_plot = "results/limma/{study}/{group1}-{group2}-{contrast}/plotMA.pdf"
    params:
        design = lambda wildcards: EXP_DESIGNS[wildcards.study]
    conda:
        "envs/edger.yml"
    log:
        "logs/limma/{study}/{group1}-{group2}-{contrast}.log"
    script:
        "src/differential/run_limma.R"

rule edgeR:
    input:
        "data/{study}/metadata.csv",
        "data/{study}/counts.csv.gz"
    output:
        counts = "results/edgeR/{study}/{group1}-{group2}-{contrast}/differential.csv.gz",
        ma_plot = "results/edgeR/{study}/{group1}-{group2}-{contrast}/plotMA.pdf"
    params:
        design = lambda wildcards: EXP_DESIGNS[wildcards.study]
    conda:
        "envs/edger.yml"
    log:
        "logs/edgeR/{study}/{group1}-{group2}-{contrast}.log"
    script:
        "src/differential/run_edgeR.R"

rule gsea:
    input:
        "results/{method}/{study}/{group1}-{group2}-{contrast}/differential.csv.gz",
        rules.build_gene_aliases.output[0],
        rules.download_gene_sets.output[0]
    output:
        "results/{method}/{study}/{group1}-{group2}-{contrast}/gsea/gsea-results.tsv.gz"
    wildcard_constraints:
        method="|".join(METHODS),
        study="|".join(STUDIES)
    conda:
        "envs/gsea.yaml"
    script:
        "src/enrichment/run_gsea.py"

def get_gsea_files_by_contrast_and_group(wildcards):

    """
    Same as get_differential_files_by_contrast_and_groups, but returns
    rule gsea outputs for every Group1/Group2/Contrast row of a study.
    """

    method=wildcards.method
    study=wildcards.study
    output = []

    for row in ANALYSIS_CONFIG.filter(pl.col("Study")==study).iter_rows(named=True):
        output.append(f"results/{method}/{study}/{row['Group1']}-{row['Group2']}-{row['Contrast']}/gsea/gsea-results.tsv.gz")

    return output

rule collect_gsea:
    input:
        get_gsea_files_by_contrast_and_group
    output:
        "results/{method}/{study}/all-gsea-results.tsv.gz"
    wildcard_constraints:
        method="|".join(METHODS),
        study="|".join(STUDIES)
    script:
        "src/visualization/collect_gsea_file.py"

def get_differential_files_by_contrast_and_groups(wildcards):

    """
    ANALYSIS_CONFIG Example:

    Study   Design             Contrast   Group1     Group2
    airway  ~dex + celltype    dex        treated    control
    airway  ~dex + celltype    celltype   N61311     N052611
    airway  ~dex + celltype    celltype   N61311     N080611
    airway  ~dex + celltype    celltype   N61311     N061011
    airway  ~dex + celltype    celltype   N052611    N080611
    airway  ~dex + celltype    celltype   N052611    N061011
    airway  ~dex + celltype    celltype   N080611    N061011
    """

    method=wildcards.method
    study=wildcards.study
    output = []

    for row in ANALYSIS_CONFIG.filter(pl.col("Study")==study).iter_rows(named=True):
        output.append(f"results/{method}/{study}/{row['Group1']}-{row['Group2']}-{row['Contrast']}/differential.csv.gz")

    return output

rule collect_differential_files:
    input:
        get_differential_files_by_contrast_and_groups
    output:
        "results/{method}/{study}/all-differential-results.csv.gz"
    conda:
        "envs/pydeseq2.yml"
    log:
        "logs/collect_differential_files/{method}/{study}.log"
    script:
        "src/visualization/collect_differential_file.py"

rule snapatac2:
    input:
        "data/rvd_scatac/snapatac/{celltype}_snap.h5ad"
    output:
        counts = "results/snapatac2/rvd_scatac/{celltype}-{group1}-{group2}-{contrast}/differential.csv",
        ma_plot = "results/snapatac2/rvd_scatac/{celltype}-{group1}-{group2}-{contrast}/plotMA.pdf"
    conda:
        "envs/snapatac.yml"
    script:
        "src/differential/run_snapatac2.py"

rule archr:
    input:
        "data/rvd_scatac/archr/{celltype}_ArchR"
    output:
        counts = "results/archr/rvd_scatac/{celltype}-{group1}-{group2}-{contrast}/differential.csv",
        ma_plot = "results/archr/rvd_scatac/{celltype}-{group1}-{group2}-{contrast}/plotMA.pdf"
    conda:
        "envs/archr.yml"
    script:
        "src/differential/run_archr.R"

def get_atac_differential_files_by_contrast_and_groups(wildcards):
    output = []
    for row in ATAC_CONFIG.filter(pl.col("Study") == wildcards.study).iter_rows(named=True):
        output.extend(expand(
            "results/{method}/{study}/{celltype}-{group1}-{group2}-{contrast}/differential.csv",
            method=wildcards.method,
            study=wildcards.study,
            celltype=CELLTYPES,
            group1=row["Group1"],
            group2=row["Group2"],
            contrast=row["Contrast"],
        ))
    return output

rule collect_atac_differential_files:
    input:
        get_atac_differential_files_by_contrast_and_groups
    output:
        "results/{method}/{study}/all-atac-differential-results.csv.gz"
    wildcard_constraints:
        study="|".join(ATAC_CONFIG["Study"].unique().to_list()),
        method="snapatac2|archr"
    conda:
        "envs/pydeseq2.yml"
    log:
        "logs/collect_differential_files/{method}/{study}.log"
    script:
        "src/visualization/collect_differential_file.py"

rule olink_lm:
    input:
        "data/{study}/olink_data.csv"
    output:
        "results/olink_lm/{study}/{group1}-{group2}-{contrast}/differential.csv"
    wildcard_constraints:
        study="altra_olink"
    params:
        design = lambda wildcards: OLINK_DESIGNS[wildcards.study]
    conda:
        "envs/olink_lm.yml"
    script:
        "src/differential/run_olink_lm.R"

def get_olink_differential_files_by_contrast_and_groups(wildcards):
    rows = OLINK_CONFIG.filter(pl.col("Study") == wildcards.study)
    return expand(
        "results/olink_lm/{study}/{group1}-{group2}-{contrast}/differential.csv",
        zip,
        study=rows["Study"].to_list(),
        group1=rows["Group1"].to_list(),
        group2=rows["Group2"].to_list(),
        contrast=rows["Contrast"].to_list(),
    )

rule collect_olink_differential_files:
    input:
        get_olink_differential_files_by_contrast_and_groups
    output:
        "results/olink_lm/{study}/all-olink-differential-results.csv.gz"
    wildcard_constraints:
        study="|".join(OLINK_CONFIG["Study"].unique().to_list())
    conda:
        "envs/pydeseq2.yml"
    script:
        "src/visualization/collect_differential_file.py"

rule rename_rna_results:
    """
    Make differential results filenames unique.
    """
    input:
        "results/{method}/{study}/all-differential-results.csv.gz"
    output:
        "results/{method}/{study}/{method}-{study}-all-differential-results.csv.gz"
    shell:
        "cp {input} {output}"

rule rename_atac_results:
    """
    Make differential results filenames unique.
    """
    input:
        "results/{method}/{study}/all-atac-differential-results.csv.gz"
    output:
        "results/{method}/{study}/{method}-{study}-all-atac-differential-results.csv.gz"
    wildcard_constraints:
        study="|".join(ATAC_STUDIES),
        method="|".join(ATAC_METHODS)
    shell:
        "cp {input} {output}"

rule adex_rna:
    input:
        template = "config/adex-examples/{method}-{study}-template.json",
        results = "results/{method}/{study}/all-differential-results.csv.gz",
        covariate_help = "config/adex-examples/{method}-{study}-markdown/covariate-help.md",
        help_page = "config/adex-examples/{method}-{study}-markdown/help_page.md",
        startup_modal = "config/adex-examples/{method}-{study}-markdown/startup_modal.md",
        gsea = "results/{method}/{study}/all-gsea-results.tsv.gz"
    output:
        "results/adex/{method}-{study}/.adex/differential/meta.parquet"
    params:
        outdir = "results/adex/{method}-{study}"
    conda:
        "envs/adex.yml"
    shell:
        "mkdir -p {params.outdir}/assets/markdown; "
        "cp {input.results} {params.outdir}; "
        "cp {input.gsea} {params.outdir}; "
        "cp {input.covariate_help} {input.help_page} {input.startup_modal} {params.outdir}/assets/markdown; "
        "cp {input.template} {params.outdir}/template.json; "
        "jq --arg file 'all-differential-results.csv.gz' '.adex.preprocess.differential.file = $file' '{params.outdir}/template.json' > '{params.outdir}/template.json.tmp' && mv '{params.outdir}/template.json.tmp' '{params.outdir}/template.json'; "
        "cd {params.outdir}; "
        "adex-preprocess --config template.json"

rule adex_olink:
    input:
        template = "config/adex-examples-olink/olink_lm-{study}-template.json",
        results = "results/olink_lm/{study}/all-olink-differential-results.csv.gz",
        covariate_help = "config/adex-examples-olink/olink_lm-{study}-markdown/covariate-help.md",
        help_page = "config/adex-examples-olink/olink_lm-{study}-markdown/help_page.md",
        startup_modal = "config/adex-examples-olink/olink_lm-{study}-markdown/startup_modal.md"
    output:
        "results/adex/olink_lm-{study}/.adex/differential/meta.parquet"
    wildcard_constraints:
        study="|".join(OLINK_CONFIG["Study"].unique().to_list())
    params:
        outdir = "results/adex/olink_lm-{study}"
    conda:
        "envs/adex.yml"
    shell:
        "mkdir -p {params.outdir}/assets/markdown; "
        "cp {input.results} {params.outdir}; "
        "cp {input.covariate_help} {input.help_page} {input.startup_modal} {params.outdir}/assets/markdown; "
        "cp {input.template} {params.outdir}/template.json; "
        "jq --arg file 'all-olink-differential-results.csv.gz' '.adex.preprocess.differential.file = $file' '{params.outdir}/template.json' > '{params.outdir}/template.json.tmp' && mv '{params.outdir}/template.json.tmp' '{params.outdir}/template.json'; "
        "cd {params.outdir}; "
        "adex-preprocess --config template.json"

rule adex_atac:
    input:
        template = "config/adex-examples-atac/{method}-{study}-template.json",
        results = "results/{method}/{study}/all-atac-differential-results.csv.gz",
        covariate_help = "config/adex-examples-atac/{method}-{study}-markdown/covariate-help.md",
        help_page = "config/adex-examples-atac/{method}-{study}-markdown/help_page.md",
        startup_modal = "config/adex-examples-atac/{method}-{study}-markdown/startup_modal.md"
    output:
        "results/adex/{method}-{study}/.adex/differential/meta.parquet"
    wildcard_constraints:
        method="|".join(ATAC_METHODS),
        study="|".join(ATAC_STUDIES)
    params:
        outdir = "results/adex/{method}-{study}"
    conda:
        "envs/adex.yml"
    shell:
        "mkdir -p {params.outdir}/assets/markdown; "
        "cp {input.results} {params.outdir}; "
        "cp {input.covariate_help} {input.help_page} {input.startup_modal} {params.outdir}/assets/markdown; "
        "cp {input.template} {params.outdir}/template.json; "
        "jq --arg file 'all-atac-differential-results.csv.gz' '.adex.preprocess.differential.file = $file' '{params.outdir}/template.json' > '{params.outdir}/template.json.tmp' && mv '{params.outdir}/template.json.tmp' '{params.outdir}/template.json'; "
        "cd {params.outdir}; "
        "adex-preprocess --config template.json"

rule hise_deploy_rna:
    """
    After rule completion, cd into folder and run 'uv run src/deploy.py'
    """
    input:
        template = "config/adex-examples/{method}-{study}-template.json",
        hise = "config/adex-examples/{method}-{study}-hise.json",
        results = "results/{method}/{study}/all-differential-results.csv.gz",
        covariate_help = "config/adex-examples/{method}-{study}-markdown/covariate-help.md",
        help_page = "config/adex-examples/{method}-{study}-markdown/help_page.md",
        startup_modal = "config/adex-examples/{method}-{study}-markdown/startup_modal.md",
        gsea = "results/{method}/{study}/all-gsea-results.tsv.gz",
    output:
        directory("results/hise/{method}-{study}")
    params:
        outdir = "results/hise/{method}-{study}",
        adex_github = ADEX_GITHUB
    conda:
        "envs/adex.yml"
    shell:
        "git clone {params.adex_github} {params.outdir}; "
        "mkdir -p {params.outdir}/assets/markdown; "
        "cp {input.results} {params.outdir}; "
        "cp {input.gsea} {params.outdir}; "
        "cp {input.covariate_help} {input.help_page} {input.startup_modal} {params.outdir}/assets/markdown; "
        "cp {input.template} {params.outdir}/template.json; "
        "cp {input.hise} {params.outdir}/config/hise.json; "
        "jq --arg file 'all-differential-results.csv.gz' '.adex.preprocess.differential.file = $file' '{params.outdir}/template.json' > '{params.outdir}/template.json.tmp' && mv '{params.outdir}/template.json.tmp' '{params.outdir}/template.json'; "
        "cd {params.outdir}; "
        "adex-preprocess --config template.json; "
        "test -f README.md || {{ echo 'Missing cloned README.md' >&2; exit 1; }}; "
        "test -f .adex/differential/meta.parquet || {{ echo 'Missing preprocessed differential metadata' >&2; exit 1; }}"

rule hise_deploy_olink:
    input:
        template = "config/adex-examples-olink/olink_lm-{study}-template.json",
        hise = "config/adex-examples-olink/olink_lm-{study}-hise.json",
        results = "results/olink_lm/{study}/all-olink-differential-results.csv.gz",
        covariate_help = "config/adex-examples-olink/olink_lm-{study}-markdown/covariate-help.md",
        help_page = "config/adex-examples-olink/olink_lm-{study}-markdown/help_page.md",
        startup_modal = "config/adex-examples-olink/olink_lm-{study}-markdown/startup_modal.md"
    output:
        directory("results/hise/olink_lm-{study}")
    wildcard_constraints:
        study="|".join(OLINK_CONFIG["Study"].unique().to_list())
    params:
        outdir = "results/hise/olink_lm-{study}",
        adex_github = ADEX_GITHUB
    conda:
        "envs/adex.yml"
    shell:
        "git clone {params.adex_github} {params.outdir}; "
        "mkdir -p {params.outdir}/assets/markdown; "
        "cp {input.results} {params.outdir}; "
        "cp {input.covariate_help} {input.help_page} {input.startup_modal} {params.outdir}/assets/markdown; "
        "cp {input.template} {params.outdir}/template.json; "
        "cp {input.hise} {params.outdir}/config/hise.json; "
        "jq --arg file 'all-olink-differential-results.csv.gz' '.adex.preprocess.differential.file = $file' '{params.outdir}/template.json' > '{params.outdir}/template.json.tmp' && mv '{params.outdir}/template.json.tmp' '{params.outdir}/template.json'; "
        "cd {params.outdir}; "
        "adex-preprocess --config template.json; "
        "test -f README.md || {{ echo 'Missing cloned README.md' >&2; exit 1; }}; "
        "test -f .adex/differential/meta.parquet || {{ echo 'Missing preprocessed differential metadata' >&2; exit 1; }}"

rule hise_deploy_atac:
    input:
        template = "config/adex-examples-atac/{method}-{study}-template.json",
        hise = "config/adex-examples-atac/{method}-{study}-hise.json",
        results = "results/{method}/{study}/all-differential-results.csv.gz",
        covariate_help = "config/adex-examples-atac/{method}-{study}-markdown/covariate-help.md",
        help_page = "config/adex-examples-atac/{method}-{study}-markdown/help_page.md",
        startup_modal = "config/adex-examples-atac/{method}-{study}-markdown/startup_modal.md",
    output:
        directory("results/hise/{method}-{study}")
    params:
        outdir = "results/hise/{method}-{study}",
        adex_github = ADEX_GITHUB
    conda:
        "envs/adex.yml"
    shell:
        "git clone {params.adex_github} {params.outdir}; "
        "mkdir -p {params.outdir}/assets/markdown; "
        "cp {input.results} {params.outdir}; "
        "cp {input.gsea} {params.outdir}; "
        "cp {input.covariate_help} {input.help_page} {input.startup_modal} {params.outdir}/assets/markdown; "
        "cp {input.template} {params.outdir}/template.json; "
        "cp {input.hise} {params.outdir}/config/hise.json; "
        "jq --arg file 'all-differential-results.csv.gz' '.adex.preprocess.differential.file = $file' '{params.outdir}/template.json' > '{params.outdir}/template.json.tmp' && mv '{params.outdir}/template.json.tmp' '{params.outdir}/template.json'; "
        "cd {params.outdir}; "
        "adex-preprocess --config template.json; "
        "test -f README.md || {{ echo 'Missing cloned README.md' >&2; exit 1; }}; "
        "test -f .adex/differential/meta.parquet || {{ echo 'Missing preprocessed differential metadata' >&2; exit 1; }}"
