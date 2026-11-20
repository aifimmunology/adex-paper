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

wildcard_constraints:
    study="|".join(STUDIES),
    celltype="|".join(CELLTYPES)

rule all:
    input:
        # differential results ------------------------------------------------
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
        expand([
            "results/{method}/{study}/all-differential-results.csv.gz",
            "results/{method}/{study}/sc-deg-explorer"
        ], 
            method=METHODS,
            study=STUDIES
        ),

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
        expand([
            "results/{method}/{study}/all-atac-differential-results.csv.gz",
            "results/{method}/{study}/sc-deg-explorer"
        ],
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
        expand("results/{method}/{study}/{method}-{study}-all-atac-differential-results.csv.gz", method=ATAC_METHODS, study=ATAC_STUDIES),

        # collect configs
        expand([
            "config/adex-examples/{method}-{study}-template.json",
            "config/adex-examples/{method}-{study}-markdown",
        ], method=METHODS, study=STUDIES),
        expand([
            "config/adex-examples-atac/{method}-{study}-template.json",
            "config/adex-examples-atac/{method}-{study}-markdown",
        ], method=ATAC_METHODS, study=ATAC_CONFIG["Study"].to_list()),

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
        output.append(f"results/{method}/{study}/{row["Group1"]}-{row["Group2"]}-{row["Contrast"]}/differential.csv.gz")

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

rule git_clone_adex_per_study_and_method:
    """
    Manually configure the config/template.json for each of these outputs,
    then preprocess and run the app.
    """
    output:
        directory("results/{method}/{study}/sc-deg-explorer")
    wildcard_constraints:
        study="|".join(STUDIES + ATAC_CONFIG["Study"].unique().to_list())
    shell:
        "git clone --recurse-submodules git@github.com:aifimmunology/sc-deg-explorer.git {output}"

rule combine_results_by_study_for_all_methods:
    """
    Read all DE results. Harmonize column names. Add 'method' as a covariates.
    Concatenate results. Write to output csv.gz file.
    """
    input:
        expand("results/{method}/{{study}}/all-differential-results.csv.gz", method=METHODS)
    output:
        "results/combined-visualizations/inputs/{study}-all-methods.csv.gz"
    conda:
        "envs/pydeseq2.yml"
    run:
        import polars as pl
        
        dfs = [pl.read_csv(i).with_columns(
            File=pl.lit(i)
        ).with_columns(
            pl.col("File").str.split("/").list.get(1).alias("method")
        ) for i in input]

        # rename columns by method
        for index, df in enumerate(dfs):
            if df["method"][0] == "limma":
                dfs[index] = df.rename({
                    "logFC": "log2FoldChange",
                    "AveExpr": "baseMean",
                    "adj.P.Val": "padj"
                })
            if df["method"][0] == "edgeR":
                dfs[index] = df.rename({
                    "logFC": "log2FoldChange",
                    "logCPM": "baseMean",
                    "FDR": "padj"
                })

        # select columns relevant to data visualization
        df = pl.concat(dfs, how="diagonal_relaxed").select([
            "gene",
            "baseMean",
            "log2FoldChange",
            "padj",
            "group1",
            "group2",
            "contrast",
            "method"
        ])

        df.write_csv(output[0], compression="gzip")

rule copy_template:
    input:
        "results/{method}/{study}/sc-deg-explorer/config/template.json"
    output:
        "config/adex-examples/{method}-{study}-template.json"
    shell:
        "cp {input} {output}"

rule copy_template_atac:
    input:
        "results/{method}/{study}/sc-deg-explorer/config/template.json"
    output:
        "config/adex-examples-atac/{method}-{study}-template.json"
    wildcard_constraints:
        study="|".join(ATAC_STUDIES),
        method="|".join(ATAC_METHODS)
    shell:
        "cp {input} {output}"

rule copy_markdowns:
    """
    These files configure startup message, help page, and covariate descriptions.
    """
    input:
        "results/{method}/{study}/sc-deg-explorer/assets/markdown"
    output:
        directory("config/adex-examples/{method}-{study}-markdown")
    shell:
        "cp -rf {input} {output}"

rule copy_markdowns_atac:
    """
    These files configure startup message, help page, and covariate descriptions.
    """
    input:
        "results/{method}/{study}/sc-deg-explorer/assets/markdown"
    output:
        directory("config/adex-examples-atac/{method}-{study}-markdown")
    wildcard_constraints:
        study="|".join(ATAC_STUDIES),
        method="|".join(ATAC_METHODS)
    shell:
        "cp -rf {input} {output}"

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