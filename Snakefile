import os
import gzip

import polars as pl

METHODS=["deseq2", "limma", "edgeR"]
STUDIES=["airway", "sound-life-wb-rna-seq"]
ANALYSIS_CONFIG = pl.read_csv("config/analysis.csv")
EXP_DESIGNS = dict(zip(ANALYSIS_CONFIG["Study"], ANALYSIS_CONFIG["Design"]))

wildcard_constraints:
    study="|".join(STUDIES)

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

        # visualizations per project combining multiple types of DE schemes
        expand([
            "results/combined-visualizations/inputs/{study}-all-methods.csv.gz",
            "results/combined-visualizations/{study}"
        ], study=STUDIES)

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
        "envs/edgeR.yml"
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
        "envs/edgeR.yml"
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

rule git_clone_adex_per_study_and_method:
    """
    Manually configure the config/template.json for each of these outputs,
    then preprocess and run the app.
    """
    output:
        directory("results/{method}/{study}/sc-deg-explorer")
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

rule git_clone_adex_combined_visualizations:
    output:
        directory("results/combined-visualizations/{study}")
    shell:
        "git clone --recurse-submodules git@github.com:aifimmunology/sc-deg-explorer.git {output}"
