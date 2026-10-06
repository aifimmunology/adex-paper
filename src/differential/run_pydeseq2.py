import pandas as pd

from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

md = pd.read_csv(snakemake.input[0], index_col=0)
df = pd.read_csv(snakemake.input[1], index_col=0).transpose()

# filter counts matrix to relevant samples
md = md[md[snakemake.wildcards.contrast].isin([snakemake.wildcards.group1, snakemake.wildcards.group2])]
df = df.loc[md.index, ]

# basic data filtering
genes_to_keep = df.columns[df.sum(axis=0) >= 10]
df = df[genes_to_keep]

# create deseq2 object
inference = DefaultInference(n_cpus=snakemake.threads)
dds = DeseqDataSet(
    counts=df,
    metadata=md,
    design=snakemake.params.design,
    refit_cooks=True,
    inference=inference,
)

# run deseq2
dds.deseq2()

# extract data from deseq2 object
stats = DeseqStats(dds, contrast=[snakemake.wildcards.contrast, snakemake.wildcards.group1, snakemake.wildcards.group2], inference=inference)
stats.summary()

# label DE results with covariates
stats.results_df.index.name = 'gene'
stats.results_df["contrast"] = snakemake.wildcards.contrast
stats.results_df["group1"] = snakemake.wildcards.group1
stats.results_df["group2"] = snakemake.wildcards.group2
stats.results_df.to_csv(snakemake.output["counts"])

ma_plot = stats.plot_MA(save_path=snakemake.output["ma_plot"])
