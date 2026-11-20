import gzip
from pathlib import Path

import gseapy as gp
import polars as pl

COLUMNS_BY_METHODS = {
    "deseq2": ("padj", "log2FoldChange"),
    "limma": ("adj.P.Val", "logFC"),
    "edgeR": ("FDR", "logFC"),
}

SPECIES = "human"

# import data
df = pl.read_csv(snakemake.input[0])
aliases = pl.read_parquet(snakemake.input[1]).filter(pl.col("Species") == SPECIES)

padj_col, lfc_col = COLUMNS_BY_METHODS[snakemake.wildcards.method]


def detect_id_type(genes: pl.Series) -> str:
    """Classify gene ids as 'ensembl', 'entrez', or 'symbol' by majority vote."""
    genes = genes.drop_nulls().cast(pl.String)
    if genes.str.contains(r"^ENSG\d+(\.\d+)?$").mean() > 0.5:
        return "ensembl"
    if genes.str.contains(r"^\d+$").mean() > 0.5:
        return "entrez"
    return "symbol"


# convert ensembl/entrez ids to symbols only when genes are not already symbols
id_type = detect_id_type(df["gene"])
if id_type == "ensembl":
    mapping = (
        aliases.select("Symbol", pl.col("Ensembl").str.split(";"))
        .explode("Ensembl", empty_as_null=True)
        .unique("Ensembl", keep="first")
    )
    df = (
        df.with_columns(pl.col("gene").str.replace(r"\.\d+$", ""))
        .join(mapping, left_on="gene", right_on="Ensembl", how="inner")
        .with_columns(pl.col("Symbol").alias("gene"))
        .drop("Symbol")
    )
elif id_type == "entrez":
    mapping = aliases.select("Symbol", "Entrez").unique("Entrez", keep="first")
    df = (
        df.with_columns(pl.col("gene").cast(pl.String))
        .join(mapping, left_on="gene", right_on="Entrez", how="inner")
        .with_columns(pl.col("Symbol").alias("gene"))
        .drop("Symbol")
    )

# rank metric: sign(logFC) * -log10(padj); keep the strongest entry per symbol
min_padj = df.filter(pl.col(padj_col) > 0)[padj_col].min()
rnk = (
    df.drop_nulls([padj_col, lfc_col])
    .filter(pl.col(padj_col).is_not_nan() & pl.col(lfc_col).is_not_nan())
    .with_columns(
        (
            pl.col(lfc_col).sign()
            * -pl.col(padj_col).clip(lower_bound=min_padj).log10()
        ).alias("score")
    )
    .sort(pl.col("score").abs(), descending=True)
    .unique("gene", keep="first")
    .sort("score", descending=True)
    .select("gene", "score")
    .to_pandas()
    .set_index("gene")["score"]
)

# hallmark gmt is downloaded once upstream to avoid concurrent writes to the gseapy cache
gene_set_path = snakemake.input[2]
gene_sets = gp.read_gmt(gene_set_path)

res = gp.prerank(
    rnk=rnk,
    gene_sets=gene_sets,
    outdir=None,
    seed=0,
    threads=snakemake.threads,
    no_plot=True,
    verbose=True,
)

# include source and covariate columns
wildcards = snakemake.wildcards
res = pl.from_pandas(res.res2d).with_columns(
    pl.lit(wildcards.method).alias("method"),
    pl.lit(wildcards.study).alias("study"),
    pl.lit(wildcards.group1).alias("group1"),
    pl.lit(wildcards.group2).alias("group2"),
    pl.lit(wildcards.contrast).alias("contrast"),
    pl.lit("MSigDB_Hallmark_2020").alias("Source")
)

with gzip.open(snakemake.output[0], "wb") as f:
    res.write_csv(f, separator="\t")
