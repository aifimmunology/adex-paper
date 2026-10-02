import polars as pl

# Load each file into a list of dataframes
dfs = [pl.scan_csv(f) for f in snakemake.input]

# Concatenate vertically (stack rows)
df = pl.concat(dfs).collect()

df.write_csv(snakemake.output[0], compression='gzip')