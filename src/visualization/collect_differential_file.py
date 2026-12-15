import polars as pl

dfs = []
for f in snakemake.input:
    df = pl.scan_csv(f, null_values="NA")
    if not df.head(1).collect().is_empty():
        dfs.append(df)

if not dfs:
    raise ValueError("No differential results contain rows.")

# Concatenate vertically (stack rows)
df = pl.concat(dfs).collect()

df.write_csv(snakemake.output[0], compression='gzip')