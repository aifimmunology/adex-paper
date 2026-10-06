import polars as pl
import requests

API_BASE = "https://expression.immunespace.org/api/counts_for_expsample_id"

df = pl.read_csv(snakemake.input[0]).filter(
    pl.col("study_id") == snakemake.wildcards[0]
)

exp_sample_ids = df.select("expsample_id").to_series().to_list()

url = (
    f"{API_BASE}/{','.join(exp_sample_ids)}"
    "&map_features_to=gene_name"
)

response = requests.get(url)
response.raise_for_status()
payload = response.json()

counts = pl.DataFrame(payload["data"], schema=payload["columns"], orient="row")

counts.write_csv(snakemake.output[0], compression='gzip')