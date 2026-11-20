import mygene
import polars as pl
from tqdm import tqdm

"""
Expected output per species --------------------------------------------
┌─────────┬──────────────┬─────────────────────────────────┬───────────┐
│ Species ┆ Symbol       ┆ Ensembl                         ┆ Entrez    │
│ ---     ┆ ---          ┆ ---                             ┆ ---       │
│ str     ┆ str          ┆ str                             ┆ str       │
╞═════════╪══════════════╪═════════════════════════════════╪═══════════╡
│ human   ┆ A1BG         ┆ ENSG00000121410                 ┆ 1         │
│ human   ┆ A1BG-AS1     ┆ ENSG00000268895                 ┆ 503538    │
│ human   ┆ A1CF         ┆ ENSG00000148584                 ┆ 29974     │
│ human   ┆ A2M          ┆ ENSG00000175899                 ┆ 2         │
│ human   ┆ A2M-AS1      ┆ ENSG00000245105                 ┆ 144571    │
│ …       ┆ …            ┆ …                               ┆ …         │
└─────────┴──────────────┴─────────────────────────────────┴───────────┘

Expected file output ---------------------------------------------------
    .outdir/gene_aliases.parquet

Note: the script should take at most 2 minutes to build per species

"""

# file input/output
OUTPUT=snakemake.output[0]


# mygene parameters
SPECIES=["human", "mouse"]

QUERY_PARAMS = {
    "fields": "symbol,ensembl.gene,entrezgene",
    "size": 1000,
}

ENSEMBL_PREFIX_BY_SPECIES = {
    "human": "ENSG",
    "mouse": "ENSMUSG"
}

def iter_gene_hits(client, species):
    """Stream gene records with search_after and one progress bar per species."""
    search_after = "*"
    page = client.query(
        "_exists_:symbol", species=species, search_after=search_after, **QUERY_PARAMS
    )
    with tqdm(total=page.get("total"), desc=f"downloading {species} gene aliases", unit="gene", dynamic_ncols=True) as progress:
        while True:
            hits = page.get("hits", [])
            if not hits:
                return
            yield from hits
            progress.update(len(hits))
            next_search_after = page.get("_search_after")
            if next_search_after is None:
                return
            if next_search_after == search_after:
                raise RuntimeError("MyGene returned a repeated search_after token.")
            search_after = next_search_after
            page = client.query(
                "_exists_:symbol", species=species, search_after=search_after, **QUERY_PARAMS
            )


# one df per species
gene_dfs = []

for species in SPECIES:

    mg = mygene.MyGeneInfo()

    results = iter_gene_hits(mg, species)

    # assemble gene synonyms from mygene generator
    records = []
    for gene in results:

        # 'alias' can be a string (if 1 synonym), a list (if multiple), or missing
        aliases = gene.get('alias', [])
        if isinstance(aliases, str):
            aliases = [aliases]

        # Optional: 'other_names' contains full-text name synonyms rather than short symbols
        other_names = gene.get('other_names', [])
        if isinstance(other_names, str):
            other_names = [other_names]

        # Handle ensembl field (can be a dict or a list of dicts)
        ensembl_data = gene.get('ensembl', {})
        if isinstance(ensembl_data, list):
            ensembl_ids = [item.get('gene') for item in ensembl_data if 'gene' in item]
        else:
            ensembl_ids = [ensembl_data.get('gene')] if 'gene' in ensembl_data else []

        ensembl_ids = [
            gene_id for gene_id in ensembl_ids
            if gene_id and gene_id.startswith(ENSEMBL_PREFIX_BY_SPECIES[species])
        ]

        records.append({
            'Species': species,
            'Symbol': gene.get('symbol'),
            'Ensembl': ';'.join(filter(None, ensembl_ids)),
            'Entrez': gene.get('entrezgene'),
        })

    # aggregate data to dataframe, filter away empty values
    df = pl.DataFrame(records).filter(
        pl.col("Ensembl") != ""
    ).filter(
        pl.col("Entrez") != "null"
    ).sort("Symbol")

    gene_dfs.append(df)

# assemble each dataframe and export
df = pl.concat(gene_dfs).write_parquet(OUTPUT)
