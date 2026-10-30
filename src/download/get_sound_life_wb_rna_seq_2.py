import anndata as ad
import pandas as pd

def main():
    # read anndata object
    adata = ad.read_h5ad(snakemake.input[0])
    
    # create gene x sample matrix and export
    df = pd.DataFrame(adata.X.T)
    df.index = adata.var.name
    df.index.name = 'gene'
    df.columns = adata.obs["geo.accession"]
    df.to_csv(snakemake.output["counts"], doublequote=False, index=True)
    
    # create sample x metadata df
    custom_columns = ["geo.accession", "geo.stimulation", "sample.visitName"]
    md = adata.obs[custom_columns].copy()
    
    # column formatting
    md["geo.stimulation"] = md["geo.stimulation"].str.replace("Poly I:C", "PolyIC", regex=False)
    md["sample.visitName"] = md["sample.visitName"].str.replace(" ", ".", regex=False)
    md["sample.visitName"] = md["sample.visitName"].str.replace("-", ".", regex=False)
    
    # export md df
    md.to_csv(snakemake.output["md"], doublequote=False, index=False)

if __name__ == "__main__":
    main()