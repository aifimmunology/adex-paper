import polars as pl

rule get_airway:
    output:
        "data/airway/metadata.csv",
        "data/airway/counts.csv.gz"
    shell:
        """
        wget -O - https://raw.githubusercontent.com/BRITE-REU/programming-workshops/refs/heads/master/source/workshops/02_R/files/airway_metadata.csv > {output[0]}
        wget -O - https://raw.githubusercontent.com/BRITE-REU/programming-workshops/refs/heads/master/source/workshops/02_R/files/airway_scaledcounts.csv | gzip > {output[1]}
        """

rule get_sound_life_wb_rna_seq_1:
    output:
        "data/sound-life-wb-rna-seq/sound-life_whole-blood_ex-vivo-stim.h5ad"
    shell:
        "curl --fail --location --retry 3 "
        "--output {output} "
        "'https://allenimmunology.org/public/publication/download/d40dbd84-2a59-40c0-bd16-0d650d79eb8c/filesets/6de99f73-8269-4c30-99b4-44ff39a86d8e/sound-life_whole-blood_ex-vivo-stim.h5ad'"

rule get_sound_life_wb_rna_seq_2:
    input:
        "data/sound-life-wb-rna-seq/sound-life_whole-blood_ex-vivo-stim.h5ad"
    output:
        counts = "data/sound-life-wb-rna-seq/counts.csv.gz",
        md = "data/sound-life-wb-rna-seq/metadata.csv"
    conda:
        "../../envs/anndata.yaml"
    run:
        import anndata as ad
        import pandas as pd

        # read anndata object
        adata = ad.read_h5ad(input[0])

        # create gene x sample matrix and export
        df = pd.DataFrame(adata.X.T)
        df.index = adata.var.name
        df.index.name = 'gene'
        df.columns = adata.obs["geo.accession"]
        df.to_csv(output["counts"], doublequote=False, index=True)

        # create sample x metadata df
        custom_columns = ["geo.accession", "geo.stimulation", "sample.visitName"]
        md = adata.obs[custom_columns].copy()

        # column formatting
        md["geo.stimulation"] = md["geo.stimulation"].str.replace("Poly I:C", "PolyIC", regex=False)
        md["sample.visitName"] = md["sample.visitName"].str.replace(" ", ".", regex=False)
        md["sample.visitName"] = md["sample.visitName"].str.replace("-", ".", regex=False)

        # export md df
        md.to_csv(output["md"], doublequote=False, index=False)
