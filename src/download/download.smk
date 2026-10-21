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

rule get_rvd_scatac:
    output:
        "data/rvd_scatac/raw/dmso_24_fragments.tsv.gz",
        "data/rvd_scatac/raw/lenalidomide_24_fragments.tsv.gz",
        "data/rvd_scatac/raw/bortezomib_24_fragments.tsv.gz",
        "data/rvd_scatac/raw/dexamethasone_24_fragments.tsv.gz",
        "data/rvd_scatac/raw/raw_metadata.csv.gz"
    shell:
        """
        wget -O - https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7536nnn/GSM7536005/suppl/GSM7536005%5FEXP%2D00454%2DP1%5FPC02184%2D044%5Ffragments%2Etsv%2Egz > {output[0]}
        wget -O - https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7536nnn/GSM7536003/suppl/GSM7536003%5FEXP%2D00454%2DP1%5FPC02184%2D042%5Ffragments%2Etsv%2Egz > {output[1]}
        wget -O - https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7536nnn/GSM7536004/suppl/GSM7536004%5FEXP%2D00454%2DP1%5FPC02184%2D043%5Ffragments%2Etsv%2Egz > {output[2]}
        wget -O - https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7536nnn/GSM7536002/suppl/GSM7536002%5FEXP%2D00454%2DP1%5FPC02184%2D041%5Ffragments%2Etsv%2Egz > {output[3]}
        wget -O - https://github.com/aifimmunology/repro-vrd-tea-seq/raw/refs/heads/development/tables/output/Supp-Table-02_cell_metadata_2023-10-30.csv.gz > {output[4]}
        """

TREATMENTS = ["dmso_24","lenalidomide_24","bortezomib_24","dexamethasone_24"]
CELLTYPES = ["t_cd4_naive", "t_cd4_cm", "t_cd8_naive", "t_cd4_em", "t_cd8_memory", "t_cd4_treg"]

rule combine_rvd_scatac:
    input:
        meta = "data/rvd_scatac/raw/raw_metadata.csv.gz",
        frag = expand("data/rvd_scatac/raw/{treatment}_fragments.tsv.gz", treatment=TREATMENTS)
    output:
        out_metadata  = expand("data/rvd_scatac/filtered/{celltype}_metadata.csv", celltype = CELLTYPES),
        out_fragments = expand("data/rvd_scatac/filtered/{celltype}_fragments.tsv.gz", celltype=CELLTYPES),
        out_index     = expand("data/rvd_scatac/filtered/{celltype}_fragments.tsv.gz.tbi", celltype=CELLTYPES)
    params:
        celltypes = CELLTYPES
    conda:
        "../../envs/snapatac.yml"
    script:
        "combine_rvd_scatac.py"

rule all_snaps:
    input:
        expand("data/rvd_scatac/snapatac/{celltype}_snap.h5ad", celltype = CELLTYPES)

rule build_snapatac_files:
    input: 
        metadata = "data/rvd_scatac/filtered/{celltype}_metadata.csv",
        fragments = "data/rvd_scatac/filtered/{celltype}_fragments.tsv.gz"
    output:
        snap = "data/rvd_scatac/snapatac/{celltype}_snap.h5ad"
    conda:
        "../../envs/snapatac.yml"
    script:
        "build_snapatac_files.py"

rule all_archr_projects:
    input:
        expand("data/rvd_scatac/archr/{celltype}_ArchR/", celltype = CELLTYPES)

rule build_archr_projects:
    input: 
        metadata = "data/rvd_scatac/filtered/{celltype}_metadata.csv",
        fragments = "data/rvd_scatac/filtered/{celltype}_fragments.tsv.gz"
    output:
        archr = directory("data/rvd_scatac/archr/{celltype}_ArchR/")
    params:
        celltypes = CELLTYPES,
        contrast = "treatment"
    conda:
        "../../envs/archr.yml"
    script:
        "build_archr_projects.R"
