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
        "data/rvd_scatac/dmso_24/fragments.tsv.gz",
        "data/rvd_scatac/lenalidomide_24/fragments.tsv.gz",
        "data/rvd_scatac/bortezomib_24/fragments.tsv.gz",
        "data/rvd_scatac/dexamethasone_24/fragments.tsv.gz",
        "data/rvd_scatac/raw_metadata.csv.gz"
    shell:
        """
        wget -O - https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7536nnn/GSM7536005/suppl/GSM7536005%5FEXP%2D00454%2DP1%5FPC02184%2D044%5Ffragments%2Etsv%2Egz > {output[0]}
        wget -O - https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7536nnn/GSM7536003/suppl/GSM7536003%5FEXP%2D00454%2DP1%5FPC02184%2D042%5Ffragments%2Etsv%2Egz > {output[1]}
        wget -O - https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7536nnn/GSM7536004/suppl/GSM7536004%5FEXP%2D00454%2DP1%5FPC02184%2D043%5Ffragments%2Etsv%2Egz > {output[2]}
        wget -O - https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7536nnn/GSM7536002/suppl/GSM7536002%5FEXP%2D00454%2DP1%5FPC02184%2D041%5Ffragments%2Etsv%2Egz > {output[3]}
        wget -O - https://github.com/aifimmunology/repro-vrd-tea-seq/raw/refs/heads/development/tables/output/Supp-Table-02_cell_metadata_2023-10-30.csv.gz > {output[4]}
        """

TREATMENTS = ["dmso_24","lenalidomide_24","bortezomib_24","dexamethasone_24"]

rule combine_rvd_scatac:
    input:
        meta = "data/rvd_scatac/raw_metadata.csv.gz",
        frag = expand("data/rvd_scatac/{treatment}/fragments.tsv.gz", treatment=TREATMENTS)
    output:
        out_metadata = "data/rvd_scatac/all_metadata.csv",
        out_fragments = "data/rvd_scatac/all_fragments.tsv"
    conda:
        "../../envs/polars.yaml"
    log:
        "logs/scatac/combine_rvd_scatac.log"
    run:
        import polars as pl
        import h5py

        meta = pl.read_csv(input.meta)
        
        frag_list = []
        frag_bc = []
        for i in range(len(input.frag)):
            frag = pl.scan_csv(
                input.frag[i], 
                separator = '\t', 
                infer_schema_length = 100000,
                has_header = False,
                new_columns = ['chr','start','end','barcodes','count']
            )

            bc = frag.select('barcodes').unique().collect()['barcodes'].to_list()
            frag_bc = frag_bc + bc
            
            query = (
                frag.filter(
                    pl.col('barcodes').is_in(meta['barcodes'].to_list())
                )
            )
            
            frag_list.append(query)

        all_meta = meta.filter(meta['barcodes'].is_in(frag_bc))
        all_meta.write_csv(output["out_metadata"])
        
        all_frag = pl.concat(frag_list)
        all_frag.sink_csv(
            output["out_fragments"],
            separator = "\t",
            include_header = False
        )

rule build_snapatac_file:
    input: 
        metadata = "data/rvd_scatac/all_metadata.csv",
        fragments = "data/rvd_scatac/all_fragments.tsv"
    output:
        "data/rvd_scatac/rvd_scatac_snap.h5ad"
    conda:
        "../../envs/snapatac.yml"
    log:
        "logs/scatac/build_snapatac_file.log"
    run:
        import pandas as pd
        import snapatac2 as snap
        
        data = snap.pp.import_fragments(
            input.fragments,
            chrom_sizes=snap.genome.hg38,
            file=output[0],
            sorted_by_barcode=False,
        )

        meta = pd.read_csv(input.metadata)
        meta = meta.set_index('barcodes',drop = True)
        meta = meta.loc[data.obs_names]
        data.obs = meta
        
        snap.tl.macs3(data, groupby='treatment-celltype')
        peaks = snap.tl.merge_peaks(data.uns['macs3'], snap.genome.hg38)
        snap.pp.make_peak_matrix(data, use_rep=peaks['Peaks'], inplace=True)
