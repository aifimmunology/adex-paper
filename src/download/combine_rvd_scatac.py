import polars as pl
import pysam

def main():

    celltype = snakemake.wildcards.celltype
    
    meta = pl.read_csv(snakemake.input.meta)
    
    frag_dict = {}
    frag_dict[celltype] = []
    
    frag_bc = []
    for i in range(len(snakemake.input.frag)):
        frag = pl.scan_csv(
            snakemake.input.frag[i], 
            separator = '\t', 
            infer_schema_length = 100000,
            has_header = False,
            new_columns = ['chr','start','end','barcodes','count']
        )
    
        bc = frag.select('barcodes').unique().collect()['barcodes'].to_list()
        frag_bc = frag_bc + bc
        
        celltype_meta = meta.filter(
            pl.col("aifi_cell_type") == celltype
        )

        celltype_query = frag.filter(
            pl.col("barcodes").is_in(celltype_meta["barcodes"].to_list())
        )
        
        frag_dict[celltype].append(celltype_query)

    all_meta = meta.filter(meta['barcodes'].is_in(frag_bc))

    # write metadata
    all_meta.filter(
        pl.col("aifi_cell_type") == celltype
    ).write_csv(
        snakemake.output.metadata
    )

    # write fragments file
    temp_tsv = snakemake.output.fragments.removesuffix(".gz")
    pl.concat(
        frag_dict[celltype]
    ).sort(
        ["chr", "start", "end"]
    ).sink_csv(
        temp_tsv,
        separator="\t",
        include_header=False
    )

    # Compress and index fragments.tsv to make fragments.tsv.gz and fragments.tsv.gz.tbi
    pysam.tabix_index(temp_tsv, preset="bed", force=True, keep_original=False)

if __name__ == "__main__":
    main()