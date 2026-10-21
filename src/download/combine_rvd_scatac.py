import polars as pl
import pysam

def main():
    celltypes = snakemake.params.celltypes
    
    meta = pl.read_csv(snakemake.input.meta)
    
    frag_dict = {}
    for ct in celltypes:
        frag_dict[ct] = []
    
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
    
        for ct in celltypes:
            ct_meta = meta.filter(
                pl.col('aifi_cell_type') == ct
            )
            ct_query = frag.filter(
                pl.col('barcodes').is_in(ct_meta['barcodes'].to_list())
            )
            frag_dict[ct].append(ct_query)
            
    all_meta = meta.filter(meta['barcodes'].is_in(frag_bc))
    
    for ct, meta_out, frag_out in zip(
        celltypes,
        snakemake.output.out_metadata,
        snakemake.output.out_fragments,
    ):
        # Write metadata for each type
        all_meta.filter(
            pl.col("aifi_cell_type") == ct
        ).write_csv(
            meta_out
        )

        # Write fragments.tsv for each type
        temp_tsv = frag_out.removesuffix(".gz")
        pl.concat(
            frag_dict[ct]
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