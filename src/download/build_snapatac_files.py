import pandas as pd
import snapatac2 as snap


def main():
    data = snap.pp.import_fragments(
        snakemake.input.fragments,
        chrom_sizes=snap.genome.hg38,
        file=snakemake.output.snap,
        sorted_by_barcode=False,
    )

    if data.n_obs == 0:
        data.close()
        raise ValueError(
            f"No cells were imported from {snakemake.input.fragments}. "
            "SnapATAC2 requires at least 200 unique fragments per barcode by default. "
            "Check for empty or truncated fragment inputs and chromosome names "
            "that do not match hg38 before changing the QC threshold."
        )

    meta = pd.read_csv(snakemake.input.metadata)
    meta = meta.set_index("barcodes", drop=True)
    meta = meta.loc[data.obs_names]
    data.obs = meta

    snap.tl.macs3(data, groupby="treatment")
    peaks = snap.tl.merge_peaks(data.uns["macs3"], snap.genome.hg38)
    snap.pp.make_peak_matrix(data, use_rep=peaks["Peaks"], inplace=True)

    data.close()


if __name__ == "__main__":
    main()