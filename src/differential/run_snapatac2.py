import snapatac2 as snap
import numpy as np
import plotnine as gg
import polars as pl

import warnings
warnings.simplefilter(action='ignore', category=FutureWarning)

def main():
    data = snap.read(snakemake.input[0], backed='r')

    contrast = snakemake.wildcards.contrast
    group1 = snakemake.wildcards.group1
    group2 = snakemake.wildcards.group2

    # Select peaks found in either condition
    peaks = snap.tl.merge_peaks(data.uns['macs3'], snap.genome.hg38)
    peaks_selected = np.logical_or(
        peaks[group1].to_numpy(),
        peaks[group2].to_numpy(),
    )
    
    # Perform logistic regression-based differentials
    group1_lgl = data.obs[contrast] == group1
    group2_lgl = data.obs[contrast] == group2
    
    diff_peaks = snap.tl.diff_test(
        data,
        cell_group1=group1_lgl,
        cell_group2=group2_lgl,
        features=peaks_selected,
        min_log_fc=0.25,
        min_pct=0.10
    )
    
    # Compute mean RPM values - used for MA plots.
    # not overwriting original h5ad file means we can read/compute h5ad in parallel
    tested = [str(value) for value in data.obs[contrast].is_in([group1,group2])]
    
    agg_peaks = snap.tl.aggregate_X(
        data,
        groupby=tested,
        normalize='RPM'
    )
    
    idx = agg_peaks.obs_names.get_loc('True')
    n_tested = tested.count('True')
    
    agg_peaks_df = pl.DataFrame({
        'feature name': data.var_names,
        'mean RPM': agg_peaks.X[idx,:] / n_tested
    })
    
    diff_peaks = diff_peaks.join(
        agg_peaks_df,
        on = 'feature name',
        how = 'left'
    )
    
    # insert covariates
    diff_peaks = diff_peaks.with_columns(
        pl.lit(snakemake.wildcards["celltype"]).alias("celltype"),
        pl.lit(snakemake.wildcards["group1"].replace("_", "-")).alias("group1"),
        pl.lit(snakemake.wildcards["group2"].replace("_", "-")).alias("group2"),
    )
    
    # Save differential peaks
    diff_peaks.filter(
        pl.col('adjusted p-value') < 0.01
    ).write_csv(snakemake.output.counts)
    
    # Build MA plot
    sig_peaks = diff_peaks.filter(
        pl.col('adjusted p-value') < 0.01
    ).with_columns(
        (-1 * np.log10(pl.col('adjusted p-value'))).alias('nlp')
    )
    nonsig_peaks = diff_peaks.filter(
        pl.col('adjusted p-value') >= 0.01
    ).with_columns(
        (-1 * np.log10(pl.col('adjusted p-value'))).alias('nlp')
    )
    
    ma_plot = (
        gg.ggplot() +
        gg.geom_point(
            data = nonsig_peaks,
            mapping = gg.aes(
                x = 'mean RPM',
                y = 'log2(fold_change)'
            ),
            color = '#000000',
            size = 0.5
        ) +
        gg.geom_point(
            data = sig_peaks,
            mapping = gg.aes(
                x = 'mean RPM',
                y = 'log2(fold_change)'
            ),
            color = '#FF0000',
            size = 0.5
        )
    )
    
    # Save MA plot
    ma_plot.save(snakemake.output.ma_plot, width=8, height=6)

if __name__ == "__main__":
    main()
