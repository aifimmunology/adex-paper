library(ArchR)
library(purrr)
addArchRVerbose(verbose = FALSE)

addArchRGenome("hg38")

proj <- loadArchRProject(
    snakemake@input[[1]]
)

pwalk(
    list(
        contrast_params = snakemake@params[["contrasts"]],
        counts_out = snakemake@output[["counts"]],
        ma_plot = snakemake@output[["ma_plot"]]
    ),
    function(
        contrast_params,
        counts_out,
        ma_plot
    ) {
        contrast = contrast_params[["Contrast"]]
        group1 = contrast_params[["Group1"]]
        group2 = contrast_params[["Group2"]]
        
        markerTest <- getMarkerFeatures(
          ArchRProj = proj, 
          useMatrix = "PeakMatrix",
          groupBy = contrast,
          testMethod = "wilcoxon",
          bias = c("TSSEnrichment", "log10(nFrags)"),
          useGroups = group1,
          bgdGroups = group2
        )
        
        test_df <- as.data.frame(as.list(assays(markerTest)))
        names(test_df) <- names(assays(markerTest))
        
        test_regions <- as.data.frame(as.list(rowData(markerTest)))
        test_regions <- data.frame(
            region = paste0(test_regions$seqnames,":",test_regions$start,"-",test_regions$end)
        )
        
        marker_df <- cbind(test_regions, test_df)
        
        write.csv(
            marker_df,
            counts_out,
            row.names = FALSE
        )
        
        pma <- plotMarkers(
            seMarker = markerTest, 
            name = group1, 
            cutOff = "FDR <= 0.1", 
            plotAs = "MA"
        )
        
        ggsave(
            ma_plot,
            pma,
            width=6,
            height=6
        )
         
})

