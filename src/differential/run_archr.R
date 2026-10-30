library(ArchR)
addArchRVerbose(verbose = FALSE)

addArchRGenome("hg38")

proj <- loadArchRProject(
    snakemake@input[[1]]
)

markerTest <- getMarkerFeatures(
    ArchRProj = proj, 
    useMatrix = "PeakMatrix",
    groupBy = snakemake@wildcards[["contrast"]],
    testMethod = "wilcoxon",
    bias = c("TSSEnrichment", "log10(nFrags)"),
    useGroups = snakemake@wildcards[["group1"]],
    bgdGroups = snakemake@wildcards[["group2"]]
)

test_df <- as.data.frame(as.list(assays(markerTest)))
names(test_df) <- names(assays(markerTest))

test_regions <- as.data.frame(as.list(rowData(markerTest)))
test_regions <- data.frame(
    region = paste0(test_regions$seqnames,":",test_regions$start,"-",test_regions$end)
)

marker_df <- cbind(test_regions, test_df)

# add covariates
marker_df$celltype <- gsub("_", "-", snakemake@wildcards[["celltype"]], fixed = TRUE)
marker_df$group1 <- snakemake@wildcards[["group1"]]
marker_df$group2 <- snakemake@wildcards[["group2"]]

# basic filter
marker_df = marker_df[
    !is.na(marker_df$FDR) & marker_df$FDR < 0.10,
]

write.csv(
    marker_df,
    snakemake@output[["counts"]],
    row.names = FALSE
)

pma <- plotMarkers(
    seMarker = markerTest, 
    name = snakemake@wildcards[["group1"]], 
    cutOff = "FDR <= 0.1", 
    plotAs = "MA"
)

ggsave(
    snakemake@output[["ma_plot"]],
    pma,
    width=6,
    height=6
)
