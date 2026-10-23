library(ArchR)
addArchRVerbose(verbose = TRUE)

# Archr tmp/ directories clobber each other - need to isolate createArrowFiles runs
build_path = paste0(snakemake@wildcards[["celltype"]][1],"_archr_temp")
dir.create(build_path)
setwd(build_path)

addArchRGenome("hg38")

ArrowFiles <- createArrowFiles(
  inputFiles = file.path("../",snakemake@input[["fragments"]][1]),
  sampleNames = snakemake@wildcards[["celltype"]][1],
  outputNames = paste0(snakemake@wildcards[["celltype"]][1],"_temp"),
  addTileMat = FALSE,
  addGeneScoreMat = FALSE
)

setwd("../")

proj <- ArchRProject(
  ArrowFiles = file.path(build_path,paste0(snakemake@wildcards[["celltype"]][1],"_temp.arrow")), 
  outputDirectory = snakemake@output[["archr"]],
  copyArrows = TRUE
)

system(paste("rm -r",build_path))

meta <- read.csv(snakemake@input[["metadata"]])
archr_bc <- sub(".+#", '',rownames(proj@cellColData))
meta <- meta[match(archr_bc, meta$barcodes),]

proj <- addCellColData(
    proj,
    data = meta[[snakemake@params[["contrast"]]]],
    name = snakemake@params[["contrast"]],
    cells = rownames(proj@cellColData)
)

proj <- addGroupCoverages(
    proj,
    groupBy = snakemake@params[["contrast"]]
)

proj <- addReproduciblePeakSet(
    ArchRProj = proj, 
    groupBy = snakemake@params[["contrast"]],
    pathToMacs2 = "macs3"
)

proj <- addPeakMatrix(proj)

saveArchRProject(proj)
