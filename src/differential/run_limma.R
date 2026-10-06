library(edgeR)
library(limma)

metadata = read.csv(snakemake@input[[1]], row.names = 1)
counts = read.csv(snakemake@input[[2]], row.names = 1)

# filter metadata and counts to the relevant samples
metadata = metadata[
    metadata[[snakemake@wildcards$contrast]] %in% c(
        snakemake@wildcards$group1,
        snakemake@wildcards$group2
    ),
    ,
    drop = FALSE
]
counts = counts[, rownames(metadata), drop = FALSE]

d0 = DGEList(counts)

# preprocessing
d0 = calcNormFactors(d0)

# filter low-expressed genes
cutoff = 1
drop <- which(apply(cpm(d0), 1, max) < cutoff)
d <- d0[-drop,]
dim(d) # number of genes left

# limma
mm = model.matrix(as.formula(snakemake@params$design), data = metadata)
y = voom(d, mm)
fit = lmFit(y, mm)

# treatment-coded coefficient names; the reference level has no column and
# contributes 0 to the contrast.
contrast = snakemake@wildcards$contrast
coef1 = paste0(contrast, snakemake@wildcards$group1)
coef2 = paste0(contrast, snakemake@wildcards$group2)
terms = c(
    if (coef1 %in% colnames(mm)) coef1,
    if (coef2 %in% colnames(mm)) paste0("-", coef2)
)
stopifnot(length(terms) > 0)
contrast_string = paste(terms, collapse = " ")

cm = makeContrasts(contrasts = contrast_string, levels = mm)
fit2 = eBayes(contrasts.fit(fit, cm))

res = topTable(fit2, coef = 1, number = Inf, sort.by = "P")
res = data.frame(gene = rownames(res), res, row.names = NULL)
res$contrast = contrast
res$group1 = snakemake@wildcards$group1
res$group2 = snakemake@wildcards$group2

write.csv(res, gzfile(snakemake@output[[1]]), row.names = FALSE)

pdf(snakemake@output[[2]])
plotMD(fit2, coef = 1, main = contrast_string, status = decideTests(fit2)[, 1])
dev.off()
