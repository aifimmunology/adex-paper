library(dplyr)
library(purrr)
library(tibble)

olink <- read.csv(snakemake@input[[1]])
olink <- olink %>%
  filter(!grepl("_II$",olink.panel))

# parameters
design <- snakemake@params$design
contrast <- snakemake@wildcards$contrast
bg <- snakemake@wildcards$group1
fg <- snakemake@wildcards$group2

result_variable <- paste0(contrast, fg)

# make sure we don't have dashes in the contrast column
olink[[contrast]] = gsub('-',' ',olink[[contrast]])

# filter inputs for this specific contrast
olink <- olink[olink[[contrast]] %in% c(fg, bg),]

# make contrasts a factor
olink[[contrast]] = factor(olink[[contrast]], levels = c(bg, fg))

# split per feature
split_data <- split(
    olink, 
    paste0(olink$olink.assay_id, "__", olink$olink.panel)
)

# keep features present in both fg and bg
keep <- map_lgl(
    split_data,
    function(df) {
        groups <- unique(df[[contrast]])
        sum(c(fg, bg) %in% groups) == 2
    }
)

split_data <- split_data[keep]

# assay metadata to add to results
# using assays after filtering (split_data)
assays <- split_data %>%
    list_rbind() %>%
    select(olink.panel, olink.assay_id, olink.assay, olink.uniprot_id) %>%
    unique()

# function to run each model
# df = single feature data.frame
# assay_id = '__' delimited panel_id and assay_id
# design = design formulat for model
# result_variable = result to retain for contrast
olink_feature_lm <- function(
    df, 
    assay_id, 
    design, 
    result_variable
) {
    
    fit <- lm(
        design,
        data = df
    )
    
    fitSummary <- summary(fit)$coef %>%
        as.data.frame() %>% 
        rownames_to_column(var = "variable") %>%
        filter(variable == result_variable) %>%
        select(Estimate, 
              `Pr(>|t|)`)
    
    res <- data.frame(
        olink.panel_id = sub(".+__","",assay_id),
        olink.assay_id = sub("__.+","",assay_id),
        Estimate = fitSummary$Estimate,
        `Pr(>|t|)` = fitSummary$`Pr(>|t|)`,
        mean = 2^mean(df$olink.NPX_norm),
        check.names = FALSE
    )
    
    return(res)    
}

# application of lm test to each feature
lm_results <- map2(
    # variable parameters
    split_data,
    names(split_data),
    # function to apply
    olink_feature_lm,
    # constant parameters
    design = design,
    result_variable = result_variable
    ) %>% 
    bind_rows() %>%
    as.data.frame()

# Perform multiple hypothesis correction
lm_results$adjP <- p.adjust(lm_results[[`Pr(>|t|)`]], method = "fdr"))

# add assay metadata, fg and bg, and order columns
formatted_results <- lm_results %>%
    left_join(assays) %>%
    mutate(
        fg = fg,
        bg = bg,
        gene = olink.assay
    ) %>%
    select(one_of(
        "fg", "bg", 
        "gene", "olink.panel", 
        "Estimate", "Pr(>|t|)", "adjP", "mean",
        "olink.assay_id", "olink.uniprot_id"
    ))

write.csv(
    formatted_results, 
    snakemake@output[[1]], 
    row.names = FALSE
)
