#!/usr/bin/env Rscript
# Run LEMUR for a single cell type.
# See https://bioconductor.org/packages/release/bioc/vignettes/lemur/inst/doc/Introduction.html

suppressPackageStartupMessages({
    library(optparse)
    library(tidyverse)
    library(glue)
    library(SingleCellExperiment)
    library(lemur)
    library(zellkonverter)
    library(scater)
    library(scran)
    library(data.table)
})

option_list <- list(
    make_option("--h5ad",          type="character", help="Path to input .h5ad"),
    make_option("--lr",            type="character", help="Path to ligand-receptor CSV"),
    make_option("--celltype",      type="character", help="Cell type to process"),
    make_option("--celltype-col",  type="character", default="cg_cov"),
    make_option("--condition-col", type="character", default="Condition"),
    make_option("--sample-col",    type="character", default="sample_id"),
    make_option("--contrast-a",    type="character", help="Case level"),
    make_option("--contrast-b",    type="character", help="Control level"),
    make_option("--n-emb",         type="integer",   default=15L),
    make_option("--test-fraction", type="double",    default=0.5),
    make_option("--n-hvg",         type="integer",   default=1000L),
    make_option("--outdir",        type="character", default=".")
)

opt <- parse_args(OptionParser(option_list=option_list))

# Inline helper (replaces src/utils.R::save_neighborhoods)
save_neighborhoods <- function(neighborhoods, outputpath) {
    neighborhood_dict <- setNames(
        lapply(neighborhoods$neighborhood, unname),
        neighborhoods$name
    )
    neighborhood_df <- tibble(
        gene = rep(names(neighborhood_dict), lengths(neighborhood_dict)),
        cell = unlist(neighborhood_dict, use.names = FALSE)
    )
    fwrite(neighborhood_df, outputpath)
}

ct            <- opt$celltype
celltype_col  <- opt[["celltype-col"]]
condition_col <- opt[["condition-col"]]
sample_col    <- opt[["sample-col"]]
contrast_a    <- opt[["contrast-a"]]
contrast_b    <- opt[["contrast-b"]]
n_emb         <- opt[["n-emb"]]
test_fraction <- opt[["test-fraction"]]
n_hvg         <- opt[["n-hvg"]]

message("Running LEMUR on cell type: ", ct)

sce <- readH5AD(opt$h5ad)
lr  <- read.csv(opt$lr, header = TRUE, row.names = 1)

genes_in_sce <- rownames(sce)
ligands   <- intersect(unique(lr$ligand),   genes_in_sce)
receptors <- intersect(unique(lr$receptor), genes_in_sce)

# Subset to this cell type
mask <- as.character(colData(sce)[[celltype_col]]) == ct
sce_ct <- sce[, mask]
message("Cells in ", ct, ": ", ncol(sce_ct))

# Preprocessing
if ("X" %in% assayNames(sce_ct)) {
    assayNames(sce_ct)[assayNames(sce_ct) == "X"] <- "counts"
}
sce_ct <- scater::logNormCounts(sce_ct)
dec <- modelGeneVar(sce_ct)
top_hvgs <- getTopHVGs(dec, n = n_hvg)
genes_to_keep <- union(top_hvgs, union(ligands, receptors))
sce_hvg <- sce_ct[genes_to_keep, ]
message("Genes included: ", length(genes_to_keep))

# Fit LEMUR
design_formula <- as.formula(paste0("~ ", condition_col))
fit <- lemur(
    sce_hvg,
    design        = design_formula,
    n_embedding   = n_emb,
    test_fraction = test_fraction
)
fit <- align_harmony(fit)

# Differential expression
gc()
contrast_expr <- substitute(
    cond(A = a) - cond(A = b),
    list(A = as.name(condition_col), a = contrast_a, b = contrast_b)
)
fit <- test_de(fit, contrast = eval(contrast_expr))

# Neighborhoods
gc()
neighborhoods <- find_de_neighborhoods(
    fit,
    test_method = "limma",
    group_by    = vars(!!sym(sample_col), !!sym(condition_col))
) %>%
    arrange(pval) %>%
    mutate(cell_type = ct)

# Outputs
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
saveRDS(fit,
        file = file.path(opt$outdir, sprintf("fit_%s.rds", ct)))
write.csv(neighborhoods %>% select(-neighborhood),
          file.path(opt$outdir, sprintf("deg_stats_%s.csv", ct)))
save_neighborhoods(
    neighborhoods,
    file.path(opt$outdir, sprintf("deg_neighborhoods_%s.csv", ct))
)

message("Done: ", ct)
