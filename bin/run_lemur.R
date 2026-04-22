#!/usr/bin/env Rscript
# Run LEMUR on a single-cell-type .h5ad slice produced by split_h5ad.py.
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
    library(arrow)
})

option_list <- list(
    make_option("--h5ad",          type="character", help="Path to .h5ad slice (already subset to one cell type)"),
    make_option("--lr",            type="character", help="Path to ligand-receptor CSV"),
    make_option("--celltype",      type="character", help="Cell type label (used for output filenames)"),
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

# gene -> cells mapping serialized as parquet (predicate-pushdown friendly)
save_neighborhoods <- function(neighborhoods, outputpath) {
    neighborhood_df <- tibble(
        gene = rep(neighborhoods$name, lengths(neighborhoods$neighborhood)),
        cell = unlist(neighborhoods$neighborhood, use.names = FALSE)
    )
    arrow::write_parquet(neighborhood_df, outputpath)
}

ct            <- opt$celltype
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
message("Cells in ", ct, ": ", ncol(sce))

genes_in_sce <- rownames(sce)
ligands   <- intersect(unique(lr$ligand),   genes_in_sce)
receptors <- intersect(unique(lr$receptor), genes_in_sce)

# Preprocessing
if ("X" %in% assayNames(sce)) {
    assayNames(sce)[assayNames(sce) == "X"] <- "counts"
}
sce <- scater::logNormCounts(sce)
dec <- modelGeneVar(sce)
top_hvgs <- getTopHVGs(dec, n = n_hvg)
genes_to_keep <- union(top_hvgs, union(ligands, receptors))
sce_hvg <- sce[genes_to_keep, ]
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
# `cond()` is NSE-only inside test_de's `contrast` argument (not a real exported
# function). Build the expression as AST with a dynamic condition-column name
# and splice it into the call via rlang::inject.
gc()
cond_call <- function(lvl) {
    as.call(c(list(as.name("cond")), setNames(list(lvl), condition_col)))
}
contrast_expr <- call("-", cond_call(contrast_a), cond_call(contrast_b))
fit <- rlang::inject(test_de(fit, contrast = !!contrast_expr))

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
    file.path(opt$outdir, sprintf("deg_neighborhoods_%s.parquet", ct))
)

message("Done: ", ct)
