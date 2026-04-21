# Run LEMUR for CCC
# see tutorial: https://bioconductor.org/packages/release/bioc/vignettes/lemur/inst/doc/Introduction.html
# TODO:
# - Add 1000 hvg + ~1000 ligands + ~ 1000 receptors
require(tidyverse)
require(glue)
require(SingleCellExperiment)
require(lemur)
require(zellkonverter)
require(arrow)
library(scater)
library(scran)
require(jsonlite)
source("src/utils.R")

# Arguments
n_emb = 15
test_fraction = 0.5
n_hvg = 1000

# PATHS
outputdir = "data/res/"

# Load data
sce = readH5AD("/nfs/research/saezrodriguez/jlinares/metaLupus/data/pp/natimm_pp.h5ad")
lr = read.csv("data/pkn/lr.csv", header = TRUE, row.names = 1)

# Define ligands and receptors and cell types for the loop
genes_in_sce <- rownames(sce)
ligands = lr %>% pull(ligand) %>% unique()
receptors = lr %>% pull(receptor) %>% unique()
ligands <- intersect(ligands, genes_in_sce)
receptors <- intersect(receptors, genes_in_sce)
celltypes = colData(sce)$cg_cov %>% unique() %>% as.character()

# loop
i = 1
for (i in seq_along(celltypes)) {

    print(paste0("Running on ...", celltypes[i]))

    sce_ct = sce[, sce$cg_cov == celltypes[i]]

    # PP
    assayNames(sce_ct)[assayNames(sce_ct) == "X"] <- "counts"
    sce_ct <- scater::logNormCounts(sce_ct)
    dec <- modelGeneVar(sce_ct)
    top_hvgs <- getTopHVGs(dec, n = n_hvg)
    genes_to_keep <- union(top_hvgs, union(ligands, receptors))
    sce_hvg <- sce_ct[genes_to_keep, ]

    print(paste0("Number of genes to be included: ", length(genes_to_keep)))

    # Fit
    fit <- lemur(
        sce_hvg, 
        design = ~ Condition,
        n_embedding = n_emb,
        test_fraction = test_fraction
        )

    fit <- align_harmony(fit)

    # calculate umap from embedding for visualization
    #umap <- uwot::umap(t(fit$embedding))

    # Differential expression analysis
    gc()
    fit <- test_de(
            fit, 
            contrast = cond(Condition = "SLE") - cond(Condition = "Healthy")
        )

    # Calculate nighborhoods
    gc()
    neighborhoods <- find_de_neighborhoods(
            fit, 
            test_method = "limma",   # to avoid memory error
            group_by = vars(sample_id, Condition)
        ) %>%
        arrange(pval) %>%
        mutate(
            cell_type = celltypes[i]
        )

    # Save LEMUR MODEL ===========
    saveRDS(fit, file = paste0(outputdir, "fit_", celltypes[i], ".rds"))
    # Save deg stats results =========
    write.csv(neighborhoods %>% select(-neighborhood), paste0(outputdir, "deg_stats_", celltypes[i], ".csv"))
    # Save neighborhoods of each gene in C x G matrix ==============
    save_neighborhoods(
        neighborhoods, 
        paste0(outputdir, "deg_neighborhoods_", celltypes[i], ".csv")
        )
}

