#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { PREPARE_LR    } from './modules/prepare_lr.nf'
include { GET_CELLTYPES } from './modules/get_celltypes.nf'
include { LEMUR_CT      } from './modules/lemur.nf'
include { CCC           } from './modules/ccc.nf'

def helpMessage() {
    log.info """
    Usage:
      nextflow run main.nf --h5ad /path/to/adata.h5ad -profile slurm

    Required:
      --h5ad            Path to input AnnData (.h5ad)

    Dataset columns:
      --celltype_col    obs column with cell-type labels (default: ${params.celltype_col})
      --condition_col   obs column with condition labels (default: ${params.condition_col})
      --sample_col      obs column with sample ids (default: ${params.sample_col})
      --contrast_a      Case level of condition_col (default: ${params.contrast_a})
      --contrast_b      Control level of condition_col (default: ${params.contrast_b})

    Optional:
      --celltypes       Comma-separated cell types to process (default: all in h5ad)
      --outdir          Output directory (default: ${params.outdir})
    """.stripIndent()
}

workflow {
    if (params.help) { helpMessage(); return }
    if (!params.h5ad) { error "Missing required parameter: --h5ad" }

    // Value input (broadcastable to every downstream process invocation)
    h5ad = file(params.h5ad, checkIfExists: true)

    // 1. Ligand-receptor PKN
    PREPARE_LR()
    lr_ch = PREPARE_LR.out.lr.first()

    // 2. Cell-type list: from --celltypes or derived from the h5ad
    if (params.celltypes) {
        celltypes_ch = Channel.fromList(params.celltypes.toString().tokenize(','))
                              .map { it.trim() }
                              .filter { it }
    } else {
        celltypes_ch = GET_CELLTYPES(h5ad)
            .celltypes
            .splitText()
            .map { it.trim() }
            .filter { it }
    }

    // 3. LEMUR per cell type (parallel)
    lemur_in = celltypes_ch.map { ct -> tuple(ct, h5ad) }
                           .combine(lr_ch)
    LEMUR_CT(lemur_in)

    // 4. Aggregate DEA stats and run CCC
    CCC(h5ad, LEMUR_CT.out.stats.collect())
}

workflow.onComplete {
    log.info "Pipeline finished ${workflow.success ? 'successfully' : 'with errors'} at ${workflow.complete}"
    log.info "Results: ${params.outdir}"
}
