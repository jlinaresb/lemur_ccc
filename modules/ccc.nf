process CCC {
    tag "liana:${params.lr_resource}"
    label 'ccc'
    publishDir "${params.outdir}/ccc", mode: 'copy'

    input:
    path h5ad
    path dea_stats, stageAs: 'dea/*'

    output:
    path "lr_res.csv", emit: lr_res

    script:
    """
    run_ccc.py \\
        --h5ad ${h5ad} \\
        --dea ${dea_stats} \\
        --output lr_res.csv \\
        --celltype-col ${params.celltype_col} \\
        --condition-col ${params.condition_col} \\
        --contrast-a '${params.contrast_a}' \\
        --expr-prop ${params.expr_prop} \\
        --resource ${params.lr_resource}
    """
}
