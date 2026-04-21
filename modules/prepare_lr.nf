process PREPARE_LR {
    tag "${params.lr_resource}"
    label 'ccc'
    publishDir "${params.outdir}/pkn", mode: 'copy'

    output:
    path "lr.csv", emit: lr

    script:
    """
    prepare_lr.py \\
        --resource ${params.lr_resource} \\
        --output lr.csv
    """
}
