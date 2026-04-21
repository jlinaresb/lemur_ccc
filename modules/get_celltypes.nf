process GET_CELLTYPES {
    tag "${h5ad.baseName}"
    label 'ccc'

    input:
    path h5ad

    output:
    path "celltypes.txt", emit: celltypes

    script:
    """
    get_celltypes.py \\
        --h5ad ${h5ad} \\
        --celltype-col ${params.celltype_col} \\
        --output celltypes.txt
    """
}
