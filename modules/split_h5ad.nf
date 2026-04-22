process SPLIT_H5AD {
    tag "split:${h5ad.baseName}"
    label 'ccc'
    publishDir "${params.outdir}/slices", mode: 'copy', pattern: 'manifest.tsv'

    input:
    path h5ad

    output:
    path "ct_*.h5ad",    emit: slices
    path "manifest.tsv", emit: manifest

    script:
    def ct_filter = params.celltypes ? "--celltypes '${params.celltypes}'" : ""
    """
    split_h5ad.py \\
        --h5ad ${h5ad} \\
        --celltype-col ${params.celltype_col} \\
        ${ct_filter} \\
        --outdir .
    """
}
