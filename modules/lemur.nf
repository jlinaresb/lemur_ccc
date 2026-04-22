process LEMUR_CT {
    tag "${celltype}"
    label 'lemur'
    publishDir "${params.outdir}/lemur",      mode: 'copy', pattern: '*.csv'
    publishDir "${params.outdir}/lemur",      mode: 'copy', pattern: '*.parquet'
    publishDir "${params.outdir}/lemur/fits", mode: 'copy', pattern: '*.rds'

    input:
    tuple val(celltype), path(h5ad), path(lr)

    output:
    path "deg_stats_${celltype}.csv",             emit: stats
    path "deg_neighborhoods_${celltype}.parquet", emit: neighborhoods
    path "fit_${celltype}.rds",                   emit: fit

    script:
    """
    run_lemur.R \\
        --h5ad ${h5ad} \\
        --lr ${lr} \\
        --celltype '${celltype}' \\
        --condition-col ${params.condition_col} \\
        --sample-col ${params.sample_col} \\
        --contrast-a '${params.contrast_a}' \\
        --contrast-b '${params.contrast_b}' \\
        --n-emb ${params.n_emb} \\
        --test-fraction ${params.test_fraction} \\
        --n-hvg ${params.n_hvg} \\
        --outdir .
    """
}
