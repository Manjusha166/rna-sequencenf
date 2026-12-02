/*
 * Differential expression with DESeq2.
 *
 * Takes the tximport object rather than the plain count matrix so DESeq2 can use
 * per-gene average transcript lengths as an offset.
 *
 * bin/lib/ is staged alongside the script because Nextflow places bin/ on PATH
 * but does not make subdirectories importable from the task's working directory.
 */
process DESEQ2 {

    tag   "${params.contrast_treatment} vs ${params.contrast_reference}"
    label 'process_medium'

    container params.containers.rnaseq_de

    input:
    path txi
    path coldata
    path helpers, stageAs: 'lib/*'

    output:
    path 'de_results.tsv',        emit: results
    path 'normalised_counts.tsv', emit: normalised
    path 'vst_counts.tsv',        emit: vst
    path 'dds.rds',               emit: dds
    path 'vsd.rds',               emit: vsd
    path 'de_summary_mqc.tsv',    emit: summary
    path 'versions.yml',          emit: versions

    script:
    def covariates = params.de_covariates ?: ''
    """
    export NXF_PROCESS="${task.process}"
    deseq2.R \\
        ${txi} \\
        ${coldata} \\
        ${params.contrast_treatment} \\
        ${params.contrast_reference} \\
        '${covariates}'
    """

    stub:
    """
    printf 'gene_id\\tbaseMean\\tlog2FoldChange\\tlfcSE\\tpvalue\\tpadj\\nG1\\t100\\t1.5\\t0.3\\t0.01\\t0.04\\n' > de_results.tsv
    printf 'gene_id\\tS1\\nG1\\t100\\n' > normalised_counts.tsv
    cp normalised_counts.tsv vst_counts.tsv
    printf 'Metric\\tValue\\nGenes tested\\t1\\n' > de_summary_mqc.tsv
    touch dds.rds vsd.rds
    echo '"${task.process}": {deseq2: 1.42.0}' > versions.yml
    """
}
