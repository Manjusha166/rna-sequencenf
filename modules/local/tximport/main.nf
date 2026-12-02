/*
 * Aggregate Salmon transcript estimates to gene level.
 *
 * Produces the count matrix that differential expression consumes, plus the
 * average transcript lengths DESeq2 needs as an offset.
 */
process TXIMPORT {

    tag   'tximport'
    label 'process_medium'

    container params.containers.tximport

    input:
    path quant_dirs, stageAs: 'quants/*'
    path tx2gene
    path coldata

    output:
    path 'gene_counts.tsv',       emit: counts
    path 'gene_tpm.tsv',          emit: tpm
    path 'gene_lengths.tsv',      emit: lengths
    path 'txi.rds',               emit: txi
    path 'gene_summary_mqc.tsv',  emit: summary
    path 'versions.yml',          emit: versions

    script:
    """
    export NXF_PROCESS="${task.process}"
    tximport.R ${tx2gene} ${coldata} ${quant_dirs}
    """

    stub:
    """
    printf 'gene_id\\tS1\\nG1\\t10\\n' > gene_counts.tsv
    cp gene_counts.tsv gene_tpm.tsv
    cp gene_counts.tsv gene_lengths.tsv
    printf 'Sample\\tTotal_counts\\n' > gene_summary_mqc.tsv
    touch txi.rds
    echo '"${task.process}": {tximport: 1.30.0}' > versions.yml
    """
}
