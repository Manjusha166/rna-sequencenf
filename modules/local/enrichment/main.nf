/*
 * GO over-representation and GSEA with clusterProfiler.
 *
 * Writes result tables even when nothing is enriched, carrying a note that says
 * why. A run with no significant genes is a legitimate outcome, and failing here
 * would stop the report from being produced at all.
 */
process ENRICHMENT {

    tag   'enrichment'
    // GSEA across all three GO ontologies is the heaviest step in the pipeline:
    // 6 GB peak on a 12-sample run. See docs/benchmarks.md.
    label 'process_high_memory'

    container params.containers.rnaseq_de

    input:
    path de_results

    output:
    path 'go_ora.tsv',   emit: ora
    path 'gsea.tsv',     emit: gsea
    path 'versions.yml', emit: versions

    script:
    """
    export NXF_PROCESS="${task.process}"
    enrichment.R ${de_results} ${params.orgdb} ${params.keytype} ${params.padj_cutoff}
    """

    stub:
    """
    printf 'Note\\nstub\\n' > go_ora.tsv
    cp go_ora.tsv gsea.tsv
    echo '"${task.process}": {clusterprofiler: 4.10.0}' > versions.yml
    """
}
