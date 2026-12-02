/*
 * Build the transcript-to-gene map that tximport needs.
 *
 * Runs bin/make_tx2gene.py, which is plain Python with no third-party imports,
 * so this needs only a stock Python image rather than a Bioconductor one. The
 * script has its own unit tests under tests/python/.
 */
process TX2GENE {

    tag   'tx2gene'
    label 'process_single'

    container params.containers.python

    input:
    path gtf

    output:
    path 'tx2gene.tsv', emit: tx2gene

    script:
    """
    make_tx2gene.py ${gtf} --output tx2gene.tsv
    """

    stub:
    """
    printf 'transcript_id\\tgene_id\\tgene_name\\nT1\\tG1\\tG1\\n' > tx2gene.tsv
    """
}
