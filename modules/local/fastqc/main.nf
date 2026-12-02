/*
 * FastQC — quality control of sequencing reads.
 *
 * This module is included twice by the workflow, once for raw reads and once for
 * trimmed reads. Everything that differs between those two uses lives in
 * conf/modules.config: the output directory and the filename prefix. The module
 * itself contains no knowledge of where it sits in the pipeline, which is what
 * makes it reusable.
 */
process FASTQC {

    tag   "$meta.id"
    label 'process_low'

    container params.containers.fastqc

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.html"), emit: html
    tuple val(meta), path("*.zip"),  emit: zip
    path  "versions.yml",            emit: versions

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // FastQC names its reports after the input filename, so stage the reads
    // under the sample name. Without this, reports are named by run accession.
    """
    i=1
    for f in ${reads}; do
        target=${prefix}_\${i}.fastq.gz
        # The staged file may already carry the wanted name, in which case
        # linking it to itself would fail.
        if [ "\$f" != "\$target" ]; then
            ln -s \$( readlink -f \$f ) "\$target"
        fi
        i=\$(( i + 1 ))
    done

    fastqc ${args} --threads ${task.cpus} ${prefix}_*.fastq.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastqc: \$( fastqc --version | sed 's/FastQC v//' )
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_1_fastqc.html ${prefix}_1_fastqc.zip
    echo '"${task.process}": {fastqc: 0.12.1}' > versions.yml
    """
}
