/*
 * fastp — adapter and quality trimming.
 *
 * Chosen over Trim Galore because one tool and one container cover adapter
 * detection, quality trimming, length filtering and a MultiQC-readable JSON
 * summary, at roughly 300 MB of memory.
 *
 * The command differs between single- and paired-end input. That decision is made
 * here from meta.single_end rather than by splitting the channel upstream, so the
 * workflow stays linear.
 */
process FASTP {

    tag   "$meta.id"
    label 'process_low'

    container params.containers.fastp

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.trimmed.fastq.gz"), emit: reads
    tuple val(meta), path("*.fastp.json"),       emit: json
    tuple val(meta), path("*.fastp.html"),       emit: html
    path  "versions.yml",                        emit: versions

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Single-end uses `reads` whole rather than `reads[0]`. When only one file
    // is staged Nextflow passes a single path, not a list of one, and indexing a
    // path in Groovy walks its directory components instead of its contents.
    def io = meta.single_end
        ? "-i ${reads} -o ${prefix}.trimmed.fastq.gz"
        : "-i ${reads[0]} -I ${reads[1]} " +
          "-o ${prefix}_1.trimmed.fastq.gz -O ${prefix}_2.trimmed.fastq.gz " +
          "--detect_adapter_for_pe"
    """
    fastp \\
        ${io} \\
        ${args} \\
        --thread ${task.cpus} \\
        --json ${prefix}.fastp.json \\
        --html ${prefix}.fastp.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: \$( fastp --version 2>&1 | sed 's/fastp //' )
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_1.trimmed.fastq.gz ${prefix}_2.trimmed.fastq.gz
    touch ${prefix}.fastp.json ${prefix}.fastp.html
    echo '"${task.process}": {fastp: 0.23.4}' > versions.yml
    """
}
