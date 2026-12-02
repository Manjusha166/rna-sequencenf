/*
 * Quantify transcript abundance with Salmon.
 *
 * Selective alignment rather than full alignment: Salmon finds where each read is
 * consistent with a transcript without producing a BAM, which is why this runs in
 * about 1 GB per sample instead of the tens of gigabytes a genome aligner needs.
 *
 * The library type is given as `-l A`, meaning Salmon infers strandedness from the
 * data. The inference is reported in lib_format_counts.json and is worth checking
 * rather than assuming.
 */
process SALMON_QUANT {

    tag   "$meta.id"
    label 'process_medium'

    container params.containers.salmon

    input:
    tuple val(meta), path(reads)
    path  index

    output:
    tuple val(meta), path("${meta.id}"), emit: results
    path  "versions.yml",                emit: versions

    script:
    def args  = task.ext.args ?: ''
    // See the note in modules/local/fastp: a lone staged file arrives as a
    // single path, so indexing it would walk the path, not the file list.
    def input = meta.single_end
        ? "-r ${reads}"
        : "-1 ${reads[0]} -2 ${reads[1]}"
    // Bias correction needs paired-end data to estimate fragment length.
    def bias  = meta.single_end ? '' : '--gcBias --seqBias'
    """
    salmon quant \\
        --index ${index} \\
        --libType A \\
        ${input} \\
        ${bias} \\
        --validateMappings \\
        --threads ${task.cpus} \\
        --output ${meta.id} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        salmon: \$( salmon --version | sed 's/salmon //' )
    END_VERSIONS
    """

    stub:
    """
    mkdir -p ${meta.id}/aux_info
    printf 'Name\\tLength\\tEffectiveLength\\tTPM\\tNumReads\\n' > ${meta.id}/quant.sf
    echo '"${task.process}": {salmon: 1.10.1}' > versions.yml
    """
}
