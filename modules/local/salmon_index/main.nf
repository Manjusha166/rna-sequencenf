/*
 * Build the Salmon index.
 *
 * This is the most memory-hungry step in the pipeline. It runs once per
 * reference, and `-resume` reuses it for every later run, so the cost is paid
 * only on a first run or after the reference changes.
 */
process SALMON_INDEX {

    tag   'salmon_index'
    label 'process_high'

    container params.containers.salmon

    input:
    path gentrome
    path decoys

    output:
    path 'salmon_index', emit: index
    path 'versions.yml', emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    salmon index \\
        --transcripts ${gentrome} \\
        --decoys ${decoys} \\
        --index salmon_index \\
        --threads ${task.cpus} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        salmon: \$( salmon --version | sed 's/salmon //' )
    END_VERSIONS
    """

    stub:
    """
    mkdir salmon_index && touch salmon_index/info.json
    echo '"${task.process}": {salmon: 1.10.1}' > versions.yml
    """
}
