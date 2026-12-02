/*
 * MultiQC — one report covering every sample and every tool.
 *
 * Each tool already writes its own per-sample report, which is unreadable once
 * there are more than a handful of samples. MultiQC parses all of them and plots
 * each metric across samples, so an outlier is visible at a glance instead of
 * being found by opening twelve files.
 *
 * Inputs arrive as one flat list of files rather than per-sample tuples: MultiQC
 * works out which tool and which sample each file came from by itself.
 */
process MULTIQC {

    label 'process_low'

    container params.containers.multiqc

    input:
    path multiqc_files, stageAs: 'inputs/*'
    path config
    path versions

    output:
    path '*multiqc_report.html', emit: report
    path '*_data'              , emit: data, optional: true
    path 'versions.yml'        , emit: versions

    script:
    def args      = task.ext.args ?: ''
    def config_arg = config ? "--config ${config}" : ''
    """
    multiqc \\
        --force \\
        ${config_arg} \\
        ${args} \\
        inputs

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: \$( multiqc --version | sed 's/multiqc, version //' )
    END_VERSIONS
    """

    stub:
    """
    touch multiqc_report.html
    echo '"${task.process}": {multiqc: 1.21}' > versions.yml
    """
}
