/*
 * The HTML report.
 *
 * Self-contained, so it can be opened or shared without the rest of the output
 * directory. This is the one artefact most readers will actually look at.
 */
process DE_REPORT {

    tag   'report'
    label 'process_medium'

    container params.containers.rnaseq_de

    input:
    path rmd
    path dds
    path vsd
    path de_results
    path coldata
    path ora
    path gsea
    path versions

    output:
    path 'de_report.html', emit: report

    script:
    def ora_arg  = ora.name  != 'NO_ORA'  ? ora  : ''
    def gsea_arg = gsea.name != 'NO_GSEA' ? gsea : ''
    """
    render_report.R \\
        ${rmd} \\
        ${dds} ${vsd} ${de_results} ${coldata} \\
        ${params.contrast_treatment} ${params.contrast_reference} \\
        '${ora_arg}' '${gsea_arg}' '${versions}'
    """

    stub:
    """
    echo '<html><body>stub</body></html>' > de_report.html
    """
}
