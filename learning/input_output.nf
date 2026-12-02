#!/usr/bin/env nextflow

process convertText {

    input:
    path myfile

    output:
    path 'uppercase.txt'

    script:
    """
    tr '[:lower:]' '[:upper:]' < ${myfile} > uppercase.txt
    """
}

workflow {
    convertText(file('input.txt'))
}
