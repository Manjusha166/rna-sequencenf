#!/usr/bin/env nextflow

process sayHello {

    output:
    path 'hello.txt'

    script:
    """
    echo "Hello! My first Nextflow process." > hello.txt
    """
}

workflow {
    sayHello()
}
