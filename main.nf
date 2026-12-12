#!/usr/bin/env nextflow

/*
 * rna-sequencenf — bulk RNA-seq differential expression pipeline
 *
 * Raw FASTQ to a differential expression report, in 11 containerised steps:
 * FastQC, fastp trimming, FastQC again, decoy-aware gentrome construction,
 * Salmon index and quantification, transcript-to-gene mapping, tximport,
 * DESeq2, GO enrichment, an HTML report, and MultiQC across the whole run.
 */

nextflow.enable.dsl = 2

/*
 * The same FASTQC module is included twice under different names. Nextflow treats
 * each alias as a separate process, so conf/modules.config can give them
 * different output directories and filename prefixes without duplicating code.
 */
include { FASTQC as FASTQC_RAW     } from './modules/local/fastqc/main.nf'
include { FASTQC as FASTQC_TRIMMED } from './modules/local/fastqc/main.nf'
include { FASTP                    } from './modules/local/fastp/main.nf'
include { SALMON_QUANT             } from './modules/local/salmon_quant/main.nf'
include { MULTIQC                  } from './modules/local/multiqc/main.nf'
include { TXIMPORT                 } from './modules/local/tximport/main.nf'
include { DESEQ2                   } from './modules/local/deseq2/main.nf'
include { ENRICHMENT               } from './modules/local/enrichment/main.nf'
include { DE_REPORT                } from './modules/local/de_report/main.nf'
include { PREPARE_REFERENCE        } from './subworkflows/local/prepare_reference.nf'


/*
 * Read the samplesheet and turn each row into [ meta, reads ].
 *
 * `meta` carries everything known about the sample: identity, experimental group,
 * and whether it is paired-end. Travelling alongside the files means a process
 * never has to re-read the samplesheet, and a sample's metadata cannot drift away
 * from its data.
 */
/*
 * Resolve one read path from the samplesheet.
 *
 * A path may be absolute, a URL, or relative. A relative path is resolved against
 * the samplesheet's own directory rather than the launch directory, so a
 * samplesheet shipped beside its data keeps working wherever it is run from.
 * That is what makes the bundled test data portable.
 *
 * Raising the error here rather than relying on `checkIfExists: true` is
 * deliberate. That option reports only "No such file or directory: <path>", on
 * stderr, with no indication of which sample or which column the path came
 * from. On a 96-sample samplesheet that is a poor diagnostic, and it is also
 * untestable: the negative tests can assert on `workflow.errorMessage`, which
 * reaches stdout, but not on stderr.
 */
def resolveRead(String p, base, String sample, String column) {

    // Remote paths are left to Nextflow: existence is a network round trip, and
    // its own error is the right one for an unreachable URL.
    if ( p ==~ /^[a-zA-Z][a-zA-Z0-9+.-]*:\/\/.*/ )
        return file(p, checkIfExists: true)

    def f = p.startsWith('/') ? file(p) : file(base.resolve(p))
    if ( !f.exists() )
        error "Sample '${sample}': ${column} does not exist: ${f}"
    return f
}


def parseSamplesheet(csv) {

    def sheet = file(csv)
    if ( !sheet.exists() )
        error "Samplesheet does not exist: ${sheet}"
    def base = sheet.parent

    Channel
        .of(sheet)
        .splitCsv(header: true, strip: true)
        .map { row ->
            if ( !row.sample )    error "Samplesheet row is missing 'sample': ${row}"
            if ( !row.condition ) error "Sample '${row.sample}' is missing 'condition'"
            if ( !row.fastq_1 )   error "Sample '${row.sample}' is missing 'fastq_1'"

            def meta = [
                id         : row.sample,
                condition  : row.condition,
                replicate  : row.replicate ?: '1',
                // Optional. When absent or constant, build_design_formula drops
                // it from the model rather than failing on a rank-deficient
                // design, so one samplesheet format covers batched and
                // unbatched experiments alike.
                batch      : row.batch ?: 'none',
                single_end : !row.fastq_2
            ]

            def reads = meta.single_end
                ? [ resolveRead(row.fastq_1, base, row.sample, 'fastq_1') ]
                : [ resolveRead(row.fastq_1, base, row.sample, 'fastq_1'),
                    resolveRead(row.fastq_2, base, row.sample, 'fastq_2') ]

            [ meta, reads ]
        }
}


workflow {

    if ( "${workflow.workDir}".startsWith('/mnt/') ) {
        log.warn "workDir is on a Windows mount (${workflow.workDir}); this will be slow. " +
                 "Set NXF_WORK to a path inside the Linux filesystem."
    }

    log.info """
    ==========================================
     rna-sequencenf  v${workflow.manifest.version}
    ==========================================
     input  : ${params.input}
     outdir : ${params.outdir}
     workDir: ${workflow.workDir}
    ==========================================
    """.stripIndent()

    ch_reads = parseSamplesheet(params.input)

    // Fail early on a duplicated sample name. Without this the run proceeds and
    // two samples quietly overwrite each other's published results.
    ch_reads
        .map { meta, reads -> meta.id }
        .toList()
        .map { ids ->
            def dups = ids.countBy { it }.findAll { _k, v -> v > 1 }.keySet()
            if ( dups ) error "Duplicate sample names in samplesheet: ${dups.join(', ')}"
        }

    FASTQC_RAW(ch_reads)
    FASTP(ch_reads)
    FASTQC_TRIMMED(FASTP.out.reads)

    // Reference preparation is independent of the samples and runs once.
    PREPARE_REFERENCE(params.genome_fasta, params.transcript_fasta, params.gtf)

    SALMON_QUANT(FASTP.out.reads, PREPARE_REFERENCE.out.index)

    /*
     * Gene-level counts.
     *
     * The sample table is built from the same meta maps that drove
     * quantification, not re-read from the samplesheet. A sample whose
     * quantification failed therefore cannot appear in the design table, and the
     * two cannot fall out of order — which is the failure that produces a
     * differential expression result that is wrong rather than obviously broken.
     */
    ch_coldata = SALMON_QUANT.out.results
        .map { meta, _dir -> "${meta.id},${meta.condition},${meta.replicate},${meta.batch}\n" }
        .collectFile(name: 'coldata.csv',
                     seed: 'sample,condition,replicate,batch\n',
                     sort: true,
                     storeDir: "${params.outdir}/pipeline_info")

    TXIMPORT(
        SALMON_QUANT.out.results.map { _meta, dir -> dir }.collect(),
        PREPARE_REFERENCE.out.tx2gene,
        ch_coldata
    )

    DESEQ2(
        TXIMPORT.out.txi,
        ch_coldata,
        Channel.fromPath("${projectDir}/bin/lib/de_helpers.R", checkIfExists: true).collect()
    )

    /*
     * Enrichment is optional. When skipped, placeholder files stand in so the
     * report still renders: the report is the deliverable, and it should not be
     * lost because an optional step was turned off.
     */
    if ( params.skip_enrichment ) {
        ch_ora  = file("${projectDir}/assets/NO_ORA")
        ch_gsea = file("${projectDir}/assets/NO_GSEA")
        ch_enrichment_versions = Channel.empty()
    } else {
        ENRICHMENT(DESEQ2.out.results)
        ch_ora  = ENRICHMENT.out.ora
        ch_gsea = ENRICHMENT.out.gsea
        ch_enrichment_versions = ENRICHMENT.out.versions
    }

    // Every task emits its own versions.yml, so deduplicate on content.
    ch_versions = FASTQC_RAW.out.versions
        .mix(FASTP.out.versions,
             FASTQC_TRIMMED.out.versions,
             PREPARE_REFERENCE.out.versions,
             SALMON_QUANT.out.versions,
             TXIMPORT.out.versions,
             DESEQ2.out.versions,
             ch_enrichment_versions)
        .map { it.text }
        .unique()
        .collectFile(name: 'software_versions.yml',
                     storeDir: "${params.outdir}/pipeline_info",
                     sort: true)

    /*
     * Gather every QC artefact into one list for MultiQC. The meta is dropped
     * here because MultiQC identifies samples from the filenames; what matters
     * is that all files arrive together, which is what collect() guarantees.
     */
    ch_multiqc_files = Channel.empty()
        .mix( FASTQC_RAW.out.zip.map     { _meta, f -> f } )
        .mix( FASTQC_TRIMMED.out.zip.map { _meta, f -> f } )
        .mix( FASTP.out.json.map         { _meta, f -> f } )
        .mix( SALMON_QUANT.out.results.map { _meta, d -> d } )
        .mix( TXIMPORT.out.summary )
        .mix( DESEQ2.out.summary )
        .collect()

    MULTIQC(
        ch_multiqc_files,
        file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
        ch_versions
    )

    DE_REPORT(
        file("${projectDir}/assets/de_report.Rmd", checkIfExists: true),
        DESEQ2.out.dds,
        DESEQ2.out.vsd,
        DESEQ2.out.results,
        ch_coldata,
        ch_ora,
        ch_gsea,
        ch_versions
    )
}
