/*
 * Reference preparation.
 *
 * Everything here depends only on the reference, not on the samples, so it runs
 * once no matter how many samples are processed. Emitting the index on a value
 * channel (via .first()) lets every sample reuse the same one; emitting it on a
 * queue channel would let only the first sample consume it.
 */

include { MAKE_GENTROME } from '../../modules/local/make_gentrome/main.nf'
include { SALMON_INDEX  } from '../../modules/local/salmon_index/main.nf'
include { TX2GENE       } from '../../modules/local/tx2gene/main.nf'

workflow PREPARE_REFERENCE {

    take:
    genome_fasta      // path or URL to the genome, used as decoy sequence
    transcript_fasta  // path or URL to the transcriptome
    gtf               // path or URL to the annotation, for the transcript-to-gene map

    main:
    ch_versions = Channel.empty()

    MAKE_GENTROME(
        file(genome_fasta,     checkIfExists: true),
        file(transcript_fasta, checkIfExists: true)
    )

    SALMON_INDEX(
        MAKE_GENTROME.out.gentrome,
        MAKE_GENTROME.out.decoys
    )

    TX2GENE( file(gtf, checkIfExists: true) )

    ch_versions = ch_versions.mix(SALMON_INDEX.out.versions)

    emit:
    index    = SALMON_INDEX.out.index.first()
    tx2gene  = TX2GENE.out.tx2gene.first()
    versions = ch_versions
}
