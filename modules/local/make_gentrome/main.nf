/*
 * Build a decoy-aware index input for Salmon.
 *
 * Salmon maps reads against transcripts. A read that truly came from an intron or
 * an intergenic region has nowhere correct to go, so it is forced onto whichever
 * transcript looks least bad, inflating that transcript's count.
 *
 * The fix is to give Salmon the whole genome as "decoy" sequence alongside the
 * transcripts. Reads that belong to the genome but not to any transcript map to
 * the decoy and are discarded instead of being misassigned. The combined file is
 * conventionally called a gentrome.
 *
 * This costs memory at index time, which is why the same approach needs roughly
 * 18 GB for human but only about 2.5 GB for yeast.
 */
process MAKE_GENTROME {

    tag   'gentrome'
    label 'process_low'

    container params.containers.salmon

    input:
    path genome_fasta
    path transcript_fasta

    output:
    path 'gentrome.fa.gz', emit: gentrome
    path 'decoys.txt',     emit: decoys

    script:
    """
    # Decoy names are the genome's sequence identifiers, one per line.
    gunzip -c ${genome_fasta} \\
        | grep '^>' \\
        | cut -d ' ' -f 1 \\
        | sed 's/^>//' \\
        > decoys.txt

    # Transcripts must come first: Salmon treats everything after the first
    # decoy name as decoy sequence.
    cat ${transcript_fasta} ${genome_fasta} > gentrome.fa.gz

    echo "decoy sequences: \$( wc -l < decoys.txt )"
    """

    stub:
    """
    echo "I" > decoys.txt
    echo "" | gzip > gentrome.fa.gz
    """
}
