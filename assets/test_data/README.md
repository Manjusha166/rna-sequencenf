# Test data

A miniature, self-contained dataset so `-profile test` runs with no network access and no external
reference. Total size 756 KB.

| | |
|---|---|
| Reads | 2,500 pairs per sample, 3 samples |
| Reference | Chromosome I of *S. cerevisiae* R64-1-1 (230 kb) |
| Transcripts | The 118 transcripts on chromosome I |
| Mapping rate | 92–93% |

## Provenance

Reads come from **GSE110004**, a yeast RAP1 study, via the nf-core test-datasets repository.
Reference files are Ensembl release 115.

The reads are not an arbitrary subsample. A Salmon index was built from chromosome I, the full
development reads were quantified against it, and only pairs that mapped were kept. An arbitrary
subsample would leave most reads with nowhere to map against a single-chromosome reference, giving a
nearly empty count matrix — which would exercise the downstream steps with degenerate input rather
than realistic numbers.

## Rebuilding

```bash
# 1. chromosome I of the genome, as decoy sequence
#    (-p matches the sequence ID; -n would match the whole header and silently return nothing)
seqkit grep -p I genome.fa.gz | gzip > chrI.genome.fa.gz

# 2. transcripts annotated to chromosome I
seqkit grep -nrp 'chromosome:R64-1-1:I:' cdna.fa.gz | gzip > chrI.cdna.fa.gz

# 3. index, then keep only read pairs that map
salmon index -t chrI.gentrome.fa.gz -d chrI.decoys.txt -i chrI_index -k 31
salmon quant -i chrI_index -l A -1 r1.fq.gz -2 r2.fq.gz -o q --writeMappings=mapped.sam
grep -v '^@' mapped.sam | awk '$3 != "*"' | cut -f1 | sort -u | head -2500 > keep.ids
seqkit grep -f keep.ids r1.fq.gz | gzip > sample_1.fastq.gz
```

## Licence

Source data is public. Ensembl reference files are distributed under a permissive licence; the
GSE110004 reads are from a published study and redistributed here, heavily subsampled, for testing.
