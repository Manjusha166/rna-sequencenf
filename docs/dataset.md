# The yeast dataset

## What it is

**ENA PRJEB5348** — *Saccharomyces cerevisiae* wild type versus a `snf2` knockout, 48 biological
replicates per condition, single-end 50 bp.

Published as Gierliński et al. 2015 (*Bioinformatics*) and Schurch et al. 2016 (*RNA*), where it was
generated to answer a methodological question: **how many biological replicates does an RNA-seq
experiment actually need?** That makes it unusually well characterised, and it means the cost of
using six replicates rather than forty-eight is something the literature has already quantified.

`SNF2` encodes the ATPase subunit of the SWI/SNF chromatin remodelling complex. Deleting it changes
expression of thousands of genes, so the effect is large and well documented — the right property
for checking that a pipeline recovers real biology rather than noise.

## Why this one

| Requirement | How this dataset meets it |
|---|---|
| Runs on 4.8 GB of RAM | Yeast is 12.1 Mb; the decoy-aware Salmon index needs about 200 MB |
| Real and citable | Two methods papers; it is the reference dataset for replication in RNA-seq |
| A result worth showing | `snf2` deletion gives a strong, documented signal, not a marginal one |
| Honest about power | The source papers state what six replicates can and cannot detect |

### Alternatives considered

- **Subsampled human reads against a single chromosome.** Rejected. Subsampling a whole-transcriptome
  library and quantifying against one chromosome distorts library sizes and size factors, so the
  differential expression result would not be defensible even if it ran.
- **A public count matrix, skipping the reads.** Rejected. It removes the half of the pipeline that
  demonstrates workflow engineering, which is the point of the repository.
- **nf-core test data as the headline result.** Used for the `test` profile only. It is tutorial
  data, recognisable as such, and far too shallow for inference — as the earlier development runs
  showed, with only 3–8% of transcripts detected.

## Selecting runs: the part that is easy to get wrong

The study has **672 runs for 96 biological samples: seven lanes each**. ENA's metadata does not
expose that grouping — every run is listed with its own `sample_accession` and an alias such as
`wt_sample1`, numbered 1 to 336 per condition.

Taking six consecutive runs would therefore take **seven lanes of the same biological replicate**,
not six replicates. Technical replicates of one library share its biological variation, so treating
them as independent is pseudoreplication: dispersion is underestimated, and p-values come out far
too small. The analysis would look stronger and be worthless.

Inspecting the runs in accession order shows the structure:

```
wt  ERR458493..ERR458499  (7 runs)     one biological replicate
mu  ERR458500..ERR458835  (336 runs)   48 replicates x 7 lanes
wt  ERR458878..ERR459206  (329 runs)   the rest of the wild type
```

Lanes of one replicate sit together, so **every seventh run is a different biological replicate**.
That is what the selection does.

This grouping is inferred from the accession layout rather than read from a metadata field, so it is
checked after the fact: technical replicates correlate at roughly 0.99, biological replicates
noticeably less. The correlations reported in `docs/benchmarks.md` are consistent with six genuine
biological replicates.

## Samples used

Six per condition, one lane each, 1.1–2.7 million reads per sample.

| Condition | Runs |
|---|---|
| WT | ERR458493, ERR458878, ERR458885, ERR458892, ERR458899, ERR458906 |
| snf2 | ERR458500, ERR458507, ERR458514, ERR458521, ERR458528, ERR458535 |

Lanes are **not** merged. Merging all seven would give roughly 7–10 million reads per sample and a
1 GB download would become 7 GB; one lane is enough for yeast, which has about 6,000 genes. Adding
run merging to the pipeline is a sensible later addition, and would be needed for a dataset where
depth per lane was marginal.

## Fetching the reads

Reads are not committed: about 1 GB total, and they belong outside a code repository.

```bash
# 1. ask ENA what is in the study
curl -fsSL "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB5348\
&result=read_run&format=tsv&limit=0\
&fields=run_accession,sample_alias,fastq_ftp,fastq_md5,fastq_bytes,read_count" \
  -o meta.tsv

# 2. take every seventh run per condition, six of each (see above)

# 3. download, then verify against the MD5 ENA publishes
curl -fsSL -C - -o WT_rep1.fastq.gz \
  "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR458/ERR458493/ERR458493.fastq.gz"
md5sum WT_rep1.fastq.gz   # compare with fastq_md5 in meta.tsv
```

Files go in `~/data/yeast/reads/`, named as in `assets/samplesheet_yeast.csv`.

## Running it

```bash
nextflow run . -profile test_full,docker -resume
```

Note that `conf/test_full.config` sets `salmon_kmer = 23`. The default of 31 is longer than is
sensible for 50 bp reads.

## Citation

> Gierliński M, Cole C, Schofield P, et al. Statistical models for RNA-seq data derived from a
> two-condition 48-replicate experiment. *Bioinformatics* 2015;31(22):3625–3630.

> Schurch NJ, Schofield P, Gierliński M, et al. How many biological replicates are needed in an
> RNA-seq experiment and which differential expression tool should you use? *RNA* 2016;22(6):839–851.
