# Development samplesheet

`samplesheet_dev.csv` points at subsampled reads from **GSE110004**, a *Saccharomyces cerevisiae*
RAP1 study, distributed by the nf-core project as test data. Each file holds 50,000 read pairs, so
the whole set is about 17 MB and a full run takes a couple of minutes.

The reads themselves are **not** committed. Fetch them into `~/data/testreads/` with the commands in
[../docs/dataset.md](../docs/dataset.md).

## Columns

| Column | Required | Meaning |
|---|---|---|
| `sample` | yes | Unique sample identifier; becomes `meta.id` |
| `condition` | yes | Experimental group, used later as the DESeq2 design variable |
| `replicate` | no | Replicate number within a condition |
| `fastq_1` | yes | Path or URL to read 1 |
| `fastq_2` | no | Path or URL to read 2; leave empty for single-end data |

Whether a sample is paired-end is inferred from `fastq_2` rather than declared, so a single
samplesheet can mix both library types.

## Known limitations of this development set

- **Unbalanced design**: two WT samples against one treated sample. Enough to exercise the code, not
  enough for a real differential expression test. The statistically sound run uses the yeast dataset
  described in `docs/dataset.md`.
- **A fourth file exists that is not listed.** `SRR6357071` is a *second sequencing run of the same
  biological sample as `SRR6357070`* (both are `WT_REP1` in the upstream nf-core samplesheet).
  Merging multiple runs per sample is handled in a later session; until then it is left out rather
  than silently treated as an independent sample, which would inflate the apparent replicate count.
