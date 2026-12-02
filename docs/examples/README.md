# Example output

A few small tables from the yeast run described in [../benchmarks.md](../benchmarks.md), so the
results can be inspected without running anything.

| File | What it is |
|---|---|
| `de_results.tsv` | Full differential expression table, 5,650 genes |
| `de_summary_mqc.tsv` | Counts of significant genes, and the design used |
| `gene_summary_mqc.tsv` | Reads assigned and genes detected per sample |
| `coldata.csv` | The sample table, built from the pipeline's own metadata |
| `software_versions.yml` | Every tool version used in that run |

Large outputs are not committed. The FastQC reports, MultiQC report, `.rds` objects and the HTML
report are produced by running the pipeline; see the main [README](../../README.md).

Quick look at the top of the results:

```bash
head -5 docs/examples/de_results.tsv | column -t
grep YOR290C docs/examples/de_results.tsv   # SNF2, the deleted gene
```
