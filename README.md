# rna-sequencenf

[![ci](https://github.com/Manjusha166/rna-sequencenf/actions/workflows/ci.yml/badge.svg)](https://github.com/Manjusha166/rna-sequencenf/actions/workflows/ci.yml)
[![tests](https://github.com/Manjusha166/rna-sequencenf/actions/workflows/tests.yml/badge.svg)](https://github.com/Manjusha166/rna-sequencenf/actions/workflows/tests.yml)
[![lint](https://github.com/Manjusha166/rna-sequencenf/actions/workflows/lint.yml/badge.svg)](https://github.com/Manjusha166/rna-sequencenf/actions/workflows/lint.yml)
[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A524.04.0-23aa62)](https://www.nextflow.io/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed)](https://www.docker.com/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

A reproducible, containerised **Nextflow DSL2** pipeline taking bulk RNA-seq from raw reads through
quality control, trimming and quantification to differential expression, functional enrichment and
an HTML report.

## Result

Validated on a published 48-replicate yeast dataset ([ENA PRJEB5348](https://www.ebi.ac.uk/ena/browser/view/PRJEB5348)),
using six biological replicates per condition: wild type versus a `snf2` knockout.

**The pipeline recovered the experiment's own design without being told it.** `SNF2` — the deleted
gene — came back at **log2 fold change −10.37** (padj 1.2 × 10⁻³⁰), roughly a 1,300-fold reduction.

| | |
|---|---|
| Mapping rate | 77–85% |
| Genes detected | 92–95% of 6,575 |
| Significant genes (padj < 0.05) | 1,425 of 5,650 tested |
| Runtime | 44 minutes, 4 CPUs, 4.8 GB RAM |

| ![PCA](docs/images/pca.png) | ![Volcano](docs/images/volcano.png) |
|---|---|

Five of the seven strongest changes are phosphate-responsive genes (`PHO84`, `PHO3`, `SPL2`, `VTC3`,
`VTC4`), all reduced — SWI/SNF is required to activate the PHO regulon. Enrichment is dominated by
ribosome biogenesis, down in the mutant, consistent with its slow growth.

One mutant sample sits apart on the PCA. It was kept, not dropped: refitting without it gives *more*
significant genes (1,984), 96% overlapping, so including it is the conservative choice.

Full numbers — the replicate check, the outlier analysis and measured resource use — are in
[docs/benchmarks.md](docs/benchmarks.md).

## Quickstart

The differential expression and reporting steps run in an image built from this repository, because
no published BioContainer carries DESeq2, apeglm, clusterProfiler, rmarkdown and testthat together.
Build it once — this takes several minutes, and only needs repeating when
`containers/rnaseq-de/environment.yml` changes:

```bash
make image        # docker build -t rnaseq-de:0.1.0 containers/rnaseq-de
```

Then run the pipeline. Every other image is pulled automatically from quay.io:

```bash
nextflow run . -profile test,docker
```

Runs the whole pipeline on the bundled test data — no downloads, no external reference — and writes
a self-contained HTML report to `results_test/report/de_report.html`. Takes a few minutes.

Skipping `make image` lets the run get as far as `TXIMPORT` and then fail at `DESEQ2` with
`Unable to find image 'rnaseq-de:0.1.0' locally`.

To check the wiring without building or pulling anything, run the stub pass instead — it executes
every process's stub block on the host in seconds:

```bash
make stub         # nextflow run . -profile test -stub-run
```

To reproduce the yeast result above, fetch the reads as described in
[docs/dataset.md](docs/dataset.md), then:

```bash
nextflow run . -profile test_full,docker
```

## Steps

| Step | Tool |
|---|---|
| Read quality control | FastQC |
| Adapter and quality trimming | fastp |
| Quality control after trimming | FastQC |
| Quantification | Salmon (selective alignment, decoy-aware) |
| Transcript to gene aggregation | tximport |
| Differential expression | DESeq2 with apeglm shrinkage |
| Functional enrichment | clusterProfiler (GO over-representation and GSEA) |
| Aggregated QC | MultiQC |
| Report | Self-contained HTML: PCA, MA, volcano, heatmaps, searchable results |

## Output

```
results/
├── fastqc/{raw,trimmed}/   per-sample quality reports
├── fastp/                  trimming statistics
├── salmon/<sample>/        transcript quantification
├── counts/                 gene-level counts, TPM and lengths
├── deseq2/                 results table, normalised and VST counts, dds.rds
├── enrichment/             GO over-representation and GSEA tables
├── report/de_report.html   the report
├── multiqc/                aggregated QC across all tools and samples
└── pipeline_info/          execution report, timeline, trace, DAG, software versions
```

## What this repository demonstrates

| Skill | Where to look |
|---|---|
| Nextflow DSL2 | [`modules/local/`](modules/local/), [`subworkflows/local/`](subworkflows/local/), [`main.nf`](main.nf) |
| Containerisation | [`conf/containers.config`](conf/containers.config), and an image built here in [`containers/rnaseq-de/`](containers/rnaseq-de/) |
| Testing | [`tests/`](tests/) — 20 pytest, 26 testthat, 8 nf-test including four negative cases |
| Continuous integration | [`.github/workflows/`](.github/workflows/) |
| Statistical judgement | [`bin/lib/de_helpers.R`](bin/lib/de_helpers.R) — the design adapts to the metadata available |
| Resource engineering | [`conf/base.config`](conf/base.config), [`conf/laptop.config`](conf/laptop.config), measured in [`docs/benchmarks.md`](docs/benchmarks.md) |
| Honest reporting | [`docs/development_log.md`](docs/development_log.md) — what broke and how it was fixed |

## Design notes

- **Organism-agnostic.** Validated on *Saccharomyces cerevisiae*; references are parameters, so the
  same pipeline runs on human given a larger machine.
- **Salmon rather than STAR** for the default route: a decoy-aware human index needs roughly 5 GB to
  quantify against, where STAR would need around 32 GB. That keeps the scale-out story honest.
- **Resource-capped by design.** Developed on WSL2 with 4 CPUs and 4.8 GB RAM, with those ceilings
  enforced in configuration rather than assumed.

## Repository layout

```
assets/      test data, samplesheets, report template
bin/         helper scripts placed on PATH inside tasks
conf/        resource, container and profile configuration
docs/        usage, design, dataset provenance, benchmarks
learning/    early Nextflow practice scripts, kept for reference
modules/     DSL2 process modules
subworkflows/
tests/       nf-test, pytest and testthat suites
workflows/   top-level workflow composition
```

## Testing

```bash
make stub      # structural check, no containers, seconds
make test      # full pipeline on the bundled test data
make pytest    # unit tests for the GTF parser
make testthat  # unit tests for the design logic
make nf-test   # module, validation and pipeline tests
make lint      # the checks CI runs
```

The negative tests matter most: a pipeline that accepts a malformed samplesheet does not crash, it
produces a result that is quietly wrong.

## Reproducibility

- Every container pinned to an exact version; the R environment is built from a single lockfile
- `software_versions.yml` emitted on every run, recording what actually executed
- Execution report, timeline, trace and DAG written to `pipeline_info/` each time
- `-resume` reuses completed work, including the reference index
- Test data committed with documented provenance, so the test run needs no network

## Limitations

- Multiple sequencing runs per sample are not merged; one lane per sample is used
- The server, HPC and cloud profiles are written from published requirements and have **not** been
  run here. They are configuration, not claims.
- The conda profile exists for sites without a container runtime and is not covered by CI
- Validated on yeast. Human data needs a larger machine — see [docs/scaling](docs/benchmarks.md#scaling)

## Documentation

| | |
|---|---|
| [docs/design.md](docs/design.md) | Architecture: the meta map, module aliasing, where things live |
| [docs/dataset.md](docs/dataset.md) | The dataset, why it was chosen, and how runs were selected |
| [docs/benchmarks.md](docs/benchmarks.md) | Measured results and resource use |
| [docs/development_log.md](docs/development_log.md) | Problems hit during development and their fixes |
| [docs/troubleshooting_wsl.md](docs/troubleshooting_wsl.md) | Running on Windows via WSL2 |

## Citation

If you use this pipeline, see [CITATION.cff](CITATION.cff). The validation dataset is from
Gierliński et al. 2015 (*Bioinformatics*) and Schurch et al. 2016 (*RNA*).

## Licence

MIT — see [LICENSE](LICENSE).
