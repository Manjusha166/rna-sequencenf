# Changelog

Format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions follow
[Semantic Versioning](https://semver.org/).

## [1.0.0] — 2026-11-29

First release. The pipeline runs end to end and has been validated on real data.

### Pipeline
- Read quality control before and after trimming (FastQC)
- Adapter and quality trimming (fastp), handling single- and paired-end input
- Decoy-aware transcript quantification (Salmon), so reads from introns and intergenic regions are
  discarded rather than misassigned
- Transcript-to-gene aggregation (tximport) carrying per-gene average transcript lengths, which
  DESeq2 uses as an offset
- Differential expression (DESeq2) with apeglm shrinkage and a design that adapts to the metadata
  available
- GO over-representation and GSEA (clusterProfiler), using the tested genes as background
- Aggregated quality control (MultiQC)
- A self-contained HTML report: PCA, sample distances, MA, volcano, heatmap and a searchable results
  table

### Engineering
- DSL2 modules with resources, containers, publishing and tool flags held in configuration rather
  than in the modules
- Seven pinned container images, plus one built here for the R steps
- Profiles for a laptop, a test run, the full dataset and a larger server
- Samplesheet validation that rejects duplicate samples, missing columns and missing files
- Software versions recorded per process
- 20 pytest cases, 26 testthat assertions, 8 nf-test tests including four negative cases
- GitHub Actions for the pipeline, the test suites and linting

### Validation
- Yeast WT versus `snf2Δ` (ENA PRJEB5348), six biological replicates per condition
- `SNF2` recovered at log2 fold change −10.37 (padj 1.2 × 10⁻³⁰) without being told which gene was
  deleted
- 1,425 of 5,650 genes significant; 77–85% mapping; 92–95% of genes detected
- 44 minutes on 4 CPUs and 4.8 GB of RAM

### Known limitations
- Multiple sequencing runs per sample are not merged; one lane per sample is used
- The human and cluster profiles are written from published requirements and have not been run here
- The conda profile is provided for sites without a container runtime and is not tested in CI
