# Benchmarks and results

Measured on the real dataset: 12 samples, *S. cerevisiae* WT versus `snf2Δ`
(ENA PRJEB5348), run on WSL2 Ubuntu with **4 CPUs and 4.8 GB of RAM**.

```
nextflow run . -profile test_full,docker
```

**56 tasks, 43 minutes 49 seconds, 1.4 CPU hours.**

## Did it work?

### The positive control

`SNF2` is the gene that was deleted. If the pipeline is right, it must come back as strongly reduced
in the mutant — and it does:

| Gene | Symbol | log2 fold change | padj |
|---|---|---|---|
| YOR290C | SNF2 | **−10.37** | 1.2 × 10⁻³⁰ |

About a 1,300-fold reduction. Nothing in the pipeline was told which gene was knocked out; it
recovered the experiment's own design from the data. An exit code of zero says the code ran. This
says the answer is correct.

### Quality

| Measure | Result | Expected |
|---|---|---|
| Mapping rate | 77–85% | 70–90% for real RNA-seq |
| Genes detected | 92–95% of 6,575 | 80–90%+ |
| Reads per sample | 1.1–2.7 M | — |

For comparison, the bundled development data reached 31–37% mapping with 3–8% of genes detected.
That gap is why no biological claim was made from it.

### Replicates are biological, not technical

The run selection assumed that lanes of one biological replicate sit together in accession order, so
every seventh run is a different replicate (see [dataset.md](dataset.md)). That inference is checked
here rather than taken on trust.

| Comparison | n | mean r | max r |
|---|---|---|---|
| Within condition | 30 | 0.941 | 0.986 |
| Between conditions | 36 | 0.895 | 0.945 |

Two things follow. The highest correlation is **0.986**, below the ~0.99 that technical replicates
of one library show — so these are genuinely separate libraries, and the selection was right. And
samples resemble their own condition more than the other, which is the structure a real experiment
should have.

Had the selection been wrong, within-condition correlations would have sat at 0.99+, dispersion
would have been underestimated, and the p-values below would have been far too small.

## Differential expression

| | |
|---|---|
| Genes tested after filtering | 5,650 |
| Significant at padj < 0.05 | **1,425** |
| Up in `snf2Δ` | 635 |
| Down in `snf2Δ` | 790 |

A quarter of the transcriptome changes, which is what deleting the ATPase subunit of a chromatin
remodelling complex should do.

### The strongest changes are coherent

| Gene | Symbol | log2FC | What it is |
|---|---|---|---|
| YML123C | PHO84 | −4.71 | High-affinity phosphate transporter |
| YGR234W | YHB1 | −4.35 | Flavohaemoglobin, nitrosative stress |
| YPL019C | VTC3 | −2.59 | Polyphosphate synthesis |
| YBR092C | PHO3 | −2.85 | Acid phosphatase |
| YHR136C | SPL2 | −4.35 | Phosphate signalling |
| YJL012C | VTC4 | −1.37 | Polyphosphate synthesis |
| YER081W | SER3 | **+3.13** | Serine biosynthesis |

Five of the seven strongest changes — PHO84, PHO3, SPL2, VTC3, VTC4 — are phosphate-responsive
genes, all down. SWI/SNF is required to activate the PHO regulon, so losing it should collapse that
response. `SER3` going **up** is the counterpart: its repression depends on SWI/SNF-associated
machinery, so removing SNF2 derepresses it.

The pipeline was given no prior information about phosphate metabolism. That the strongest signals
form a known regulon is the second independent check that the result is real.

### Enrichment

105 over-represented GO terms and 254 enriched gene sets. The top terms are ribosome biogenesis,
rRNA processing and nucleolus, all with **negative** enrichment scores — down in the mutant.
`snf2Δ` cells grow slowly, and ribosome biogenesis is tightly coupled to growth rate, so this is the
expected signature rather than a surprise.

### One sample sits apart, and it was checked rather than dropped

![PCA](images/pca.png)

PC1 carries 60.6% of the variance and separates the conditions cleanly. But `snf2_rep6` sits well
away from the other five mutants.

Three things were checked before deciding what to do with it:

- **Is it a bad file?** No. It is the one download that had to be re-fetched, so its MD5 was verified
  twice against ENA's published checksum.
- **Is it shallow?** No. Its library is 1.27 M assigned counts, mid-range for the twelve.
- **Is it driving the result?** No — the opposite.

Refitting without it:

| | All 12 samples | Without `snf2_rep6` |
|---|---|---|
| Significant genes | 1,425 | **1,984** |
| Overlap | — | 1,370 (96.1%) |
| Correlation of log2 fold changes | — | 0.964 |
| SNF2 | −10.37, padj 1.2 × 10⁻³⁰ | −10.05, padj 2.6 × 10⁻²⁵ |

Removing it *increases* the number of significant genes, because it inflates within-group variance
and so makes the test more conservative. The gene lists agree to 96%, and the fold changes correlate
at 0.96.

**It was kept.** Dropping a sample because it is inconvenient is how analyses become unreproducible;
there is no technical reason to exclude this one, and keeping it is the more cautious choice. The
headline figure of 1,425 significant genes is therefore an underestimate, not a flattering one.

## Resources

| Process | Peak memory | Time | Note |
|---|---|---|---|
| SALMON_INDEX | 205 MB | 23 s | Decoy-aware, whole yeast genome |
| SALMON_QUANT (per sample) | ~330 MB | 2–20 s | |
| FASTQC (per sample) | 140–580 MB | 11 s – 6 m | Highly variable under contention |
| FASTP (per sample) | 1.3–1.5 GB | 8 s – 3 m | |
| TXIMPORT | ~800 MB | ~1 m | |
| DESEQ2 | 755 MB | 1 m 17 s | |
| **ENRICHMENT** | **6 GB** | 4 m 38 s | Exceeded the machine; see below |
| DE_REPORT | 790 MB | 39 s | |

### The one thing that needed fixing

`ENRICHMENT` peaked at **6 GB on a machine with 4.8 GB**, and its `process_medium` label had asked
for 3 GB.

It did not fail, which is the uncomfortable part. `process.resourceLimits` caps what a task may
*request*; nothing stops it using more. Linux fell back on swap, and the step took nearly five
minutes instead of seconds.

Fixed by adding a `process_high_memory` label asking for the measured 6 GB. On this laptop the
request is still clamped and the step still swaps, but the requirement is now stated rather than
hidden, and on a machine with enough memory it simply runs.

The lesson generalises: a resource request that is too low does not announce itself. It shows up as
a step that is mysteriously slow.

## Scaling

| Target | Profile | Peak single-task memory | Expected time |
|---|---|---|---|
| Yeast, 12 samples — **measured** | `test_full,docker` | 6 GB (enrichment); 1.5 GB otherwise | 44 min on 4 CPUs |
| Test data — **measured** | `test,docker` | < 1 GB | ~7 min on 4 CPUs |
| Human, 12 samples, Salmon — **projected** | `docker,server` | ~18–20 GB to build the index, ~5 GB per quant | 4–6 h on 16 CPUs |

Nothing in `main.nf`, the modules or the subworkflows changes between those rows. Only the reference
parameters, `--orgdb` and the resource profile differ. The human figures are projections from
published requirements, not measurements, and are labelled as such.
