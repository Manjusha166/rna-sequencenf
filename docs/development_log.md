# Development log

What broke while building this pipeline, and what fixed it. Kept because the fixes are the
interesting part, and because the next person to hit these errors should not have to guess.

---

## Session 2 — Nextflow 26.10 rejects two older idioms

Both failures came from the stricter parser introduced in recent Nextflow versions. Plenty of
tutorials and older pipelines still use the rejected forms, so the error messages are worth
recording.

### `def` in `nextflow.config`

Timestamped report filenames were written as:

```groovy
def ts = new java.util.Date().format('yyyy-MM-dd_HH-mm-ss')
report { file = "${params.outdir}/pipeline_info/report_${ts}.html" }
```

```
Error nextflow.config:62:1: Variable declarations cannot be mixed with config statements
```

A configuration file is no longer an arbitrary Groovy script. Fixed by dropping the variable and
using fixed filenames with `overwrite = true`; run history lives in git and in `trace.txt` rather
than in filenames.

### `workflow.onComplete` as a top-level statement

```groovy
workflow.onComplete {
    log.info "Done"
}
```

```
Error main.nf:78:1: Statements cannot be mixed with script declarations
  -- move statements into a process, workflow, or function
```

A script may now contain only declarations: processes, workflows and functions. Completion handlers
belong in `nextflow.config`, where `workflow.onComplete` is a supported option.

### …and then `log` turned out to be null there

Moving the handler into the config produced:

```
Failed to invoke `workflow.onComplete` event handler
java.lang.NullPointerException: Cannot invoke method info() on null object
```

The pipeline itself had already succeeded — only the handler failed, which is easy to misread as a
pipeline failure. `log` is injected into scripts, not into configuration. Fixed by using `println`.

Related: `workflow.onStart` is *not* a valid config option at all. Setting it produces
`WARN: Unrecognized config option 'workflow.onStart'` on every run. The guard against `workDir`
landing on a Windows mount therefore lives inside the `workflow` block in `main.nf`.

---

## Session 10 — tests and continuous integration

### A test found a real bug in the pipeline

The single-end FASTP test failed on what looked like a trivial assertion:

```
assert process.out.reads[0][1].size() == 1
                                 |
                                 134
```

134 is the *length of the path string*. When only one file matches a `path("*.fastq.gz")` output,
Nextflow emits a single path rather than a list of one. The test was wrong — but so was the
pipeline. Both `FASTP` and `SALMON_QUANT` used `reads[0]` on their single-end branch, and indexing a
`Path` in Groovy walks its **directory components**, not a file list. `reads[0]` on
`/home/manjus/data/x.fastq.gz` yields `home`.

The single-end branch had never been exercised: the development and test data are both paired-end.
Both modules now use `reads` whole on that branch.

This is the argument for writing tests even when the code "obviously works". The bug was invisible
in every run performed so far and would have surfaced only when someone pointed the pipeline at
single-end data — a situation where the error message would have been thoroughly confusing.

### nf-test 0.9.2 is incompatible with Nextflow 26.10

Generated test harnesses call processes with the Groovy spread operator:

```
Error .nf-test-....nf:37:13: Unexpected input: '*'
│  37 |     TX2GENE(*input)
```

Nextflow 26.10's stricter parser rejects it. nf-test 0.9.5 generates compatible code. Version drift
between the workflow engine and its test framework is worth pinning in CI, which is why `ci.yml`
runs a matrix over two Nextflow versions.

### Scope of the suite

| Layer | Count | Covers |
|---|---|---|
| pytest | 20 | GTF parsing: quoting, spaces in values, comments, truncated rows, gzip detection, determinism |
| testthat | 26 | Design formula, covariate dropping, contrast validation, replication warning |
| nf-test modules | 3 | tx2gene output shape and ordering, fastp paired and single-end |
| nf-test negative | 4 | Duplicate sample, missing condition, missing read file, missing samplesheet |
| nf-test pipeline | 1 | End to end: file existence, matrix shape, counts non-negative, p-values in [0,1], counts and metadata agreeing, embedded plots, version capture |

The negative tests matter most. A pipeline that accepts a malformed samplesheet does not crash — it
produces a result that is quietly wrong.

---

## Session 9 — enrichment and the report

### The report rendered into the repository

`DE_REPORT` failed with `Missing output file(s) de_report.html`, yet the log said the render had
succeeded:

```
Output created: /mnt/d/Mine-persona/rnaseq-nf/assets/de_report.html
```

`rmarkdown::render()` interprets `output_file` relative to the **input file's** directory, not the
working directory. The staged `de_report.Rmd` is a symlink into `assets/`, so the report was written
back into the project source tree while Nextflow looked for it in the task directory. Passing
`output_dir`, `intermediates_dir` and `knit_root_dir` explicitly pins all three.

Two things worth noting: the task "failed" while actually having done its work, and it quietly
wrote into the repository. A build step that can modify its own source tree is worth catching early.

### Designing for an empty result

With no significant genes, the obvious implementations fail: `enrichGO` on an empty list, `gseGO` on
a 19-gene ranking, a volcano plot with nothing to label. Each of those would have stopped the report
being produced at all — and the report is the deliverable.

Instead every step checks whether it has enough input and writes an explanation when it does not:

```
go_ora.tsv  → "Only 0 significant gene(s); too few for over-representation analysis."
gsea.tsv    → "Only 19 ranked genes with usable fold changes; too few for GSEA."
report      → "No gene reached significance. With few replicates or shallow coverage
               this is the expected outcome rather than a failure..."
```

The report still renders in full: 1.9 MB, five plots, the complete results table. A reader learns
what was run and why there is nothing to show, which is more useful than a missing file.

### Background in over-representation analysis

ORA uses the genes that were actually tested as the background, not every gene in the genome. Using
the genome inflates significance, because genes never expressed in the sample could never have
appeared in the list and should not count as "available but not chosen".

---

## Session 8 — differential expression

### No existing container had what was needed

The stock `bioconductor-deseq2:1.42.0` image carries DESeq2 and ggplot2 but **not** apeglm,
tximport, pheatmap, rmarkdown, DT or testthat. Assembling those from four BioContainers would mean
roughly 7 GB of pulls and four independently built R environments.

`containers/rnaseq-de/` builds one image instead: 3.58 GB, every R package pinned in a single
`environment.yml`, with `procps-ng` included after the lesson from Session 7.

The build took **25 minutes**, almost all of it conda resolving around 400 R packages and then
extracting them. It is a one-time cost — the image is cached, and Session 9's enrichment and report
steps reuse it.

### `docker.registry` broke the locally built image

```
failed to resolve reference "quay.io/rnaseq-de:0.1.0": not found
```

`docker.registry = 'quay.io'` prefixes any image name that has no registry of its own. Every
BioContainer in `conf/containers.config` is already fully qualified, so the setting was doing
nothing useful and silently rewrote the local image into one that cannot exist. Removed.

### What the safeguards did on inadequate data

The test dataset has two WT samples and one treated sample. Every guard in `de_helpers.R` fired, and
the log says why:

```
only one replicate for: RAP1_IAA. Dispersion cannot be estimated within these groups,
so p-values are unreliable.
note: dropped covariate - 'batch' has a single level, so it explains nothing
design: ~condition
genes: 118 total, 19 kept after pre-filtering
note: vst failed (too few genes), falling back to rlog-like shift
```

The result: **0 significant genes**, with shrunk log fold changes of order 1e-6.

That is the correct answer, not a failure. With one replicate in a group and 19 genes surviving
filtering, nothing can be concluded, and apeglm shrinks every poorly supported estimate to
approximately zero. A pipeline that returned a confident gene list from this input would be the one
with the bug.

**These numbers are not biology.** They demonstrate that the statistics behave sensibly on
inadequate input. Real differential expression waits for the full dataset.

---

## Session 7 — gene-level counts

### `python:3.11-slim` is missing `ps`

The first `TX2GENE` run failed with exit status 1 and no useful output except:

```
Command 'ps' required by nextflow to collect task metrics cannot be found
```

Nextflow runs `ps` inside every task to record CPU and memory, and the official slim image omits
`procps`. `quay.io/biocontainers/python:3.10.4` includes it and is 237 MB, against 1.62 GB for the
full `python:3.11`. BioContainers images carry `procps` precisely because of this requirement, which
is a good reason to prefer them even for a plain Python step.

### tximport wanted a dependency it did not need

```
Error in readInfRepFish(x, type) :
  importing inferential replicates for Salmon or Sailfish requires package `jsonlite`.
  to skip this step, set dropInfReps=TRUE
```

tximport tries to read Salmon's inferential replicates by default. Salmon here is run without
`--numBootstraps`, so there are none, and the attempt only pulled in a dependency the container
lacks. Setting `dropInfReps = TRUE` is correct rather than a workaround: it matches what was actually
computed.

Worth revisiting if bootstraps are ever enabled — inferential replicates let DESeq2 account for
quantification uncertainty, which matters for lowly expressed genes.

### Result

| Sample | Counts | Genes detected | % of 118 |
|---|---|---|---|
| WT_REP1 | 2,171 | 70 | 59.3 |
| WT_REP2 | 2,191 | 71 | 60.2 |
| RAP1_IAA_30M_REP1 | 2,248 | 73 | 61.9 |

118 genes in the matrix against 126 transcripts in the annotation: the eight missing entries are
features present in the GTF but absent from the cDNA FASTA, so nothing was quantified against them.
Expected, and the reason the tx2gene map is built from the annotation rather than assumed to match
the index.

---

## Session 6 — MultiQC and the test profile

### Building the test data: a silent `seqkit` mismatch

Chromosome I was extracted with:

```bash
seqkit grep -n -p I genome.fa.gz
```

which produced a 20-byte file rather than 230 kb — and did so **without an error**. `-n` matches
against the full header line (`>I dna:chromosome chromosome:R64-1-1:I:1:230218:1`), so the pattern
`I` never matched. Without `-n`, `grep -p` matches the sequence ID, which is what was wanted.

The failure only surfaced two steps later as `The decoy file was empty`, because an empty genome
produced an empty decoy list. Worth remembering: check sequence counts immediately after any
filtering step rather than trusting it silently.

### A rename that collided with itself

`FASTQC` stages reads under the sample name so reports are not named after run accessions. On the
test data, where files are already called `WT_REP2_1.fastq.gz`, this tried to link a file to its own
name:

```
ln: WT_REP2_1.fastq.gz: File exists
```

Fixed by linking only when the staged name differs from the target.

### Closures and the strict parser

A helper defined as a local closure and called from inside a `.map { }` fails to resolve:

```
Error main.nf:64:21: `resolveRead` is not defined
```

Nextflow 26.10 does not make local closure variables visible inside another closure's scope. Making
it a script-level function instead works.

### Test data design

2,500 read pairs per sample, chosen because they **map** to chromosome I, quantified against the 118
transcripts on that chromosome. Mapping rate is 92–93%, against 31–37% on the unselected development
reads. Total committed size is 756 KB.

Selecting mapping reads matters: with an arbitrary subsample, most reads miss the single-chromosome
reference and the resulting count matrix is nearly empty, so downstream steps would be exercised with
degenerate input.

### Runtime overhead is the filesystem, not the tools

| | |
|---|---|
| Sum of task runtimes | 2 m 17 s |
| Wall clock | 7 m 0 s |

The difference is per-task container startup and publishing results across the 9p mount to the
Windows drive. The work directory is already on the Linux filesystem; it is the published copies and
the `.command.*` files that cross the bridge. On a native Linux CI runner this overhead largely
disappears, which is the environment the test profile is sized for.

---

## Session 5 — quantification

### Parameters cannot reference each other in `nextflow.config`

Reference URLs were written with the release number factored out:

```groovy
params {
    ensembl_release = 115
    gtf = "...release-${ensembl_release}/..."
}
```

```
Error nextflow.config:42:144: `ensembl_release` is not defined
```

The stricter parser evaluates each entry independently, so the release number is
now repeated in each URL with a comment explaining why.

### Mapping rate is low on the development data — and that is expected

Salmon reports **31–37% of reads mapped** across the three development samples. Real yeast RNA-seq
normally sits at 70–90%, so this is worth explaining rather than ignoring.

These files are nf-core test data: 50,000 read pairs subsampled from much larger libraries and
filtered by taxonomic assignment. Subsampling that way does not preserve the proportion of reads
that originate from mature transcripts, and the decoy-aware index correctly sends intronic and
intergenic reads to the decoy rather than forcing them onto a transcript. A low rate here is a
property of the test files, not a fault in the pipeline.

The number to judge the pipeline on is the one from the full dataset in a later session. Until then
the figure is recorded, not explained away.

### The quantification is biologically sensible

The most abundant transcripts in `WT_REP1` are a good sanity check:

| Transcript | Gene | What it is |
|---|---|---|
| YAL038W | CDC19 | Pyruvate kinase, central to glycolysis |
| YLL024C | SSA2 | Abundant Hsp70 chaperone |
| YAL003W | EFB1 | Translation elongation factor 1β |
| YAL005C | SSA1 | Hsp70 chaperone |

These are among the most highly expressed genes in growing yeast. Recovering them at the top,
without having told the pipeline anything about yeast biology, is evidence the quantification is
correct in a way that an exit code of zero is not.

Salmon inferred the library type as `IU` (inward-facing, unstranded) from the data rather than
being told.

### Measured resource use

| Process | Peak memory | Runtime |
|---|---|---|
| MAKE_GENTROME | 11.7 MB | 3 s |
| SALMON_INDEX | **204.8 MB** | 23 s |
| SALMON_QUANT (per sample) | ~321 MB | 2–4 s |
| FASTP (per sample) | 1.1 GB | 6–57 s |
| FASTQC (per sample) | 236–296 MB | 6 s–1 m 36 s |

The Salmon index was expected to need roughly 2.5 GB and needed 205 MB. The estimate came from
figures for larger genomes scaled down; yeast at 12.1 Mb is small enough that the decoy-aware index
is cheap. Worth noting because it means the index could be rebuilt comfortably inside a CI runner.

Whole run: 7 minutes 26 seconds including reference download, 216 MB of working files, 16 MB of
published results.

---

## Session 1 — Docker on WSL2

Covered in [troubleshooting_wsl.md](troubleshooting_wsl.md): the installer's Docker Desktop prompt,
the ~45 second daemon startup delay after a WSL boot, and keeping container output owned by the user
rather than root.

---

## First CI run — four faults that only a clean machine could show

The pipeline ran correctly on the development laptop for weeks. The first time GitHub Actions ran
it, 3 of 8 checks failed. Every fault was invisible locally, and three of the four came from the
same underlying cause: **this repository lives on `/mnt/d`, a 9p mount, which does not tell the
truth about file metadata.** Worth recording in full, because "works on my machine" had a specific
and findable mechanism here.

### 1. `bin/` scripts were committed non-executable

```
.command.sh: line 2: bin/make_tx2gene.py: Permission denied
Command exit status: 126
```

The modules invoke the helper scripts by bare name — `make_tx2gene.py ${gtf} --output tx2gene.tsv`
— relying on Nextflow prepending `bin/` to `PATH`. That requires the file to be executable. All six
were committed as mode `100644`.

Why it was never noticed: `ls -l` on `/mnt/d` reports `-rwxrwxrwx` for every file regardless of its
real mode, and `core.fileMode=false` was set locally (correctly — without it, git would report
spurious mode changes on every file). So the working tree looked executable, git had no reason to
record a change, and nothing failed until a fresh clone on a real Linux filesystem produced 644.

Fixed by setting the bit in the index directly, which works regardless of `core.fileMode`:

```bash
git update-index --add --chmod=+x bin/make_tx2gene.py bin/deseq2.R bin/enrichment.R \
                                  bin/render_report.R bin/tximport.R
```

`bin/lib/de_helpers.R` deliberately stays `100644`: it is `source()`d by the R scripts, never
executed, so an executable bit on it would be noise.

### 2. `.gitignore` silently swallowed the negative-test fixtures

```
# Input data is never committed
data/
```

A pattern with no leading slash matches at **every** depth, not just the repository root. So
`data/` also matched `tests/data/`, and the three malformed samplesheets the samplesheet-validation
tests depend on were never committed. Anchoring it to `/data/` fixed it.

### 3. Two negative tests passed for the wrong reason

This is the part worth remembering. Fault 2 should have been caught immediately by the tests that
read those fixtures — but two of the four asserted only:

```groovy
then {
    assert workflow.failed
}
```

A missing samplesheet also makes the run fail. So in CI, where the fixtures did not exist, these
tests passed while testing nothing at all. A test that cannot distinguish the condition under test
from its own setup being broken is not a test.

Both now assert on the name in the error message — the missing FASTQ for one, the missing
samplesheet for the other — which is the one thing that separates the real case from the accident.

### 4. The stub job needed a container it never built

`-stub-run` replaces each task's script with its `stub:` block, but it still runs that block
*inside the container* when a container engine is enabled. The stub job used `-profile test,docker`,
so it required the locally built `rnaseq-de:0.1.0` image that only the `pipeline` job builds, and
died at `DESEQ2`.

Dropping `docker` from that one command fixed it and made the job do its real job properly: the stub
blocks are plain shell, so they run on the host in seconds and check exactly what the job exists to
check — channel wiring and declared outputs — with no image build and no registry pulls.

### Two more found while verifying, not from the logs

- **A lint step that could not fail.** `ruff format` ran under `continue-on-error: true`, reporting a
  real formatting difference on every run behind a green tick. The files are now formatted, the step
  is a hard gate, and `ruff` is pinned — unpinned, the formatter changes under the repository and
  turns CI red on a commit that touched no Python.

- **A "compile check" that would have run the whole pipeline.** `lint.yml` contained
  `nextflow run . --help || nextflow inspect . -profile test,docker`. There is no `--help` handler in
  this pipeline, so that first command simply sets `params.help` and launches the pipeline with no
  container engine; the fallback then needed the un-built image. Replaced with `nextflow lint .`,
  which parses every script and config without executing anything and fails only on errors.

### The lesson, concretely

Three of these six faults were hidden by the development filesystem, and two more by checks that
were incapable of failing. Neither category can be found by running the pipeline again on the
machine where it already works. The verification that matters is a clone into the Linux filesystem:

```bash
git clone -b <branch> /mnt/d/Mine-persona/rnaseq-nf ~/clone-check/rna-sequencenf
cd ~/clone-check/rna-sequencenf && make stub && make test && make nf-test
```

Cloning to anywhere under `/mnt/` defeats the purpose — the mount hands out 0777 again and the
permission fault reappears as a pass.

---

## Measurements worth keeping

From `results/pipeline_info/trace.txt`, FastQC on 50,000 paired reads:

| | |
|---|---|
| Peak resident memory | 236–261 MB |
| Runtime per sample | ~24 s |
| CPU utilisation | ~53% of 2 allocated cores |

Useful for setting realistic resource labels later: FastQC is comfortably a `process_low` task.
