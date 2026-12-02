# Design

How the pipeline is put together, and why.

## The meta map

Every per-sample item on a channel is a two-element tuple: `[ meta, files ]`. `meta` is a plain
Groovy map holding what is known about the sample.

```groovy
[ [ id: 'WT_REP1', condition: 'WT', replicate: '1', single_end: false ],
  [ /path/WT_REP1_1.fastq.gz, /path/WT_REP1_2.fastq.gz ] ]
```

The alternative — identifying samples by filename and re-reading the samplesheet wherever metadata
is needed — fails in two ways that matter. Sample order can drift between a count matrix and its
metadata table, which produces a differential expression result that is wrong rather than broken.
And a process has no way to know whether its input is single- or paired-end.

Carrying `meta` alongside the data removes both problems. `FASTP` reads `meta.single_end` and builds
the appropriate command; later, the DESeq2 design table is derived from the same `meta` objects that
drove quantification, so a mismatch is not possible.

## One module, two uses

FastQC runs twice: once on raw reads, once after trimming. Rather than two near-identical modules,
the one module is included twice under different names:

```groovy
include { FASTQC as FASTQC_RAW     } from './modules/local/fastqc/main.nf'
include { FASTQC as FASTQC_TRIMMED } from './modules/local/fastqc/main.nf'
```

Nextflow treats each alias as a distinct process, so `conf/modules.config` can give them different
output directories and filename prefixes. The module itself contains no knowledge of where it sits
in the pipeline.

## What lives where

A module declares *what it does*. Configuration declares *how it should behave here*.

| Concern | Location | Why |
|---|---|---|
| Tool command | `modules/local/<tool>/main.nf` | The one thing genuinely specific to the tool |
| Container image | `conf/containers.config` | Every version visible in one file |
| CPU, memory, retries | `conf/base.config` via labels | The same module runs on a laptop and a cluster unedited |
| Output location | `conf/modules.config` | Depends on position in the pipeline, not on the tool |
| Tool flags | `conf/modules.config` as `ext.args` | Tunable per dataset without touching code |
| Machine ceilings | `conf/laptop.config` | Swappable for a server profile |

A module that hardcodes its own `publishDir` cannot be reused elsewhere without editing, which
defeats the purpose of having modules at all.

## Resource limits

Two independent caps are set, and omitting either causes a different failure:

- `process.resourceLimits` clamps what a **single** task may request, so a task asking for more
  memory than the machine has is scaled down rather than failing outright.
- `executor.cpus` and `executor.memory` cap the **sum** across concurrent tasks. Without this the
  local executor starts four 2 GB tasks at once on a 4.8 GB machine and the out-of-memory killer
  takes the Nextflow process with them.

Memory escalates on retry (`memory = { 2.GB * task.attempt }`), clamped by the ceiling. A task killed
for memory is retried with more; a task that failed for a real reason is not retried at all, which is
what the `errorStrategy` exit-code list encodes.

## Stub blocks

Every module carries a `stub:` block that creates empty output files instead of running the tool.
`nextflow run . -stub-run` then checks that the whole pipeline is wired correctly — every channel
connects, every output is produced — in a few seconds and with no containers. It is the cheapest
possible structural test, and it runs in CI on every commit.

## Current flow

```
samplesheet.csv
  └─ parseSamplesheet ──► [meta, reads]
        ├──► FASTQC_RAW ─────────────────► html, zip
        └──► FASTP ──► trimmed reads ────► FASTQC_TRIMMED ──► html, zip
                   └─► json (for MultiQC)

  all processes ──► versions.yml ──► software_versions.yml
```

Quantification, differential expression and reporting attach to the trimmed-reads channel in later
sessions.
