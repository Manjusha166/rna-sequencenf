#!/usr/bin/env Rscript

# Render the differential expression report.
#
# A thin wrapper so the Rmd stays free of file-location logic and can be knitted
# by hand during development. Paths are made absolute because rmarkdown renders
# in a temporary directory.

suppressPackageStartupMessages(library(rmarkdown))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 7) {
    stop("usage: render_report.R <report.Rmd> <dds.rds> <vsd.rds> <de_results.tsv> ",
         "<coldata.csv> <treatment> <reference> [ora.tsv] [gsea.tsv] [versions.yml]")
}

abs_or_empty <- function(p) if (nzchar(p) && file.exists(p)) normalizePath(p) else ""

rmd <- normalizePath(args[1])
p <- list(
    dds        = normalizePath(args[2]),
    vsd        = normalizePath(args[3]),
    de         = normalizePath(args[4]),
    coldata    = normalizePath(args[5]),
    treatment  = args[6],
    reference  = args[7],
    ora        = abs_or_empty(if (length(args) >= 8)  args[8]  else ""),
    gsea       = abs_or_empty(if (length(args) >= 9)  args[9]  else ""),
    versions   = abs_or_empty(if (length(args) >= 10) args[10] else "")
)

# output_file alone is interpreted relative to the input file's directory, and
# the staged Rmd is a symlink into the project, so rendering would write the
# report back into assets/ instead of the task directory. output_dir pins it.
out_dir <- getwd()

render(input       = rmd,
       output_file = "de_report.html",
       output_dir  = out_dir,
       intermediates_dir = out_dir,
       knit_root_dir     = out_dir,
       params      = p,
       envir       = new.env(),
       quiet       = FALSE)

message("wrote de_report.html")
