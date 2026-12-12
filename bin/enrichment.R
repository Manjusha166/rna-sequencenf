#!/usr/bin/env Rscript

# Functional enrichment with clusterProfiler.
#
# Two complementary views:
#
#   Over-representation (ORA) asks whether the significant gene list contains
#   more members of a category than chance would give. It needs a cutoff, and it
#   throws away everything below it.
#
#   GSEA uses the whole ranked list, so a category where many genes shift
#   slightly in the same direction is detected even when no single gene passes
#   the cutoff. That situation is common and is exactly what ORA misses.
#
# The background for ORA is the set of genes that were actually tested, not every
# gene in the genome. Using the genome inflates significance, because genes that
# were never expressed in this tissue could never have appeared in the list.
#
# Empty results are written rather than treated as an error: a run with nothing
# significant is a legitimate outcome, and the report should say so.

suppressPackageStartupMessages({
    library(clusterProfiler)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: enrichment.R <de_results.tsv> <orgdb> [keytype] [padj_cutoff]")

de_file  <- args[1]
orgdb    <- args[2]
keytype  <- if (length(args) >= 3 && nzchar(args[3])) args[3] else "ORF"
cutoff   <- if (length(args) >= 4 && nzchar(args[4])) as.numeric(args[4]) else 0.05

suppressPackageStartupMessages(library(orgdb, character.only = TRUE))
org <- get(orgdb)

de <- read.delim(de_file, stringsAsFactors = FALSE)
de <- de[!is.na(de$padj), ]
message(sprintf("%d genes with an adjusted p-value", nrow(de)))

universe <- de$gene_id
sig      <- de$gene_id[de$padj < cutoff]
message(sprintf("%d significant at padj < %s", length(sig), cutoff))

empty_table <- function(path, note) {
    write.table(data.frame(Note = note), path,
                sep = "\t", quote = FALSE, row.names = FALSE)
}

# --- over-representation -----------------------------------------------------

if (length(sig) >= 5) {
    ora <- enrichGO(gene          = sig,
                    universe      = universe,
                    OrgDb         = org,
                    keyType       = keytype,
                    ont           = "ALL",
                    pAdjustMethod = "BH",
                    pvalueCutoff  = 0.05,
                    qvalueCutoff  = 0.2,
                    readable      = FALSE)

    if (!is.null(ora) && nrow(as.data.frame(ora)) > 0) {
        write.table(as.data.frame(ora), "go_ora.tsv",
                    sep = "\t", quote = FALSE, row.names = FALSE)
        message(sprintf("ORA: %d enriched terms", nrow(as.data.frame(ora))))
    } else {
        empty_table("go_ora.tsv", "No GO term was over-represented among the significant genes.")
        message("ORA: no enriched terms")
    }
} else {
    empty_table("go_ora.tsv",
                sprintf("Only %d significant gene(s); too few for over-representation analysis.",
                        length(sig)))
    message("ORA: skipped, too few significant genes")
}

# --- GSEA --------------------------------------------------------------------

# Rank by the shrunk log fold change. Shrinkage matters here: unshrunk estimates
# put noisy low-count genes at the extremes of the ranking, which is precisely
# where GSEA draws its signal from.
ranks <- de$log2FoldChange
names(ranks) <- de$gene_id
ranks <- sort(ranks[is.finite(ranks)], decreasing = TRUE)

if (length(ranks) >= 20 && length(unique(round(ranks, 8))) > 5) {
    gsea <- tryCatch(
        gseGO(geneList     = ranks,
              OrgDb        = org,
              keyType      = keytype,
              ont          = "ALL",
              minGSSize    = 5,
              maxGSSize    = 500,
              pvalueCutoff = 0.05,
              verbose      = FALSE),
        error = function(e) { message("GSEA failed: ", conditionMessage(e)); NULL })

    if (!is.null(gsea) && nrow(as.data.frame(gsea)) > 0) {
        write.table(as.data.frame(gsea), "gsea.tsv",
                    sep = "\t", quote = FALSE, row.names = FALSE)
        message(sprintf("GSEA: %d enriched sets", nrow(as.data.frame(gsea))))
    } else {
        empty_table("gsea.tsv", "No gene set was significantly enriched.")
        message("GSEA: no enriched sets")
    }
} else {
    empty_table("gsea.tsv",
                sprintf("Only %d ranked genes with usable fold changes; too few for GSEA.",
                        length(ranks)))
    message("GSEA: skipped, ranking too short or degenerate")
}

writeLines(c(
    sprintf('"%s":', Sys.getenv("NXF_PROCESS", unset = "ENRICHMENT")),
    sprintf("    clusterprofiler: %s", as.character(packageVersion("clusterProfiler"))),
    sprintf("    %s: %s", orgdb, as.character(packageVersion(orgdb)))
), "versions.yml")
