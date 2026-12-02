#!/usr/bin/env Rscript

# Differential expression with DESeq2.
#
# Reads the tximport object rather than the count matrix, because tximport also
# carries the average transcript length per gene and sample. DESeq2 uses that as
# an offset, which corrects for the case where a gene's apparent count changes
# only because a shorter isoform became dominant.
#
# Log fold changes are shrunk with apeglm. Unshrunk estimates for lowly expressed
# genes are wildly variable, so ranking by raw fold change puts noise at the top.
# Shrinkage pulls poorly supported estimates toward zero and leaves well
# supported ones alone, which makes the ranking usable.

suppressPackageStartupMessages({
    library(DESeq2)
    library(apeglm)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
    stop("usage: deseq2.R <txi.rds> <coldata.csv> <treatment> <reference> [covariates]")
}

txi_file   <- args[1]
coldata_f  <- args[2]
treatment  <- args[3]
reference  <- args[4]
covariates <- if (length(args) >= 5 && nzchar(args[5])) {
    trimws(strsplit(args[5], ",")[[1]])
} else {
    character(0)
}

helpers <- file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])),
                     "lib", "de_helpers.R")
if (!file.exists(helpers)) helpers <- "lib/de_helpers.R"
source(helpers)

txi     <- readRDS(txi_file)
coldata <- read.csv(coldata_f, stringsAsFactors = FALSE)
rownames(coldata) <- coldata$sample

# Columns of the count matrix must line up with rows of the sample table.
if (!identical(colnames(txi$counts), rownames(coldata))) {
    coldata <- coldata[colnames(txi$counts), , drop = FALSE]
    if (any(is.na(coldata$sample))) {
        stop("sample table does not cover every column of the count matrix")
    }
}

validate_contrast(coldata, c(treatment, reference))
print(check_replication(coldata))

design_info <- build_design_formula(coldata, "condition", covariates)
if (length(design_info$dropped) > 0) {
    for (r in design_info$reasons) message("note: dropped covariate - ", r)
}
message("design: ", paste(deparse(design_info$formula), collapse = ""))

# The reference level must be set explicitly, or R orders factor levels
# alphabetically and the comparison silently runs the other way round.
coldata$condition <- factor(coldata$condition)
coldata$condition <- relevel(coldata$condition, ref = reference)
for (cv in design_info$kept) coldata[[cv]] <- factor(coldata[[cv]])

dds <- DESeqDataSetFromTximport(txi, colData = coldata, design = design_info$formula)

# Drop genes with almost no information. This is not the significance filter;
# it removes rows that would only add to the multiple-testing burden.
keep <- rowSums(counts(dds) >= 10) >= max(2, min(table(coldata$condition)))
message(sprintf("genes: %d total, %d kept after pre-filtering", nrow(dds), sum(keep)))
dds <- dds[keep, ]

dds <- DESeq(dds)

coef_name <- paste0("condition_", treatment, "_vs_", reference)
if (!coef_name %in% resultsNames(dds)) {
    stop("expected coefficient '", coef_name, "' not found. Available: ",
         paste(resultsNames(dds), collapse = ", "))
}

res_raw <- results(dds, name = coef_name, alpha = 0.05)
res     <- lfcShrink(dds, coef = coef_name, type = "apeglm", res = res_raw)

out <- as.data.frame(res)
out$gene_id <- rownames(out)
out <- out[order(out$padj, -abs(out$log2FoldChange)), ]
out <- out[, c("gene_id", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")]
write.table(out, "de_results.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

norm <- counts(dds, normalized = TRUE)
write.table(data.frame(gene_id = rownames(norm), norm, check.names = FALSE),
            "normalised_counts.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# Variance-stabilised values for PCA and clustering. blind = FALSE lets the
# transformation use the design, which is right once the design is known.
vsd <- tryCatch(vst(dds, blind = FALSE),
                error = function(e) {
                    message("note: vst failed (too few genes), falling back to rlog-like shift")
                    normTransform(dds)
                })
write.table(data.frame(gene_id = rownames(assay(vsd)), assay(vsd), check.names = FALSE),
            "vst_counts.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

saveRDS(dds, "dds.rds")
saveRDS(vsd, "vsd.rds")

sig <- sum(!is.na(out$padj) & out$padj < 0.05)
up   <- sum(!is.na(out$padj) & out$padj < 0.05 & out$log2FoldChange > 0)
down <- sum(!is.na(out$padj) & out$padj < 0.05 & out$log2FoldChange < 0)

summary_df <- data.frame(
    Metric = c("Comparison", "Design", "Genes tested",
               "Significant (padj<0.05)", "Up in treatment", "Down in treatment"),
    Value  = c(paste(treatment, "vs", reference),
               paste(deparse(design_info$formula), collapse = ""),
               nrow(out), sig, up, down)
)
write.table(summary_df, "de_summary_mqc.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(summary_df, row.names = FALSE)

writeLines(c(
    sprintf('"%s":', Sys.getenv("NXF_PROCESS", unset = "DESEQ2")),
    sprintf("    r-base: %s", paste0(R.version$major, ".", R.version$minor)),
    sprintf("    deseq2: %s", as.character(packageVersion("DESeq2"))),
    sprintf("    apeglm: %s", as.character(packageVersion("apeglm")))
), "versions.yml")
