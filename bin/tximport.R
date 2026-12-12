#!/usr/bin/env Rscript

# Aggregate Salmon's transcript-level estimates to gene level.
#
# Salmon reports abundance per transcript. Differential expression is almost
# always asked at gene level, and summing transcript counts naively is wrong:
# transcripts of the same gene differ in effective length, so a shift in which
# isoform is expressed changes the gene's total even when its true output is
# unchanged. tximport handles this by carrying an average transcript length per
# gene and sample, which DESeq2 then uses as an offset.
#
# Sample order is taken from the coldata file and the quantification directories
# are looked up by name, so the columns of the count matrix cannot drift out of
# step with the sample metadata.

suppressPackageStartupMessages({
    library(tximport)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
    stop("usage: tximport.R <tx2gene.tsv> <coldata.csv> <quant_dir> [quant_dir ...]")
}

tx2gene_file <- args[1]
coldata_file <- args[2]
quant_dirs   <- args[-(1:2)]

tx2gene <- read.delim(tx2gene_file, stringsAsFactors = FALSE)
if (!all(c("transcript_id", "gene_id") %in% colnames(tx2gene))) {
    stop("tx2gene must have transcript_id and gene_id columns")
}
message(sprintf("tx2gene: %d transcripts, %d genes",
                nrow(tx2gene), length(unique(tx2gene$gene_id))))

coldata <- read.csv(coldata_file, stringsAsFactors = FALSE)
if (!"sample" %in% colnames(coldata)) stop("coldata must have a 'sample' column")

# Match directories to samples by name rather than by position.
dir_names <- basename(quant_dirs)
missing   <- setdiff(coldata$sample, dir_names)
if (length(missing) > 0) {
    stop("no quantification directory for: ", paste(missing, collapse = ", "))
}
files <- file.path(quant_dirs[match(coldata$sample, dir_names)], "quant.sf")
names(files) <- coldata$sample

absent <- files[!file.exists(files)]
if (length(absent) > 0) stop("missing quant.sf: ", paste(absent, collapse = ", "))

message(sprintf("importing %d samples", length(files)))

txi <- tximport(files,
                type                = "salmon",
                tx2gene             = tx2gene[, c("transcript_id", "gene_id")],
                countsFromAbundance = "no",
                ignoreTxVersion     = TRUE,
                # Salmon is run without --numBootstraps, so there are no
                # inferential replicates to import. Reading them would also pull
                # in a jsonlite dependency this container does not carry.
                dropInfReps         = TRUE)

write_matrix <- function(m, path) {
    out <- data.frame(gene_id = rownames(m), m, check.names = FALSE)
    write.table(out, path, sep = "\t", quote = FALSE, row.names = FALSE)
}

write_matrix(txi$counts,    "gene_counts.tsv")
write_matrix(txi$abundance, "gene_tpm.tsv")
write_matrix(txi$length,    "gene_lengths.tsv")
saveRDS(txi, "txi.rds")

# A short summary that MultiQC can display, and that makes an empty or degenerate
# matrix obvious in the report rather than three steps later.
detected <- colSums(txi$counts > 0)
summary_df <- data.frame(
    Sample          = colnames(txi$counts),
    Total_counts    = round(colSums(txi$counts)),
    Genes_detected  = detected,
    Percent_detected = round(100 * detected / nrow(txi$counts), 1)
)
write.table(summary_df, "gene_summary_mqc.tsv", sep = "\t",
            quote = FALSE, row.names = FALSE)

message(sprintf("genes: %d   samples: %d", nrow(txi$counts), ncol(txi$counts)))
print(summary_df, row.names = FALSE)

writeLines(c(
    sprintf('"%s":', Sys.getenv("NXF_PROCESS", unset = "TXIMPORT")),
    sprintf("    r-base: %s", paste0(R.version$major, ".", R.version$minor)),
    sprintf("    tximport: %s", as.character(packageVersion("tximport")))
), "versions.yml")
