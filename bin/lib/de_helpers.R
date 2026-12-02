# Helpers for the differential expression step.
#
# Kept separate from deseq2.R so they can be unit tested without running a
# differential expression analysis. See tests/R/testthat/test-de_helpers.R.

#' Decide which covariates can actually be modelled.
#'
#' A design such as `~ batch + condition` is only valid when `batch` varies. If
#' every sample shares one batch, DESeq2 fails with a rank-deficient model
#' matrix; if batch and condition describe exactly the same split, the model is
#' confounded and neither effect can be estimated.
#'
#' Rather than ask the user to maintain a different formula per dataset, drop the
#' covariates that cannot be fitted and say so. The condition term is never
#' dropped: without it there is nothing to test.
#'
#' @param coldata data frame of sample metadata
#' @param condition name of the column holding the comparison of interest
#' @param covariates covariates to include if usable
#' @return list(formula, dropped, reasons)
build_design_formula <- function(coldata,
                                 condition  = "condition",
                                 covariates = c("batch")) {

  if (!condition %in% colnames(coldata)) {
    stop("coldata has no column '", condition, "'")
  }
  if (length(unique(coldata[[condition]])) < 2) {
    stop("'", condition, "' has fewer than two levels; nothing to compare")
  }

  kept <- character(0)
  dropped <- character(0)
  reasons <- character(0)

  for (cv in covariates) {
    if (!cv %in% colnames(coldata)) {
      dropped <- c(dropped, cv)
      reasons <- c(reasons, sprintf("'%s' is not a column in the sample table", cv))
      next
    }

    values <- as.character(coldata[[cv]])

    if (length(unique(values)) < 2) {
      dropped <- c(dropped, cv)
      reasons <- c(reasons, sprintf("'%s' has a single level, so it explains nothing", cv))
      next
    }

    if (length(unique(values)) == nrow(coldata)) {
      dropped <- c(dropped, cv)
      reasons <- c(reasons,
                   sprintf("'%s' is unique per sample, so it would absorb every effect", cv))
      next
    }

    # Confounded: knowing the covariate tells you the condition exactly. The two
    # effects cannot be separated by any amount of data.
    tab <- table(values, as.character(coldata[[condition]]))
    if (all(rowSums(tab > 0) == 1)) {
      dropped <- c(dropped, cv)
      reasons <- c(reasons,
                   sprintf("'%s' is confounded with '%s'; their effects cannot be separated",
                           cv, condition))
      next
    }

    kept <- c(kept, cv)
  }

  terms <- c(kept, condition)
  list(
    formula = stats::as.formula(paste("~", paste(terms, collapse = " + "))),
    kept    = kept,
    dropped = dropped,
    reasons = reasons
  )
}


#' Check a requested contrast against the data.
#'
#' Catches a misspelled or absent level here, with a message naming the levels
#' that do exist, rather than letting DESeq2 fail further in with a less obvious
#' error.
validate_contrast <- function(coldata, contrast, condition = "condition") {
  if (length(contrast) != 2) {
    stop("contrast must be two levels, treatment and reference")
  }
  levels_present <- unique(as.character(coldata[[condition]]))
  missing <- setdiff(contrast, levels_present)
  if (length(missing) > 0) {
    stop("level(s) not found in '", condition, "': ", paste(missing, collapse = ", "),
         ". Available: ", paste(sort(levels_present), collapse = ", "))
  }
  if (contrast[1] == contrast[2]) {
    stop("treatment and reference are the same level: ", contrast[1])
  }
  invisible(TRUE)
}


#' Count replicates per group, and warn when there are too few.
#'
#' DESeq2 runs happily on one sample per group and reports p-values, but the
#' dispersion estimate is then borrowed almost entirely from other genes and the
#' result should not be trusted. Saying so in the log is more useful than a
#' silent run.
check_replication <- function(coldata, condition = "condition") {
  counts <- table(as.character(coldata[[condition]]))
  low <- names(counts)[counts < 2]
  if (length(low) > 0) {
    warning("only one replicate for: ", paste(low, collapse = ", "),
            ". Dispersion cannot be estimated within these groups, so p-values ",
            "are unreliable.", call. = FALSE)
  }
  counts
}
