library(testthat)

source(file.path(Sys.getenv("BIN_DIR", unset = "../../../bin"), "lib", "de_helpers.R"))

# A balanced design: batch crosses condition, so both can be fitted.
balanced <- data.frame(
  sample    = paste0("S", 1:4),
  condition = c("WT", "WT", "KO", "KO"),
  batch     = c("b1", "b2", "b1", "b2"),
  stringsAsFactors = FALSE
)

context_formula <- function(x) paste(deparse(x$formula), collapse = "")


test_that("a usable covariate is kept in the design", {
  d <- build_design_formula(balanced)
  expect_equal(context_formula(d), "~batch + condition")
  expect_equal(d$kept, "batch")
  expect_length(d$dropped, 0)
})


test_that("a single-level covariate is dropped", {
  one_batch <- transform(balanced, batch = "b1")
  d <- build_design_formula(one_batch)
  expect_equal(context_formula(d), "~condition")
  expect_equal(d$dropped, "batch")
  expect_match(d$reasons, "single level")
})


test_that("a covariate confounded with condition is dropped", {
  # Every WT in b1 and every KO in b2: the two effects are indistinguishable.
  confounded <- transform(balanced, batch = c("b1", "b1", "b2", "b2"))
  d <- build_design_formula(confounded)
  expect_equal(context_formula(d), "~condition")
  expect_equal(d$dropped, "batch")
  expect_match(d$reasons, "confounded")
})


test_that("a covariate unique per sample is dropped", {
  unique_batch <- transform(balanced, batch = paste0("b", 1:4))
  d <- build_design_formula(unique_batch)
  expect_equal(context_formula(d), "~condition")
  expect_match(d$reasons, "unique per sample")
})


test_that("a covariate that is not a column is dropped, not an error", {
  d <- build_design_formula(balanced, covariates = c("batch", "sex"))
  expect_equal(context_formula(d), "~batch + condition")
  expect_equal(d$dropped, "sex")
  expect_match(d$reasons, "not a column")
})


test_that("several covariates are each judged on their own", {
  df <- cbind(balanced, sex = c("m", "f", "m", "f"), lane = "L1")
  d <- build_design_formula(df, covariates = c("batch", "sex", "lane"))
  expect_setequal(d$kept, c("batch", "sex"))
  expect_equal(d$dropped, "lane")
})


test_that("the condition term is always last, as DESeq2 expects", {
  # DESeq2 reports results for the final term by default.
  d <- build_design_formula(balanced)
  terms <- all.vars(d$formula)
  expect_equal(terms[length(terms)], "condition")
})


test_that("a missing condition column is an error", {
  expect_error(build_design_formula(balanced[, c("sample", "batch")]),
               "no column 'condition'")
})


test_that("a condition with one level is an error", {
  single <- transform(balanced, condition = "WT")
  expect_error(build_design_formula(single), "fewer than two levels")
})


test_that("validate_contrast accepts levels that exist", {
  expect_true(validate_contrast(balanced, c("KO", "WT")))
})


test_that("validate_contrast rejects an unknown level and lists the real ones", {
  expect_error(validate_contrast(balanced, c("Knockout", "WT")),
               "Knockout")
  expect_error(validate_contrast(balanced, c("Knockout", "WT")),
               "Available: KO, WT")
})


test_that("validate_contrast rejects a self-comparison", {
  expect_error(validate_contrast(balanced, c("WT", "WT")), "same level")
})


test_that("validate_contrast needs exactly two levels", {
  expect_error(validate_contrast(balanced, "WT"), "two levels")
})


test_that("check_replication warns when a group has one sample", {
  unreplicated <- data.frame(
    sample    = c("S1", "S2", "S3"),
    condition = c("WT", "WT", "KO"),
    stringsAsFactors = FALSE
  )
  expect_warning(check_replication(unreplicated), "only one replicate for: KO")
})


test_that("check_replication is quiet when every group is replicated", {
  expect_silent(check_replication(balanced))
})
