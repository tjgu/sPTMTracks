test_that("the constructor builds an object from tables and a matrix", {
  obj <- sPTMtracksData(diffexp = list(comparison = toy_diffexp),
                        expression = toy_matrix,
                        sample_metadata = toy_sample_metadata,
                        feature_metadata = toy_feature_metadata)

  expect_s4_class(obj, "sPTMtracksData")
  expect_named(diffexp(obj), "comparison")
  expect_s4_class(expressionSE(obj), "SummarizedExperiment")
  expect_equal(dim(expressionSE(obj)), c(4L, 4L))
  expect_equal(colnames(SummarizedExperiment::rowData(expressionSE(obj))), c("protein", "gene", "ID"))
  expect_equal(colnames(SummarizedExperiment::colData(expressionSE(obj))), c("group", "sample"))
})

test_that("the constructor accepts a SummarizedExperiment and diffexp-only input", {
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(expression = toy_matrix))

  expect_equal(expressionSE(sPTMtracksData(expression = se)), se)

  obj <- sPTMtracksData(diffexp = list(a = toy_diffexp))
  expect_null(expressionSE(obj))
})

test_that("DataFrame tables are converted to data frames", {
  obj <- sPTMtracksData(diffexp = list(a = S4Vectors::DataFrame(toy_diffexp)))

  expect_true(is.data.frame(diffexp(obj, "a")))
})

test_that("the constructor rejects invalid input", {
  expect_error(sPTMtracksData(), "At least one of diffexp or expression")
  expect_error(sPTMtracksData(diffexp = toy_diffexp), "named list of data frames")
  expect_error(sPTMtracksData(diffexp = list(toy_diffexp)), "uniquely named")
  expect_error(sPTMtracksData(diffexp = list(a = toy_diffexp, a = toy_diffexp)), "uniquely named")
  expect_error(sPTMtracksData(diffexp = list(a = 1)), "must be data frames")

  expect_error(sPTMtracksData(expression = matrix(letters[1:4], 2)), "numeric matrix")
  expect_error(sPTMtracksData(expression = toy_matrix), "sample_metadata is required")
  expect_error(sPTMtracksData(expression = unname(toy_matrix), sample_metadata = toy_sample_metadata),
               "must have row names")
  expect_error(sPTMtracksData(expression = toy_matrix, sample_metadata = toy_sample_metadata[1:3, ]),
               "sample_metadata has no rows for 1 sample")
  expect_error(sPTMtracksData(expression = toy_matrix, sample_metadata = toy_sample_metadata,
                              feature_metadata = toy_feature_metadata[1:3, ]),
               "feature_metadata has no rows for 1 feature")
})

test_that("the constructor ignores metadata that does not apply with a warning", {
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(expression = toy_matrix))

  expect_warning(obj <- sPTMtracksData(expression = se, sample_metadata = toy_sample_metadata),
                 "Ignoring")
  expect_equal(expressionSE(obj), se)
})

test_that("diffexp() gets tables by name and position", {
  obj <- sPTMtracksData(diffexp = list(first = toy_diffexp, second = toy_diffexp[1:2, ]))

  expect_named(diffexp(obj), c("first", "second"))
  expect_equal(diffexp(obj, "second"), toy_diffexp[1:2, ])
  expect_equal(diffexp(obj, 1), toy_diffexp)
  expect_error(diffexp(obj, "missing"), "No diffexp table named missing")
  expect_error(diffexp(obj, 3), "contrast must be between 1 and 2")
  expect_error(diffexp(obj, c("first", "second")), "single table name or position")
})

test_that("diffexp<- replaces, adds and removes tables", {
  obj <- sPTMtracksData(diffexp = list(first = toy_diffexp))

  diffexp(obj, "second") <- toy_diffexp[1:2, ]
  expect_named(diffexp(obj), c("first", "second"))

  diffexp(obj, "second") <- toy_diffexp[1:3, ]
  expect_equal(nrow(diffexp(obj, "second")), 3)

  diffexp(obj, 1) <- toy_diffexp[1:1, ]
  expect_equal(nrow(diffexp(obj, "first")), 1)

  diffexp(obj, "second") <- NULL
  expect_named(diffexp(obj), "first")

  diffexp(obj) <- list(only = toy_diffexp)
  expect_named(diffexp(obj), "only")

  expect_error(diffexp(obj, "only") <- "x", "value must be a data frame")
  expect_error(diffexp(obj, 5) <- toy_diffexp, "contrast must be between")
  expect_error(diffexp(obj, "nope") <- NULL, "No diffexp table named nope to remove")
  expect_error(diffexp(obj) <- list(1), "uniquely named")
})

test_that("the last table cannot be removed when there is no expression data", {
  obj <- sPTMtracksData(diffexp = list(only = toy_diffexp))

  expect_error(diffexp(obj, "only") <- NULL, "At least one of diffexp or expression")
  expect_named(diffexp(obj), "only")
})

test_that("expressionSE<- replaces and removes the expression data", {
  obj <- sPTMtracksData(diffexp = list(a = toy_diffexp),
                        expression = toy_matrix,
                        sample_metadata = toy_sample_metadata)

  expect_s4_class(expressionSE(obj), "SummarizedExperiment")

  expressionSE(obj) <- NULL
  expect_null(expressionSE(obj))

  expect_error(expressionSE(obj) <- "not an experiment")
})

test_that("show() prints a summary", {
  obj <- standardizeData(sPTMtracksData(diffexp = list(comparison = toy_diffexp),
                                        expression = toy_matrix,
                                        sample_metadata = toy_sample_metadata,
                                        feature_metadata = toy_feature_metadata))

  expect_output(show(obj), "class: sPTMtracksData")
  expect_output(show(obj), "diffexp tables\\(1\\): comparison")
  expect_output(show(obj), "expression: 4 features x 4 samples")
  expect_output(show(obj), "plots available\\(7\\)")

  expect_output(show(sPTMtracksData(diffexp = list(a = toy_diffexp))), "expression: none")
})
