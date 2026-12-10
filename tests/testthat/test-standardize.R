test_that("standardizeData renames diffexp columns and numbers the rows", {
  raw <- data.frame(FDR = c(0.01, 0.30, 0.04, 0.90),
                    Log2FC = c(2, 0.5, -1.5, 0.1),
                    prot = c("P1", "P1", "P2", "P2"),
                    symbol = c("A", "A", "B", "B"),
                    site = c(10, 10, 20, 30),
                    glycan = c("HexNAc(2)Hex(1)", "HexNAc(2)Hex(2)", "HexNAc(3)Hex(3)", "HexNAc(1)"))

  obj <- sPTMtracksData(diffexp = list(comparison = raw))
  obj <- standardizeData(obj, pval_col = "FDR", logfc_col = "Log2FC", uniprot_col = "prot",
                         gene_col = "symbol", site_col = "site", glycan_col = "glycan")

  expect_setequal(colnames(diffexp(obj, 1)),
                  c("adj.P.Val", "logFC", "protein", "gene", "protein_site", "GlycanList"))
  expect_equal(rownames(diffexp(obj, 1)), paste0("glycoform_", 1:4))
})

test_that("standardizeData renames feature and sample annotation", {
  obj <- sPTMtracksData(expression = toy_matrix,
                        sample_metadata = data.frame(sample_id_unique = toy_samples,
                                                     sample_type = c("a", "a", "b", "b"),
                                                     row.names = toy_samples),
                        feature_metadata = data.frame(uniprot = c("P1", "P1", "P2", "P2"),
                                                      symbol = c("A", "A", "B", "B"),
                                                      site_id = paste0("site_", 1:4),
                                                      row.names = toy_features))

  obj <- standardizeData(obj, feature_uniprot_col = "uniprot", feature_gene_col = "symbol",
                         feature_id_col = "site_id", sample_col = "sample_id_unique",
                         group_col = "sample_type")

  expect_equal(colnames(SummarizedExperiment::rowData(expressionSE(obj))), c("protein", "gene", "ID"))
  expect_equal(colnames(SummarizedExperiment::colData(expressionSE(obj))), c("sample", "group"))
})

test_that("non-numeric statistics are converted with a warning", {
  raw <- toy_diffexp
  raw$adj.P.Val <- c("0.01", "0.30", "abc", "0.90")

  obj <- sPTMtracksData(diffexp = list(comparison = raw))

  expect_warning(obj <- standardizeData(obj), "converted adj.P.Val to numeric; 1 value")
  expect_true(is.numeric(diffexp(obj, 1)$adj.P.Val))
  expect_true(is.na(diffexp(obj, 1)$adj.P.Val[3]))
})

test_that("standardizeData stops when feature names do not match the tables", {
  mismatched_matrix <- toy_matrix
  rownames(mismatched_matrix) <- paste0("x", 1:4)
  mismatched_features <- toy_feature_metadata
  rownames(mismatched_features) <- paste0("x", 1:4)

  obj <- sPTMtracksData(diffexp = list(comparison = toy_diffexp),
                        expression = mismatched_matrix,
                        sample_metadata = toy_sample_metadata,
                        feature_metadata = mismatched_features)

  expect_error(standardizeData(obj), "not all found in the feature names")
})

test_that("standardizeData can be run twice with the same result", {
  obj <- sPTMtracksData(diffexp = list(comparison = toy_diffexp),
                        expression = toy_matrix,
                        sample_metadata = toy_sample_metadata,
                        feature_metadata = toy_feature_metadata)

  once <- standardizeData(obj)
  twice <- standardizeData(once)

  expect_equal(diffexp(once), diffexp(twice))
})

test_that("availablePlots reports every plot for complete data", {
  obj <- standardizeData(sPTMtracksData(diffexp = list(comparison = toy_diffexp),
                                        expression = toy_matrix,
                                        sample_metadata = toy_sample_metadata,
                                        feature_metadata = toy_feature_metadata))
  status <- availablePlots(obj)

  expect_equal(status$plot, c("gene_selector", "diffexp_controls", "lollipop", "volcano",
                              "alphafold", "functional", "heatmap"))
  expect_true(all(status$available))
})

test_that("availablePlots adapts to the data that is present", {
  diffexp_only <- availablePlots(sPTMtracksData(diffexp = list(comparison = toy_diffexp)))
  diffexp_only <- stats::setNames(diffexp_only$available, diffexp_only$plot)

  expect_false(diffexp_only[["heatmap"]])
  expect_true(all(diffexp_only[names(diffexp_only) != "heatmap"]))

  expression_only <- availablePlots(standardizeData(sPTMtracksData(expression = toy_matrix,
                                                                   sample_metadata = toy_sample_metadata,
                                                                   feature_metadata = toy_feature_metadata)))
  expression_only <- stats::setNames(expression_only$available, expression_only$plot)

  expect_true(all(expression_only[c("gene_selector", "functional", "heatmap")]))
  expect_false(any(expression_only[c("diffexp_controls", "lollipop", "volcano", "alphafold")]))
})

test_that("availablePlots lists the missing required columns", {
  incomplete <- toy_diffexp[, setdiff(colnames(toy_diffexp), "GlycanList")]

  status <- availablePlots(sPTMtracksData(diffexp = list(comparison = incomplete)))
  lollipop <- status[status$plot == "lollipop", ]

  expect_false(lollipop$available)
  expect_equal(lollipop$missing_required[[1]], "GlycanList")
})
