test_that("siteSummaries summarizes glycoforms per site", {
  obj <- standardizeData(sPTMtracksData(diffexp = list(comparison = toy_diffexp)))

  summaries <- siteSummaries(obj)
  expect_named(summaries, "comparison")

  site <- summaries$comparison
  expect_equal(site$protein_site, c(10, 20, 30))
  expect_equal(site$n_glycoforms, c(2, 1, 1))
  expect_equal(site$n_sig_glycoforms, c(1, 1, 0))
  expect_equal(site$is_hit, c(TRUE, TRUE, FALSE))
  expect_equal(site$mean_logFC, c(2, -1.5, 0))
  expect_equal(as.character(site$direction), c("up", "down", "ns"))
  expect_equal(levels(site$direction), c("up", "down", "ns"))
  expect_equal(site$n_sites, c(1, 2, 2))
  expect_equal(site$n_hit_sites, c(1, 1, 1))
})

test_that("siteSummaries respects the cutoffs and the contrast argument", {
  obj <- standardizeData(sPTMtracksData(diffexp = list(comparison = toy_diffexp)))

  strict <- siteSummaries(obj, logfc_cutoff = 3, contrast = "comparison")
  expect_s3_class(strict, "data.frame")
  expect_false(any(strict$is_hit))

  expect_error(siteSummaries(obj, contrast = "nope"), "contrast must be the name of one diffexp table")
})

test_that("the cutoffs are inclusive at the boundary", {
  edge <- data.frame(adj.P.Val = 0.2, logFC = c(1, -1), protein = "P", gene = "G",
                     protein_site = c(1, 2), GlycanList = "HexNAc(1)")
  obj <- sPTMtracksData(diffexp = list(edge = edge))

  expect_true(all(siteSummaries(obj, contrast = "edge")$is_hit))
  expect_equal(nrow(sigGenesList(obj, contrast = "edge")), 2)
})

test_that("siteSummaries and sigGenesList ask for standardized columns", {
  obj <- sPTMtracksData(diffexp = list(a = data.frame(x = 1)))

  expect_error(siteSummaries(obj), "Run standardizeData\\(\\) first")
  expect_error(sigGenesList(obj), "Run standardizeData\\(\\) first")
})

test_that("sigGenesList keeps the significant glycoforms", {
  obj <- standardizeData(sPTMtracksData(diffexp = list(comparison = toy_diffexp)))

  sig <- sigGenesList(obj)
  expect_named(sig, "comparison")
  expect_equal(sig$comparison$glycoform_id, c("glycoform_1", "glycoform_3"))

  expect_s3_class(sigGenesList(obj, contrast = "comparison"), "data.frame")
  expect_equal(nrow(sigGenesList(obj, pval_cutoff = 0.02, contrast = "comparison")), 1)
})

test_that("mapProteinIds requires an organism for gene names", {
  obj <- sPTMtracksData(diffexp = list(a = data.frame(protein = "TP53", gene = "TP53",
                                                      adj.P.Val = 0.01, logFC = 1)))

  expect_error(mapProteinIds(obj, id_type = "Gene_Name"), "taxon_id is required")
})

test_that("mapProteinIds maps gene names within an organism", {
  skip_if_offline("rest.uniprot.org")

  tab <- data.frame(protein = c("M6PR", "CD74"), gene = c("M6PR", "CD74"),
                    adj.P.Val = c(0.01, 0.2), logFC = c(1.5, -0.4))
  obj <- standardizeData(sPTMtracksData(diffexp = list(example = tab)))

  obj <- mapProteinIds(obj, id_type = "Gene_Name", taxon_id = 9606)

  expect_equal(diffexp(obj, "example")$protein, c("P20645", "P04233"))
  expect_equal(diffexp(obj, "example")$original_id, c("M6PR", "CD74"))
})

test_that("mapProteinIds checks its input before querying", {
  expect_error(mapProteinIds(sPTMtracksData(diffexp = list(a = data.frame(x = 1)))),
               "have no protein column")

  no_feature_protein <- sPTMtracksData(diffexp = list(a = toy_diffexp),
                                       expression = toy_matrix,
                                       sample_metadata = toy_sample_metadata)
  expect_error(mapProteinIds(no_feature_protein), "no protein column")
})

test_that("mapProteinIds maps Ensembl proteins to UniProt accessions", {
  skip_if_offline("rest.uniprot.org")

  tab <- data.frame(protein = c("ENSP00000000412", "ENSP00000009530"),
                    gene = c("M6PR", "CD74"),
                    adj.P.Val = c(0.01, 0.2),
                    logFC = c(1.5, -0.4))
  obj <- standardizeData(sPTMtracksData(diffexp = list(example = tab)))

  expect_message(obj <- mapProteinIds(obj), "Kept 2 of 2 protein IDs")
  expect_equal(diffexp(obj, "example")$protein, c("P20645", "P04233"))
  expect_equal(diffexp(obj, "example")$ensembl_protein_id, tab$protein)
})

test_that("plot_volcano returns a plotly object", {
  p <- plot_volcano("P1", toy_diffexp, fc_thresh = 1, p_thresh = 0.2)
  expect_s3_class(p, "plotly")

  expect_warning(plot_volcano("P1", toy_diffexp, fc_thresh = 1, p_thresh = 0.2, metadata_cols = "nope"),
                 "not found in res_data")
})

test_that("plot_protein_heatmap returns a plotly object or NULL", {
  obj <- standardizeData(sPTMtracksData(diffexp = list(comparison = toy_diffexp),
                                        expression = toy_matrix,
                                        sample_metadata = toy_sample_metadata,
                                        feature_metadata = toy_feature_metadata))

  p <- plot_protein_heatmap("P1", expressionSE(obj), res_data = diffexp(obj, "comparison"))
  expect_s3_class(p, "plotly")

  expect_null(plot_protein_heatmap("none", expressionSE(obj)))
})
