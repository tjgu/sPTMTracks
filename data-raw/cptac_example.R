# Builds the example dataset `cptac_example` from the CPTAC PDAC glycosite
# data: a subset of proteins and samples, run through sPTMtracksData(),
# standardizeData() and mapProteinIds() (needs an internet connection), then
# stored as plain inputs. Re-run only to rebuild the dataset.
devtools::load_all()
library(magrittr)

mainDir <- "/scratch/g/tgu/svenkatesan/Hoffmeister_lab/cptac_analysis/"
inputDir <- file.path(mainDir, "inputfiles")
processedDir <- file.path(inputDir, "processed")

set.seed(1)

project_data <- readr::read_rds(file.path(processedDir, "PDAC_PandG_271_272_processed.rds"))
glycosite_se <- project_data[["glycosite"]]

sample_meta <- readr::read_csv(file.path(processedDir, "pdac_metadata.csv")) %>%
  dplyr::mutate(group_colors = dplyr::recode(sample_type, "NAT" = "#619CFF",
                                             "Tumor" = "#F8766D",
                                             .default = NA_character_))

diffexp_full <- readr::read_csv(file.path(processedDir, "diffexp_pdac.csv"))

stopifnot(all(diffexp_full$Feature %in% rownames(glycosite_se)))

# ---- proteins: some with significant glycoforms, some without ----
protein_stats <- diffexp_full %>%
  dplyr::group_by(protein) %>%
  dplyr::summarise(n_features = dplyr::n(),
                   n_sites = dplyr::n_distinct(protein_site),
                   n_sig = sum(FDR <= 0.2 & abs(Log2FC_mean) >= 1, na.rm = TRUE),
                   .groups = "drop") %>%
  dplyr::filter(n_sites >= 2, n_features >= 4, n_features <= 30)

hit_proteins <- protein_stats %>%
  dplyr::filter(n_sig > 0) %>%
  dplyr::slice_max(n_sig, n = 10, with_ties = FALSE)

other_proteins <- protein_stats %>%
  dplyr::filter(n_sig == 0) %>%
  dplyr::slice_sample(n = 6)

example_proteins <- c(hit_proteins$protein, other_proteins$protein)

example_diffexp <- diffexp_full %>%
  dplyr::filter(protein %in% example_proteins) %>%
  dplyr::arrange(protein, protein_site, glycan) %>%
  dplyr::select(Feature, protein, gene, protein_site, glycan, Log2FC_mean, P_value, FDR) %>%
  as.data.frame()

# ---- samples: 20 per group ----
example_samples <- sample_meta %>%
  dplyr::filter(sample_id_unique %in% colnames(glycosite_se),
                sample_type %in% c("Tumor", "NAT")) %>%
  dplyr::group_by(sample_type) %>%
  dplyr::slice_sample(n = 20) %>%
  dplyr::ungroup()

stopifnot(nrow(example_samples) > 0)

# ---- inputs for the constructor, rows aligned by position ----
feature_ids <- as.character(glue::glue("glycoform_{seq_len(nrow(example_diffexp))}"))

expression <- as.matrix(SummarizedExperiment::assay(glycosite_se))[example_diffexp$Feature, example_samples$sample_id_unique]
rownames(expression) <- feature_ids

rownames(example_diffexp) <- feature_ids

feature_metadata <- example_diffexp %>%
  dplyr::select(protein, gene, Feature, glycan, protein_site) %>%
  dplyr::rename(ID = Feature, GlycanList = glycan)
rownames(feature_metadata) <- feature_ids

sample_metadata <- example_samples %>%
  dplyr::select(sample_id_unique, sample_type, group_colors) %>%
  as.data.frame()
rownames(sample_metadata) <- sample_metadata$sample_id_unique

sptm_obj <- sPTMtracksData(diffexp = list("Tumor vs NAT" = example_diffexp),
                           expression = expression,
                           sample_metadata = sample_metadata,
                           feature_metadata = feature_metadata)

sptm_obj <- standardizeData(sptm_obj, pval_col = "FDR", logfc_col = "Log2FC_mean", glycan_col = "glycan",
                            sample_col = "sample_id_unique", group_col = "sample_type")

sptm_obj <- mapProteinIds(sptm_obj, id_type = "Ensembl_Protein")

# ---- renumber features so tables and expression stay aligned by position ----
final_table <- diffexp(sptm_obj, 1)
final_se <- expressionSE(sptm_obj)

stopifnot(identical(rownames(final_table), rownames(final_se)))

final_ids <- as.character(glue::glue("glycoform_{seq_len(nrow(final_table))}"))
rownames(final_table) <- final_ids

final_expression <- SummarizedExperiment::assay(final_se, "expression")
rownames(final_expression) <- final_ids

final_feature_metadata <- as.data.frame(SummarizedExperiment::rowData(final_se), optional = TRUE)
rownames(final_feature_metadata) <- final_ids

final_sample_metadata <- as.data.frame(SummarizedExperiment::colData(final_se), optional = TRUE)

cptac_example <- list(diffexp = list("Tumor vs NAT" = final_table),
                      expression = final_expression,
                      sample_metadata = final_sample_metadata,
                      feature_metadata = final_feature_metadata)

usethis::use_data(cptac_example, overwrite = TRUE, compress = "xz")

# ---- check the stored inputs and print the numbers used in the documentation ----
check_obj <- standardizeData(do.call(sPTMtracksData, cptac_example))
stopifnot(all(availablePlots(check_obj)$available))
check_obj

length(unique(final_feature_metadata$protein))
dim(final_expression)
table(final_sample_metadata$group)
file.size("data/cptac_example.rda")
