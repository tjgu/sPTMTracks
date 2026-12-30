#' CPTAC pancreatic cancer glycosite example data
#'
#' A small subset of the CPTAC pancreatic ductal adenocarcinoma (PDAC)
#' glycoproteomics data , prepared for
#' the examples, tests and vignettes of this package. It contains 16 proteins
#' with their glycosites and glycan compositions, and 40 samples (20 Tumor and
#' 20 NAT). The statistics in the differential expression table were computed
#' on the full cohort and not recomputed on this subset.
#'
#' @format A list with four components, the inputs of [sPTMtracksData()]:
#' \describe{
#'   \item{diffexp}{A named list with one data frame, "Tumor vs NAT", with one
#'     row per glycoform. Columns: Feature, protein (UniProt accession), gene,
#'     protein_site, GlycanList, logFC (mean log2 fold change), P_value,
#'     adj.P.Val and ensembl_protein_id.}
#'   \item{expression}{A numeric matrix of glycoform abundances, 284 glycoforms
#'     by 40 samples.}
#'   \item{sample_metadata}{A data frame with one row per sample: the sample ID
#'     (sample_id_unique), group and group_colors.}
#'   \item{feature_metadata}{A data frame with one row per glycoform: protein,
#'     gene, ID, GlycanList, protein_site and ensembl_protein_id.}
#' }
#'
#' @source Built by `data-raw/cptac_example.R`.
#'
#' @usage data(cptac_example)
#'
#' @examples
#' data(cptac_example)
#' str(cptac_example, max.level = 1)
"cptac_example"
