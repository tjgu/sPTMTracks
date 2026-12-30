#' CPTAC pancreatic cancer glycosite example data
#'
#' A small subset of the glycoproteomics data of the Clinical Proteomic Tumor
#' Analysis Consortium (CPTAC) pancreatic ductal adenocarcinoma (PDAC) cohort,
#' as processed for the Glycoprotein-Notebook resource, prepared for the
#' examples, tests and vignette of this package. It contains 16 proteins with
#' their glycosites and glycan compositions, and 40 samples (20 tumor and 20
#' normal adjacent tissue, NAT).
#'
#' A glycoform is an intact N-linked glycopeptide summarized by protein, gene,
#' glycosylation site and glycan composition. Compositions are written as the
#' counts of HexNAc (N), Hex (H), Fuc (F), NeuAc (S) and NeuGc (G), for example
#' N2H8F0S0G0. The statistics in the differential expression table come from
#' the tumor versus NAT comparison of the full cohort, which used a Wilcoxon
#' rank-sum test with Benjamini-Hochberg adjustment, and were not recomputed on
#' this subset. The log fold change is the mean log2 fold change.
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
#' @source Zhang H, Hoang T, Hu Y (2025). Glycoprotein-Notebook: a pan-cancer
#'   glycoproteomic database and toolkit for analysis of protein glycosylation
#'   changes associated with cancer phenotypes. Molecular & Cellular Proteomics
#'   24(11):101089, \url{https://doi.org/10.1016/j.mcpro.2025.101089}. Processed data:
#'   \url{https://zenodo.org/records/14019975}. The PDAC cohort is described in
#'   Cao L et al. (2021) Proteogenomic characterization of pancreatic ductal
#'   adenocarcinoma. Cell 184:5031-5052. Built by `data-raw/cptac_example.R`.
#'
#' @usage data(cptac_example)
#'
#' @examples
#' data(cptac_example)
#' str(cptac_example, max.level = 1)
"cptac_example"
