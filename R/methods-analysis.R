# Site summaries
#' Summarize significant glycoforms per protein site
#'
#' For every differential expression table, summarizes how many glycoforms at
#' each protein site are significant, the direction of change, and how many
#' sites of each protein are hits.
#'
#' @param object An sPTMtracksData object, after standardizeData().
#' @param ... Additional arguments passed to methods.
#'
#' @return A named list with one data frame per differential expression table.
#'
#' @export
#'
#' @examples
#' data(cptac_example)
#' obj <- standardizeData(do.call(sPTMtracksData, cptac_example))
#'
#' summaries <- siteSummaries(obj)
#' head(summaries[["Tumor vs NAT"]])
#'
#' # One comparison, with stricter cutoffs
#' head(siteSummaries(obj, pval_cutoff = 0.05, logfc_cutoff = 1.5,
#'                    contrast = "Tumor vs NAT"))
methods::setGeneric(name = "siteSummaries", function(object, ...) {
  methods::standardGeneric("siteSummaries")
})

#' @rdname siteSummaries
#' @aliases siteSummaries,sPTMtracksData-method
#'
#' @param pval_cutoff Adjusted p-value cutoff. A glycoform is significant when
#'   adj.P.Val is at or below this value.
#' @param logfc_cutoff Absolute log fold-change cutoff. A glycoform is
#'   significant when abs(logFC) is at or above this value.
#' @param contrast Optional. The name of a single diffexp table. When given,
#'   only that table is summarized and a data frame is returned instead of a
#'   list.
methods::setMethod(f = "siteSummaries", signature = "sPTMtracksData",
                   function(object, pval_cutoff = 0.2, logfc_cutoff = 1, contrast = NULL) {

                     contrasts <- names(object@diffexp)

                     if (!is.null(contrast)) {
                       if (length(contrast) != 1 || !(contrast %in% contrasts)) {
                         available <- glue::glue_collapse(contrasts, sep = ", ")
                         stop(glue::glue("contrast must be the name of one diffexp table. Available tables: {available}."), call. = FALSE)
                       }

                       contrasts <- contrast
                     }

                     tables <- object@diffexp[contrasts]

                     required_cols <- c("adj.P.Val", "logFC", "protein", "gene", "protein_site")
                     missing_cols <- lapply(tables, function(df) setdiff(required_cols, colnames(df)))
                     missing_cols <- purrr::keep(missing_cols, ~ length(.x) > 0)

                     if (length(missing_cols) > 0) {
                       bad_tables <- glue::glue_collapse(names(missing_cols), sep = ", ")
                       bad_cols <- glue::glue_collapse(unique(unlist(missing_cols)), sep = ", ")
                       stop(glue::glue("diffexp tables ({bad_tables}) are missing required columns ({bad_cols}). Run standardizeData() first."), call. = FALSE)
                     }

                     site_summaries <- lapply(contrasts, function(comp) {
                       temp_df <- tables[[comp]] %>%
                         dplyr::select(adj.P.Val, logFC, protein, gene, protein_site)

                       site_summary <- temp_df %>%
                         dplyr::mutate(is_sig = adj.P.Val <= pval_cutoff & abs(logFC) >= logfc_cutoff) %>%
                         dplyr::group_by(protein, gene, protein_site) %>%
                         dplyr::summarise(n_glycoforms = dplyr::n(),
                                          n_sig_glycoforms = sum(is_sig, na.rm = TRUE),
                                          pct_sig_glycoforms = (n_sig_glycoforms/n_glycoforms)*100,
                                          is_hit = any(is_sig, na.rm = TRUE),
                                          mean_logFC = ifelse(is_hit, mean(logFC[is_sig], na.rm = TRUE), 0),
                                          .groups = "drop") %>%
                         dplyr::mutate(direction = dplyr::case_when(is_hit & mean_logFC > 0 ~ "up",
                                                                    is_hit & mean_logFC < 0 ~ "down",
                                                                    TRUE ~ "ns")) %>%
                         dplyr::mutate(direction = forcats::fct(direction, levels = c("up", "down", "ns"))) %>%
                         dplyr::group_by(protein) %>%
                         dplyr::mutate(n_sites = dplyr::n(),
                                       n_hit_sites = sum(is_hit),
                                       pct_hit_sites = (n_hit_sites/n_sites)*100) %>%
                         dplyr::ungroup() %>%
                         dplyr::arrange(dplyr::desc(is_hit), protein) %>%
                         as.data.frame()

                       return(site_summary)
                     })
                     names(site_summaries) <- contrasts

                     if (!is.null(contrast)) {
                       site_summaries <- site_summaries[[1]]
                     }

                     return(site_summaries)
                   })


# Significant glycoforms
#' List the significant glycoforms of each differential expression table
#'
#' @param object An sPTMtracksData object, after standardizeData().
#' @param ... Additional arguments passed to methods.
#'
#' @return A named list with one data frame per differential expression table,
#'   containing only the significant rows, with the row names moved into a
#'   glycoform_id column.
#'
#' @export
#'
#' @examples
#' data(cptac_example)
#' obj <- standardizeData(do.call(sPTMtracksData, cptac_example))
#'
#' sig <- sigGenesList(obj)
#' vapply(sig, nrow, integer(1))
#'
#' # One comparison, with stricter cutoffs
#' head(sigGenesList(obj, pval_cutoff = 0.05, logfc_cutoff = 1.5,
#'                   contrast = "Tumor vs NAT"))
methods::setGeneric(name = "sigGenesList", function(object, ...) {
  methods::standardGeneric("sigGenesList")
})

#' @rdname sigGenesList
#' @aliases sigGenesList,sPTMtracksData-method
#'
#' @param pval_cutoff Adjusted p-value cutoff. A glycoform is significant when
#'   adj.P.Val is at or below this value.
#' @param logfc_cutoff Absolute log fold-change cutoff. A glycoform is
#'   significant when abs(logFC) is at or above this value.
#' @param contrast Optional. The name of a single diffexp table. When given,
#'   only that table is filtered and a data frame is returned instead of a list.
methods::setMethod(f = "sigGenesList", signature = "sPTMtracksData",
                   function(object, pval_cutoff = 0.2, logfc_cutoff = 1, contrast = NULL) {
                     contrasts <- names(object@diffexp)

                     if (!is.null(contrast)) {
                       if (length(contrast) != 1 || !(contrast %in% contrasts)) {
                         available <- glue::glue_collapse(contrasts, sep = ", ")
                         stop(glue::glue("contrast must be the name of one diffexp table. Available tables: {available}."), call. = FALSE)
                       }

                       contrasts <- contrast
                     }

                     tables <- object@diffexp[contrasts]

                     required_cols <- c("adj.P.Val", "logFC")
                     missing_cols <- lapply(tables, function(df) setdiff(required_cols, colnames(df)))
                     missing_cols <- purrr::keep(missing_cols, ~ length(.x) > 0)

                     if (length(missing_cols) > 0) {
                       bad_tables <- glue::glue_collapse(names(missing_cols), sep = ", ")
                       bad_cols <- glue::glue_collapse(unique(unlist(missing_cols)), sep = ", ")
                       stop(glue::glue("diffexp tables ({bad_tables}) are missing required columns ({bad_cols}). Run standardizeData() first."), call. = FALSE)
                     }

                     sig_genes_list <- lapply(contrasts, function(comp) {
                       temp_df <- tables[[comp]]

                       temp_df <- temp_df %>%
                         dplyr::filter(adj.P.Val <= pval_cutoff & abs(logFC) >= logfc_cutoff) %>%
                         tibble::rownames_to_column(var = "glycoform_id")

                       return(temp_df)
                     })
                     names(sig_genes_list) <- contrasts

                     if (!is.null(contrast)) {
                       sig_genes_list <- sig_genes_list[[1]]
                     }

                     return(sig_genes_list)
                   })

# Protein ID mapping
#' Map protein IDs to UniProt accessions
#'
#' Replaces Ensembl protein IDs in the protein column of the differential
#' expression tables and of the feature annotation with UniProt accessions,
#' using the UniProt ID-mapping service through UniProt.ws. The original IDs
#' are kept in a new ensembl_protein_id column.
#'
#' @details When one original ID maps to several UniProt accessions, the
#'   reviewed (Swiss-Prot) accession is preferred. When several Ensembl
#'   proteins map to one accession, the one with the most features is kept.
#'   Features whose protein has no mapping, or whose Ensembl protein was not
#'   kept, are removed from the tables and from the expression data. Run
#'   standardizeData() first. An internet connection is required.
#'
#' @param object An sPTMtracksData object, after standardizeData().
#' @param ... Additional arguments passed to methods.
#'
#' @return An sPTMtracksData object with UniProt accessions in the protein
#'   column.
#'
#' @export
#'
#' @examples
#' tab <- data.frame(protein = c("ENSP00000000412", "ENSP00000009530"),
#'                   gene = c("M6PR", "CD74"),
#'                   adj.P.Val = c(0.01, 0.2),
#'                   logFC = c(1.5, -0.4))
#'
#' obj <- sPTMtracksData(diffexp = list(example = tab))
#' obj <- standardizeData(obj)
#' diffexp(obj, "example")
#'
#' \donttest{
#' # Requires an internet connection
#' obj <- mapProteinIds(obj)
#' diffexp(obj, "example")
#' }
methods::setGeneric("mapProteinIds",
                    function(object, ...) {
                      methods::standardGeneric("mapProteinIds")
                    })

#' @rdname mapProteinIds
#' @aliases mapProteinIds,sPTMtracksData-method
#'
#' @param id_type Type of the IDs currently in the protein column, named as in
#'   the UniProt ID-mapping service, for example "Ensembl_Protein" (default),
#'   "RefSeq_Protein", "GeneID" or "Gene_Name". See UniProt.ws::allFromKeys()
#'   for all types.
#' @param taxon_id NCBI taxonomy ID of the organism, for example 9606 for human.
#'   Required when id_type is "Gene_Name", where it restricts the mapping to
#'   that organism. Ignored for other types.
#' @param original_col Name of the new column that keeps the original IDs.
#'   Defaults to "ensembl_protein_id" when id_type is "Ensembl_Protein" and to
#'   "original_id" otherwise.
methods::setMethod(f = "mapProteinIds", signature = "sPTMtracksData",
                   function(object, id_type = "Ensembl_Protein", taxon_id = NULL, original_col = NULL) {
                     if (id_type == "Gene_Name" && is.null(taxon_id)) {
                       stop("taxon_id is required when id_type is Gene_Name, for example 9606 for human.", call. = FALSE)
                     }

                     if (id_type != "Gene_Name" && !is.null(taxon_id)) {
                       warning("taxon_id is only used when id_type is Gene_Name and was ignored.", call. = FALSE)
                       taxon_id <- NULL
                     }

                     if (is.null(original_col)) {
                       original_col <- if (id_type == "Ensembl_Protein") "ensembl_protein_id" else "original_id"
                     }

                     diffexp <- object@diffexp
                     se <- object@expression

                     tables_without_protein <- diffexp %>%
                       purrr::keep(~ !"protein" %in% colnames(.x)) %>%
                       names()
                     if (length(tables_without_protein) > 0) {
                       bad_tables <- glue::glue_collapse(tables_without_protein, sep = ", ")
                       stop(glue::glue("diffexp tables ({bad_tables}) have no protein column. Run standardizeData() first."), call. = FALSE)
                     }

                     if (!is.null(se) && !"protein" %in% colnames(SummarizedExperiment::rowData(se))) {
                       stop("The feature annotation of the expression data has no protein column. Run standardizeData() first.", call. = FALSE)
                     }

                     feature_proteins <- unlist(lapply(diffexp, function(df) as.character(df$protein)), use.names = FALSE)

                     if (!is.null(se)) {
                       feature_proteins <- c(feature_proteins, as.character(SummarizedExperiment::rowData(se)$protein))
                     }

                     feature_proteins <- feature_proteins[!is.na(feature_proteins) & nzchar(feature_proteins)]
                     ids <- unique(feature_proteins)

                     if (length(ids) == 0) {
                       stop("There are no protein IDs to map.", call. = FALSE)
                     }

                     query <- ids

                     if (!is.null(taxon_id)) {
                       query <- list(taxId = taxon_id, ids = ids)
                     }

                     mapped <- UniProt.ws::mapUniProt(from = id_type, to = "UniProtKB", query = query)

                     if (is.null(mapped) || nrow(mapped) == 0) {
                       stop("None of the protein IDs could be mapped to UniProt.", call. = FALSE)
                     }

                     feature_counts <- tibble::tibble(original_id = feature_proteins) %>%
                       dplyr::count(original_id, name = "n_features")

                     mapping <- mapped %>%
                       dplyr::transmute(original_id = From,
                                        uniprot_id = Entry,
                                        reviewed = Reviewed == "reviewed") %>%
                       dplyr::filter(!is.na(uniprot_id)) %>%
                       dplyr::arrange(original_id, dplyr::desc(reviewed), uniprot_id) %>%
                       dplyr::distinct(original_id, .keep_all = TRUE) %>%
                       dplyr::left_join(feature_counts, by = "original_id") %>%
                       dplyr::arrange(uniprot_id, dplyr::desc(n_features), original_id) %>%
                       dplyr::distinct(uniprot_id, .keep_all = TRUE)

                     n_before <- sum(vapply(diffexp, nrow, integer(1)))

                     if (!is.null(se)) {
                       n_before <- n_before + nrow(se)
                     }

                     diffexp <- lapply(diffexp, function(df) {
                       df[[original_col]] <- as.character(df$protein)

                       df <- df %>%
                         dplyr::mutate(protein = mapping$uniprot_id[match(.data[[original_col]], mapping$original_id)]) %>%
                         dplyr::filter(!is.na(protein))

                       return(df)
                     })

                     if (!is.null(se)) {
                       row_data <- SummarizedExperiment::rowData(se)
                       row_data$ensembl_protein_id <- as.character(row_data$protein)
                       row_data$protein <- mapping$uniprot_id[match(row_data[[original_col]], mapping$original_id)]
                       SummarizedExperiment::rowData(se) <- row_data
                       se <- se[!is.na(SummarizedExperiment::rowData(se)$protein), ]
                     }

                     n_after <- sum(vapply(diffexp, nrow, integer(1)))

                     if (!is.null(se)) {
                       n_after <- n_after + nrow(se)
                     }

                     message(glue::glue("Kept {nrow(mapping)} of {length(ids)} protein IDs; removed {n_before - n_after} of {n_before} feature rows without a kept UniProt mapping."))

                     object@diffexp <- diffexp
                     object@expression <- se
                     methods::validObject(object)

                     return(object)
                   })
