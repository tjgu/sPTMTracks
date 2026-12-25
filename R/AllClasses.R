#' @import methods
#' @importClassesFrom SummarizedExperiment SummarizedExperiment
#' @noRd
methods::setClassUnion("SummarizedExperiment_OR_NULL",
                       c("SummarizedExperiment", "NULL"))

#' sPTMtracksData class
#'
#' Container for differential expression results and/or expression data.
#' At least one of the two must be provided.
#'
#' @name sPTMtracksData-class
#' @slot diffexp Named list of differential expression data frames.
#' @slot expression Optional SummarizedExperiment object.
#'
#' @importClassesFrom SummarizedExperiment SummarizedExperiment
#' @exportClass sPTMtracksData
.sPTMtracksData <- methods::setClass("sPTMtracksData",
                                     slots = c(diffexp = "list",
                                               expression = "SummarizedExperiment_OR_NULL"))

# Validity
S4Vectors::setValidity2(Class = "sPTMtracksData",
                        function(object) {
                          errors <- character()

                          if (length(object@diffexp) > 0) {
                            if (is.null(names(object@diffexp)) || anyNA(names(object@diffexp)) || any(names(object@diffexp) == "") || anyDuplicated(names(object@diffexp))) {
                              errors <- c(errors, "diffexp must be a uniquely named list.")
                            }

                            if (!all(vapply(object@diffexp, is.data.frame, logical(1)))) {
                              errors <- c(errors, "All diffexp elements must be data frames.")
                            }
                          }

                          if (length(object@diffexp) == 0 && is.null(object@expression)) {
                            errors <- c(errors, "At least one of diffexp or expression must be provided.")
                          }

                          if (length(errors) > 0) {
                            return(errors)
                          }

                          return(TRUE)
                        })


# Constructor
#' Create an sPTMtracksData object
#'
#' @param diffexp Named list of differential expression data frames. Elements
#'   that are S4Vectors `DataFrame` objects are converted to `data.frame`.
#'   Use `list()` when no differential expression results are available.
#' @param expression Either a `SummarizedExperiment`, or a numeric matrix
#'   (features x samples) with row and column names. A matrix is converted to a
#'   `SummarizedExperiment` with a single assay named "expression".
#' @param sample_metadata Data frame of sample metadata with sample IDs as row
#'   names. Required when `expression` is a matrix; ignored otherwise.
#' @param feature_metadata Optional data frame of feature annotation with
#'   feature IDs as row names, for example the columns protein, gene and ID.
#'   Only allowed when `expression` is a matrix, and every matrix row must have
#'   a matching row; ignored otherwisee.
#'
#' @return An `sPTMtracksData` object.
#'
#' @export
#' @importFrom magrittr %>%
#'
#' @examples
#' data(cptac_example)
#'
#' obj <- sPTMtracksData(diffexp = cptac_example$diffexp,
#'                       expression = cptac_example$expression,
#'                       sample_metadata = cptac_example$sample_metadata,
#'                       feature_metadata = cptac_example$feature_metadata)
#' obj
sPTMtracksData <- function(diffexp = list(), expression = NULL, sample_metadata = NULL, feature_metadata = NULL) {
  if (is.null(diffexp)) {
    diffexp <- list()
  }

  if (!is.list(diffexp) || is.data.frame(diffexp)) {
    stop("diffexp must be a named list of data frames.", call. = FALSE)
  }

  diffexp <- diffexp %>%
    purrr::map_if(~ methods::is(.x, "DataFrame"), as.data.frame)

  if (!is.null(expression) && !methods::is(expression, "SummarizedExperiment")) {
    if (!is.matrix(expression) || !is.numeric(expression)) {
      stop("expression must be a SummarizedExperiment or a numeric matrix.", call. = FALSE)
    }

    if (is.null(sample_metadata)) {
      stop("sample_metadata is required when expression is a matrix.", call. = FALSE)
    }

    if (is.null(rownames(expression)) || is.null(colnames(expression))) {
      stop("expression matrix must have row names (features) and column names (samples).", call. = FALSE)
    }

    missing_samples <- setdiff(colnames(expression), rownames(sample_metadata))
    if (length(missing_samples) > 0) {
      stop(glue::glue("sample_metadata has no rows for {length(missing_samples)} sample(s) in the expression matrix."), call. = FALSE)
    }

    row_data <- NULL
    if (!is.null(feature_metadata)) {
      missing_features <- setdiff(rownames(expression), rownames(feature_metadata))
      if (length(missing_features) > 0) {
        stop(glue::glue("feature_metadata has no rows for {length(missing_features)} feature(s) in the expression matrix."), call. = FALSE)
      }

      row_data <- S4Vectors::DataFrame(feature_metadata[rownames(expression), , drop = FALSE], check.names = FALSE)
    }

    expression <- SummarizedExperiment::SummarizedExperiment(assays = list(expression = expression),
                                                             rowData = row_data,
                                                             colData = S4Vectors::DataFrame(sample_metadata[colnames(expression), , drop = FALSE], check.names = FALSE))
  } else if (!is.null(sample_metadata) || !is.null(feature_metadata)) {
    warning("Ignoring `sample_metadata` and `feature_metadata`; they are only used when `expression` is a matrix.", call. = FALSE)
  }

  object <- .sPTMtracksData(diffexp = diffexp, expression = expression)

  return(object)
}


# Generics
#' Standardize an sPTMtracksData object
#'
#' Renames columns in the differential expression tables and in the feature
#' and sample annotation of the expression object to the names the app expects,
#' and checks that adj.P.Val and logFC are numeric.
#'
#' @param object An sPTMtracksData object.
#' @param ... Additional arguments passed to methods.
#'
#' @return A standardized sPTMtracksData object.
#'
#' @export
#'
#' @examples
#' data(cptac_example)
#' obj <- do.call(sPTMtracksData, cptac_example)
#'
#' # The example data already use the standard column names, so the defaults
#' # apply. For other column names, map them explicitly, for example:
#' # standardizeData(obj, pval_col = "FDR", logfc_col = "Log2FC_mean")
#' obj <- standardizeData(obj)
#' availablePlots(obj)
methods::setGeneric(name = "standardizeData", function(object, ...) {
  methods::standardGeneric(f = "standardizeData")
})

#' Determine which plots an sPTMtracksData object supports
#'
#' Compares the columns present in the object with the requirements of each
#' plot and sidebar control, and reports which can be drawn.
#'
#' @param object An sPTMtracksData object, usually after standardizeData().
#' @param ... Additional arguments passed to methods.
#'
#' @return A tibble with one row per plot: plot, available (logical),
#'   missing_required and missing_optional (list columns of column names).
#'
#' @export
#'
#' @examples
#' data(cptac_example)
#' obj <- standardizeData(do.call(sPTMtracksData, cptac_example))
#' availablePlots(obj)
#'
#' # Without expression data the heatmap is not available
#' diffexp_only <- sPTMtracksData(diffexp = cptac_example$diffexp)
#' availablePlots(diffexp_only)
methods::setGeneric(name = "availablePlots", function(object, ...) {
  methods::standardGeneric(f = "availablePlots")
})

# Plot requirements
# Columns each plot needs and where they must be found. availablePlots() reads
# this table, so edit it here to change what the app requires.
.plotRequirements <- tibble::tribble(~plot,              ~origin,              ~column,        ~required,
                                     "gene_selector",    "diffexp_or_rowData", "gene",         TRUE,
                                     "gene_selector",    "diffexp_or_rowData", "protein",      TRUE,
                                     "diffexp_controls", "diffexp",            "adj.P.Val",    TRUE,
                                     "diffexp_controls", "diffexp",            "logFC",        TRUE,
                                     "lollipop",         "diffexp",            "adj.P.Val",    TRUE,
                                     "lollipop",         "diffexp",            "logFC",        TRUE,
                                     "lollipop",         "diffexp",            "protein",      TRUE,
                                     "lollipop",         "diffexp",            "gene",         TRUE,
                                     "lollipop",         "diffexp",            "protein_site", TRUE,
                                     "lollipop",         "diffexp",            "GlycanList",   TRUE,
                                     "volcano",          "diffexp",            "adj.P.Val",    TRUE,
                                     "volcano",          "diffexp",            "logFC",        TRUE,
                                     "volcano",          "diffexp_or_rowData", "gene",         TRUE,
                                     "volcano",          "diffexp",            "protein",      TRUE,
                                     "volcano",          "diffexp",            "protein_site", FALSE,
                                     "volcano",          "diffexp",            "GlycanList",   FALSE,
                                     "alphafold",        "diffexp",            "adj.P.Val",    TRUE,
                                     "alphafold",        "diffexp",            "logFC",        TRUE,
                                     "alphafold",        "diffexp",            "protein",      TRUE,
                                     "alphafold",        "diffexp",            "gene",         TRUE,
                                     "alphafold",        "diffexp",            "protein_site", TRUE,
                                     "functional",       "diffexp_or_rowData", "protein",      TRUE,
                                     "functional",       "diffexp_or_rowData", "gene",         TRUE,
                                     "heatmap",          "assay",              "assay",        TRUE,
                                     "heatmap",          "rowData",            "protein",      TRUE,
                                     "heatmap",          "diffexp_or_rowData", "gene",         TRUE,
                                     "heatmap",          "rowData",            "ID",           TRUE,
                                     "heatmap",          "colData",            "sample",       TRUE,
                                     "heatmap",          "colData",            "group",        TRUE,
                                     "heatmap",          "diffexp_or_rowData", "GlycanList",   FALSE)


# Methods
#' @rdname standardizeData
#' @aliases standardizeData,sPTMtracksData-method
#'
#' @details Stops if the row names of a diffexp table are not all found in the
#'   feature names of the expression data, because plots that combine the two
#'   match rows by name.
#'
#' @param pval_col Name of the adjusted p-value column in the diffexp tables.
#'   Renamed to "adj.P.Val".
#' @param logfc_col Name of the log fold-change column. Renamed to "logFC".
#' @param uniprot_col Name of the column holding UniProt accessions. Renamed to
#'   "protein".
#' @param gene_col Name of the gene symbol column. Renamed to "gene".
#' @param site_col Name of the protein site column. Renamed to "protein_site".
#' @param glycan_col Name of the glycan composition column. Renamed to
#'   "GlycanList".
#' @param feature_uniprot_col Name of the UniProt accession column in the
#'   feature annotation (rowData) of the expression object. Renamed to "protein".
#' @param feature_gene_col Name of the gene symbol column in the feature
#'   annotation (rowData) of the expression object. Renamed to "gene".
#' @param feature_id_col Name of the column identifying each feature (full site
#'   name) in the feature annotation. Renamed to "ID".
#' @param sample_col Name of the sample ID column in the sample annotation
#'   (colData) of the expression object. Renamed to "sample".
#' @param group_col Name of the sample group column in the sample annotation.
#'   Renamed to "group".
#'
#' Columns that are not found are left alone and reported by availablePlots().
methods::setMethod(f = "standardizeData", signature = "sPTMtracksData",
                   function(object,
                            pval_col = "adj.P.Val",
                            logfc_col = "logFC",
                            uniprot_col = "protein",
                            gene_col = "gene",
                            site_col = "protein_site",
                            glycan_col = "GlycanList",
                            feature_uniprot_col = "protein",
                            feature_gene_col = "gene",
                            feature_id_col = "ID",
                            sample_col = "sample_id_unique",
                            group_col = "group") {

                     diffexp_cols <- c(adj.P.Val = pval_col,
                                       logFC = logfc_col,
                                       protein = uniprot_col,
                                       gene = gene_col,
                                       protein_site = site_col,
                                       GlycanList = glycan_col)

                     diffexp <- lapply(names(object@diffexp), function(contrast) {
                       df <- object@diffexp[[contrast]] %>%
                         dplyr::rename(dplyr::any_of(diffexp_cols))

                       stat_cols <- intersect(c("adj.P.Val", "logFC"), colnames(df))
                       non_numeric_cols <- stat_cols[!vapply(df[stat_cols], is.numeric, logical(1))]

                       if (length(non_numeric_cols) > 0) {
                         na_before <- sum(is.na(df[non_numeric_cols]))

                         df <- df %>%
                           dplyr::mutate(dplyr::across(dplyr::all_of(non_numeric_cols),
                                                       ~ suppressWarnings(as.numeric(as.character(.x)))))

                         na_after <- sum(is.na(df[non_numeric_cols]))
                         coerced_cols <- glue::glue_collapse(non_numeric_cols, sep = ", ")
                         warning(glue::glue("diffexp table {contrast}: converted {coerced_cols} to numeric; {na_after - na_before} value(s) could not be converted and are now NA."), call. = FALSE)
                       }

                       df <- df %>%
                         tibble::rowid_to_column(var = "glycoform_id") %>%
                         dplyr::mutate(glycoform_id = glue::glue("glycoform_{glycoform_id}")) %>%
                         tibble::column_to_rownames(var = "glycoform_id")

                       return(df)
                     })
                     names(diffexp) <- names(object@diffexp)

                     se <- object@expression

                     if (!is.null(se)) {
                       feature_cols <- c(protein = feature_uniprot_col,
                                         gene = feature_gene_col,
                                         ID = feature_id_col)
                       sample_cols <- c(sample = sample_col,
                                        group = group_col)

                       row_data <- SummarizedExperiment::rowData(se)
                       colnames(row_data) <- row_data %>%
                         as.data.frame(optional = TRUE) %>%
                         dplyr::rename(dplyr::any_of(feature_cols)) %>%
                         colnames()
                       SummarizedExperiment::rowData(se) <- row_data

                       col_data <- SummarizedExperiment::colData(se)
                       colnames(col_data) <- col_data %>%
                         as.data.frame(optional = TRUE) %>%
                         dplyr::rename(dplyr::any_of(sample_cols)) %>%
                         colnames()
                       SummarizedExperiment::colData(se) <- col_data
                     }

                     if (!is.null(se) && length(diffexp) > 0) {
                       unmatched <- lapply(diffexp, function(df) setdiff(rownames(df), rownames(se)))
                       unmatched <- Filter(length, unmatched)

                       if (length(unmatched) > 0) {
                         bad_tables <- glue::glue_collapse(names(unmatched), sep = ", ")
                         stop(glue::glue("Row names of diffexp tables ({bad_tables}) are not all found in the feature names of the expression data (for example {unmatched[[1]][1]}). Name the expression features to match, for example glycoform_1, glycoform_2, and so on."), call. = FALSE)
                       }
                     }

                     object@diffexp <- diffexp
                     object@expression <- se
                     methods::validObject(object = object)

                     return(object)
                   })

#' @rdname availablePlots
#' @aliases availablePlots,sPTMtracksData-method
methods::setMethod(f = "availablePlots", signature = "sPTMtracksData",
                   function(object, ...) {
                     diffexp_present <- character()
                     rowdata_present <- character()
                     coldata_present <- character()
                     assay_present <- FALSE

                     if (length(object@diffexp) > 0) {
                       diffexp_present <- object@diffexp %>%
                         purrr::map(colnames) %>%
                         purrr::reduce(intersect)
                     }

                     if (!is.null(object@expression)) {
                       rowdata_present <- colnames(SummarizedExperiment::rowData(object@expression))
                       coldata_present <- colnames(SummarizedExperiment::colData(object@expression))
                       assay_present <- length(SummarizedExperiment::assays(object@expression)) > 0
                     }

                     status <- .plotRequirements %>%
                       dplyr::mutate(present = dplyr::case_when(origin == "diffexp" ~ column %in% diffexp_present,
                                                                origin == "rowData" ~ column %in% rowdata_present,
                                                                origin == "colData" ~ column %in% coldata_present,
                                                                origin == "diffexp_or_rowData" ~ column %in% diffexp_present | column %in% rowdata_present,
                                                                origin == "assay" ~ assay_present))

                     status <- status %>%
                       dplyr::mutate(plot = forcats::fct_inorder(plot)) %>%
                       dplyr::group_by(plot) %>%
                       dplyr::summarise(available = all(present[required]),
                                        missing_required = list(column[required & !present]),
                                        missing_optional = list(column[!required & !present]),
                                        .groups = "drop") %>%
                       dplyr::mutate(plot = as.character(plot))

                     return(status)
                   })

# Accessors
#' Access and replace the differential expression tables
#'
#' @param object An sPTMtracksData object.
#' @param contrast Optional. The name or position of a single table in the
#'   diffexp list. When NULL (the default), the whole list is used.
#' @param value A uniquely named list of data frames when contrast is NULL. When
#'   contrast is given, a single data frame to replace or add that table, or
#'   NULL to remove it. Replacing tables does not standardize them; run
#'   standardizeData() afterwards.
#'
#' @return `diffexp()` returns the named list of differential expression data
#'   frames, or one data frame when contrast is given. `diffexp<-` returns the
#'   updated sPTMtracksData object.
#'
#' @rdname diffexp
#' @export
#'
#' @examples
#' data(cptac_example)
#' obj <- standardizeData(do.call(sPTMtracksData, cptac_example))
#'
#' names(diffexp(obj))
#' head(diffexp(obj, "Tumor vs NAT"))
#'
#' # Add a second table (here a copy), then remove it again
#' diffexp(obj, "copy") <- diffexp(obj, "Tumor vs NAT")
#' names(diffexp(obj))
#' diffexp(obj, "copy") <- NULL
#' names(diffexp(obj))
methods::setGeneric(name = "diffexp", function(object, contrast = NULL) {
  methods::standardGeneric(f = "diffexp")
}, signature = "object")

#' @rdname diffexp
#' @export
methods::setGeneric("diffexp<-", function(object, contrast = NULL, value) {
  methods::standardGeneric("diffexp<-")
}, signature = "object")

#' @rdname diffexp
#' @aliases diffexp,sPTMtracksData-method
methods::setMethod(f = "diffexp", signature = "sPTMtracksData",
                   function(object, contrast = NULL) {

                     if (is.null(contrast)) {
                       return(object@diffexp)
                     }

                     if (length(contrast) != 1 || !(is.character(contrast) || is.numeric(contrast))) {
                       stop("contrast must be a single table name or position.", call. = FALSE)
                     }

                     if (is.character(contrast) && !(contrast %in% names(object@diffexp))) {
                       available <- glue::glue_collapse(names(object@diffexp), sep = ", ")
                       stop(glue::glue("No diffexp table named {contrast}. Available tables: {available}."), call. = FALSE)
                     }

                     if (is.numeric(contrast) && (contrast < 1 || contrast > length(object@diffexp))) {
                       stop(glue::glue("contrast must be between 1 and {length(object@diffexp)}."), call. = FALSE)
                     }

                     return(object@diffexp[[contrast]])
                   })

#' @rdname diffexp
#' @aliases diffexp<-,sPTMtracksData-method
methods::setMethod(f = "diffexp<-", signature = "sPTMtracksData",
                   function(object, contrast = NULL, value) {

                     if (is.null(contrast)) {
                       object@diffexp <- value
                     } else {
                       if (length(contrast) != 1 || !(is.character(contrast) || is.numeric(contrast))) {
                         stop("contrast must be a single table name or position.", call. = FALSE)
                       }

                       if (!is.null(value) && !is.data.frame(value)) {
                         stop("value must be a data frame, or NULL to remove the table.", call. = FALSE)
                       }

                       if (is.numeric(contrast) && (contrast < 1 || contrast > length(object@diffexp))) {
                         stop(glue::glue("contrast must be between 1 and {length(object@diffexp)}."), call. = FALSE)
                       }

                       if (is.null(value) && is.character(contrast) && !(contrast %in% names(object@diffexp))) {
                         stop(glue::glue("No diffexp table named {contrast} to remove."), call. = FALSE)
                       }

                       object@diffexp[[contrast]] <- value
                     }

                     methods::validObject(object)

                     return(object)
                   })

#' Access and replace the expression data
#'
#' @param object An sPTMtracksData object.
#' @param value A SummarizedExperiment, or NULL to remove the expression data.
#'   Replacing the object does not standardize it; run standardizeData()
#'   afterwards.
#'
#' @return `expressionSE()` returns the SummarizedExperiment, or NULL when no
#'   expression data was provided. `expressionSE<-` returns the updated
#'   sPTMtracksData object.
#'
#' @rdname expressionSE
#' @export
#'
#' @examples
#' data(cptac_example)
#' obj <- standardizeData(do.call(sPTMtracksData, cptac_example))
#'
#' expressionSE(obj)
#'
#' # Remove the expression data; the differential expression tables remain
#' expressionSE(obj) <- NULL
#' obj
methods::setGeneric(name = "expressionSE", function(object) {
  methods::standardGeneric("expressionSE")
})

#' @rdname expressionSE
#' @export
methods::setGeneric(name = "expressionSE<-", function(object, value) {
  methods::standardGeneric("expressionSE<-")
})

#' @rdname expressionSE
#' @aliases expressionSE,sPTMtracksData-method
methods::setMethod(f = "expressionSE", signature = "sPTMtracksData",
                   function(object) {
                     return(object@expression)
                   })

#' @rdname expressionSE
#' @aliases expressionSE<-,sPTMtracksData-method
methods::setMethod(f = "expressionSE<-", signature = "sPTMtracksData",
                   function(object, value) {
                     object@expression <- value
                     methods::validObject(object)

                     return(object)
                   })

# Show
#' @rdname sPTMtracksData-class
#' @aliases show,sPTMtracksData-method
#'
#' @param object An sPTMtracksData object.
#'
#' @return `show()` prints a summary of the object and returns NULL invisibly.
#'
#' @export
#'
#' @examples
#' data(cptac_example)
#' obj <- standardizeData(do.call(sPTMtracksData, cptac_example))
#' obj
methods::setMethod(f = "show", signature = "sPTMtracksData",
                   function(object) {

                     diffexp_columns <- character()

                     if (length(object@diffexp) > 0) {
                       diffexp_columns <- object@diffexp %>%
                         lapply(colnames) %>%
                         purrr::reduce(intersect)
                     }

                     cat("class:", S4Vectors::classNameForDisplay(object), "\n")
                     S4Vectors::coolcat("diffexp tables(%d): %s\n", as.character(names(object@diffexp)))
                     S4Vectors::coolcat("diffexp columns(%d): %s\n", diffexp_columns)

                     if (is.null(object@expression)) {
                       cat("expression: none\n")
                     } else {
                       cat("expression:", nrow(object@expression), "features x", ncol(object@expression), "samples\n")
                       S4Vectors::coolcat("feature annotation(%d): %s\n", colnames(SummarizedExperiment::rowData(object@expression)))
                       S4Vectors::coolcat("sample annotation(%d): %s\n", colnames(SummarizedExperiment::colData(object@expression)))
                     }

                     available <- availablePlots(object)
                     S4Vectors::coolcat("plots available(%d): %s\n", available$plot[available$available])

                     return(invisible(NULL))
                   })

# Global variables
#' @importFrom utils globalVariables
#' @noRd
utils::globalVariables(c("GlycanList", "ID", "adj.P.Val", "column", "description", "direction",
                         "end", "gene", "glycoform_label", "glycoid", "group", "is_hit", "is_sig",
                         "label", "logFC", "mean_logFC", "n_glycoforms", "n_hit_sites",
                         "n_sig_glycoforms", "n_sites", "present", "protein", "protein_site",
                         "required", "res_row", "start", "top_glycoforms_text", "type",
                         "HexNAc", "Hex", "Fuc", "NeuAc", "NeuGc", "count", "residue", "x", "y",
                         "From", "Entry", "Reviewed", "ensembl_protein_id", "uniprot_id", "reviewed", "n_features", ".data", "original_id"))
