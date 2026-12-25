
.residueColors <- c(HexNAc = "#0072BC", Hex = "#00A651", Fuc = "#ED1C24", NeuAc = "#A54399", NeuGc = "#4AA8D8")

#' Fetch a UniProt record
#'
#' Retrieves the UniProt entry of a protein through the UniProt REST service.
#' Needs an internet connection.
#'
#' @param accession UniProt accession, for example "P04233".
#'
#' @return A list with the parsed JSON record, as used by
#'   \code{\link{plot_protein_sites_interactive}}.
#'
#' @export
get_uniprot_record <- function(accession) {
  record <- httr::GET(url = glue::glue("https://rest.uniprot.org/uniprotkb/{accession}.json")) %>%
    httr::content()

  return(record)
}

#' Volcano plot of one comparison
#'
#' Plots the log fold change against the adjusted p-value of every glycoform
#' in one comparison and highlights the glycoforms of one protein.
#'
#' @param accession UniProt accession of the protein to highlight.
#' @param res_data Data frame of one comparison with the standardized columns
#'   `adj.P.Val`, `logFC` and `protein`. The columns `gene`, `protein_site` and
#'   `GlycanList` are added to the hover text when present. See
#'   \code{\link{standardizeData}} and \code{\link{diffexp}}.
#' @param fc_thresh Absolute log fold-change threshold, drawn as dashed lines.
#' @param p_thresh Adjusted p-value threshold, drawn as a dashed line.
#' @param metadata_cols Optional character vector of further columns of
#'   `res_data` to show in the hover text. Names that are not found are ignored
#'   with a warning.
#'
#' @return A plotly object.
#'
#' @export
#' @examples
#' data(cptac_example)
#' obj <- standardizeData(do.call(sPTMtracksData, cptac_example))
#' res_data <- diffexp(obj, "Tumor vs NAT")
#'
#' p <- plot_volcano(res_data$protein[1], res_data = res_data,
#'                   fc_thresh = 1, p_thresh = 0.2)
#' if (interactive()) p
plot_volcano <- function(accession, res_data, fc_thresh = 1, p_thresh = 0.2,
                         metadata_cols = NULL) {
  missing_metadata_cols <- setdiff(metadata_cols, names(res_data))
  if (length(missing_metadata_cols) > 0) {
    missing_list <- glue::glue_collapse(missing_metadata_cols, sep = ", ")
    warning(glue::glue("The following metadata columns were not found in res_data and will be ignored: {missing_list}"),
            call. = FALSE)
  }

  metadata_cols <- intersect(metadata_cols, names(res_data))

  hover_spec <- tibble::tibble(column = c("protein", "gene", "protein_site", "GlycanList", metadata_cols, "logFC", "adj.P.Val"),
                               label = c("Protein", "Gene", "Site", "Glycans", metadata_cols, "logFC", "adj.P.Val"),
                               expr = c("protein", "gene", "protein_site", "GlycanList", glue::glue("`{metadata_cols}`"), "round(logFC, 3)", "signif(adj.P.Val, 3)")) %>%
    dplyr::filter(column %in% names(res_data)) %>%
    dplyr::distinct(column, .keep_all = TRUE) %>%
    dplyr::mutate(piece = glue::glue("{label}: {{{expr}}}"))
  hover_template <- glue::glue_collapse(hover_spec$piece, sep = "<br>")

  plot_data <- res_data %>%
    dplyr::select(protein, logFC, adj.P.Val, dplyr::any_of(hover_spec$column))

  plot_data <- plot_data %>%
    dplyr::mutate(neglogP = -log10(adj.P.Val),
                  fc_flag = abs(logFC) >= fc_thresh,
                  p_flag = adj.P.Val <= p_thresh,
                  group = dplyr::case_when(fc_flag & p_flag ~ "both",
                                           fc_flag & !p_flag ~ "log2FC",
                                           p_flag & !fc_flag ~ "p-value",
                                           TRUE ~ "none"),
                  hover = glue::glue(hover_template))

  cols <- c("none" = "#4C4C4C",
            "log2FC" = "#9BC495",
            "p-value" = "#4967DA",
            "both" = "#E78582")

  main_plot <- plotly::plot_ly(data = plot_data,
                               x = ~logFC, y = ~neglogP,
                               type = "scatter", mode = "markers",
                               marker = list(size = 6, opacity = 1, color = cols[plot_data$group]),
                               text = ~hover,
                               name = "all", showlegend = FALSE,
                               hovertemplate = glue::glue("<b>%{{text}}</b>",
                                                          "<br>logFC: %{{x:.3f}}",
                                                          "<br>-log10(adj.P.Val): %{{y:.3g}}",
                                                          "<extra></extra>")) %>%
    plotly::add_trace(data = plot_data %>% dplyr::filter(protein == accession),
                      x = ~logFC, y = ~neglogP,
                      type = "scatter", mode = "markers",
                      marker = list(size = 10, color = "#E41A1C",
                                    line = list(width = 1, color = "black")),
                      showlegend = FALSE) %>%
    plotly::layout(xaxis = list(title = list(text = "log<sub>2</sub>(Fold Change)", font = list(family = "Arial", bold = TRUE)),
                                showline = TRUE,
                                ticks = "outside",
                                range = c(-max(abs(plot_data$logFC), na.rm = TRUE),
                                          max(abs(plot_data$logFC), na.rm = TRUE))),
                   yaxis = list(title = list(text = "-log<sub>10</sub>(adj. P-value)", font = list(family = "Arial", bold = TRUE)),
                                showline = TRUE,
                                ticks = "outside"),
                   shapes = list(list(type = "line", x0 = -fc_thresh, x1 = -fc_thresh, y0 = 0, y1 = 1,
                                      xref = "x", yref = "paper",
                                      line = list(dash = "dash", color = "black")),
                                 list(type = "line", x0 = fc_thresh, x1 = fc_thresh, y0 = 0, y1 = 1,
                                      xref = "x", yref = "paper",
                                      line = list(dash = "dash", color = "black")),
                                 list(type = "line", x0 = -max(abs(plot_data$logFC), na.rm = TRUE), x1 = max(abs(plot_data$logFC), na.rm = TRUE),
                                      y0 = -log10(p_thresh), y1 = -log10(p_thresh),
                                      xref = "x", yref = "y", line = list(dash = "dash", color = "black"))),
                   annotations = list(list(x = 0, y = -log10(p_thresh),
                                           xref = "x", yref = "y", text = "", showarrow = FALSE)))

  return(main_plot)
}

#' Heatmap of the glycoforms of one protein
#'
#' Shows the abundance of each glycoform of a protein across samples, scaled
#' within each row, with the sample groups, and the glycan composition when
#' available.
#'
#' @param accession UniProt accession of the protein.
#' @param expression_se A SummarizedExperiment with the standardized feature
#'   annotation (`protein`, `ID`) and sample annotation (`sample`, `group`). The
#'   first assay is used. See \code{\link{expressionSE}}.
#' @param res_data Optional data frame of one comparison, with row names
#'   matching the feature names of `expression_se`. When given, significant
#'   glycoforms are marked and rows can be sorted by `adj.P.Val` and `logFC`.
#' @param fc_thresh Absolute log fold-change threshold used to mark significant
#'   rows.
#' @param p_thresh Adjusted p-value threshold used to mark significant rows.
#' @param sort_by Character vector of the columns to sort the rows by, in order.
#'   Any of "adj.P.Val", "logFC", "protein_site", "HexNAc", "Hex", "Fuc",
#'   "NeuAc" and "NeuGc". Columns that are not available are ignored.
#' @param sort_desc Sort in descending order when TRUE.
#' @param residue_ranges Optional named list restricting the monosaccharide
#'   counts, for example `list(Fuc = c(1, Inf), NeuAc = c(0, 2))`.
#' @param show_sample_names Show the sample names above the columns when TRUE.
#'
#' @return A plotly object, or NULL when no glycoform of the protein remains.
#'
#' @export
#' @examples
#' data(cptac_example)
#' obj <- standardizeData(do.call(sPTMtracksData, cptac_example))
#' res_data <- diffexp(obj, "Tumor vs NAT")
#'
#' p <- plot_protein_heatmap(res_data$protein[1], expression_se = expressionSE(obj),
#'                           res_data = res_data, fc_thresh = 1, p_thresh = 0.2,
#'                           sort_by = "logFC", sort_desc = TRUE)
#' if (interactive()) p
plot_protein_heatmap <- function(accession, expression_se, res_data = NULL, fc_thresh = 1, p_thresh = 0.2,
                                 sort_by = "adj.P.Val", sort_desc = FALSE, residue_ranges = NULL, show_sample_names = TRUE) {
  sample_meta <- SummarizedExperiment::colData(expression_se) %>%
    as.data.frame(optional = TRUE) %>%
    dplyr::select(sample, group, dplyr::any_of("group_colors"))

  if (!"group_colors" %in% colnames(sample_meta)) {
    group_levels <- unique(as.character(sample_meta$group))
    group_palette <- stats::setNames(grDevices::hcl.colors(length(group_levels), palette = "Dark 3"), group_levels)

    sample_meta <- sample_meta %>%
      dplyr::mutate(group_colors = unname(group_palette[as.character(group)]))
  }

  sample_cols <- intersect(sample_meta$sample, colnames(expression_se))

  plot_data <- SummarizedExperiment::rowData(expression_se) %>%
    as.data.frame(optional = TRUE) %>%
    tibble::rownames_to_column(var = "glycoid") %>%
    dplyr::select(glycoid, protein, ID, dplyr::any_of(c("GlycanList", "protein_site"))) %>%
    dplyr::filter(protein == accession)

  if (nrow(plot_data) == 0) return(NULL)

  if (!is.null(res_data)) {
    plot_data <- plot_data %>%
      dplyr::mutate(res_row = match(glycoid, rownames(res_data)))

    plot_data <- plot_data %>%
      dplyr::mutate(logFC = res_data$logFC[res_row],
                    adj.P.Val = res_data$adj.P.Val[res_row])

    if (!"GlycanList" %in% colnames(plot_data) && "GlycanList" %in% names(res_data)) {
      plot_data <- plot_data %>%
        dplyr::mutate(GlycanList = res_data$GlycanList[res_row])
    }

    if (!"protein_site" %in% colnames(plot_data) && "protein_site" %in% names(res_data)) {
      plot_data <- plot_data %>%
        dplyr::mutate(protein_site = res_data$protein_site[res_row])
    }
  }

  has_glycans <- "GlycanList" %in% colnames(plot_data)

  # Parses both "HexNAc(4)Hex(5)Fuc(1)NeuAc(2)" and "N4H5F1S2G0" style strings
  if (has_glycans) {
    plot_data <- plot_data %>%
      dplyr::mutate(HexNAc = stringr::str_extract(GlycanList, "(?<=HexNAc\\()\\d+|(?<=N)\\d+"),
                    Hex = stringr::str_extract(GlycanList, "(?<=Hex\\()\\d+|(?<=H)\\d+"),
                    Fuc = stringr::str_extract(GlycanList, "(?<=Fuc\\()\\d+|(?<=F)\\d+"),
                    NeuAc = stringr::str_extract(GlycanList, "(?<=NeuAc\\()\\d+|(?<=S)\\d+"),
                    NeuGc = stringr::str_extract(GlycanList, "(?<=NeuGc\\()\\d+|(?<=G)\\d+")) %>%
      dplyr::mutate(dplyr::across(c(HexNAc, Hex, Fuc, NeuAc, NeuGc), as.integer)) %>%
      dplyr::mutate(dplyr::across(c(HexNAc, Hex, Fuc, NeuAc, NeuGc), ~ tidyr::replace_na(.x, 0L)))
  }

  # Optional filters on residue counts, e.g. list(Fuc = c(1, Inf), NeuAc = c(0, 2))
  if (has_glycans && !is.null(residue_ranges)) {
    for (r in names(residue_ranges)) {
      plot_data <- plot_data %>%
        dplyr::filter(.data[[r]] >= residue_ranges[[r]][1],
                      .data[[r]] <= residue_ranges[[r]][2])
    }
  }

  if (nrow(plot_data) == 0) return(NULL)

  if ("protein_site" %in% colnames(plot_data)) {
    plot_data <- plot_data %>%
      dplyr::mutate(protein_site = as.integer(protein_site))
  }
  # Sort by one or more of: adj.P.Val, logFC, HexNAc, Hex, Fuc, NeuAc, NeuGc (those that exist)
  sort_by <- intersect(sort_by, colnames(plot_data))

  if (length(sort_by) > 0) {
    plot_data <- plot_data %>%
      dplyr::arrange(dplyr::across(dplyr::all_of(sort_by), ~ .x * dplyr::if_else(sort_desc, -1, 1)),
                     dplyr::across(dplyr::any_of("adj.P.Val")))
  }

  mat_unscaled <- SummarizedExperiment::assay(expression_se, 1)[plot_data$glycoid, sample_cols, drop = FALSE]
  rownames(mat_unscaled) <- plot_data$ID

  mat <- t(scale(t(mat_unscaled), center = TRUE, scale = TRUE))
  mat[is.nan(mat)] <- 0
  # mat <- mat_unscaled
  limit <- max(abs(mat), na.rm = TRUE)
  if (!is.finite(limit) || limit == 0) limit <- 1

  sig_flags <- rep(FALSE, nrow(plot_data))

  if (!is.null(res_data)) {
    sig_flags <- plot_data$adj.P.Val <= p_thresh & abs(plot_data$logFC) >= fc_thresh
    sig_flags[is.na(sig_flags)] <- FALSE
  }

  row_labels <- rownames(mat)

  group_colors <- sample_meta %>%
    dplyr::slice(match(colnames(mat), sample)) %>%
    dplyr::pull(group_colors)

  group_colors[is.na(group_colors)] <- "#BDBDBD"
  group_color_levels <- unique(group_colors)
  group_index <- match(group_colors, group_color_levels)
  n_groups <- length(group_color_levels)

  group_names <- as.character(sample_meta$group[match(colnames(mat), sample_meta$sample)])
  group_names[is.na(group_names)] <- "Unknown"
  group_runs <- rle(group_names)
  run_ends <- cumsum(group_runs$lengths)
  run_starts <- run_ends - group_runs$lengths + 1
  run_centers <- (run_starts + run_ends) / 2

  run_rgb <- grDevices::col2rgb(group_colors[run_starts])
  run_luminance <- 0.299 * run_rgb["red", ] + 0.587 * run_rgb["green", ] + 0.114 * run_rgb["blue", ]
  run_text_colors <- ifelse(run_luminance > 150, "black", "white")

  # Label only runs wide enough to hold their name
  labeled_runs <- which(group_runs$lengths >= max(1, 0.03 * ncol(mat)))

  group_annotations <- lapply(labeled_runs, function(i) {
    list(x = run_centers[i], y = 0.945,
         text = group_runs$values[i],
         xref = "x", yref = "paper",
         showarrow = FALSE,
         font = list(color = run_text_colors[i], size = 10),
         xanchor = "center", yanchor = "middle")
  })

  group_scale <- unlist(lapply(seq_len(n_groups), function(i) {
    list(list((i - 1) / n_groups, group_color_levels[i]),
         list(i / n_groups, group_color_levels[i]))
  }), recursive = FALSE)

  x_annotations <- list()
  if (show_sample_names) {
    x_annotations <- lapply(seq_along(colnames(mat)), function(i) {
      list(x = i, y = min(1.002, 1 + 6 / nrow(mat)),
           text = colnames(mat)[i],
           xref = "x", yref = "paper",
           showarrow = FALSE,
           textangle = -90,
           font = list(color = group_colors[i], size = 11),
           xanchor = "center", yanchor = "bottom")
    })
  }

  # SNFG-style symbol panel, drawn to the left of the heatmap in the same coordinate system
  residue_levels <- c("HexNAc", "Hex", "Fuc", "NeuAc", "NeuGc")
  snfg_symbols <- c(HexNAc = "square", Hex = "circle", Fuc = "triangle-up", NeuAc = "diamond", NeuGc = "diamond-wide")
  snfg_colors <- .residueColors

  keep_residues <- character()

  if (has_glycans) {
    keep_residues <- residue_levels[colSums(plot_data[, residue_levels, drop = FALSE]) > 0]
  }

  if (has_glycans && length(keep_residues) == 0) {
    warning("GlycanList was found but no glycan residues could be parsed; the glycan symbol panel will not be drawn.", call. = FALSE)
  }

  n_res <- length(keep_residues)
  sp <- if (n_res > 0) 0.25 * ncol(mat) / (n_res + 0.6) else 0

  sym_df <- if (n_res > 0) {
    plot_data %>%
      dplyr::mutate(y = rev(seq_len(dplyr::n()))) %>%
      dplyr::select(ID, GlycanList, y, dplyr::all_of(keep_residues)) %>%
      tidyr::pivot_longer(dplyr::all_of(keep_residues), names_to = "residue", values_to = "count") %>%
      dplyr::filter(count > 0) %>%
      dplyr::mutate(residue = factor(residue, levels = keep_residues)) %>%
      dplyr::mutate(x = (as.integer(residue) - (n_res + 1)) * sp)
  } else {
    data.frame()
  }

  sym_annotations <- lapply(seq_along(keep_residues), function(k) {
    list(x = (k - (n_res + 1)) * sp, y = min(1.002, 1 + 6 / nrow(mat)),
         text = keep_residues[k],
         xref = "x", yref = "paper",
         showarrow = FALSE,
         textangle = -90,
         font = list(color = snfg_colors[[keep_residues[k]]], size = 11),
         xanchor = "center", yanchor = "bottom")
  })

  xaxis_args <- list(showticklabels = FALSE, side = "top", automargin = TRUE, zeroline = FALSE, showline = FALSE)

  if (n_res > 0) {
    xaxis_args$range <- c(-(n_res + 0.6) * sp, ncol(mat) + 0.5)
  }

  mat_unscaled_rev <- mat_unscaled[nrow(mat_unscaled):1, , drop = FALSE]
  main_plot <- heatmaply::heatmaply(mat,
                                    colors = rev(RColorBrewer::brewer.pal(n = 7, name = "RdYlBu")),
                                    limits = c(-limit, limit),
                                    dendrogram = "none",
                                    main = "",
                                    show_dendrogram = c(FALSE, FALSE),
                                    grid_color = NA,
                                    plot_method = "plotly",
                                    height = max(400, nrow(mat) * 30)) %>%
    plotly::style(customdata = mat_unscaled_rev,
                  hovertemplate = "Row: %{y}<br>Col: %{x}<br>Intensity: %{customdata:.3f}<extra></extra>")

  if (nrow(sym_df) > 0) {
    main_plot <- main_plot %>%
      plotly::add_trace(data = sym_df,
                        x = ~x, y = ~y,
                        type = "scatter", mode = "markers+text",
                        color = ~residue, colors = snfg_colors[keep_residues],
                        symbol = ~residue, symbols = unname(snfg_symbols[keep_residues]),
                        text = ~count, textposition = "middle center",
                        textfont = list(color = "white", size = 10),
                        marker = list(size = 19, line = list(color = "grey20", width = 1)),
                        cliponaxis = FALSE,
                        hovertext = ~glue::glue("{ID}<br>{GlycanList}"), hoverinfo = "text",
                        showlegend = FALSE, inherit = FALSE)
  }

  main_plot <- main_plot %>%
    plotly::add_trace(type = "heatmap",
                      x = seq_len(ncol(mat)), y = "Group", z = matrix(group_index, nrow = 1),
                      colorscale = group_scale,
                      zmin = 0.5, zmax = n_groups + 0.5,
                      showscale = FALSE,
                      text = matrix(as.character(sample_meta$group[match(colnames(mat), sample_meta$sample)]), nrow = 1),
                      hoverinfo = "text",
                      xaxis = "x", yaxis = "y2",
                      xgap = 0, ygap = 0,
                      inherit = FALSE)

  # panel_shapes <- list()
  #
  # if (n_res > 0) {
  #   panel_shapes <- list(list(type = "rect",
  #                             x0 = -(n_res + 0.5) * sp, x1 = -0.5 * sp,
  #                             y0 = 0.5, y1 = nrow(mat) + 0.5,
  #                             xref = "x", yref = "y",
  #                             fillcolor = "rgba(0,0,0,0)",
  #                             line = list(color = "grey60", width = 1),
  #                             layer = "above"))
  # }

  if (n_res > 0) {
    panel_x <- c(-(n_res + 0.5) * sp,
                 -0.5 * sp,
                 -0.5 * sp,
                 -(n_res + 0.5) * sp,
                 -(n_res + 0.5) * sp)

    panel_y <- c(0.5,
                 0.5,
                 nrow(mat) + 0.5,
                 nrow(mat) + 0.5,
                 0.5)

    main_plot <- main_plot %>%
      plotly::add_trace(x = panel_x, y = panel_y,
                        type = "scatter", mode = "lines",
                        line = list(color = "black", width = 1),
                        hoverinfo = "skip",
                        showlegend = FALSE,
                        inherit = FALSE)
  }

  main_plot <- main_plot %>%
    plotly::layout(title = list(text = glue::glue("{accession}"),
                                x = 0.25, y = 0.98,
                                xanchor = "left"),
                   autosize=TRUE,
                   margin = list(t = 100),
                   xaxis = xaxis_args,
                   # shapes = panel_shapes,
                   yaxis = list(domain = c(0, 0.91),
                                showgrid = FALSE,
                                zeroline = FALSE,
                                ticktext = dplyr::if_else(sig_flags, as.character(glue::glue("<b>* {row_labels}</b>")), row_labels),
                                tickvals = rev(seq_len(nrow(mat))),
                                tickmode = "array"),
                   yaxis2 = list(domain = c(0.92, 0.97),
                                 anchor = "x",
                                 showticklabels = FALSE, showgrid = FALSE,
                                 zeroline = FALSE, fixedrange = TRUE),
                   annotations = c(x_annotations, sym_annotations, group_annotations),
                   coloraxis = list(colorbar = list(title = "Z-score")))

  return(main_plot)
}

parse_protein_summary <- function(prot_info) {
  return(list(protein_name = prot_info$proteinDescription$recommendedName$fullName$value,
              gene_name = prot_info$genes[[1]]$geneName$value,
              uniprot_id = prot_info$primaryAccession,
              function_text = prot_info$comments %>%
                purrr::keep(\(c) identical(c$commentType, "FUNCTION")) %>%
                purrr::pluck(1, "texts", 1, "value", .default = NULL)))
}

#' AlphaFold structure with the glycosites marked
#'
#' Shows the AlphaFold model of a protein coloured by model confidence, with
#' each glycosite drawn as a sphere coloured by direction of change. The model
#' is of the unmodified protein.
#'
#' @param accession UniProt accession of the protein.
#' @param site_summary Site summary of one comparison, from
#'   \code{\link{siteSummaries}} with the `contrast` argument.
#'
#' @return An NGLVieweR object.
#'
#' @export
#' @examples
#' data(cptac_example)
#' obj <- standardizeData(do.call(sPTMtracksData, cptac_example))
#' accession <- diffexp(obj, "Tumor vs NAT")$protein[1]
#' site_summary <- siteSummaries(obj, contrast = "Tumor vs NAT")
#'
#' \donttest{
#' # Needs an internet connection
#' v <- view_alphafold(accession, site_summary)
#' if (interactive()) v
#' }
view_alphafold <- function(accession, site_summary) {
  site_summary <- site_summary %>%
    dplyr::select(protein, protein_site, is_hit, mean_logFC, direction)

  meta <- httr2::request(glue::glue("https://alphafold.ebi.ac.uk/api/prediction/{accession}")) %>%
    httr2::req_perform() %>%
    httr2::resp_body_json()

  pdb_url <- meta[[1]]$pdbUrl
  sequence   <- meta[[1]]$uniprotSequence

  pdb_string <- httr2::request(pdb_url) %>%
    httr2::req_user_agent("sPTMTracks/0.1.0") %>%
    httr2::req_perform() %>%
    httr2::resp_body_string()

  plot_data <- site_summary %>%
    dplyr::filter(protein == accession) %>%
    dplyr::mutate(protein_site = as.integer(protein_site),
                  aa = stringr::str_sub(sequence, protein_site, protein_site),
                  site_label = glue::glue("{aa}{protein_site}"),
                  mean_logFC = dplyr::if_else(is_hit, mean_logFC, 0)) %>%
    dplyr::mutate(resno = protein_site,
                  color = dplyr::case_when(direction == "up" ~ "#d73027",
                                           direction == "down" ~ "#4575b4",
                                           TRUE ~ "#b0b0b0"))

  main_plot <- NGLVieweR::NGLVieweR(data = pdb_string, format = "pdb") %>%
    NGLVieweR::stageParameters(backgroundColor = "white") %>%
    NGLVieweR::setQuality(quality = "high") %>%
    NGLVieweR::setSpin(spin = FALSE) %>%
    NGLVieweR::addRepresentation(type = "cartoon",
                                 param = list(name = "cartoon", colorScheme = "bfactor", opacity = 1))

  # add a ball+stick sphere at each glycosite Cα
  for (i in seq_len(nrow(plot_data))) {
    main_plot <- main_plot %>%
      NGLVieweR::addRepresentation(type = "spacefill",
                                   param = list(name = glue::glue("site_{plot_data$protein_site[i]}"),
                                                sele = glue::glue("{plot_data$protein_site[i]} and .CA"),
                                                colorValue = plot_data$color[i],
                                                colorScheme = "uniform",
                                                radius = 1.5))
  }

  return(main_plot)
}

#' Lollipop plot of the glycosites of one protein
#'
#' Shows the site-level change along the protein sequence, with UniProt
#' topology and annotation tracks.
#'
#' @param prot_info The UniProt record of the protein, from
#'   \code{\link{get_uniprot_record}}.
#' @param site_summary Site summary of one comparison, from
#'   \code{\link{siteSummaries}} with the `contrast` argument.
#' @param sig_genes Significant glycoforms of the same comparison, from
#'   \code{\link{sigGenesList}} with the `contrast` argument.
#'
#' @return A plotly object.
#'
#' @export
#' @examples
#' data(cptac_example)
#' obj <- standardizeData(do.call(sPTMtracksData, cptac_example))
#' accession <- diffexp(obj, "Tumor vs NAT")$protein[1]
#'
#' site_summary <- siteSummaries(obj, contrast = "Tumor vs NAT")
#' sig_genes <- sigGenesList(obj, contrast = "Tumor vs NAT")
#'
#' \donttest{
#' # Needs an internet connection
#' prot_info <- get_uniprot_record(accession)
#' p <- plot_protein_sites_interactive(prot_info, site_summary, sig_genes)
#' if (interactive()) p
#' }
plot_protein_sites_interactive <- function(prot_info, site_summary, sig_genes) {
  sig_genes <- sig_genes %>%
    dplyr::select(protein, protein_site, logFC, adj.P.Val, GlycanList)

  site_summary <- site_summary %>%
    dplyr::select(protein, protein_site, is_hit, mean_logFC, n_sig_glycoforms, n_glycoforms, direction)

  # fetch from UniProt
  accession <- prot_info$primaryAccession
  sequence   <- prot_info$sequence$value
  seq_length <- prot_info$sequence$length
  gene_name  <- prot_info$genes[[1]]$geneName$value
  prot_name  <- prot_info$proteinDescription$recommendedName$fullName$value

  # parse features
  features_df <- purrr::map_dfr(prot_info$features, ~ data.frame(type = .x$type,
                                                                 description = .x$description,
                                                                 start = .x$location$start$value,
                                                                 end = .x$location$end$value))

  track1_types <- c("Signal", "Transmembrane", "Chain")
  track2_types <- c("Glycosylation", "Disulfide bond", "Binding site", "Motif", "Modified residue")
  track1_colors <- c("Signal" = "#b2abd2", "Chain" = "#aec7e8",
                     "Transmembrane" = "#d6604d")
  track2_colors <- c("Glycosylation" = "#4575b4", "Disulfide bond" = "#d73027", "Modified residue" = "green",
                     "Binding site" = "#f46d43", "Motif" = "#74add1")

  track1 <- features_df %>% dplyr::filter(type %in% track1_types)
  track2_other <- features_df %>% dplyr::filter(type %in% track2_types & type != "Disulfide bond")
  track2_disulfide <- features_df %>% dplyr::filter(type == "Disulfide bond")

  top_glycoforms <- sig_genes %>%
    dplyr::filter(protein == accession) %>%
    dplyr::mutate(protein_site = as.integer(protein_site)) %>%
    dplyr::group_by(protein_site) %>%
    dplyr::slice_min(adj.P.Val, n = 2, with_ties = FALSE) %>%
    dplyr::mutate(glycoform_label = glue::glue("{GlycanList} (logFC={round(logFC, 2)}, adj.P={round(adj.P.Val, 3)})")) %>%
    dplyr::summarise(top_glycoforms_text = glue::glue_collapse(glycoform_label, sep = "<br>") %>% as.character(), .groups = "drop")

  # plot data
  plot_data <- site_summary %>%
    dplyr::filter(protein == accession) %>%
    dplyr::mutate(protein_site = as.integer(protein_site),
                  aa = stringr::str_sub(sequence, protein_site, protein_site),
                  site_label = glue::glue("{aa}{protein_site}"),
                  mean_logFC = dplyr::if_else(is_hit, mean_logFC, 0)) %>%
    dplyr::left_join(top_glycoforms, by = "protein_site") %>%
    dplyr::mutate(top_glycoforms_text = tidyr::replace_na(top_glycoforms_text, "None")) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(overlapping_features = features_df %>%
                    dplyr::filter(start <= protein_site & end >= protein_site) %>%
                    dplyr::mutate(label = dplyr::if_else(description == "", type, as.character(glue::glue("{type}: {description}")))) %>%
                    dplyr::pull(label) %>%
                    glue::glue_collapse(sep = "<br>") %>%
                    as.character()) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(hover_text = glue::glue("<b>{site_label}</b><br>",
                                          "Mean logFC: {round(mean_logFC, 3)}<br>",
                                          "Sig glycoforms: {n_sig_glycoforms} / {n_glycoforms}<br>",
                                          "Direction: {direction}<br>",
                                          "<br><b>Top glycoforms:</b><br>{top_glycoforms_text}<br>",
                                          "<br><b>Features:</b><br>{overlapping_features}"))

  direction_colors <- c("#d73027", "#4575b4", "grey70")

  # --- plot 1: lollipop ---
  p1 <- plotly::plot_ly() %>%
    plotly::add_segments(x = 1, xend = seq_length, y = 0, yend = 0,
                         line = list(color = "grey40", width = 3),
                         showlegend = FALSE, hoverinfo = "none") %>%
    plotly::add_segments(data = plot_data,
                         x = ~protein_site, xend = ~protein_site,
                         y = 0, yend = ~mean_logFC,
                         line = list(color = "grey60", width = 1, dash = "dash"),
                         showlegend = FALSE, hoverinfo = "none") %>%
    plotly::add_markers(data = plot_data,
                        x = ~protein_site, y = ~mean_logFC,
                        color = ~direction, colors = direction_colors,
                        marker = list(size = 12, line = list(color = "white", width = 1.5)),
                        text = ~hover_text, hoverinfo = "text", name = ~direction) %>%
    plotly::add_text(data = plot_data,
                     x = ~protein_site, y = ~mean_logFC,
                     text = ~site_label,
                     textposition = ~ifelse(mean_logFC >= 0, "top center", "bottom center"),
                     textfont = list(size = 10, color = "black"),
                     showlegend = FALSE, hoverinfo = "none") %>%
    plotly::layout(yaxis = list(title = "Mean logFC", zeroline = TRUE),
                   xaxis = list(title = "", showticklabels = FALSE),
                   legend = list(title = list(text = "Direction")),
                   annotations = list(list(x = seq_length,
                                           y = 0,
                                           text = glue::glue("{seq_length} aa"),
                                           xanchor = "right",
                                           yanchor = "bottom",
                                           showarrow = FALSE,
                                           font = list(size = 11, color = "grey40"))))

  # --- plot 2: topology track ---
  p2 <- plotly::plot_ly()

  # backbone
  p2 <- p2 %>%
    plotly::add_segments(x = 1, xend = seq_length, y = 0.5, yend = 0.5,
                         line = list(color = "grey70", width = 2),
                         showlegend = FALSE, hoverinfo = "none")

  # one trace per feature type for legend
  for (ft in unique(track1$type)) {
    ft_data <- track1 %>% dplyr::filter(type == ft)
    for (i in seq_len(nrow(ft_data))) {
      row <- ft_data[i, ]
      hover <- ifelse(row$description == "", row$type,
                      glue::glue("{row$type}: {row$description}"))
      p2 <- p2 %>%
        plotly::add_polygons(x = c(row$start, row$end, row$end, row$start, row$start),
                             y = c(0.2, 0.2, 0.8, 0.8, 0.2),
                             color = I(track1_colors[[ft]]),
                             line = list(color = "black", width = 1),
                             text = hover,
                             hoverinfo = "text",
                             hoveron = "fills",
                             name = ft, legendgroup = ft, showlegend = (i == 1))
    }
  }

  p2 <- p2 %>%
    plotly::layout(yaxis = list(title = "Topology", showticklabels = FALSE,
                                range = c(0, 1), zeroline = FALSE),
                   xaxis = list(title = "", showticklabels = FALSE),
                   legend = list(title = list(text = "Feature")))

  # --- plot 3: site annotations track ---
  p3 <- plotly::plot_ly() %>%
    plotly::add_segments(x = 1, xend = seq_length, y = 0.5, yend = 0.5,
                         line = list(color = "grey70", width = 2),
                         showlegend = FALSE, hoverinfo = "none")

  # other point features
  if (nrow(track2_other) > 0) {
    for (ft in unique(track2_other$type)) {
      ft_data <- track2_other %>% dplyr::filter(type == ft)
      p3 <- p3 %>%
        plotly::add_markers(data = ft_data,
                            x = ~((start + end) / 2), y = 0.5,
                            marker = list(color = track2_colors[[ft]], size = 10, symbol = "diamond"),
                            name = ft,
                            legendgroup = ft,
                            text = ~ifelse(description == "", type, glue::glue("{type}: {description}")),
                            hoverinfo = "text")
    }
  }

  # disulfide bond arcs as bezier via many segments
  if (nrow(track2_disulfide) > 0) {
    first_disulfide <- TRUE
    for (i in seq_len(nrow(track2_disulfide))) {
      row <- track2_disulfide[i, ]
      # generate arc points
      t_seq <- seq(0, 1, length.out = 50)
      arc_x <- row$start + (row$end - row$start) * t_seq
      arc_y <- 0.5 + ((row$end - row$start) / (seq_length * 0.2)) * sin(pi * t_seq)
      hover_txt <- glue::glue("Disulfide bond: {row$start}-{row$end}")
      p3 <- p3 %>%
        plotly::add_lines(x = arc_x, y = arc_y,
                          line = list(color = "#d73027", width = 2),
                          name = "Disulfide bond",
                          legendgroup = "Disulfide bond", showlegend = first_disulfide,
                          text = hover_txt, hoverinfo = "text")
      first_disulfide <- FALSE
    }
  }

  p3 <- p3 %>%
    plotly::layout(yaxis = list(title = "Annotations", showticklabels = FALSE,
                                range = c(0, 2), zeroline = FALSE),
                   xaxis = list(title = "Sequence position"),
                   legend = list(title = list(text = "Annotation")))

  # combine with subplot
  plotly::subplot(p1, p2, p3,
                  nrows = 3,
                  shareX = TRUE,
                  heights = c(0.6, 0.2, 0.2),
                  titleY = TRUE) %>%
    plotly::layout(title = glue::glue("{accession} - {gene_name} - {prot_name}"),
                   legend = list(tracegroupgap = 20))
}
