app_server <- function(sptm_data, volcano_metadata_cols = NULL) {
  plot_status <- availablePlots(sptm_data)
  available_plots <- plot_status$plot[plot_status$available]

  has_comparisons <- "diffexp_controls" %in% available_plots
  heatmap_row <- match("heatmap", plot_status$plot)
  has_glycan_info <- !("GlycanList" %in% plot_status$missing_optional[[heatmap_row]])

  diffexp_has_genes <- has_comparisons &&
    all(vapply(diffexp(sptm_data), function(df) all(c("gene", "protein") %in% colnames(df)), logical(1)))

  rowdata_has_genes <- !is.null(expressionSE(sptm_data)) &&
    all(c("gene", "protein") %in% colnames(SummarizedExperiment::rowData(expressionSE(sptm_data))))

  server <- function(input, output, session) {
    if (has_comparisons) {
      shiny::observe({
        comparisons <- sort(names(diffexp(sptm_data)))
        shinyWidgets::updatePickerInput(session = session, inputId = "comparison", choices = comparisons, selected = comparisons[[1]])
      })
    }

    res_data <- shiny::reactive({
      shiny::req(input$comparison)

      diffexp(sptm_data, input$comparison)
    })

    sig_genes <- shiny::reactive({
      shiny::req(input$comparison, input$fc_thresh, input$p_thresh)

      temp_df <- sigGenesList(sptm_data, pval_cutoff = input$p_thresh, logfc_cutoff = input$fc_thresh, contrast = input$comparison)

      temp_df
    })

    site_summary <- shiny::reactive({
      shiny::req(input$comparison, input$fc_thresh, input$p_thresh)

      temp_df <- siteSummaries(sptm_data, pval_cutoff = input$p_thresh, logfc_cutoff = input$fc_thresh, contrast = input$comparison)

      temp_df
    })

    prot_info <- shiny::reactive({
      shiny::req(input$accession)

      get_uniprot_record(input$accession)
    })

    sort_key <- shiny::reactiveVal("adj.P.Val")
    sort_desc <- shiny::reactiveVal(FALSE)
    n_samples <- if (is.null(expressionSE(sptm_data))) 0L else ncol(expressionSE(sptm_data))
    show_sample_names <- shiny::reactiveVal(n_samples <= 50)

    shiny::observeEvent(input$toggle_sample_names, {
      show_sample_names(!show_sample_names())
    })

    sort_labels <- c(adj.P.Val = "P-value", logFC = "logFC", protein_site = "Site", HexNAc = "HexNAc", Hex = "Hex", Fuc = "Fuc", NeuAc = "NeuAc", NeuGc = "NeuGc")
    lapply(names(sort_labels), function(key) {
      shiny::observeEvent(input[[as.character(glue::glue("sort_{key}"))]], {
        sort_key(key)
      })
    })

    shiny::observeEvent(input$sort_direction, {
      sort_desc(!sort_desc())
    })

    output$heatmap_sort_controls <- shiny::renderUI({
      key_colors <- c(adj.P.Val = "#495057", logFC = "#495057", protein_site = "#495057", .residueColors)

      show_key <- c(adj.P.Val = has_comparisons, logFC = has_comparisons, protein_site = has_comparisons,
                    HexNAc = has_glycan_info, Hex = has_glycan_info, Fuc = has_glycan_info,
                    NeuAc = has_glycan_info, NeuGc = has_glycan_info)
      shown_keys <- names(sort_labels)[show_key[names(sort_labels)]]

      sort_buttons <- lapply(shown_keys, function(key) {
        selected <- identical(sort_key(), key)
        fill_color <- if (selected) key_colors[[key]] else "white"
        text_color <- if (selected) "white" else key_colors[[key]]

        shiny::actionButton(inputId = as.character(glue::glue("sort_{key}")),
                            label = sort_labels[[key]],
                            class = "btn-sm",
                            style = glue::glue("background-color: {fill_color}; color: {text_color}; border: 1px solid {key_colors[[key]]}; font-size: 12px; padding: 2px 8px;"))
      })

      direction_label <- if (sort_desc()) "Descending \u2193" else "Ascending \u2191"

      shiny::div(style = "margin: 12px 0; display: flex; flex-wrap: wrap; align-items: center; gap: 4px;",
                 shiny::actionButton(inputId = "sort_direction", label = direction_label,
                                     class = "btn-sm",
                                     style = "min-width: 105px; margin-right: 8px; background-color: white; color: #495057; border: 1px solid #495057; font-size: 12px; padding: 2px 8px;"),
                 shiny::span("Sort by:", style = "font-size: 13px; font-weight: 600; margin-right: 4px;"),
                 sort_buttons,
                 shiny::actionButton(inputId = "toggle_sample_names",
                                     label = if (show_sample_names()) "Sample names: on" else "Sample names: off",
                                     class = "btn-sm",
                                     style = "min-width: 120px; margin-left: 12px; background-color: white; color: #495057; border: 1px solid #495057; font-size: 12px; padding: 2px 8px;"))
    })

    shiny::observe({
      shiny::req(res_data())

      max_fc <- max(abs(res_data()$logFC), na.rm = TRUE)
      shiny::updateSliderInput(session = session, inputId = "fc_thresh", max = ceiling(max_fc), value = min(1, max_fc))
    })

    if ("gene_selector" %in% available_plots) {
      if (diffexp_has_genes) {
        shiny::observeEvent(input$comparison, {
          gene_to_accession <- res_data() %>%
            dplyr::distinct(gene, protein) %>%
            dplyr::arrange(gene, protein)

          current_accession <- shiny::isolate(input$accession)
          selected_accession <- if (!is.null(current_accession) && current_accession %in% gene_to_accession$protein) {
            current_accession
          } else {
            gene_to_accession$protein[[1]]
          }

          shinyWidgets::updatePickerInput(session = session, inputId = "accession", label = "Gene",
                                          choices = stats::setNames(gene_to_accession$protein, gene_to_accession$gene),
                                          selected = selected_accession)
        })
      } else if (rowdata_has_genes) {
        shiny::observe({
          gene_to_accession <- SummarizedExperiment::rowData(expressionSE(sptm_data)) %>%
            as.data.frame(optional = TRUE) %>%
            dplyr::distinct(gene, protein) %>%
            dplyr::arrange(gene, protein)

          shinyWidgets::updatePickerInput(session = session, inputId = "accession", label = "Gene",
                                          choices = stats::setNames(gene_to_accession$protein, gene_to_accession$gene),
                                          selected = gene_to_accession$protein[[1]])
        })
      }
    }

    output$protein_plot <- plotly::renderPlotly({
      shiny::req(input$accession)
      plot_protein_sites_interactive(prot_info = prot_info(), site_summary = site_summary(), sig_genes = sig_genes())
    })

    output$volcano_plot <- plotly::renderPlotly({
      shiny::req(input$comparison, input$accession)
      plot_volcano(accession = input$accession, res_data = res_data(), fc_thresh = input$fc_thresh, p_thresh = input$p_thresh,
                   metadata_cols = volcano_metadata_cols)
    })

    output$alphafold_viewer <- NGLVieweR::renderNGLVieweR({
      shiny::req(input$accession)
      view_alphafold(accession = input$accession, site_summary = site_summary())
    })

    output$alphafold_legend <- shiny::renderUI({
      shiny::req(input$accession)
      htmltools::tags$div(style = "font-family: sans-serif; font-size: 12px; margin: 8px 12px; display: flex; align-items: center; gap: 16px;",
                          htmltools::tags$span(style = "font-weight: bold;",
                                               "Model confidence:"),
                          htmltools::tags$span(htmltools::tags$span(style = "display:inline-block; width:14px; height:14px; background:#2152CE; border-radius:2px; margin-right:4px; vertical-align:middle;"),
                                               "Very high (pLDDT > 90)"),
                          htmltools::tags$span(htmltools::tags$span(style = "display:inline-block; width:14px; height:14px; background:#7FC9EF; border-radius:2px; margin-right:4px; vertical-align:middle;"),
                                               "High (90 > pLDDT > 70)"),
                          htmltools::tags$span(htmltools::tags$span(style = "display:inline-block; width:14px; height:14px; background:#F9DC4D; border-radius:2px; margin-right:4px; vertical-align:middle;"),
                                               "Low (70 > pLDDT > 50)"),
                          htmltools::tags$span(htmltools::tags$span(style = "display:inline-block; width:14px; height:14px; background:#EE8453; border-radius:2px; margin-right:4px; vertical-align:middle;"),
                                               "Very low (pLDDT < 50)"))
    })

    output$func_annotation_card <- shiny::renderUI({
      shiny::req(input$accession)
      ann <- parse_protein_summary(prot_info = prot_info())

      shiny::div(style = "max-width: 700px;",
                 shiny::div(style = paste("background: #f8f9fa; border: 1px solid #dee2e6;",
                                          "border-radius: 8px; padding: 20px 24px;"),
                            shiny::div(style = "display: flex; justify-content: space-between; align-items: flex-start; margin-bottom: 16px;",
                                       shiny::div(shiny::h4(style = "margin: 0 0 4px 0; font-size: 16px;",
                                                            ann$protein_name),
                                                  shiny::span(style = "font-size: 13px; color: #6c757d; font-weight: 600;",
                                                              ann$gene_name)),
                                       shiny::tags$a(href = glue::glue("https://www.uniprot.org/uniprot/{ann$uniprot_id}"),
                                                     target = "_blank",
                                                     style  = "font-size: 12px; color: #0d6efd; white-space: nowrap; margin-left: 16px;",
                                                     ann$uniprot_id,
                                                     "\u2197")),
                            shiny::tags$hr(style = "margin: 0 0 16px 0; border-color: #dee2e6;"),
                            shiny::div(shiny::span(style = "font-size: 11px; font-weight: 600; text-transform: uppercase; letter-spacing: 0.05em; color: #6c757d;",
                                                   "Function"),
                                       shiny::p(style = "font-size: 14px; line-height: 1.6; margin: 6px 0 0 0; color: #212529;",
                                                if (is.null(ann$function_text)) "No functional annotation available." else ann$function_text))))
    })

    output$protein_heatmap <- plotly::renderPlotly({
      shiny::req(input$accession)
      plot_protein_heatmap(accession = input$accession,
                           expression_se = expressionSE(sptm_data),
                           res_data = if (has_comparisons) res_data() else NULL,
                           fc_thresh = input$fc_thresh,
                           p_thresh = input$p_thresh,
                           sort_by = sort_key(),
                           sort_desc = sort_desc(),
                           show_sample_names = show_sample_names())
    })
  }

  return(server)
}

#' Create the sPTMtracks Shiny app
#'
#' Builds the Shiny app for an sPTMtracksData object. The tabs and controls
#' shown depend on what the object contains, see availablePlots().
#'
#' @param sptm_data An sPTMtracksData object, after standardizeData().
#' @param dataset_name Name shown in the header of the app.
#' @param volcano_metadata_cols Optional character vector of additional
#'   differential expression columns to show in the hover text of the volcano
#'   plot.
#'
#' @return A Shiny app object. Launch it with shiny::runApp().
#'
#' @export
#' @examples
#' data(cptac_example)
#' obj <- standardizeData(do.call(sPTMtracksData, cptac_example))
#' app <- run_app(obj, dataset_name = "CPTAC PDAC example")
#'
#' if (interactive()) {
#'   shiny::runApp(app)
#' }
run_app <- function(sptm_data, dataset_name, volcano_metadata_cols = NULL) {
  app <- shiny::shinyApp(ui = app_ui(sptm_data = sptm_data, dataset_name = dataset_name),
                         server = app_server(sptm_data = sptm_data, volcano_metadata_cols = volcano_metadata_cols))

  return(app)
}
