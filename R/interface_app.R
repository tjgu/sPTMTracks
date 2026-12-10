info_card <- function(text) {
  bslib::card(style = "margin-top: 10px; margin-bottom: 12px;",
              bslib::card_body(style = "padding: 10px 14px; font-size: 13px; color: #333;",
                               text))
}

app_ui <- function(sptm_data, dataset_name) {
  plot_status <- availablePlots(sptm_data)
  available_plots <- plot_status$plot[plot_status$available]

  lollipop_inst <- glue::glue("Each circle along the protein in the top lane represents a glycosylation site.
  There may be multiple glycans which can be bound to the protein at the site.
  The height of the lollipop is the mean log fold change of all glycans which pass both the log fold change and p value threshold at the site as set by the sliders on the left.
  The topology present in the second lane displays chains, helices and other features.
  The annotation lane at the bottom displays features annotated in UniProt such as disulfide bond locations, already known glycosylation, phosphorylation sites, motifs, etc.") %>%
    stringr::str_squish()

  alphafold_inst <- glue::glue("The color of the protein represents the confidence scores of the protein as predicted by AlphaFold.
  The spheres are glycosylation sites found in data and the color (red for up, blue for down, gray for non-significant) represents mean log fold change (same as in lollipop plot).") %>%
    stringr::str_squish()

  header <- shiny::div(style = paste("background: #1e3a5f; color: white;",
                                     "padding: 12px 24px; border-radius: 8px;",
                                     "margin-bottom: 20px; display: flex;",
                                     "justify-content: space-between; align-items: center;"),
                       shiny::div(shiny::span("sPTMTracks",
                                              style = "font-size: 18px; font-weight: 600;"),
                                  shiny::span(glue::glue(" \u00b7 {dataset_name}"),
                                              style = "font-size: 14px; opacity: 0.75;")))

  # Sidebar
  show_item <- c(comparison = "diffexp_controls" %in% available_plots,
                 accession = "gene_selector" %in% available_plots,
                 p_thresh = "diffexp_controls" %in% available_plots,
                 fc_thresh = "diffexp_controls" %in% available_plots)

  sidebar_items <- list(comparison = shinyWidgets::pickerInput(inputId = "comparison", label = "Comparison", choices = NULL,
                                                               options = shinyWidgets::pickerOptions(liveSearch   = TRUE,
                                                                                                     liveSearchPlaceholder = "Search...",
                                                                                                     style = "btn-outline-secondary btn-sm")),
                        accession = shinyWidgets::pickerInput(inputId = "accession", label = "Gene", choices = NULL,
                                                              options = shinyWidgets::pickerOptions(liveSearch   = TRUE,
                                                                                                    liveSearchPlaceholder = "Search...",
                                                                                                    style = "btn-outline-secondary btn-sm")),
                        p_thresh = shiny::sliderInput(inputId = "p_thresh", label = "Adjusted P-value threshold", min = 0, max = 1, value = 0.2, step = 0.01),
                        fc_thresh = shiny::sliderInput(inputId = "fc_thresh", label = "Absolute Log2 Fold change threshold", min = 0, max = 5, value = 1, step = 0.1))

  sidebar_items <- unname(sidebar_items[show_item])

  tab_panels <- list(lollipop = shiny::tabPanel(title = "Lollipop plot",
                                                info_card(lollipop_inst),
                                                bslib::card(style = "margin-top: 16px;",
                                                            bslib::card_body(shinycssloaders::withSpinner(plotly::plotlyOutput("protein_plot", height = "850px"), color = "#1e3a5f"),
                                                                             padding = 0))),
                     volcano = shiny::tabPanel(title = "Volcano",
                                               bslib::card(style = "margin-top: 16px;",
                                                           bslib::card_body(shinycssloaders::withSpinner(plotly::plotlyOutput("volcano_plot", height = "850px"), color = "#1e3a5f"),
                                                                            padding = 0))),
                     alphafold = shiny::tabPanel(title = "Alphafold Viewer",
                                                 info_card(alphafold_inst),
                                                 bslib::card(style = "margin-top: 16px;",
                                                             bslib::card_body(shiny::uiOutput(outputId = "alphafold_legend"),
                                                                              shinycssloaders::withSpinner(ui_element = NGLVieweR::NGLVieweROutput(outputId = "alphafold_viewer", height = "850px"), color = "#1e3a5f"),
                                                                              padding = 0))),
                     functional = shiny::tabPanel(title = "Functional annotation",
                                                  shiny::div(style = "padding: 20px 10px;",
                                                             shiny::uiOutput("func_annotation_card"))),
                     heatmap = shiny::tabPanel(title = "Heatmap",
                                               shiny::uiOutput("heatmap_sort_controls"),
                                               bslib::card(style = "margin-top: 16px;",
                                                           bslib::card_body(shinycssloaders::withSpinner(plotly::plotlyOutput(outputId = "protein_heatmap", height = "auto"), color = "#1e3a5f"),
                                                                            padding = 0))))

  tab_panels <- unname(tab_panels[names(tab_panels) %in% available_plots])

  if (length(tab_panels) == 0) {
    stop("None of the plots can be drawn from this object. Run standardizeData() and check availablePlots().", call. = FALSE)
  }

  tabs <- do.call(shiny::tabsetPanel, tab_panels)

  if (length(sidebar_items) > 0) {
    body <- shiny::sidebarLayout(sidebarPanel = do.call(shiny::sidebarPanel, sidebar_items),
                                 mainPanel = shiny::mainPanel(tabs))
  } else {
    body <- shiny::mainPanel(tabs, width = 12)
  }

  ui <- shiny::fluidPage(theme = bslib::bs_theme(version = 5),
                         header,
                         body)

  return(ui)
}
