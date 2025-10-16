#' Launch spatialgater
#'
#' Interactively draw polygon gates on spatial coordinates from a
#' [`SpatialExperiment`](https://bioconductor.org/packages/SpatialExperiment) object.
#' Selected cells can be exported to CSV and/or written back as **logical gate
#' columns** in `colData(spe)` (add-only) per `(sample_id, cell_id)`.
#'
#' @section Defaults:
#' * `cell_id = "ObjectNumber"` — column in `colData(spe)` holding cell IDs.
#' * `color_by = "celltype"` — column in `colData(spe)` holding cell phenotypes.
#' * `sample_id = "sample_id"` — column in `colData(spe)` used to switch samples.
#' * `on_export = NULL` — use built-in writer that sets `colData(spe)$<gate>` to `TRUE` for the current sample; if you provide a function, this custom callback is run instead.
#' * `auto_write_back = TRUE` — when the app closes, the updated `spe` object is assigned back to the original spe in the calling environment.
#'
#' @param spe A `SpatialExperiment`. Must have valid `spatialCoords(spe)` and the columns referenced by `cell_id`, `color_by`, and `sample_id` present in `colData(spe)`.
#' @param cell_id Character scalar. Name of the `colData(spe)` column containing cell IDs. Default: `"ObjectNumber"`.
#' @param color_by Character scalar. Name of the `colData(spe)` column used to color cell centers. Default: `"celltype"`. Supply a palette at `metadata(spe)$color_vectors$celltype` (named vector of hex colors).
#' @param sample_id Character scalar. Name of the `colData(spe)` column that identifies samples. Default: `"sample_id"`.
#' @param on_export `NULL` (default) or a function with signature `function(ids, gate_name, sample_value) { ... }`, where `ids` is a character vector of selected cell IDs, `gate_name` is the text entered in the UI, and `sample_value` is the
#'   currently selected sample. If non-`NULL`, the built-in writer is **not** called.
#' @param auto_write_back Logical. If `TRUE` (default), the modified `spe` object is assigned back to the same variable on app exit.
#'
#' @details
#' - **Add-only**: exporting sets `colData(spe)$<gate>` to `TRUE` for the selected cells in the selected sample. It never sets previously `TRUE` values back to `FALSE`.
#' - **Clearing polygons**: the UI “Clear gates” button removes the currently selected cell IDs and resets the live selection for the active sample. It does **not** undo any prior exports.
#' - **CSV export**: the “Download CSV” button saves the current selection (union of polygons).
#'#'
#' @return Invisibly returns a `shiny.appobj`.
#'
#' @examplesIf interactive()
#' library(spatialgater)
#' data(spatialgater_test)
#' spatialgater(
#'   spatialgater_test,
#'   cell_id    = "ObjectNumber",
#'   color_by   = "celltype",
#'   sample_id  = "sample_id"
#' )
#'
#' @seealso [SpatialExperiment::spatialCoords()], [SummarizedExperiment::colData()],
#' [S4Vectors::metadata()]
#'
#' @importFrom shiny fluidPage tags div span selectInput textInput actionButton
#' @importFrom shiny downloadButton verbatimTextOutput textOutput renderPrint renderText
#' @importFrom shiny observeEvent reactiveVal reactive shinyApp HTML h4 downloadHandler
#' @importFrom leaflet leaflet leafletOutput addCircleMarkers addLegend addPolygons
#' @importFrom leaflet leafletOptions leafletCRS setView colorFactor leafletProxy renderLeaflet
#' @importFrom leaflet removeShape clearGroup
#' @importFrom leaflet.extras addDrawToolbar drawPolygonOptions editToolbarOptions
#' @importFrom htmlwidgets onRender
#' @importFrom sf st_sfc st_polygon st_as_sf st_within NA_crs_
#' @importFrom S4Vectors DataFrame metadata
#' @importFrom SpatialExperiment spatialCoords
#' @importFrom SummarizedExperiment colData 'colData<-'
#' @importFrom utils write.csv
#' @importFrom magrittr %>%
#'
#' @export


spatialgater <- function(
    spe,
    cell_id         = "ObjectNumber",
    color_by        = "celltype",
    sample_id      = "sample_id",
    on_export       = NULL,     # optional callback
    auto_write_back = TRUE      # assign updated 'spe' back to caller on session end
) {
  stopifnot(inherits(spe, "SpatialExperiment"))

  req_cols <- c(cell_id, color_by, sample_id)
  miss <- setdiff(req_cols, colnames(colData(spe)))
  if (length(miss)) stop("Missing columns in colData(spe): ", paste(miss, collapse = ", "))

  cv <- metadata(spe)$color_vectors
  if (is.null(cv) || is.null(cv[[color_by]]))
    stop(sprintf("metadata(spe)$color_vectors[['%s']] is missing.", color_by))

  color_map <- cv[[color_by]]
  samples   <- unique(spe[[sample_id]])

  # Internal env + write-back
  spe_env_internal <- list2env(list(spe = spe))
  spe_sym  <- substitute(spe)
  spe_name <- if (is.symbol(spe_sym)) deparse(spe_sym) else NULL
  caller_env <- parent.frame()
  can_write_back <- auto_write_back && !is.null(spe_name) &&
    exists(spe_name, envir = caller_env, inherits = FALSE)

  writer_cb <- if (is.null(on_export)) {
    make_gate_writer(spe_env_internal, sample_id = sample_id, cell_id = cell_id)
  } else on_export

  ui <- fluidPage(
    tags$head(tags$style(HTML("
      #bar{display:flex;gap:10px;align-items:center;margin-bottom:10px;flex-wrap:wrap}
      #map{height:65vh;min-height:250px}
      #out{height:25vh;overflow:auto;background:#f8f9fa;padding:8px;margin-top:8px}
      .selectize-dropdown{z-index:99999 !important}
      .counter{font-size:12px;color:#555;margin-left:6px}
    "))),
    div(id="bar",
        selectInput("samp","Sample", choices = samples),
        textInput("gate","Gated tissue region name", value = "Gate1"),
        actionButton("export","Export IDs to spe"),
        downloadButton("dl", "Download CSV"),
        actionButton("clear_all", "Clear gates"),
        span(class = "counter", textOutput("poly_count", inline = TRUE))
    ),
    leafletOutput("map", height = "65vh"),
    div(
      id="out",
      h4("Selected cell IDs (union of active polygons)"),
      verbatimTextOutput("ids"),
      verbatimTextOutput("status")
    )
  )

  server <- function(input, output, session) {
    # Registry for current sample, list of ids (one per polygon)
    active_feats <- reactiveVal(list())
    sel_ids <- reactive({
      feats <- active_feats()
      if (!length(feats)) character() else sort(unique(unlist(feats, use.names = FALSE)))
    })

    # live polygon counter
    output$poly_count <- renderText({
      n <- length(active_feats())
      paste0(n, if (n == 1) " polygon" else " polygons")
    })

    # write back on session end
    if (can_write_back && is.null(on_export)) {
      session$onSessionEnded(function(...) {
        try(assign(spe_name, get("spe", envir = spe_env_internal, inherits = FALSE),
                   envir = caller_env), silent = TRUE)
      })
    }

    # current sample data
    filtered_df <- reactive({
      spe_sub <- spe_env_internal$spe[, spe_env_internal$spe[[sample_id]] == input$samp]
      coords <- as.data.frame(spatialCoords(spe_sub))
      if (ncol(coords) < 2) stop("spatialCoords must have at least two columns.")
      names(coords)[1:2] <- c("x","y")
      # Mirror Y across full range
      coords$y <- (max(coords$y, na.rm=TRUE) + min(coords$y, na.rm=TRUE)) - coords$y
      meta <- as.data.frame(colData(spe_sub))
      df <- cbind(coords, meta)
      df$cell_id  <- df[[cell_id]]
      df$clr_val  <- df[[color_by]]
      df
    })

    # switch sample, clear polygons, clear selection
    observeEvent(input$samp, ignoreInit = TRUE, {
      leafletProxy("map") %>% clearGroup("gates")
      active_feats(list())
      output$status <- renderText("")
    })

    output$map <- renderLeaflet({
      df <- filtered_df()
      if (!nrow(df)) return(NULL)

      pal <- colorFactor(palette = unname(color_map), domain = unique(df$clr_val))
      xr <- range(df$x, na.rm=TRUE); yr <- range(df$y, na.rm=TRUE)

      # build base map and polygon draw toolbar
      base <- leaflet(options = leafletOptions(
        crs = leafletCRS(crsClass = "L.CRS.Simple"),
        zoomSnap = 0.25, zoomDelta = 0.25, minZoom = -2
      )) %>%
        setView(lng = mean(xr), lat = mean(yr), zoom = 1) %>%
        addCircleMarkers(
          data = df, lng = ~x, lat = ~y, layerId = ~cell_id,
          color = ~pal(clr_val), fillColor = ~pal(clr_val),
          fillOpacity = 0.85, opacity = 0.85, radius = 5,
          label = ~as.character(cell_id)
        ) %>%
        leaflet.extras::addDrawToolbar(
          targetGroup = NULL,
          polygonOptions = leaflet.extras::drawPolygonOptions(showArea = TRUE, repeatMode = TRUE),
          polylineOptions = FALSE, rectangleOptions = FALSE, circleOptions = FALSE,
          markerOptions = FALSE, circleMarkerOptions = FALSE,
          editOptions = leaflet.extras::editToolbarOptions(edit = FALSE, remove = FALSE)
        ) %>%
        addLegend("topright",
                  colors = unname(color_map), labels = names(color_map),
                  title  = color_by, opacity = 1)

      htmlwidgets::onRender(
        base,
        "
        function(el, x) {
          var map = this;
          map.on('draw:created', function(e) {
            //
            if (e && e.layer) { map.removeLayer(e.layer); }
          });
        }
        "
      )
    })

    # new polygon, compute IDs, add to "gates"
    observeEvent(input$map_draw_new_feature, {
      feat <- input$map_draw_new_feature
      if (is.null(feat) || is.null(feat$geometry) || feat$geometry$type != "Polygon") return()
      df <- filtered_df()

      # store ids
      ids  <- .ids_in_polygon(feat, df)
      feats <- active_feats()
      feats[[paste0("feat_", length(feats) + 1L)]] <- ids
      active_feats(feats)

      # add polygon
      ring <- feat$geometry$coordinates[[1]]
      poly_mat <- do.call(rbind, lapply(ring, function(pt) c(pt[[1]], pt[[2]])))
      leafletProxy("map") %>%
        addPolygons(lng = poly_mat[,1], lat = poly_mat[,2],
                    group = "gates", weight = 2, opacity = 0.7,
                    fillOpacity = 0.1, color = "#444")
    })

    # clear gates, remove polygons, reset selection
    observeEvent(input$clear_all, {
      leafletProxy("map") %>% clearGroup("gates")
      active_feats(list())
      output$status <- renderText("Cleared all gates for the current sample.")
    })

    output$ids <- renderPrint({
      ids <- sel_ids()
      if (!length(ids)) "No cells selected." else ids
    })

    # CSV download of current union selection
    output$dl <- downloadHandler(
      filename = function() {
        gate <- if (nzchar(input$gate)) input$gate else "Gate1"
        paste0(gate, "_cells.csv")
      },
      content = function(file) {
        write.csv(data.frame(cell_id = sel_ids()), file, row.names = FALSE)
      }
    )

    # write into colData(spe)$<gate> for current sample
    observeEvent(input$export, {
      ids <- sel_ids()
      if (!length(ids)) {
        output$status <- renderText("No cells to export.")
        return()
      }
      if (is.null(writer_cb)) {
        output$status <- renderText("No writer configured. Provide 'on_export' to customize writing.")
      } else {
        gate <- if (nzchar(input$gate)) input$gate else "Gate1"
        writer_cb(as.character(ids), gate_name = gate, sample_value = input$samp)
        output$status <- renderText(sprintf(
          "Wrote %d IDs to spe$%s for sample '%s' (add-only).",
          length(ids), make.names(gate), input$samp
        ))
      }
    })
  }

  shinyApp(ui, server)
}
