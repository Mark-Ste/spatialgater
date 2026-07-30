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
#' @param on_export `NULL` (default) or a function with signature `function(ids, gate_name, sample_value) {...}`, where `ids` is a character vector of selected cell IDs, `gate_name` is the text entered in the UI, and `sample_value` is the
#'   currently selected sample. If non-`NULL`, the built-in writer is **not** called.
#' @param auto_write_back Logical. If `TRUE` (default), the modified `spe` object is assigned back to the same variable on app exit.
#'
#' @details
#' - **Add-only**: exporting sets `colData(spe)$<gate>` to `TRUE` for the selected cells in the selected sample. It never sets previously `TRUE` values back to `FALSE`.
#' - **Clearing polygons**: the UI “Clear gates” button removes the currently selected cell IDs and resets the live selection for the active sample. It does **not** undo any prior exports.
#' - **CSV export**: the “Download CSV” button saves the current selection (union of polygons).
#'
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
#' @importFrom shiny isolate numericInput sliderInput updateSliderInput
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

  # subset to levels present in data, preserving the user-supplied name order
  color_map <- cv[[color_by]]
  if (is.null(names(color_map)))
    stop(sprintf("metadata(spe)$color_vectors[['%s']] must be a named vector (names = levels of %s).",
                 color_by, color_by))
  present   <- unique(as.character(spe[[color_by]]))
  miss_lvls <- setdiff(present, names(color_map))
  if (length(miss_lvls))
    stop("color vector missing levels: ", paste(miss_lvls, collapse = ", "))
  color_map <- color_map[intersect(names(color_map), present)]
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

  # gate persistence keyed on the caller's variable name (NULL if spe isn't a bare symbol).
  log_path <- if (!is.null(spe_name)) paste0(spe_name, "_gates.log") else NULL
  saved_gates <- load_polygon_log(log_path)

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
        actionButton("find_similar", "Find similar cells"),
        span(class = "counter", textOutput("poly_count", inline = TRUE))
    ),
    leafletOutput("map", height = "65vh"),
    div(
      id="simbar", style = "display:flex;gap:10px;align-items:center;flex-wrap:wrap;margin-top:8px",
      span(style = "font-size:12px;color:#555", "Similarity threshold:"),
      div(style = "width:250px", sliderInput("sim_threshold", NULL, min = 0, max = 1, value = 0.5, step = 0.01)),
      span(style = "font-size:12px;color:#555", "Neighbors k:"),
      div(style = "width:80px", numericInput("sim_k", NULL, value = 10, min = 3, max = 100, step = 1)),
      span(style = "font-size:12px;color:#555", textOutput("sim_count", inline = TRUE))
    ),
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

    # find-similar state: NULL or list(score = per-cell probs, pos_ids = training ids)
    sim_result <- reactiveVal(NULL)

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

    # restore this sample's saved polygons onto the map + into active_feats
    .restore_saved <- function(sample_value) {
      saved <- load_polygon_log(log_path)
      polys <- .polys_for_sample(saved, sample_value)
      if (!length(polys)) return(invisible(NULL))
      df <- filtered_df()
      feats <- list()
      proxy <- leafletProxy("map")
      for (nm in names(polys)) {
        poly_mat <- polys[[nm]]
        feats[[nm]] <- .ids_in_saved_polygon(poly_mat, df)
        proxy <- proxy %>%
          addPolygons(lng = poly_mat[, 1], lat = poly_mat[, 2],
                      group = "gates", weight = 2, opacity = 0.7,
                      fillOpacity = 0.1, color = "#444")
      }
      active_feats(feats)
    }

    # switch sample, clear polygons, clear selection
    observeEvent(input$samp, ignoreInit = TRUE, {
      leafletProxy("map") %>% clearGroup("gates") %>%
        clearGroup("sim_train") %>% clearGroup("sim_above")
      active_feats(list())
      .reset_similar()
      output$status <- renderText("")
      .restore_saved(input$samp)
    })

    # restore saved polygons for the initially-selected sample once the map exists
    session$onFlushed(function() isolate(.restore_saved(input$samp)), once = TRUE)

    # --- find similar cells: celltype colors stay; rings mark gated/detected ---

    .reset_similar <- function() {
      sim_result(NULL)
      if (!is.null(session$input$sim_threshold))
        updateSliderInput(session, "sim_threshold", value = 0.5)
    }

    # redraw the orange "above threshold" rings for the current slider value
    .draw_sim_rings <- function(threshold) {
      res <- sim_result()
      if (is.null(res)) return(character())
      df <- filtered_df()
      # only newly found cells get orange rings; gated cells are already in the selection
      above <- setdiff(as.character(df$cell_id[res$score >= threshold]), res$pos_ids)
      proxy <- leafletProxy("map") %>% clearGroup("sim_above")
      if (length(above)) {
        sub <- df[df$cell_id %in% above, ]
        proxy <- proxy %>% addCircleMarkers(
          data = sub, lng = ~x, lat = ~y, group = "sim_above",
          color = "#e66101", weight = 3, fill = FALSE, opacity = 1,
          radius = 9, label = ~as.character(cell_id))
      }
      above
    }

    observeEvent(input$find_similar, {
      ids <- sel_ids()
      if (!length(ids)) {
        output$status <- renderText("No cells selected. Draw gates first.")
        return()
      }
      df <- filtered_df()
      k <- input$sim_k
      if (is.null(k) || is.na(k) || k < 3) k <- 10
      res <- tryCatch(
        .similarity_scores(df, ids, k = k),
        error = function(e) { output$status <- renderText(e$message); NULL }
      )
      if (is.null(res)) return()
      sim_result(res)
      # black rings on the gated (training) cells; fill stays celltype color
      pos <- df[df$cell_id %in% res$pos_ids, ]
      leafletProxy("map") %>%
        clearGroup("sim_train") %>%
        addCircleMarkers(
          data = pos, lng = ~x, lat = ~y, group = "sim_train",
          color = "#000000", weight = 2, fill = FALSE, opacity = 1,
          radius = 8, label = ~as.character(cell_id))
      above <- .draw_sim_rings(input$sim_threshold)
      output$status <- renderText(sprintf(
        "Trained on %d gated cells (black rings, k = %d); %d new cells above threshold (orange rings).",
        length(res$pos_ids), k, length(above)
      ))
    })

    # slider live-updates rings + exportable selection
    observeEvent(input$sim_threshold, {
      res <- sim_result()
      if (is.null(res)) return()
      above <- .draw_sim_rings(input$sim_threshold)
      feats <- active_feats()
      feats[["sim_matches"]] <- above
      active_feats(feats)
      output$sim_count <- renderText(sprintf("%d new cells above threshold", length(above)))
      output$status <- renderText(sprintf(
        "Trained on %d gated cells (black rings); %d new cells above threshold (orange rings).",
        length(res$pos_ids), length(above)
      ))
    }, ignoreInit = TRUE)

    # changing k re-trains from the same gated cells (black rings stay put)
    observeEvent(input$sim_k, {
      res <- sim_result()
      if (is.null(res)) return()
      k <- input$sim_k
      if (is.null(k) || is.na(k) || k < 3) k <- 10
      df <- filtered_df()
      new_res <- tryCatch(
        .similarity_scores(df, res$pos_ids, k = k),
        error = function(e) { output$status <- renderText(e$message); NULL }
      )
      if (is.null(new_res)) return()
      sim_result(new_res)
      above <- .draw_sim_rings(input$sim_threshold)
      feats <- active_feats()
      feats[["sim_matches"]] <- above
      active_feats(feats)
      output$sim_count <- renderText(sprintf("%d new cells above threshold", length(above)))
      output$status <- renderText(sprintf(
        "Re-trained on %d gated cells (black rings, k = %d); %d new cells above threshold (orange rings).",
        length(new_res$pos_ids), k, length(above)
      ))
    }, ignoreInit = TRUE)

    output$map <- renderLeaflet({
      df <- filtered_df()
      if (!nrow(df)) return(NULL)

      # exact name lookup
      pal <- function(v) unname(color_map[as.character(v)])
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
      save_polygon_log(feat, input$samp, if (nzchar(input$gate)) input$gate else "Gate1", log_path)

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
      leafletProxy("map") %>% clearGroup("gates") %>%
        clearGroup("sim_train") %>% clearGroup("sim_above")
      active_feats(list())
      .reset_similar()
      clear_polygon_log(log_path, input$samp)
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
