#' @keywords internal
#' @noRd

# helpers for spatialgater
make_gate_writer <- function(spe_env, sample_id = "sample_id", cell_id = "ObjectNumber") {
  force(sample_id); force(cell_id)
  function(ids, gate_name, sample_value) {
    if (!exists("spe", envir = spe_env, inherits = FALSE))
      stop("spe not found in spe_env.")
    spe <- get("spe", envir = spe_env, inherits = FALSE)

    needed <- c(sample_id, cell_id)
    if (!all(needed %in% colnames(colData(spe))))
      stop(sprintf("'%s' and/or '%s' not found in colData(spe).", sample_id, cell_id))

    cd <- colData(spe)  # keep as S4Vectors::DataFrame

    gate_name <- if (nzchar(gate_name)) gate_name else "Gate1"
    gate_col  <- make.names(gate_name)

    if (!gate_col %in% colnames(cd)) cd[[gate_col]] <- rep(FALSE, ncol(spe))
    if (!is.logical(cd[[gate_col]]))
      stop(sprintf("Existing column '%s' is not logical; refusing to overwrite.", gate_col))

    sample_vec <- as.vector(cd[[sample_id]])
    id_vec     <- as.character(cd[[cell_id]])
    ids        <- as.character(ids)

    idx <- which(sample_vec == sample_value & id_vec %in% ids)
    if (length(idx)) {
      tmp <- cd[[gate_col]]
      tmp[idx] <- TRUE
      cd[[gate_col]] <- tmp
    }

    colData(spe) <- cd
    assign("spe", spe, envir = spe_env)
    invisible(NULL)
  }
}

# compute gated cell_ids in GeoJSON polygon for current df
.ids_in_polygon <- function(feat, df) {
  ring <- feat$geometry$coordinates[[1]]
  poly_mat <- do.call(rbind, lapply(ring, function(pt) c(pt[[1]], pt[[2]])))
  poly_sf <- sf::st_sfc(sf::st_polygon(list(poly_mat)), crs = sf::NA_crs_)
  pts_sf  <- sf::st_as_sf(df, coords = c("x","y"), crs = sf::NA_crs_)
  inside  <- sf::st_within(pts_sf, poly_sf, sparse = FALSE)[,1]
  df$cell_id[inside]
}
