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

# polygon gate log: auto-save/restore drawn polygons across sessions

# append one drawn polygon's vertices to <spe_name>_gates.log
save_polygon_log <- function(feat, sample_value, gate_name, log_path) {
  if (is.null(log_path)) return(invisible(NULL))
  try({
    ring <- feat$geometry$coordinates[[1]]
    poly_mat <- do.call(rbind, lapply(ring, function(pt) c(pt[[1]], pt[[2]])))
    poly_id <- paste0(sample_value, "_", format(Sys.time(), "%Y%m%d%H%M%OS3"))
    rows <- data.frame(
      sample_id = sample_value, gate_name = gate_name, poly_id = poly_id,
      vertex_order = seq_len(nrow(poly_mat)), x = poly_mat[, 1], y = poly_mat[, 2]
    )
    utils::write.table(rows, log_path, sep = ",", row.names = FALSE,
                        col.names = !file.exists(log_path), append = file.exists(log_path))
  }, silent = TRUE)
  invisible(NULL)
}

# read saved polygons for a spe; NULL if none/unreadable
load_polygon_log <- function(log_path) {
  if (is.null(log_path) || !file.exists(log_path)) return(NULL)
  out <- try(utils::read.csv(log_path, stringsAsFactors = FALSE), silent = TRUE)
  if (inherits(out, "try-error") || !nrow(out)) return(NULL)
  out
}

# drop all saved polygons for one sample (Clear gates)
clear_polygon_log <- function(log_path, sample_value) {
  if (is.null(log_path) || !file.exists(log_path)) return(invisible(NULL))
  try({
    df <- utils::read.csv(log_path, stringsAsFactors = FALSE)
    df <- df[df$sample_id != sample_value, , drop = FALSE]
    if (nrow(df)) utils::write.csv(df, log_path, row.names = FALSE) else unlink(log_path)
  }, silent = TRUE)
  invisible(NULL)
}

# polygon save as list of vertex-order matrices (x,y)
.polys_for_sample <- function(saved_gates, sample_value) {
  if (is.null(saved_gates)) return(list())
  sub <- saved_gates[saved_gates$sample_id == sample_value, , drop = FALSE]
  if (!nrow(sub)) return(list())
  lapply(split(sub, sub$poly_id), function(p) {
    p <- p[order(p$vertex_order), , drop = FALSE]
    as.matrix(p[, c("x", "y")])
  })
}

# ids inside a saved polygon matrix (mirrors .ids_in_polygon, skips GeoJSON reconstruction)
.ids_in_saved_polygon <- function(poly_mat, df) {
  poly_sf <- sf::st_sfc(sf::st_polygon(list(poly_mat)), crs = sf::NA_crs_)
  pts_sf  <- sf::st_as_sf(df, coords = c("x", "y"), crs = sf::NA_crs_)
  inside  <- sf::st_within(pts_sf, poly_sf, sparse = FALSE)[, 1]
  df$cell_id[inside]
}

# find similar cells: propagate a gated pattern across the current sample
# BiocNeighbors if present, no hard dependency, logistic regression via stats::glm.

# k-nearest-neighbor index matrix; prefer BiocNeighbors when installed (base fallback)
.knn_base <- function(x, k) {
  if (requireNamespace("BiocNeighbors", quietly = TRUE)) {
    return(BiocNeighbors::findKNN(x, k = k)$index)
  }
  n <- nrow(x)
  if (n > 10000) stop(
    "Too many cells (", n, ") for built-in kNN; install BiocNeighbors for large samples."
  )
  d <- as.matrix(stats::dist(x))
  nn <- t(apply(d, 1, function(row) order(row)[2:(k + 1)]))
  if (k == 1) nn <- t(nn)
  storage.mode(nn) <- "integer"
  nn
}

# per-cell neighborhood celltype composition from a kNN index matrix
.nbh_composition <- function(nn, ct, levels_ct) {
  ct <- as.character(ct)
  avg <- matrix(0, nrow(nn), length(levels_ct),
                dimnames = list(NULL, paste0("nbh_", levels_ct)))
  for (i in seq_len(nrow(nn))) avg[i, ] <- tabulate(match(ct[nn[i, ]], levels_ct),
                                                    nbins = length(levels_ct))
  avg / ncol(nn)
}

# train glm on gated ids, return per-cell probabilities + positive ids used
.similarity_scores <- function(df, pos_ids, k = 10, min_pos = 10) {
  pos_ids <- intersect(as.character(pos_ids), as.character(df$cell_id))
  if (length(pos_ids) < min_pos)
    stop(sprintf("Only %d gated cells in the current sample; need at least %d.",
                 length(pos_ids), min_pos))
  nn <- .knn_base(cbind(df$x, df$y), k)
  nbh <- .nbh_composition(nn, df$clr_val, levels(factor(df$clr_val)))
  y <- as.integer(df$cell_id %in% pos_ids)
  mod_df <- data.frame(y = y, ct = factor(df$clr_val), nbh)
  fit <- suppressWarnings(stats::glm(y ~ ., data = mod_df, family = stats::binomial()))
  list(score = as.numeric(stats::predict(fit, type = "response")), pos_ids = pos_ids)
}
