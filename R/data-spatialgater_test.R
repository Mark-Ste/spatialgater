#' Test SpatialExperiment for spatialgater
#'
#' A small \code{SpatialExperiment} used to demonstrate and test \pkg{spatialgater}. Includes spatial coordinates, per-cell metadata, and a color map at
#' \code{metadata(spatialgater_test)$color_vectors[["celltype"]]}.
#'
#' @format A \code{SpatialExperiment} with:
#' \itemize{
#'   \item \code{colData} columns: \code{ObjectNumber}, \code{celltype}, \code{sample_id}
#'   \item valid \code{spatialCoords}
#' }
#' @source Prepared by the package authors.
#' @usage data(spatialgater_test)
#' @examples
#' data(spatialgater_test)
#' # Launch the app (uncomment to run interactively):
#' # spatialgater(spatialgater_test,
#' #              cell_id    = "ObjectNumber",
#' #              color_by   = "celltype",
#' #              sample_id  = "sample_id")
"spatialgater_test"
