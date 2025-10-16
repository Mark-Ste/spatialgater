src <- "/home/limcr/Documents/Data/spatialgater_data/spatialgater_test_data.rda"

nm <- load(src)
stopifnot(length(nm) == 1)
obj <- get(nm)

# Quick validation
stopifnot(
  inherits(obj, "SpatialExperiment"),
  ncol(obj) > 0,
  nrow(SpatialExperiment::spatialCoords(obj)) >= 2,
  all(c("ObjectNumber","celltype","sample_id") %in%
        colnames(SummarizedExperiment::colData(obj)))
)

# Rename to the canonical dataset name
spatialgater_test <- obj

# Save to data/ as .rda so users can `data(spatialgater_test)`
usethis::use_data(spatialgater_test, compress = "xz", overwrite = TRUE)

