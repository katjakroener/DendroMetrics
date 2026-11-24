# Run from the repository root; no packages, point clouds or output files needed.
local({
  source("R/metric_paths.R", local = TRUE)
  vars <- c("TREE_SPACE_DATA_DIR", "TREE_SPACE_CSP_SOURCE_DIR", "TREE_SPACE_CNN_CHECKPOINT")
  old <- Sys.getenv(vars, unset = NA_character_)
  on.exit({
    for (i in seq_along(vars)) {
      if (is.na(old[i])) Sys.unsetenv(vars[i]) else do.call(Sys.setenv, setNames(list(old[i]), vars[i]))
    }
  })
  root <- tempfile("metric-path-test-")
  dir.create(root)
  dir.create(file.path(root, "R"))
  writeLines("fixture", file.path(root, "R", "cnn_definition.R"))
  writeLines("fixture", file.path(root, "R", "CNN_MobileNetV3Large_v1.pt"))
  alternate <- file.path(root, "alternate.pt")
  writeLines("fixture", alternate)
  Sys.setenv(TREE_SPACE_DATA_DIR = root, TREE_SPACE_CSP_SOURCE_DIR = root)
  Sys.unsetenv("TREE_SPACE_CNN_CHECKPOINT")
  stopifnot(identical(metric_data_root(), paste0(normalizePath(root, winslash = "/"), "/")),
            file.exists(metric_csp_source("cnn_definition.R")),
            identical(metric_checkpoint(), normalizePath(file.path(root, "R", "CNN_MobileNetV3Large_v1.pt"), winslash = "/")))
  Sys.setenv(TREE_SPACE_CNN_CHECKPOINT = alternate)
  stopifnot(identical(metric_checkpoint(), normalizePath(alternate, winslash = "/")))
  Sys.unsetenv("TREE_SPACE_DATA_DIR")
  stopifnot(inherits(try(metric_data_root(), silent = TRUE), "try-error"),
            inherits(try(metric_csp_source("missing.R"), silent = TRUE), "try-error"))
  cat("Metric path tests passed\n")
})
