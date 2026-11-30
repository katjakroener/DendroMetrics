# Run from the repository root; tests use only disposable files.
local({
  source("R/metric_paths.R", local = TRUE)
  vars <- c("DATA_DIR", "CSP_SOURCE_DIR", "CNN_CHECKPOINT")
  old <- Sys.getenv(vars, unset = NA_character_)
  on.exit({
    for (i in seq_along(vars)) {
      if (is.na(old[i])) Sys.unsetenv(vars[i]) else do.call(Sys.setenv, setNames(list(old[i]), vars[i]))
    }
  }, add = TRUE)
  root <- tempfile("metric-path-test-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  dir.create(file.path(root, "R"))
  writeLines("fixture", file.path(root, "R", "cnn_definition.R"))
  alternate <- file.path(root, "alternate.pt")
  writeLines("fixture", alternate)
  Sys.setenv(DATA_DIR = root, CSP_SOURCE_DIR = root, CNN_CHECKPOINT = alternate)
  stopifnot(identical(metric_data_root(), paste0(normalizePath(root, winslash = "/"), "/")),
            file.exists(metric_csp_source("cnn_definition.R")),
            identical(metric_checkpoint(), normalizePath(alternate, winslash = "/")))
  Sys.setenv(CNN_CHECKPOINT = file.path(root, "missing.pt"))
  stopifnot(inherits(try(metric_checkpoint(), silent = TRUE), "try-error"))
  Sys.unsetenv("DATA_DIR")
  stopifnot(inherits(try(metric_data_root(), silent = TRUE), "try-error"),
            inherits(try(metric_csp_source("missing.R"), silent = TRUE), "try-error"))
  cat("Metric path tests passed\n")
})
