# Explicit local paths for the preparation and metrics scripts. Set these in
# the R session before running a script; do not commit private data paths.
metric_required_dir <- function(variable) {
  value <- Sys.getenv(variable, unset = "")
  if (!nzchar(value) || !dir.exists(value)) {
    stop(
      "Set ",
      variable,
      " to an existing directory before running this script."
    )
  }
  normalizePath(value, winslash = "/", mustWork = TRUE)
}

metric_data_root <- function() paste0(metric_required_dir("DATA_DIR"), "/")

metric_csp_source <- function(filename) {
  path <- file.path(metric_required_dir("CSP_SOURCE_DIR"), "R", filename)
  if (!file.exists(path)) {
    stop("Missing CspStandSegmentation source file: ", path)
  }
  path
}

metric_checkpoint <- function() {
  path <- Sys.getenv("CNN_CHECKPOINT", unset = "")
  if (!nzchar(path)) {
    path <- metric_csp_source("CNN_MobileNetV3Large_v1.pt")
  }
  if (!file.exists(path)) {
    stop("Missing CNN checkpoint: ", path)
  }
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

metric_load_csp <- function(library_variable) {
  lib <- Sys.getenv(library_variable, unset = "")
  if (nzchar(lib) && !dir.exists(lib)) {
    stop("Library directory does not exist: ", lib)
  }
  if ("package:CspStandSegmentation" %in% search()) {
    detach("package:CspStandSegmentation", unload = TRUE, character.only = TRUE)
  }
  if (nzchar(lib)) {
    old_paths <- .libPaths()
    on.exit(.libPaths(old_paths), add = TRUE)
    .libPaths(c(lib, old_paths))
    library("CspStandSegmentation", lib.loc = lib, character.only = TRUE)
  } else {
    library("CspStandSegmentation", character.only = TRUE)
  }
}
