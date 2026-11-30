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
  if (nzchar(path)) {
    if (!file.exists(path)) stop("Missing CNN checkpoint: ", path)
    return(normalizePath(path, winslash = "/", mustWork = TRUE))
  }

  if (!requireNamespace("digest", quietly = TRUE)) {
    stop("Install the R package 'digest' to verify the downloaded CNN checkpoint.")
  }
  sha <- "c613bc2d4eb289d54de0a50931212fb230ebf516ce6fced57c423f8d465eaf14"
  cache <- file.path(tools::R_user_dir("DendroMetrics", "cache"), "checkpoints")
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(cache)) stop("Cannot create CNN checkpoint cache: ", cache)
  path <- file.path(cache, paste0("CNN_MobileNetV3Large_v1-", substr(sha, 1, 12), ".pt"))
  valid <- function(file) {
    file.exists(file) && identical(digest::digest(file = file, algo = "sha256"), sha)
  }
  if (!valid(path)) {
    url <- paste0(
      "https://raw.githubusercontent.com/JulFrey/CspStandSegmentation/",
      "40ac127a2860e23d912808694710266f7d7742ab/R/CNN_MobileNetV3Large_v1.pt"
    )
    tmp <- tempfile("checkpoint-", tmpdir = cache, fileext = ".pt")
    on.exit(unlink(tmp), add = TRUE)
    message("Downloading the stem CNN checkpoint to ", cache)
    tryCatch(
      utils::download.file(url, tmp, mode = "wb", quiet = TRUE),
      error = function(e) stop("Cannot download the stem CNN checkpoint; check internet access: ", conditionMessage(e))
    )
    if (!valid(tmp)) stop("Downloaded CNN checkpoint failed SHA-256 verification.")
    # Do not replace an existing file until the new download is verified.
    if (!file.copy(tmp, path, overwrite = TRUE)) stop("Cannot save checkpoint to cache: ", path)
  }
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

metric_check_stem_csp <- function() {
  if (!requireNamespace("CspStandSegmentation", quietly = TRUE) ||
      !"circlecnn_load_checkpoint" %in% getNamespaceExports("CspStandSegmentation") ||
      !exists(".prep_chip", envir = asNamespace("CspStandSegmentation"), inherits = FALSE)) {
    stop("A compatible CspStandSegmentation StemInventory installation is required. Install JulFrey/CspStandSegmentation at commit 40ac127a2860e23d912808694710266f7d7742ab and restart R if another version is loaded.")
  }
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
