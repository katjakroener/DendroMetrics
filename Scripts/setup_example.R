# Experimental setup: a one-pass clean installation has not yet been validated.
# Install missing dependencies for Scripts/run_example.R in a separate library.
# Internet access and a C++ build toolchain (Rtools on Windows) are required.
setup_example <- function() {
  lib <- Sys.getenv("DENDROMETRICS_R_LIBRARY", unset = "")
  if (!nzchar(lib)) {
    lib <- file.path(tools::R_user_dir("DendroMetrics", "data"),
                     paste0("R-", getRversion()[1, 1], ".", getRversion()[1, 2]), "library")
  }
  dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(lib)) stop("Cannot create the DendroMetrics R library: ", lib)
  lib <- normalizePath(lib, winslash = "/", mustWork = TRUE)
  .libPaths(c(lib, .libPaths()))
  old_options <- options(repos = c(CRAN = "https://cloud.r-project.org"),
                         timeout = max(600, getOption("timeout")))
  on.exit(options(old_options), add = TRUE)

  if ("CspStandSegmentation" %in% loadedNamespaces() &&
      !identical(normalizePath(system.file(package = "CspStandSegmentation"), winslash = "/"),
                 normalizePath(file.path(lib, "CspStandSegmentation"), winslash = "/", mustWork = FALSE))) {
    stop("Restart R before running the example: another CspStandSegmentation is already loaded.")
  }

  cran <- c("remotes", "lidR", "data.table", "sf", "rgl", "RANN", "alphashape3d",
            "VoxR", "dplyr", "future.apply", "ggplot2", "torch", "torchvision",
            "digest", "concaveman", "geometry", "viridis", "FNN", "raster", "terra",
            "dbscan", "deldir", "foreach", "doParallel", "magrittr", "igraph",
            "RCSF", "conicfit", "Rcpp", "RcppArmadillo", "BH", "rstudioapi", "Rfast",
            "shiny", "plotly", "htmlwidgets", "DT", "gdata", "patchwork")
  available <- rownames(utils::installed.packages())
  missing <- setdiff(cran, available)
  if (length(missing)) {
    message("Installing missing R packages in ", lib)
    utils::install.packages(missing, lib = lib,
                            dependencies = c("Depends", "Imports", "LinkingTo"))
    missing <- setdiff(cran, rownames(utils::installed.packages()))
    if (length(missing)) stop("Could not install: ", paste(missing, collapse = ", "))
  }

  if (!torch::torch_is_installed()) {
    message("Installing Torch's native runtime (a large download).")
    torch::install_torch()
    stop("Torch's runtime installation was attempted. Restart R, then rerun setup to verify it before continuing.")
  }

  # Keep the stem version separate from any other installed CSP version.
  csp_ref <- "40ac127a2860e23d912808694710266f7d7742ab"
  csp_desc <- tryCatch(utils::packageDescription("CspStandSegmentation", lib.loc = lib),
                       error = function(e) NULL, warning = function(w) NULL)
  if (is.null(csp_desc) || !identical(csp_desc$RemoteSha, csp_ref)) {
    if (!is.null(csp_desc)) stop("A different CSP installation already exists in ", lib,
                                  ". Choose a new DENDROMETRICS_R_LIBRARY; it will not be overwritten.")
    message("Installing the stem-compatible CspStandSegmentation in ", lib)
    remotes::install_github(paste0("JulFrey/CspStandSegmentation@", csp_ref),
                            lib = lib, dependencies = FALSE, upgrade = "never")
    csp_desc <- tryCatch(utils::packageDescription("CspStandSegmentation", lib.loc = lib),
                         error = function(e) NULL, warning = function(w) NULL)
    if (is.null(csp_desc) || !identical(csp_desc$RemoteSha, csp_ref)) {
      stop("CspStandSegmentation installation failed. Check the installation log and build tools.")
    }
  }

  if (!"TreeCompR" %in% rownames(utils::installed.packages())) {
    message("Installing TreeCompR in ", lib)
    remotes::install_github("juliarieder/TreeCompR@b37d51896f57fd7076a5596b0e3de5ece03434f0",
                            lib = lib, dependencies = FALSE, upgrade = "never")
    if (!"TreeCompR" %in% rownames(utils::installed.packages())) stop("TreeCompR installation failed.")
  }
  Sys.setenv(TREE_SPACE_CSP_STEM_LIBRARY = lib)
  invisible(lib)
}
