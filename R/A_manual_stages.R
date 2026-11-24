# Reusable manual-preparation stages. All paths refer to a working data copy.
manual_plot_path <- function(data_root, dataset, plot) {
  path <- file.path(data_root, dataset, plot)
  if (!dir.exists(path)) {
    stop("Plot directory not found: ", path)
  }
  path
}

manual_csv <- function(path, required) {
  if (!file.exists(path)) {
    stop("Required file not found: ", path)
  }
  for (sep in c(",", ";", "\t")) {
    x <- tryCatch(
      utils::read.csv(
        path,
        sep = sep,
        stringsAsFactors = FALSE,
        colClasses = "character",
        check.names = FALSE
      ),
      error = function(e) NULL
    )
    if (!is.null(x) && all(required %in% names(x))) return(x)
  }
  stop(
    "Required columns missing from ",
    path,
    ": ",
    paste(required, collapse = ", ")
  )
}
manual_unique <- function(x, label) {
  if (anyNA(x) || any(!nzchar(trimws(x))) || anyDuplicated(x)) {
    stop(label, " must contain unique, non-empty IDs.")
  }
}
manual_short_id <- function(x) sub("^.*_", "", sub("_norm$", "", x))
manual_outputs <- function(paths, overwrite) {
  if (!overwrite && any(file.exists(paths))) {
    stop(
      "Output already exists: ",
      paste(paths[file.exists(paths)], collapse = ", ")
    )
  }
}

# Apply only edits explicitly supplied by the user; each row updates one column.
# GAM settings are mandatory when use_gam is TRUE. No height cutoff is implicit.
manual_inventory_correction <- function(
  data_root,
  dataset,
  plot,
  edits = NULL,
  remove_ids = character(),
  min_height = NULL,
  use_gam = FALSE,
  gam_settings = NULL,
  species = NULL,
  buffer_size = 10,
  make_plots = FALSE,
  overwrite = FALSE
) {
  path <- manual_plot_path(data_root, dataset, plot)
  target <- file.path(path, "intermediate_results", "B_inventory_corrected.csv")
  manual_outputs(target, overwrite)
  inv <- utils::read.csv(file.path(
    path,
    "intermediate_results",
    "A_inventory.csv"
  ))
  if (!all(c("TreeID", "X", "Y", "DBH", "Height") %in% names(inv))) {
    stop("Inventory lacks required columns.")
  }
  manual_unique(as.character(inv$TreeID), "Inventory TreeID")
  if (!is.null(edits)) {
    if (!all(c("TreeID", "column", "value") %in% names(edits))) {
      stop("edits needs TreeID, column and value columns.")
    }
    if (anyDuplicated(paste(edits$TreeID, edits$column))) {
      stop("Duplicate inventory edits.")
    }
    for (i in seq_len(nrow(edits))) {
      row <- match(as.character(edits$TreeID[i]), as.character(inv$TreeID))
      col <- as.character(edits$column[i])
      if (is.na(row) || !col %in% c("X", "Y", "DBH", "Height")) {
        stop("Invalid inventory edit.")
      }
      v <- suppressWarnings(as.numeric(as.character(edits$value[i])))
      if (is.na(v) && !is.na(edits$value[i])) {
        stop("Inventory edit value must be numeric or NA.")
      }
      inv[row, col] <- v
    }
  }
  inv <- inv[
    !as.character(inv$TreeID) %in% as.character(remove_ids),
    ,
    drop = FALSE
  ]
  if (!is.null(min_height)) {
    inv <- inv[!is.na(inv$Height) & inv$Height >= min_height, , drop = FALSE]
  }
  if (use_gam) {
    needed <- c(
      "quantile_l",
      "quantile_u",
      "min_dbh",
      "correct_na",
      "correct_na_height"
    )
    if (is.null(gam_settings) || !all(needed %in% names(gam_settings))) {
      stop("Supply explicit GAM settings: ", paste(needed, collapse = ", "))
    }
    inv <- do.call(
      apply_inventory_gam_correction,
      c(
        list(inventory = inv, id_0 = NULL, make_plots = make_plots),
        gam_settings
      )
    )
  }
  meta <- manual_csv(
    file.path(data_root, "Metadata_master.csv"),
    c("dataset_abbr", "plot_name", "dominant_species")
  )
  meta <- meta[
    meta$dataset_abbr == dataset & meta$plot_name == plot,
    ,
    drop = FALSE
  ]
  if (
    nrow(meta) != 1L ||
      is.na(meta$dominant_species) ||
      !nzchar(meta$dominant_species)
  ) {
    stop("Expected one metadata row with dominant_species.")
  }
  inv$Species <- meta$dominant_species
  if (!is.null(species)) {
    if (!all(c("TreeID", "species") %in% names(species))) {
      stop("species needs TreeID and species columns.")
    }
    manual_unique(as.character(species$TreeID), "Species TreeID")
    m <- match(as.character(inv$TreeID), as.character(species$TreeID))
    use <- !is.na(m) & !is.na(species$species[m]) & nzchar(species$species[m])
    inv$Species[use] <- species$species[m[use]]
  }
  samples <- manual_csv(file.path(path, "SampleIDs.csv"), "TreeID")
  inv <- mark_edge_trees(
    inv,
    buffer_size = buffer_size,
    sample_tree_data = samples,
    plot_inventory = make_plots
  )
  dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(inv, target, row.names = FALSE)
  inv
}

prepare_cbh_neighbors <- function(
  data_root,
  dataset,
  plot,
  plot_filename,
  radius,
  voxel_size = 0.2,
  exclude_ids = NULL,
  overwrite = FALSE
) {
  path <- manual_plot_path(data_root, dataset, plot)
  # By default, use every non-empty TreeID in the optional exclusion file.
  # Pass a vector explicitly (including character()) to override this choice.
  if (is.null(exclude_ids)) {
    exclude_ids <- character()
    exclude_file <- file.path(path, "TreeID_exclude.csv")
    if (file.exists(exclude_file)) {
      ids <- trimws(manual_csv(exclude_file, "TreeID")$TreeID)
      exclude_ids <- unique(ids[!is.na(ids) & nzchar(ids)])
    }
  }
  target <- file.path(
    path,
    "intermediate_results",
    "Ea_proximity_neighbors.RData"
  )
  manual_outputs(target, overwrite)
  inv <- utils::read.csv(file.path(
    path,
    "intermediate_results",
    "B_inventory_corrected.csv"
  ))
  if (
    !all(c("TreeID", "X", "Y", "DBH", "Height", "sample_tree") %in% names(inv))
  ) {
    stop("Corrected inventory lacks required columns.")
  }
  sample_data <- inv[
    !is.na(inv$sample_tree) & inv$sample_tree,
    c("TreeID", "X", "Y", "DBH", "Height"),
    drop = FALSE
  ]
  if (!nrow(sample_data)) {
    stop("No sample trees in corrected inventory.")
  }
  las <- lidR::readLAS(file.path(path, plot_filename))
  # Ignore normalized attributes as in the previous manual workflow.
  cols <- intersect(c("Zref", "Z_norm", "Znorm"), names(las@data))
  if (length(cols)) {
    las@data[, cols] <- NULL
  }
  compute_proximity_neighbors(
    las,
    sample_data,
    id_0 = exclude_ids,
    radius_proximity = radius,
    save_path = dirname(target),
    voxel_size = voxel_size
  )
}

# Supply IDs explicitly, or omit them to annotate every normalized tree.
annotate_cbh <- function(
  data_root,
  dataset,
  plot,
  ids = NULL,
  overwrite = FALSE
) {
  path <- manual_plot_path(data_root, dataset, plot)
  files <- list.files(
    file.path(path, "individual_trees", "normalized"),
    pattern = "_norm\\.la[sz]$",
    full.names = TRUE,
    ignore.case = TRUE
  )
  stems <- sub("_norm$", "", tools::file_path_sans_ext(basename(files)))
  shorts <- manual_short_id(stems)
  manual_unique(shorts, "Normalized tree short IDs")
  if (!is.null(ids)) {
    missing <- setdiff(as.character(ids), shorts)
    if (length(missing)) {
      stop("No normalized tree for ID(s): ", paste(missing, collapse = ", "))
    }
    files <- files[shorts %in% as.character(ids)]
  }
  run_cbh_annotation(path, files, overwrite)
}

# Create notes once from the saved annotations; subsequent review is manual.
prepare_cbh_notes <- function(data_root, dataset, plot, overwrite = FALSE) {
  path <- manual_plot_path(data_root, dataset, plot)
  target <- file.path(path, "cbh_notes.csv")
  manual_outputs(target, overwrite)
  cbh <- manual_csv(
    file.path(path, "crown_base_heights.csv"),
    c("TreeID", "cbh", "scbh")
  )
  ids <- manual_short_id(cbh$TreeID)
  manual_unique(ids, "Annotation short IDs")
  samples <- manual_csv(file.path(path, "SampleIDs.csv"), "TreeID")
  species <- if ("species" %in% names(samples)) {
    samples$species[match(ids, samples$TreeID)]
  } else {
    rep(NA_character_, length(ids))
  }
  notes <- data.frame(
    TreeID = ids,
    exclude_reason = ifelse(is.na(cbh$cbh) | cbh$cbh == "", "X", NA_character_),
    species = species,
    secondary_crown_rel = ifelse(!is.na(cbh$scbh) & cbh$scbh != "", TRUE, NA)
  )
  utils::write.csv(notes, target, row.names = FALSE)
  notes
}
review_cbh <- function(data_root, dataset, plot) {
  review_cbh_snapshots(manual_plot_path(data_root, dataset, plot))
}

# Tree-data IDs must match actual normalized filenames used by downstream B.
# Species changes require an explicit, collision-checked rename before this stage.
rename_normalized_species <- function(
  data_root,
  dataset,
  plot,
  species,
  dry_run = TRUE
) {
  path <- manual_plot_path(data_root, dataset, plot)
  if (!all(c("TreeID", "species") %in% names(species))) {
    stop("species needs TreeID and species columns.")
  }
  manual_unique(as.character(species$TreeID), "Species TreeID")
  if (
    anyNA(species$species) || any(!grepl("^[A-Za-z0-9-]+$", species$species))
  ) {
    stop("Invalid species code.")
  }
  files <- list.files(
    file.path(path, "individual_trees", "normalized"),
    pattern = "_norm\\.la[sz]$",
    full.names = TRUE,
    ignore.case = TRUE
  )
  stems <- sub("_norm$", "", tools::file_path_sans_ext(basename(files)))
  ids <- manual_short_id(stems)
  manual_unique(ids, "Normalized tree short IDs")
  if (length(setdiff(as.character(species$TreeID), ids))) {
    stop("Some requested IDs have no normalized file.")
  }
  m <- match(ids, as.character(species$TreeID))
  prefix <- paste0(plot, "_")
  if (any(!startsWith(stems[!is.na(m)], prefix))) {
    stop("Filename does not start with plot name.")
  }
  dest <- files
  for (i in which(!is.na(m))) {
    dest[i] <- file.path(
      dirname(files[i]),
      paste0(
        plot,
        "_",
        species$species[m[i]],
        "_",
        ids[i],
        "_norm.",
        tools::file_ext(files[i])
      )
    )
  }
  # Both paths are in the same directory; compare filenames so mixed Windows
  # path separators do not make an unchanged file look like a rename.
  changed <- basename(files) != basename(dest)
  if (anyDuplicated(tolower(dest)) || any(file.exists(dest[changed]))) {
    stop("Rename would collide with an existing file.")
  }
  plan <- data.frame(from = files[changed], to = dest[changed])
  if (!dry_run) {
    for (i in seq_len(nrow(plan))) {
      if (!file.rename(plan$from[i], plan$to[i])) {
        stop("Rename failed: ", plan$from[i])
      }
    }
  }
  plan
}

finish_preparation <- function(
  data_root,
  dataset,
  plot,
  spacing = 0.5,
  overwrite = FALSE,
  verbose = FALSE
) {
  path <- manual_plot_path(data_root, dataset, plot)
  cbh <- manual_csv(
    file.path(path, "crown_base_heights.csv"),
    c("TreeID", "cbh", "scbh")
  )
  notes <- manual_csv(
    file.path(path, "cbh_notes.csv"),
    c("TreeID", "exclude_reason", "species", "secondary_crown_rel")
  )
  notes$TreeID <- trimws(notes$TreeID)
  notes$species <- trimws(notes$species)
  samples <- manual_csv(file.path(path, "SampleIDs.csv"), "TreeID")
  stems <- utils::read.csv(
    file.path(path, "stem_bases_and_offsets.csv"),
    stringsAsFactors = FALSE
  )
  for (col in intersect(
    c("tree_height", "cbh", "sh", "scbh", "dbzh"),
    names(cbh)
  )) {
    cbh[[col]] <- as.numeric(cbh[[col]])
  }
  ids <- manual_short_id(cbh$TreeID)
  stem_ids <- manual_short_id(stems$TreeID)
  manual_unique(ids, "Annotation short IDs")
  manual_unique(stem_ids, "Stem short IDs")
  manual_unique(notes$TreeID, "Notes TreeID")
  if (length(setdiff(ids, stem_ids)) || length(setdiff(ids, notes$TreeID))) {
    stop("Annotations missing corresponding stem data or reviewed notes.")
  }
  nm <- match(ids, notes$TreeID)
  sm <- match(ids, stem_ids)
  secondary <- toupper(trimws(notes$secondary_crown_rel[nm]))
  secondary[is.na(secondary) | secondary == ""] <- "FALSE"
  if (any(!secondary %in% c("TRUE", "FALSE", "T", "F", "1", "0"))) {
    stop("Invalid secondary_crown_rel value.")
  }
  use_secondary <- secondary %in% c("TRUE", "T", "1")
  if (any(use_secondary & is.na(cbh$scbh))) {
    stop("A tree marked for secondary crown has no SCBH.")
  }
  excluded <- character()
  exclude_file <- file.path(path, "TreeID_exclude.csv")
  if (file.exists(exclude_file)) {
    excluded <- manual_csv(exclude_file, "TreeID")$TreeID
  }
  meta <- manual_csv(
    file.path(data_root, "Metadata_master.csv"),
    c("dataset_abbr", "plot_name", "dominant_species")
  )
  meta <- meta[
    meta$dataset_abbr == dataset & meta$plot_name == plot,
    ,
    drop = FALSE
  ]
  if (nrow(meta) != 1L) {
    stop("Expected exactly one metadata row.")
  }
  sp <- notes$species[nm]
  sp[is.na(sp) | sp == ""] <- meta$dominant_species
  if (anyNA(sp) || any(!nzchar(sp))) {
    stop("Every annotated tree needs a species code.")
  }
  # Keep IDs aligned with actual filenames; never silently rename input data.
  norm_dir <- file.path(path, "individual_trees", "normalized")
  files <- list.files(
    norm_dir,
    pattern = "_norm\\.la[sz]$",
    full.names = TRUE,
    ignore.case = TRUE
  )
  names_files <- sub("_norm$", "", tools::file_path_sans_ext(basename(files)))
  file_short <- manual_short_id(names_files)
  manual_unique(file_short, "Normalized tree short IDs")
  fm <- match(ids, file_short)
  if (anyNA(fm)) {
    stop("Some annotated trees lack normalized point clouds.")
  }
  expected <- paste0(plot, "_", sp, "_", ids)
  if (any(names_files[fm] != expected)) {
    mismatch <- which(names_files[fm] != expected)
    stop(
      "Species/filename mismatch for TreeID(s): ", paste(ids[mismatch], collapse = ", "),
      ". Review the rename plan and run rename_normalized_species(dry_run = FALSE) before continuing."
    )
  }
  cbh$TreeID <- names_files[fm]
  cbh$TreeID_short <- ids
  cbh$SampleTree <- ids %in% samples$TreeID
  cbh$ExcludeTree <- ids %in%
    excluded |
    (!is.na(notes$exclude_reason[nm]) & nzchar(notes$exclude_reason[nm]))
  cbh$Species <- sp
  cbh$tree_height <- NULL
  stems$TreeID <- NULL
  tree_data <- cbind(cbh, stems[sm, , drop = FALSE])
  tree_data2 <- tree_data
  tree_data2$cbh_notanalysis <- tree_data2$cbh
  tree_data2$cbh[use_secondary] <- tree_data2$scbh[use_secondary]
  targets <- c(
    file.path(path, paste0(plot, "_tree_data.csv")),
    file.path(path, paste0(plot, "_tree_data2.csv"))
  )
  down_dir <- file.path(path, "individual_trees", "downsampled")
  down_targets <- file.path(
    down_dir,
    paste0(cbh$TreeID[!is.na(tree_data2$cbh)], "_norm_downsC.las")
  )
  manual_outputs(c(targets, down_targets), overwrite)
  if (
    !is.numeric(spacing) ||
      length(spacing) != 1L ||
      is.na(spacing) ||
      spacing <= 0
  ) {
    stop("spacing must be positive.")
  }
  if (!"spacing" %in% names(formals(CspStandSegmentation::fds))) {
    stop(
      "Installed CspStandSegmentation::fds does not support spacing-based sampling; install the compatible project version before continuing."
    )
  }
  utils::write.csv(tree_data, targets[1], row.names = FALSE)
  utils::write.csv(tree_data2, targets[2], row.names = FALSE)
  dir.create(down_dir, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_along(fm)) {
    if (is.na(tree_data2$cbh[i])) {
      warning("No analysis CBH for ", cbh$TreeID[i], "; not downsampled.")
      next
    }
    las <- lidR::readLAS(files[fm[i]])
    if (lidR::is.empty(las)) {
      warning("Empty tree: ", files[fm[i]])
      next
    }
    trees <- stats::setNames(list(las), cbh$TreeID[i])
    fds_crowns(
      trees,
      tree_data2,
      spacing = spacing,
      save_path = down_dir,
      verbose = verbose
    )
  }
  invisible(list(tree_data = tree_data, tree_data2 = tree_data2))
}
