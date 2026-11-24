pts <- tree_pts[
  Z >= z0 - slice_thickness_m / 2 &
    Z <  z0 + slice_thickness_m / 2
]

prep_fun <- getFromNamespace(".prep_chip", "CspStandSegmentation")
ctx_fun  <- getFromNamespace(".get_circle_ctx", "CspStandSegmentation")

mark <- function(x) {
  cat(x, "\n")
  flush.console()
}

mark("1: preparing chip")
prep <- prep_fun(
  pts, c(x0, y0),
  window_size_m = 2, chip_n = 200L,
  slice_thickness_m = slice_thickness_m,
  min_points = 50L
)

if (is.null(prep)) stop("Not enough usable points in this slice")

#mark("2: getting model")
#ctx <- ctx_fun()
#print(ctx$device)
#
#mark("3: creating tensor")
#x <- torch::torch_tensor(
#  array(prep$chip, dim = c(1L, dim(prep$chip))),
#  dtype = torch::torch_float()
#)$to(device = ctx$device)
#
#mark("4: running model")
#out <- torch::with_no_grad(ctx$model(x))
#
#mark("5: moving outputs to CPU")
#p <- torch::as_array(torch::torch_sigmoid(out$logit_stem)$cpu())
#reg <- torch::as_array(out$reg$cpu())
#
#mark("6: success")

ckpt <- "C:/Users/Kroener/Documents/CspStandSegmentation/R/CNN_MobileNetV3Large_v1.pt"
stopifnot(file.exists(ckpt))


cat("Loading on CPU\n"); flush.console()
obj <- CspStandSegmentation::circlecnn_load_checkpoint(
  ckpt,
  device = torch::torch_device("cpu"),
  use_pretrained = FALSE
)
obj$model$eval()

x <- torch::torch_tensor(
  array(prep$chip, dim = c(1L, dim(prep$chip))),
  dtype = torch::torch_float()
)

print(x$size())
stopifnot(all(is.finite(prep$chip)))

cat("CPU forward\n"); flush.console()
out <- torch::with_no_grad(obj$model(x))

cat("CPU success\n"); flush.console()






library(data.table)
library(CspStandSegmentation)

# ── 1. Load checkpoint explicitly on CPU ────────────────────────────────

ckpt <- paste0(
  "C:/Users/Kroener/Documents/CspStandSegmentation/R/",
  "CNN_MobileNetV3Large_v1.pt"
)
stopifnot(file.exists(ckpt))

cat("Loading checkpoint on CPU\n")
flush.console()

cpu <- torch::torch_device("cpu")

obj <- CspStandSegmentation::circlecnn_load_checkpoint(
  ckpt,
  device = cpu,
  use_pretrained = FALSE
)
obj$model$eval()

# The package's context loader checks this global cache first.
if (!exists(".stemq_cache", envir = .GlobalEnv, inherits = FALSE)) {
  assign(
    ".stemq_cache",
    new.env(parent = emptyenv()),
    envir = .GlobalEnv
  )
}

.stemq_cache$ctx <- list(model = obj$model, device = cpu)

# ── 2. Function with progress markers and crash-input saving ────────────

process_trunk_slices_KK <- function(
    tree_pts,
    x0,
    y0,
    z0,
    dbh0,
    slice_thickness_m = 0.6,
    z_max_rel = 10,
    p_min = 0.6
) {
  predict_circle <- getFromNamespace(
    ".predict_circle", "CspStandSegmentation"
  )
  
  mark <- function(...) {
    cat(..., "\n")
    flush.console()
  }
  
  make_row <- function(z, cx, cy, r, p) {
    data.frame(
      slice_z = z,
      center_x = cx,
      center_y = cy,
      radius = r,
      p_stem = p
    )
  }
  
  tree_pts <- data.table::as.data.table(tree_pts)
  z_seq <- seq(z0, z0 + z_max_rel, by = slice_thickness_m)
  anchor <- c(x0, y0, dbh0 / 2)
  out <- vector("list", length(z_seq))
  
  for (i in seq_along(z_seq)) {
    zi <- z_seq[i]
    
    pts_i <- tree_pts[
      Z >= zi - slice_thickness_m / 2 &
        Z < zi + slice_thickness_m / 2
    ]
    
    mark(
      "BEFORE prediction: slice", i, "/", length(z_seq),
      "| z =", zi, "| points =", nrow(pts_i)
    )
    
    # Overwritten each iteration; survives a session crash.
    saveRDS(
      list(
        slice = i,
        z = zi,
        pts = pts_i,
        center_xy = anchor[1:2],
        slice_thickness_m = slice_thickness_m
      ),
      file = "last_slice.rds"
    )
    
    pred <- predict_circle(
      pts_i,
      anchor[1:2],
      slice_thickness_m = slice_thickness_m
    )
    
    mark("AFTER prediction: slice", i)
    
    # Also reject non-finite center coordinates.
    ok <- all(is.finite(c(
      pred$p_stem, pred$r, pred$cx, pred$cy
    ))) &&
      pred$p_stem >= p_min &&
      pred$r > 0
    
    if (i == 1L) {
      ok <- ok &&
        is.finite(dbh0) &&
        sqrt((pred$cx - x0)^2 + (pred$cy - y0)^2) <= dbh0
      
      if (ok) {
        anchor <- c(pred$cx, pred$cy, pred$r)
        out[[i]] <- make_row(
          zi, pred$cx, pred$cy, pred$r, pred$p_stem
        )
      } else {
        out[[i]] <- make_row(
          zi, x0, y0, dbh0 / 2, pred$p_stem
        )
      }
      
    } else if (ok && is.finite(anchor[3])) {
      d <- sqrt(
        (pred$cx - anchor[1])^2 +
          (pred$cy - anchor[2])^2
      )
      r_gate <- max(anchor[3], 0.3)
      
      if (d <= 2 * r_gate) {
        anchor <- c(pred$cx, pred$cy, pred$r)
        out[[i]] <- make_row(
          zi, pred$cx, pred$cy, pred$r, pred$p_stem
        )
      } else {
        out[[i]] <- make_row(
          zi, NA_real_, NA_real_, NA_real_, pred$p_stem
        )
      }
    }
  }
  
  data.table::rbindlist(out)
}

# ── 3. Run ─────────────────────────────────────────────────────────────

cat("Crash-input file:", file.path(getwd(), "last_slice.rds"), "\n")
flush.console()

result <- process_trunk_slices_KK(
  tree_pts = tree_pts,
  x0 = x0,
  y0 = y0,
  z0 = z0,
  dbh0 = dbh0,
  slice_thickness_m = 0.6,
  z_max_rel = 10,
  p_min = 0.6
)

print(result)




# Use the same package installation as your workflow
lib_stem <- "C:/Users/Kroener/AppData/Local/Programs/R/R-4.4.3/library_stem"
.libPaths(c(lib_stem, .libPaths()))

library(CspStandSegmentation)
library(lidR)

# Source the file defining fit_dbh_single_tree(), if needed.
# Do NOT load the CNN checkpoint yet.

d <- readRDS("dbh_crash_input.rds")
d

cat("Testing DBH:", d$tree_name, "\n")
flush.console()

dbh_pars <- fit_dbh_single_tree(d$tree, seed = d$seed)

print(dbh_pars)









