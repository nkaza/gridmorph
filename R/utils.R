## Shared helpers: valid-cell derivation, mass/weight handling, CRS and
## input validation, Monte Carlo sampling, and temp-file cleanup used by
## every exported index function in this package.
##
## SHAPE RULE: a cell is part of the shape iff its value is strictly
## greater than 0 - NA, 0, and negative values are all holes alike.
## `weighted` then controls each valid cell's mass: `rast`'s own values
## when TRUE, a constant 1 when FALSE (an exact, not approximate,
## reproduction of the old unweighted convention - see `.resolve_weight_raster()`).
##
## PLANAR CRS REQUIRED: this package's point-based geometry (line-
## crossing tests, pairwise distances, moment tensors, circle fitting)
## works in raw x/y coordinates, which is only physical distance under a
## projected CRS. A genuine geographic (lon/lat) CRS is rejected with an
## error (`.check_planar_crs()`); a missing CRS only warns, since there's
## nothing to check it against.

#' Evaluate `expr`, muffling any warning mentioning "crs" - swallows
#' terra's own scattered "unknown crs" chatter once `.check_planar_crs()`
#' has already told the caller once.
#' @param expr an expression to evaluate
#' @return the value of `expr`
#' @noRd
.muffle_crs_warnings <- function(expr) {
    withCallingHandlers(expr, warning = function(w) {
        if (grepl("crs", conditionMessage(w), ignore.case = TRUE)) {
            invokeRestart("muffleWarning")
        }
    })
}

#' Hard-errors on a geographic (longitude/latitude) CRS - not because
#' area/distance/perimeter can't be computed correctly there (terra's own
#' `distance()`/`perim()`/`expanse()` do, via geodesic math), but because
#' this package's own point-based geometry assumes planar coordinates
#' throughout and is not geodesic-aware. Warns instead of erroring when
#' `rast` has no CRS at all, since terra's primitives already fall back
#' to plain Euclidean math in that case.
#' @param rast terra SpatRaster, the exported function's own primary input
#' @param fn_name character, the calling function's own name, for the
#'   error/warning message
#' @return invisible `NULL`
#' @noRd
.check_planar_crs <- function(rast, fn_name) {
    # terra::is.lonlat()'s own `warn` does not suppress this warning; it
    # fires unconditionally in the missing-CRS branch
    lonlat <- .muffle_crs_warnings(terra::is.lonlat(rast, warn = FALSE))
    if (isTRUE(lonlat)) {
        stop(
            fn_name, "(): `rast` has a geographic (longitude/latitude) CRS (", terra::crs(rast, describe = TRUE)$name,
            "). This is not because area, distance, or perimeter can't be computed correctly on geographic ",
            "data - terra's own distance()/perim()/expanse() do that correctly, via geodesic math. The actual ",
            "problem is that this package's own point-based geometry (line-crossing tests for convexity, ",
            "pairwise distances for span/radial_concentration, moment-tensor calculations, minimum-enclosing- ",
            "circle fitting) works directly in raw x/y coordinate space throughout, which assumes planar ",
            "(Cartesian) coordinates and is not yet geodesic-aware. Reproject to a suitable projected CRS ",
            "first (e.g. via terra::project()) before calling this function - not silently corrected here."
        )
    }
    if (is.na(lonlat)) {
        warning(fn_name, "(): `rast` has no CRS set. Every computation here assumes `rast`'s own x/y ",
            "coordinate units already ARE physical planar distance (as they would be for a purely ",
            "synthetic/abstract grid) - proceeding on that assumption. If this raster represents ",
            "real-world geographic data, set its CRS explicitly (e.g. terra::crs(rast) <- \"EPSG:...\") ",
            "so a geographic CRS can be caught and rejected here instead of silently assumed planar.",
            call. = FALSE
        )
    }
    invisible(NULL)
}

#' Hard-errors when `rast` has more than one layer - every index here
#' expects a single 2D field, with no defined meaning for "the shape"
#' across several layers at once.
#' @param rast terra SpatRaster, the exported function's own primary input
#' @param fn_name character, the calling function's own name, for the
#'   error message
#' @return invisible `NULL`
#' @noRd
.check_single_layer <- function(rast, fn_name) {
    if (terra::nlyr(rast) > 1) {
        stop(
            fn_name, "(): `rast` has ", terra::nlyr(rast), " layers; every index in this package ",
            "expects a single-layer SpatRaster - there's no defined \"the shape\" across several ",
            "layers at once. Select one layer first, e.g. rast[[1]] or rast[[\"layer_name\"]]."
        )
    }
    invisible(NULL)
}

#' Warns (does not exclude - `.valid_cells()` already excludes a negative
#' cell exactly like `0` or `NA`) when `rast` has any negative value,
#' since that's a common symptom of an unconverted "NA sentinel" (e.g.
#' `-999` for missing data) rather than deliberately excluded background.
#' @param rast terra SpatRaster, the exported function's own primary input
#' @param fn_name character, the calling function's own name, for the
#'   warning message
#' @return invisible `NULL`
#' @noRd
.check_negative_values <- function(rast, fn_name) {
    min_val <- as.numeric(terra::global(rast, "min", na.rm = TRUE)[1, 1])
    if (!is.na(min_val) && min_val < 0) {
        warning(fn_name, "(): `rast` has negative values (minimum ", min_val, "). Every index in ",
            "this package already treats a cell as OUTSIDE the shape unless its value is ",
            "strictly greater than 0 - 0, negative values, and NA are all holes alike - so ",
            "negative cells are excluded already, not used as negative mass. This is a common ",
            "symptom of an unconverted NA sentinel (e.g. -999 for missing data): if that's what ",
            "these are, set them to NA explicitly first (rast[rast < 0] <- NA) so it reads as ",
            "genuinely missing data rather than an excluded-but-still-numeric cell; if they're ",
            "real data you intend to exclude this way, this warning can be ignored.",
            call. = FALSE
        )
    }
    invisible(NULL)
}

#' Evaluate `expr`, muffling any warning mentioning "negative values" -
#' the `.check_negative_values()` analogue of `.muffle_crs_warnings()`.
#' @param expr an expression to evaluate
#' @return the value of `expr`
#' @noRd
.muffle_negative_value_warnings <- function(expr) {
    withCallingHandlers(expr, warning = function(w) {
        if (grepl("negative values", conditionMessage(w), ignore.case = TRUE)) {
            invokeRestart("muffleWarning")
        }
    })
}

#' The single boolean "valid cell" indicator every index computes over:
#' part of the shape iff strictly greater than `0`. On a categorical
#' (`terra::is.factor()`) raster, a cell coded `0` or negative is still a
#' hole even if that code is one of the raster's own real class levels -
#' deliberately unchanged for categorical input, since every index's own
#' notion of "shape" is built on this rule.
#' @param x terra SpatRaster (an exported function's own `rast` argument)
#' @return logical terra SpatRaster
#' @noRd
.valid_cells <- function(x) {
    if (!inherits(x, "SpatRaster")) stop("`rast` must be a terra SpatRaster.")
    !is.na(x) & (x > 0)
}

#' Builds a rasterized disk at a given cell size and (approximately)
#' target valid-cell count, centred on its own raster - shared by every
#' index whose reference needs computing through the same raster
#' measurement pipeline as the input, rather than a pure closed-form
#' formula. Never lands on exactly `n_valid` cells, but the resulting
#' mismatch leaves the reference computation stable.
#' @param cell_area scalar, one cell's area
#' @param n_valid target valid-cell count (approximate)
#' @param phase length-2 numeric, `c(x, y)` offset of the disk's own
#'   centre from the raster's centre, in cell-size units. Default `c(0,
#'   0)`; `gm_polsby_popper_index()`'s phase-averaged reference is the
#'   one caller that varies this
#' @return logical terra SpatRaster (TRUE = inside the disk), the same
#'   convention `.valid_cells()` returns
#' @noRd
.reference_disk_raster <- function(cell_area, n_valid, phase = c(0, 0)) {
    cell_size <- sqrt(cell_area)
    R <- sqrt(n_valid * cell_area / pi)
    pad <- ceiling(R / cell_size) + 2L
    n <- 2L * pad + 1L
    ext <- n * cell_size
    ref <- terra::rast(nrows = n, ncols = n, xmin = 0, xmax = ext, ymin = 0, ymax = ext, crs = "local")
    xy <- terra::xyFromCell(ref, seq_len(terra::ncell(ref)))
    cx <- ext / 2 + phase[1] * cell_size
    cy <- ext / 2 + phase[2] * cell_size
    d <- sqrt((xy[, 1] - cx)^2 + (xy[, 2] - cy)^2)
    terra::values(ref) <- ifelse(d <= R, 1, NA)
    !is.na(ref)
}

#' Warns (does not error) when `weighted = TRUE` is requested on a
#' categorical raster: its category code numbers would be used as the
#' weight value directly (a density for most indices, a friction-surface
#' cost for `gm_geodesic_core_index()` - the generic term "weight" is used
#' here since this warning is shared across both roles), which is rarely
#' the intended comparison.
#' @param rast terra SpatRaster
#' @return invisible `NULL`
#' @noRd
.warn_categorical_weighted <- function(rast) {
    warning("`rast` is a categorical raster (terra::is.factor(rast) is TRUE) and weighted = TRUE: ",
        "its category CODE NUMBERS will be used as the weight value directly, not just its footprint. ",
        "This is rarely the intended comparison for categorical data - pass weighted = FALSE to use ",
        "only where rast is nonzero/non-NA, ignoring the category codes themselves. Proceeding with ",
        "the codes as weight, since weighted = TRUE was explicitly requested.",
        call. = FALSE
    )
    invisible(NULL)
}

#' Evaluate `expr`, muffling any warning mentioning "categorical" - the
#' `.warn_categorical_weighted()` analogue of `.muffle_crs_warnings()`.
#' @param expr an expression to evaluate
#' @return the value of `expr`
#' @noRd
.muffle_categorical_warnings <- function(expr) {
    withCallingHandlers(expr, warning = function(w) {
        if (grepl("categorical", conditionMessage(w), ignore.case = TRUE)) {
            invokeRestart("muffleWarning")
        }
    })
}

#' The per-cell DENSITY every index computes over: `rast`'s own values
#' when `weighted = TRUE` (each cell's own mass is `value * cell_area`),
#' or a constant 1 over every valid cell when `FALSE` (an exact
#' reproduction of the old unweighted convention). `is.factor()` is used
#' (rather than a value-distribution heuristic) to detect categorical
#' input, so it never false-positives on legitimately discrete weighted
#' data (e.g. a per-cell density that happens to take only a few distinct
#' values) that just has few distinct values. NOTE: a raster holding a raw
#' per-cell COUNT (not yet divided by cell area) should be converted
#' before being passed as `rast` here - see `gm_depth_index()`'s own
#' `@param weighted` doc for the cross-package convention this matches.
#' @param rast terra SpatRaster, the exported function's own primary input
#' @param valid logical terra SpatRaster, `.valid_cells(rast)`
#' @param weighted logical
#' @return terra SpatRaster
#' @noRd
.resolve_weight_raster <- function(rast, valid, weighted) {
    if (!weighted) {
        return(terra::ifel(valid, 1, NA))
    }
    if (terra::is.factor(rast)) .warn_categorical_weighted(rast)
    rast
}

#' Adaptive exact/binned (density, count) pairs for a concentric-rings
#' weighted reference construction, shared by `gm_depth_index()`'s D1
#' reference and `gm_moment_of_inertia_index()`'s J_ref.
#'
#' Exact below `n_bins` valid cells (one ring per cell). Above it, bins
#' `density_raster`'s values into `n_bins` levels via `terra::app()` +
#' `terra::freq()` (chunk-safe; never materialises the full per-cell
#' vector) - `terra::classify()` + `freq()` was rejected here because
#' `freq()` silently omits empty bins, which would misattribute counts
#' under positional bin-index mapping. Relative error vs. the exact
#' computation is ~12% at 10 bins, ~0.4% at 300, ~0.1% at 1000; the
#' default `n_bins = 1000` trades that small residual error, only above
#' the threshold, for a hard memory bound.
#'
#' Three mutually exclusive modes:
#'  - `"exact"`: `n_valid <= n_bins`, every cell is its own bin
#'  - `"degenerate"`: density has zero range (e.g. uniform weight)
#'  - `"binned"`: the general case - `r_idx` is a real bin-index raster
#' @param valid logical terra SpatRaster (TRUE = inside the shape)
#' @param density_raster terra SpatRaster, need not already be masked to
#'   `valid` - masked internally
#' @param n_bins integer, the exact/binned threshold and bin count
#' @return a mode-tagged list (see above)
#' @noRd
.bin_index_raster <- function(valid, density_raster, n_bins) {
    d <- terra::ifel(valid, density_raster, NA)
    n_valid <- as.numeric(terra::global(valid, "sum", na.rm = TRUE)[1, 1])
    if (n_valid <= n_bins) {
        return(list(mode = "exact", d = d, n_valid = n_valid))
    }

    rng <- as.numeric(terra::global(d, "range", na.rm = TRUE)[1, ])
    if (!all(is.finite(rng)) || rng[2] <= rng[1]) {
        return(list(mode = "degenerate", value = if (is.finite(rng[1])) rng[1] else 0, n_valid = n_valid))
    }

    bin_width <- (rng[2] - rng[1]) / n_bins
    r_idx <- terra::app(d, fun = \(x) pmin(floor((x - rng[1]) / bin_width), n_bins - 1))
    list(mode = "binned", r_idx = r_idx, rng = rng, bin_width = bin_width, n_valid = n_valid)
}

#' `density_raster` must be a genuine per-unit-area quantity (`w /
#' cell_area`), not the raw `.resolve_weight_raster()` output - every caller (depth,
#' span, radial-concentration, geodesic span/core) now divides by
#' `cell_area` before calling this, matching `gm_moment_of_inertia_index()`'s
#' own `.density_raster()`. Previously five of the six callers passed raw
#' weight directly, mislabeled as "density" here and in `.bin_index_raster()`
#' - dimensionally wrong, but numerically invisible today because every
#' cell in a gridmorph raster shares one global `cell_area`: ring SIZE is
#' built from cell count alone (never from this argument), and every place
#' this argument enters a formula is a normalized ratio/weighted-mean, so a
#' uniform rescale (raw weight vs. true density differ only by the same
#' constant `cell_area` for every cell) cancels out. `gm_moment_of_inertia_index()`
#' already suffered this exact bug for real once (see `.density_raster()`'s
#' own header, `R/moment-indices.R`) before J_ref and Ixx/Iyy/Ixy were
#' unified onto one correctly-scaled density - fixed here for consistency
#' and to remove the latent risk if `cell_area` ever stops being uniform
#' (e.g. a warped/geographic grid), not because of an observed numeric bug.
#' @param valid logical terra SpatRaster (TRUE = inside the shape)
#' @param density_raster terra SpatRaster, the same per-cell density
#'   quantity the caller's own moment/reference formula uses. Need not
#'   already be masked to `valid` - masked internally.
#' @param n_bins integer, the exact/binned threshold and bin count
#' @return `list(density, count)`, both numeric vectors sorted
#'   density-descending, `sum(count) == n_valid`
#' @noRd
.adaptive_density_bins <- function(valid, density_raster, n_bins = 1000) {
    b <- .bin_index_raster(valid, density_raster, n_bins)

    if (b$mode == "exact") {
        d_v <- b$d |>
            terra::values() |>
            as.vector()
        d_v <- d_v[!is.na(d_v)]
        return(list(density = sort(d_v, decreasing = TRUE), count = rep(1, length(d_v))))
    }
    if (b$mode == "degenerate") {
        return(list(density = b$value, count = b$n_valid))
    }

    f <- terra::freq(b$r_idx)
    bin_mid <- b$rng[1] + (f$value + 0.5) * b$bin_width
    ord <- order(bin_mid, decreasing = TRUE)
    list(density = bin_mid[ord], count = f$count[ord])
}

#' Best-effort estimate of currently-available system memory, in MB -
#' used only to size a Monte Carlo sample ceiling, never to guarantee
#' anything, so a wrong answer just makes the ceiling more/less
#' conservative. Reads `/proc/meminfo`'s `MemAvailable` on Linux,
#' `vm_stat`'s free + inactive + speculative pages on macOS (the analogue
#' of `MemAvailable`: macOS keeps "Pages free" deliberately small and
#' hands inactive pages out on demand, so free pages alone swung between
#' a few hundred MB and several GB with ordinary use and made the ceiling,
#' and tests near it, flaky); falls back to a fixed conservative constant
#' everywhere else, including on parse failure.
#' @return numeric, estimated available memory in MB
#' @noRd
.available_memory_mb <- function() {
    fallback_mb <- 2048
    tryCatch(
        {
            sys <- Sys.info()[["sysname"]]
            if (identical(sys, "Linux") && file.exists("/proc/meminfo")) {
                meminfo <- readLines("/proc/meminfo", n = 5L, warn = FALSE)
                avail <- grep("^MemAvailable:", meminfo, value = TRUE)
                kb <- if (length(avail) == 1) {
                    as.numeric(regmatches(avail, regexpr("[0-9]+", avail)))
                } else {
                    NA_real_
                }
                if (is.finite(kb) && kb > 0) {
                    return(kb / 1024)
                }
                fallback_mb
            } else if (identical(sys, "Darwin")) {
                vmstat <- system("vm_stat", intern = TRUE, ignore.stderr = TRUE)
                page_line <- grep("page size of", vmstat, value = TRUE)
                page_bytes <- if (length(page_line) == 1) {
                    as.numeric(regmatches(page_line, regexpr("[0-9]+", page_line)))
                } else {
                    NA_real_
                }
                if (!is.finite(page_bytes) || page_bytes <= 0) page_bytes <- 4096
                count_pages <- function(label) {
                    line <- grep(paste0("^Pages ", label, ":"), vmstat, value = TRUE)
                    if (length(line) == 1) as.numeric(regmatches(line, regexpr("[0-9]+", line))) else NA_real_
                }
                pages <- sum(purrr::map_dbl(c("free", "inactive", "speculative"), count_pages), na.rm = TRUE)
                if (is.finite(pages) && pages > 0) {
                    return(pages * page_bytes / 1024^2)
                }
                fallback_mb
            } else {
                fallback_mb
            }
        },
        error = function(e) fallback_mb,
        warning = function(w) fallback_mb
    )
}

#' Draws `size` points from the shape, density-weighted proportional to
#' `weight`'s own value (uniform sampling falls out automatically when
#' `weight` is spatially constant). Shared by `gm_convexity_index()`,
#' `gm_span_index()`, `gm_radial_concentration_index()`, and the
#' geodesic indices.
#'
#' Each point is a uniform draw from INSIDE its chosen cell, not that
#' cell's centre: the indices compare the shape against a continuous
#' reference disk of the same area, so the shape must be treated as a
#' continuous region too. Snapping to cell centres makes a one-cell shape
#' a single point (mean pairwise distance 0, so `gm_span_index()` returned
#' `Inf` and `gm_radial_concentration_index()` ~1e8) and biases every small
#' shape towards looking more compact than its reference. Callers that
#' need cells (the geodesic indices) recover them with
#' `terra::cellFromXY()`, which the within-cell jitter leaves unchanged.
#'
#' `replace = TRUE` is load-bearing, not incidental: every one of these
#' indices is a Monte Carlo estimate of an expectation over i.i.d. draws,
#' and sampling without replacement would make each draw depend on every
#' earlier one, silently breaking that justification.
#'
#' Cells are picked without `terra::spatSample()`, which on a sparse
#' raster (valid cells a small fraction of the extent) silently returns
#' FEWER points than requested with `method = "random", na.rm = TRUE`
#' (e.g. 38 of 1000 at 0.7% coverage) - `gm_convexity_index()` then failed
#' with "subscript out of bounds". Instead: `"exact"` mode (at most
#' `n_bins` valid cells) enumerates the valid cells and draws among them
#' directly; `"degenerate"` mode (spatially-constant weight) uses
#' `.rejection_sample_cells()`, whose cost scales with `size` rather than
#' the raster; `"binned"` mode uses `.sample_from_bins()`. Every path
#' returns exactly `size` points.
#' @param valid logical terra SpatRaster (TRUE = inside the shape)
#' @param weight terra SpatRaster, the same raster the shape itself was
#'   derived from - need not already be masked to `valid`, masked
#'   internally
#' @param size integer, number of points to draw
#' @param n_bins integer, the exact/binned threshold
#' @return `size` x 2 numeric coordinate matrix, columns `x`, `y`
#' @noRd
.sample_valid_points <- function(valid, weight, size, n_bins = 1000) {
    b <- .bin_index_raster(valid, weight, n_bins)

    cells <- switch(b$mode,
        exact = {
            ok <- as.vector(terra::cells(terra::ifel(valid, 1, NA)))
            wv <- terra::extract(weight, ok)[[1]]
            prob <- if (length(ok) > 1 && all(is.finite(wv)) && any(wv != wv[1])) wv else NULL
            ok[sample.int(length(ok), size, replace = TRUE, prob = prob)]
        },
        degenerate = .rejection_sample_cells(valid, size, b$n_valid, target = 1, vals = .cell_values_if_fits(valid)),
        binned = .sample_from_bins(b, size)
    )
    .jitter_in_cells(valid, cells)
}

#' Uniform point inside each given cell (see `.sample_valid_points()`).
#' @noRd
.jitter_in_cells <- function(r, cells) {
    xy <- terra::xyFromCell(r, cells)
    res <- terra::res(r)
    n <- length(cells)
    xy[, 1] <- xy[, 1] + (stats::runif(n) - 0.5) * res[1]
    xy[, 2] <- xy[, 2] + (stats::runif(n) - 0.5) * res[2]
    colnames(xy) <- c("x", "y")
    xy
}

#' Draws exactly `m` cells, uniformly with replacement, among the cells
#' of `r` equal to `target`, by rejection sampling on random cell numbers
#' (reads only the cells it draws, so cost scales with `m`, not with the
#' raster). If `match_count` matching cells are too rare for that to
#' succeed within a few rounds, falls back to enumerating them with
#' `terra::cells()` (memory O(`match_count`), cheap precisely because
#' rejection only fails when matches are few).
#' @param r single-layer SpatRaster
#' @param m number of cells to draw
#' @param match_count number of cells of `r` equal to `target`
#' @param target value to match
#' @param safety_margin expected hits per wanted cell to aim for
#' @param exp_ceiling upper bound on the oversampling factor
#' @return integer vector of `m` cell numbers
#' @noRd
.rejection_sample_cells <- function(r, m, match_count, target, safety_margin = 3, exp_ceiling = 2000, vals = NULL) {
    if (m <= 0) {
        return(integer(0))
    }
    n_grid <- terra::ncell(r)
    exp_try <- min(exp_ceiling, max(5, ceiling(safety_margin * n_grid / match_count)))
    hits <- integer(0)
    for (round in 1:5) {
        cnrs <- sample.int(n_grid, (m - length(hits)) * exp_try, replace = TRUE)
        v <- if (is.null(vals)) r[cnrs][[1]] else vals[cnrs]
        hits <- c(hits, cnrs[!is.na(v) & v == target])
        if (length(hits) >= m) {
            return(hits[seq_len(m)])
        }
        exp_try <- min(exp_try * 4, exp_ceiling)
    }
    pool <- if (is.null(vals)) terra::cells(r, target)[[1]] else which(vals == target)
    c(hits, pool[sample.int(length(pool), m - length(hits), replace = TRUE)])
}

#' All of `r`'s cell values as one vector when they fit comfortably in
#' memory, else `NULL`. `.rejection_sample_cells()` is called once per
#' bin, and each `r[cnrs]` read is a separate terra call with a fixed
#' overhead (~ms, far more on a slow temp filesystem): with hundreds of
#' bins that overhead, not the sampling, was ~4 s per index call
#' regardless of the shape's size. Reading the values once and indexing
#' the vector draws exactly the same cells (same random numbers consumed,
#' same comparisons), so results are unchanged.
#' @noRd
.cell_values_if_fits <- function(r, mem_fraction = 0.1) {
    if (terra::ncell(r) * 8 > .available_memory_mb() * 1024^2 * mem_fraction) {
        return(NULL)
    }
    terra::values(r, mat = FALSE)
}

#' Draws `size` cells from a `"binned"` `.bin_index_raster()` result: one
#' bin per point first (a cheap categorical draw over each bin's own
#' total mass), then that point's actual cell via
#' `.rejection_sample_cells()` restricted to its own bin.
#'
#' Results are assembled one bin at a time and then explicitly shuffled
#' before returning - not cosmetic: `gm_convexity_index()`/
#' `gm_span_index()` pair up consecutive rows, and real-world weight
#' rasters routinely have spatial autocorrelation, so unshuffled same-bin
#' runs would bias a mean-pairwise-distance estimate downward by pairing
#' spatially-nearby points together too often.
#' @param b a `"binned"`-mode `.bin_index_raster()` result
#' @param size number of cells to draw
#' @return integer vector of `size` cell numbers, shuffled
#' @noRd
.sample_from_bins <- function(b, size) {
    f <- terra::freq(b$r_idx)
    bin_value <- f$value
    bin_count <- f$count
    bin_mass <- (b$rng[1] + (bin_value + 0.5) * b$bin_width) * bin_count
    n_bin_actual <- length(bin_value)

    bin_draw <- sample.int(n_bin_actual, size, replace = TRUE, prob = bin_mass)
    needed <- tabulate(bin_draw, nbins = n_bin_actual)

    vals <- .cell_values_if_fits(b$r_idx)
    all_cells <- which(needed > 0) |>
        purrr::map(\(k) .rejection_sample_cells(b$r_idx, needed[k], bin_count[k], bin_value[k], vals = vals)) |>
        purrr::list_c()
    all_cells[sample.int(length(all_cells))]
}

#' The largest Monte Carlo `size` considered safe to sample, given a
#' memory budget - shared by `gm_convexity_index()`/`gm_span_index()`/
#' `gm_radial_concentration_index()`.
#' @param valid logical terra SpatRaster - only its own dimensions matter
#'   here, not its actual TRUE/FALSE pattern
#' @param formula which index's own cost this ceiling protects: `"point"`
#'   (O(size)), `"line"` (O(size * raster diagonal in cells), more
#'   expensive since each line needs its own sub-sampling), or
#'   `"geodesic"` (see below)
#' @param bytes_per_unit conservative bytes needed per point/sub-point -
#'   unused for `formula = "geodesic"`, which has its own constant
#' @param mem_fraction fraction of estimated available memory to budget
#' @return integer >= 1, the largest `size` (or, for `"geodesic"`, `K`)
#'   considered safe
#' @noRd
.safe_mc_size_ceiling <- function(valid, formula = c("point", "line", "geodesic"), bytes_per_unit = 64, mem_fraction = 0.2) {
    formula <- match.arg(formula)
    # clamp before as.integer(): on hosts with > ~655 GB available the raw
    # count exceeds .Machine$integer.max and as.integer() would return NA
    as_count <- function(x) max(1L, as.integer(min(floor(x), .Machine$integer.max)))
    budget_bytes <- .available_memory_mb() * 1024^2 * mem_fraction
    max_units <- budget_bytes / bytes_per_unit
    if (formula == "point") {
        return(as_count(max_units))
    }

    if (formula == "geodesic") {
        # gm_geodesic_span_index()/gm_geodesic_chord_index()'s own K
        # sampled points each cost one whole-raster terra::gridDist()
        # call - wall-clock time, not peak memory, is the real resource
        # being protected here; geodesic_unit_bytes is calibrated against
        # a measured ~5e-8s/cell/call, not a literal memory accounting
        n_cells <- terra::ncell(valid)
        geodesic_unit_bytes <- 2
        max_geo_units <- budget_bytes / geodesic_unit_bytes
        return(as_count(max_geo_units / n_cells))
    }

    # "line": each of size/2 lines needs ~diag_cells sub-points at raster
    # resolution; diag_cells (the raster's own extent) is a conservative
    # upper bound on any sampled line's length
    diag_cells <- sqrt(sum(dim(valid)[1:2]^2))
    as_count(2 * max_units / diag_cells)
}

#' Hard-stops (does not silently clamp) if `size` exceeds the
#' memory-derived ceiling.
#' @param arg_name the caller's own argument name for `size` in its error
#'   message - `"size"` for every current caller
#' @noRd
.check_mc_size <- function(size, valid, formula, fn_name, arg_name = "size") {
    ceiling_size <- .safe_mc_size_ceiling(valid, formula = formula)
    if (size > ceiling_size) {
        stop(
            fn_name, "(): `", arg_name, "` (", size, ") exceeds the estimated safe ceiling (",
            ceiling_size, ") given available memory and this raster's extent. ",
            "Lower `", arg_name, "`, or free up memory before calling again - not silently clamped."
        )
    }
}

#' Fraction of each line's length lying outside `valid`, via raster
#' discretisation - the raster analogue of `shapeindices`' vector
#' segment-vs-boundary-edge line clipping, but simpler: sample each line
#' at raster resolution and look up whether each sub-point falls on a
#' valid cell. All lines' sub-points are flattened into one coordinate
#' matrix so `terra::extract()` runs once, not once per line.
#' @param valid logical terra SpatRaster (TRUE = inside the shape)
#' @param x1,x2 Nx2 coordinate matrices, line endpoints (line `i` runs
#'   from `x1[i, ]` to `x2[i, ]`)
#' @return numeric vector, length N, fraction of each line's length where
#'   the raster is NOT valid (`NA` counts as outside, same as a hole)
#' @noRd
.frac_outside_line <- function(valid, x1, x2) {
    n <- nrow(x1)
    len <- sqrt((x2[, 1] - x1[, 1])^2 + (x2[, 2] - x1[, 2])^2)
    step <- min(terra::res(valid)) / 2
    n_sub <- pmax(2L, ceiling(len / step) + 1L)

    line_id <- rep(seq_len(n), n_sub)
    tt <- n_sub |>
        purrr::map(\(k) seq(0, 1, length.out = k)) |>
        purrr::list_c()
    px <- x1[line_id, 1] + tt * (x2[line_id, 1] - x1[line_id, 1])
    py <- x1[line_id, 2] + tt * (x2[line_id, 2] - x1[line_id, 2])

    inside <- terra::extract(valid, cbind(px, py))[[1]]
    inside[is.na(inside)] <- FALSE

    # uniform t-spacing along each line => the plain mean over that
    # line's own sub-points already is its length-weighted mean
    as.numeric(tapply(1 - as.numeric(inside), line_id, mean))
}

#' Concentric-rings D1 reference (distance-to-median), raster version -
#' each ring is either one valid cell (exact path) or one density bin
#' spanning several cells (binned path), so ring k's outer boundary comes
#' from cumulative cell count rather than a fixed `k * cell_area`. Shared
#' by `gm_depth_index()` (as `R - D1_ref`) and
#' `gm_radial_concentration_index()` (directly, as `D1_ref`) - a closed-
#' form integral, exact regardless of ring count.
#' @param cell_area scalar, the (identical) area of one raster cell
#' @param density_sorted numeric vector, density per ring, sorted
#'   descending
#' @param count numeric vector, number of cells in each ring (default: one
#'   cell per ring, i.e. `density_sorted` itself is the per-cell vector)
#' @return D1_ref
#' @noRd
.annulus_reference_D1_raster <- function(cell_area, density_sorted, count = rep(1, length(density_sorted))) {
    S <- cell_area * cumsum(count)
    S_prev <- c(0, S[-length(S)])
    r_hi <- sqrt(S / pi)
    r_lo <- sqrt(S_prev / pi)
    mass <- density_sorted * count
    W <- mass / sum(mass)
    mean_r <- (2 / 3) * (r_lo^2 + r_lo * r_hi + r_hi^2) / (r_lo + r_hi)
    sum(W * mean_r)
}

#' Cleared on exit of every exported index function via
#' `on.exit(.cleanup_tmpfiles(), add = TRUE)` - terra spills intermediate
#' rasters to disk under memory pressure and does not always clean up
#' eagerly mid-session.
#' @noRd
.cleanup_tmpfiles <- function() {
    terra::tmpFiles(remove = TRUE)
}
