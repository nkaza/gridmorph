## =========================================================================
## Geodesic-distance indices: span, chord (Angel et al.'s "Traversal"),
## and core. Distances are shortest paths confined to the shape.
##
## DESIGN NOTES
## - gridDist(): Computes exact discrete wavefront/cost-distance. No edge-
##   padding fix is needed (unlike Euclidean metrics).
## - References: Grid angular-quantization error doesn't vanish with
##   resolution. We use Monte Carlo same-resolution reference disks instead
##   of closed forms to cancel out this grid-connectivity bias.
## - Weighted: Span/Core have a weighted variant; Chord does not (boundary
##   cells lack interior mass to weight by). Core's weighted cost field is
##   relative density (finite as density -> 0), not 1/density.
## - Sampling (Span/Chord): Each of K draws yields the EXACT target-side
##   mean for one gridDist sweep, minimizing variance (vs K-to-K sampling).
## - Cleanup: .cleanup_tmpfiles() runs per-iteration to prevent disk bloat.
## - Disconnected shapes: Detected up-front. directions=8 matches gridDist's
##   diagonal step allowance. Span/Chord are undefined for disconnected shapes.
## =========================================================================

# --- SHARED GEODESIC HELPERS -----------------------------------------------

#' Validate inputs and calculate base raster statistics
#' @noRd
.prep_geodesic_input <- function(rast, fn_name) {
    .check_single_layer(rast, fn_name)
    .check_planar_crs(rast, fn_name)
    .check_negative_values(rast, fn_name)

    valid <- .valid_cells(rast)
    n_valid <- as.numeric(terra::global(valid, "sum", na.rm = TRUE)[1, 1])
    cell_area <- prod(terra::res(rast))
    area <- n_valid * cell_area

    list(
        valid = valid,
        n_valid = as.integer(n_valid),
        cell_area = cell_area,
        area = area
    )
}

#' Generate unified early NA returns for undefined shapes
#' @noRd
.early_return_na <- function(prep, type = c("span", "chord"), n_bnd = 0L) {
    type <- match.arg(type)
    res <- list(index = NA_real_)

    res$D <- NA_real_
    res$D_ref <- NA_real_

    res$area <- prep$area
    res$n_valid_cells <- prep$n_valid

    if (type == "chord") {
        res$n_boundary_cells <- as.integer(n_bnd)
    }

    res
}

#' Compute the geodesic depth field from boundary inwards - weighted
#' (`costDist()`) or plain (`gridDist()`) depending on `weighted`.
#' With `weighted = TRUE`, `cost` is each cell's friction. The core index
#' passes density relative to the shape's mean density, so a cell's depth
#' is the least population (per unit width) crossed to reach the boundary;
#' cost goes to 0, not infinity, as density goes to 0. The observed shape
#' and its reference always go through the same branch, so the
#' costDist/gridDist step convention below cancels in their ratio.
#' `terra::gridDist()` does NOT use a raster's own cell VALUES as a cost
#' surface at all - cells valued 1 vs 1000 give identical distances - it
#' only uses them to tell `NA`/impassable cells apart from
#' `target`-matching ones, i.e. plain unweighted step-distance through
#' the valid mask. `terra::costDist()` is the one that actually
#' multiplies by each cell's own value as friction. So `weighted = TRUE`
#' must go through `costDist()`; `weighted = FALSE` uses `gridDist()`,
#' both for its own cheaper/simpler unweighted algorithm and so it
#' matches the plain step-distance convention `gm_geodesic_span_index()`/
#' `gm_geodesic_chord_index()` already use elsewhere in this file for
#' their own unweighted case - `costDist()` on a constant friction
#' surface is not numerically the same thing (a constant-1 friction
#' surface gives 0, 0.5, 1.5, 2.5, 3.5 from a source cell via
#' `costDist()`, vs 0, 1, 2, 3, 4 via `gridDist()`).
#'
#' Both branches' own `target` argument is the VALUE within the cost/
#' source surface that marks origin cells, not a separate origin raster
#' (there is no `origin` argument on either function at all - passing one
#' silently falls through to `...`/writeRaster and errors deep in the
#' C++ layer, not as a catchable R condition). Boundary cells are
#' stamped with the sentinel 0 - both functions' own default `target` -
#' and targeted by value. Reuses `.boundary_cells()` (below) rather than
#' `terra::boundaries()` directly: `boundaries()`'s default
#' `classes = FALSE` only detects edges between `NA` and non-`NA` cells,
#' and `valid` is a plain TRUE/FALSE logical raster with no `NA` cells at
#' all, so it silently returns an all-zero "no boundary anywhere" result
#' instead of erroring.
#' @noRd
.geodesic_depth_field <- function(valid, cost, weighted) {
    boundary <- .boundary_cells(valid)
    if (weighted) {
        cost <- terra::ifel(valid, cost, NA)
        cost[boundary] <- 0
        terra::costDist(cost, target = 0)
    } else {
        src <- terra::ifel(valid, 1, NA)
        src[boundary] <- 0
        terra::gridDist(src, target = 0)
    }
}

#' Weighted quantiles at midpoint probabilities. `probs` must not include
#' 0 or 1: an endpoint makes a single extreme cell one of the quantiles.
#' @noRd
.weighted_quantiles <- function(x, w, probs) {
    o <- order(x)
    x <- x[o]
    cw <- cumsum(w[o]) / sum(w)
    x[pmin(findInterval(probs, cw) + 1L, length(x))]
}

#' For each src_cell, exact weighted mean distance over target_weight support.
#' Replaces sampled partners: exact O(n_cells) reduction per sweep.
#' @noRd
.geodesic_source_means <- function(valid, src_cells, target_weight) {
    K <- length(src_cells)
    if (K == 0) {
        return(list(D = NA_real_, K = 0L, any_unreachable = FALSE))
    }

    base <- terra::ifel(valid, 0, NA)
    base_v <- as.vector(terra::values(base))
    tw_v <- as.numeric(as.vector(terra::values(target_weight)))
    tw_v[is.na(tw_v)] <- 0

    h1 <- numeric(K)
    any_unreachable <- FALSE
    for (i in seq_len(K)) {
        src_v <- base_v
        src_v[src_cells[i]] <- 1
        src <- base
        terra::values(src) <- src_v
        d <- terra::gridDist(src, target = 1)
        d_v <- as.vector(terra::values(d))

        # Per-sweep cleanup protects against disk saturation for huge rasters
        .cleanup_tmpfiles()

        w_i <- tw_v
        w_i[src_cells[i]] <- 0 # Exclude source cell itself
        keep <- w_i > 0 & !is.nan(d_v)
        if (any(w_i > 0 & is.nan(d_v))) any_unreachable <- TRUE
        h1[i] <- sum(d_v[keep] * w_i[keep]) / sum(w_i[keep])
    }
    list(D = mean(h1), K = K, any_unreachable = any_unreachable)
}

#' Boundary cells of a raster shape (8-connectivity)
#' @noRd
.boundary_cells <- function(valid) {
    interior <- valid |>
        terra::ifel(1, 0) |>
        terra::focal(w = 3, fun = "min", fillvalue = 0)
    valid & (interior == 0)
}

#' Check if raster forms a single connected component.
#' directions = 8 matches gridDist's diagonal allowance.
#' @noRd
.is_connected <- function(valid) {
    p <- valid |>
        terra::ifel(1, NA) |>
        terra::patches(directions = 8, values = FALSE)
    rng <- terra::global(p, "range", na.rm = TRUE)
    isTRUE(rng[1, 1] == rng[1, 2])
}

#' Warn that shape has disconnected components
#' @noRd
.warn_disconnected <- function(fn_name) {
    warning(
        fn_name, "(): the shape has more than one connected part. ",
        "Geodesic distance is undefined across disconnected components. ",
        "Unlike gm_span_index, larger `size` cannot fix this."
    )
    invisible(NULL)
}

#' Resolution-matched weighted reference disk
#' Uses cumulative fraction of radius rank (innermost = highest density).
#' @noRd
.reference_disk_raster_weighted <- function(cell_area, density_sorted, count = rep(1, length(density_sorted))) {
    n_total <- sum(count)
    ref_valid <- .reference_disk_raster(cell_area, n_total)

    xy <- terra::xyFromCell(ref_valid, seq_len(terra::ncell(ref_valid)))
    valid_v <- as.vector(terra::values(ref_valid))
    ext <- terra::ext(ref_valid)
    cx <- (ext$xmin + ext$xmax) / 2
    cy <- (ext$ymin + ext$ymax) / 2
    r_valid <- sqrt((xy[valid_v, 1] - cx)^2 + (xy[valid_v, 2] - cy)^2)
    n_ref <- length(r_valid)

    cum_frac <- cumsum(count) / n_total
    frac <- (rank(r_valid, ties.method = "first") - 0.5) / n_ref
    ring_idx <- pmin(findInterval(frac, cum_frac) + 1L, length(density_sorted))

    w_v <- rep(NA_real_, length(valid_v))
    w_v[valid_v] <- density_sorted[ring_idx]
    w <- ref_valid
    terra::values(w) <- w_v
    list(valid = ref_valid, weight = w)
}

#' Defensive backstop: warn if sampled source hit an unreachable target.
#' Shouldn't fire if .is_connected() check passes upstream.
#' @noRd
.warn_if_unreachable <- function(res, fn_name, which) {
    if (res$any_unreachable) {
        warning(
            fn_name, "(): at least one sampled ", which, " source hit an ",
            "unreachable cell. Geodesic distance is undefined."
        )
        return(NA_real_)
    }
    res$D
}

## -- EXPORTED INDEX FUNCTIONS ----------------------------------------------

#' Geodesic span index for a terra raster
#'
#' Mean GEODESIC distance between two random interior points, relative to
#' an equal-area circle. Agrees with gm_span_index on convex shapes,
#' diverging when concavity forces a detour.
#'
#' @inheritParams gm_depth_index
#' @param size number of interior points to sample as sources. Checked against cost ceiling.
#' @param seed optional RNG seed.
#' @param n_bins integer, exact/binned threshold and bin count for the weighted reference.
#' @return list(index, D, D_ref, area, n_valid_cells)
#' @export
gm_geodesic_span_index <- function(rast, weighted = TRUE, size = 40, seed = NULL, n_bins = 100) {
    on.exit(.cleanup_tmpfiles(), add = TRUE)
    prep <- .prep_geodesic_input(rast, "gm_geodesic_span_index")

    if (prep$n_valid < 2) {
        if (prep$n_valid == 0) {
            warning("No valid cells; index is not defined.")
        } else {
            warning("Only one valid cell; no distinct point pairs to sample.")
        }
        return(.early_return_na(prep, type = "span"))
    }

    if (!.is_connected(prep$valid)) {
        .warn_disconnected("gm_geodesic_span_index")
        return(.early_return_na(prep, type = "span"))
    }

    .check_mc_size(size, prep$valid, formula = "geodesic", fn_name = "gm_geodesic_span_index")
    if (!is.null(seed)) set.seed(seed)

    w <- .resolve_weight_raster(rast, prep$valid, weighted)

    src_pts <- .sample_valid_points(prep$valid, w, size)
    src_cells <- terra::cellFromXY(prep$valid, src_pts)
    actual <- .geodesic_source_means(prep$valid, src_cells, w)

    bins <- .adaptive_density_bins(prep$valid, w / prep$cell_area, n_bins)
    ref <- .reference_disk_raster_weighted(prep$cell_area, bins$density, bins$count)
    ref_src_pts <- .sample_valid_points(ref$valid, ref$weight, size)
    ref_src_cells <- terra::cellFromXY(ref$valid, ref_src_pts)
    reference <- .geodesic_source_means(ref$valid, ref_src_cells, ref$weight)

    D <- .warn_if_unreachable(actual, "gm_geodesic_span_index", "shape")
    D_ref <- .warn_if_unreachable(reference, "gm_geodesic_span_index", "reference")
    index <- if (is.na(D) || is.na(D_ref)) NA_real_ else D_ref / D

    list(index = index, D = D, D_ref = D_ref, area = prep$area, n_valid_cells = prep$n_valid)
}

#' Geodesic chord index for a terra raster
#'
#' Mean GEODESIC distance between two random points on the boundary,
#' relative to an equal-area circle (Raster analogue of Angel et al.'s
#' Traversal Index). Sampled uniformly without replacement.
#'
#' @inheritParams gm_hull_ratio_index
#' @param size number of boundary points to sample as sources.
#' @param seed optional RNG seed.
#' @return list(index, D, D_ref, area, n_valid_cells, n_boundary_cells)
#' @export
gm_geodesic_chord_index <- function(rast, size = 40, seed = NULL) {
    on.exit(.cleanup_tmpfiles(), add = TRUE)
    prep <- .prep_geodesic_input(rast, "gm_geodesic_chord_index")

    if (prep$n_valid == 0) {
        warning("No valid cells; index is not defined.")
        return(.early_return_na(prep, type = "chord", n_bnd = 0L))
    }

    bnd <- .boundary_cells(prep$valid)
    bnd_cells <- which(as.vector(terra::values(bnd)))
    n_bnd <- length(bnd_cells)

    if (n_bnd < 2) {
        warning("Fewer than two boundary cells; index is not defined.")
        return(.early_return_na(prep, type = "chord", n_bnd = n_bnd))
    }

    if (!.is_connected(prep$valid)) {
        .warn_disconnected("gm_geodesic_chord_index")
        return(.early_return_na(prep, type = "chord", n_bnd = n_bnd))
    }

    .check_mc_size(size, prep$valid, formula = "geodesic", fn_name = "gm_geodesic_chord_index")
    if (size > n_bnd) {
        warning(
            "`size` (", size, ") exceeds the number of boundary cells (", n_bnd,
            "); sampling all ", n_bnd, " instead."
        )
    }

    k <- min(size, n_bnd)
    if (!is.null(seed)) set.seed(seed)

    pick <- sample(bnd_cells, k)
    actual <- .geodesic_source_means(prep$valid, pick, bnd)

    ref_valid <- .reference_disk_raster(prep$cell_area, prep$n_valid)
    ref_bnd_mask <- .boundary_cells(ref_valid)
    ref_bnd_cells <- which(as.vector(terra::values(ref_bnd_mask)))
    ref_pick <- sample(ref_bnd_cells, min(k, length(ref_bnd_cells)))
    reference <- .geodesic_source_means(ref_valid, ref_pick, ref_bnd_mask)

    D <- .warn_if_unreachable(actual, "gm_geodesic_chord_index", "shape")
    D_ref <- .warn_if_unreachable(reference, "gm_geodesic_chord_index", "reference")
    index <- if (is.na(D) || is.na(D_ref)) NA_real_ else D_ref / D

    list(
        index = index, D = D, D_ref = D_ref, area = prep$area,
        n_valid_cells = prep$n_valid, n_boundary_cells = n_bnd
    )
}

#' Geodesic core index for a terra raster
#'
#' How deep inside the shape its mass sits, measured along paths that stay
#' inside the shape, relative to an equal-area disk with the same density
#' values arranged in concentric rings, densest at the centre.
#'
#' **Unweighted.** A cell's depth is its geodesic (8-connected
#' step) distance to the shape's boundary. In the continuum this equals
#' the straight-line distance to the boundary, so the unweighted index is
#' close to [gm_depth_index()] with `weighted = FALSE`; it differs mainly
#' through the grid metric.
#'
#' **Weighted.** Each cell is a friction surface with cost equal to its
#' density divided by the shape's mean density, and a cell's depth is the
#' least-cost path to the boundary. Depth is then the population (per unit
#' width) that a resident must cross to leave the shape. Depths are
#' averaged over population, not over cells. Since cost goes to 0 as
#' density goes to 0, nearly empty cells (for example resampling residue
#' of 1e-4 people) act as cheap gaps rather than walls: a few of them
#' change the index little, while a connected corridor of them (a river or
#' park reaching the centre) lowers it, as it should.
#'
#' **Index.** `index = mean_depth / ref_depth`, the population-weighted
#' mean depth of the shape over that of the reference. It is `>= 0` by
#' construction and close to 1 for a centre-dense disk. The upper bound of
#' 1 is empirical, not proven: because the cost depends on the density
#' arrangement itself, the rearrangement argument behind
#' [gm_depth_index()]'s bound does not apply. In tests (disks with
#' centre-dense, rim-dense and shuffled densities, rectangles, and 12
#' cities) the shape's population-weighted depth quantiles never exceeded
#' the reference's beyond grid error, so a centre-dense disk can score
#' slightly above 1 (about 1.003).
#'
#' `W1` is the first Wasserstein distance between the two
#' population-weighted depth distributions, evaluated at midpoint
#' quantiles, as a diagnostic. When the shape's depth quantiles never
#' exceed the reference's, `1 - W1 / ref_depth` equals `index`.
#' Unlike span/chord, disconnected components are allowed: each part's
#' depth is measured to its own boundary.
#'
#' The index does not depend on cell size or on the scale of `rast`'s
#' values on resampled synthetic shapes. On real, fragmented grids
#' coarser cells fill small gaps and raise the index somewhat, as they do
#' for [gm_depth_index()].
#'
#' @inheritParams gm_depth_index
#' @param weighted logical, default `TRUE`. When `TRUE`, `rast`'s cell
#'   values are a per-cell density (same convention as [gm_depth_index()])
#'   and set both the friction surface (`cost = density / mean density`)
#'   and the population weight of each cell's depth. When `FALSE`, every
#'   valid cell has equal weight and the depth is plain geodesic distance.
#' @param n_bins integer; number of bins used for weighted reference construction.
#' @return list(index, mean_depth, ref_depth, W1, area, n_valid_cells).
#'   `mean_depth` and `ref_depth` are in units of cell size (unweighted) or
#'   cell size times relative density (weighted).
#' @export
gm_geodesic_core_index <- function(rast, weighted = TRUE, n_bins = 100) {
    on.exit(.cleanup_tmpfiles(), add = TRUE)
    prep <- .prep_geodesic_input(rast, "gm_geodesic_core_index")
    na_out <- list(
        index = NA_real_, mean_depth = NA_real_, ref_depth = NA_real_, W1 = NA_real_,
        area = prep$area, n_valid_cells = prep$n_valid
    )

    if (prep$n_valid == 0) {
        warning("No valid cells; index is not defined.")
        return(na_out)
    }

    w <- .resolve_weight_raster(rast, prep$valid, weighted)
    density <- terra::ifel(prep$valid, w / prep$cell_area, NA)
    # Relative density: dimensionless, so the index does not depend on the scale of the weights.
    # The reference uses the same divisor, so both depth fields are in the same units.
    mean_density <- as.numeric(terra::global(density, "mean", na.rm = TRUE)[1, 1])
    rel <- density / mean_density

    # --- Observed depth field ---
    depth <- .geodesic_depth_field(prep$valid, rel, weighted)

    # --- Concentric reference: same density values, densest ring at the centre ---
    bins <- .adaptive_density_bins(prep$valid, density, n_bins)
    ref <- .reference_disk_raster_weighted(prep$cell_area, bins$density / mean_density, bins$count)
    ref_depth <- .geodesic_depth_field(ref$valid, ref$weight, weighted)

    d <- as.vector(terra::values(depth))
    p <- as.vector(terra::values(rel))
    keep <- is.finite(d) & is.finite(p)
    d <- d[keep]
    p <- p[keep]

    rd <- as.vector(terra::values(ref_depth))
    rp <- as.vector(terra::values(ref$weight))
    rkeep <- is.finite(rd) & is.finite(rp)
    rd <- rd[rkeep]
    rp <- rp[rkeep]

    if (length(d) == 0 || length(rd) == 0) {
        warning("No finite geodesic depth values; index is not defined.")
        return(na_out)
    }

    mean_depth <- sum(p * d) / sum(p)
    ref_mean <- sum(rp * rd) / sum(rp)
    if (ref_mean <= .Machine$double.eps) {
        warning("Reference raster has no measurable geodesic core; index is not defined.")
        return(na_out)
    }

    probs <- (seq_len(2000) - 0.5) / 2000
    W1 <- mean(abs(.weighted_quantiles(d, p, probs) - .weighted_quantiles(rd, rp, probs)))

    list(
        index = mean_depth / ref_mean, mean_depth = mean_depth, ref_depth = ref_mean, W1 = W1,
        area = prep$area, n_valid_cells = prep$n_valid
    )
}
