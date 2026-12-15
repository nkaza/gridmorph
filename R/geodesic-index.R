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
##   cells lack interior mass to weight by).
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
.early_return_na <- function(prep, type = c("span", "chord", "core"), n_bnd = 0L) {
    type <- match.arg(type)
    res <- list(index = NA_real_)

    if (type %in% c("span", "chord")) {
        res$D <- NA_real_
        res$D_ref <- NA_real_
    } else if (type == "core") {
        res$W1 <- NA_real_
        res$Wmax <- NA_real_
    }

    res$area <- prep$area
    res$n_valid_cells <- prep$n_valid

    if (type == "chord") {
        res$n_boundary_cells <- as.integer(n_bnd)
    }

    res
}

#' Compute the geodesic depth field from boundary inwards - weighted
#' (`costDist()`) or plain (`gridDist()`) depending on `weighted`.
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
.geodesic_depth_field <- function(valid, weight, weighted) {
    boundary <- .boundary_cells(valid)
    if (weighted) {
        cost <- 1 / weight
        cost[!valid] <- NA
        cost[boundary] <- 0
        terra::costDist(cost, target = 0)
    } else {
        src <- terra::ifel(valid, 1, NA)
        src[boundary] <- 0
        terra::gridDist(src, target = 0)
    }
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
#' Compares the distribution of weighted geodesic depths in the observed
#' raster against an optimally concentrated equal-area reference via the
#' first Wasserstein distance. Unlike span/chord, disconnected components
#' are allowed and penalized naturally via depth fragmentation.
#'
#' **The "optimal" reference is empirically strong, not rearrangement-inequality-proven.**
#' The reference places the observed density histogram into concentric
#' rings (densest at the centre), the same construction
#' `gm_moment_of_inertia_index()`/`gm_depth_index()` use for their own
#' weighted references - but those two are backed by the Hardy-Littlewood
#' rearrangement inequality specifically because they weight a FIXED,
#' arrangement-independent kernel (distance to a fixed centroid/boundary).
#' Here the kernel isn't fixed: weighted geodesic depth is computed under
#' a cost field of `1/density`, so density's own arrangement changes what
#' "depth" even means at every point, not just which points count more -
#' rearrangement inequality doesn't cover that self-referential case, and
#' no closed-form proof of optimality is claimed. On a disk,
#' concentric-rings-densest-at-centre beats both its own exact inversion
#' (densest at the rim) and random full permutations of the same density
#' histogram on mean geodesic depth - a real, if not exhaustive, margin
#' (radially-symmetric and fully-random alternatives were compared;
#' off-centre or other structured arrangements weren't ruled out). Treat
#' `Wmax`/`index` as a well-motivated, well-tested comparison, not a
#' provably tight bound the way `gm_moment_of_inertia_index()`'s `(0, 1]`
#' is.
#'
#' @inheritParams gm_depth_index
#' @param weighted logical, default `TRUE`. Unlike every other index in
#'   this package, `rast`'s own cell values (a per-cell DENSITY, same
#'   convention as `gm_depth_index()`'s own `weighted` doc) aren't just a
#'   ring-sorting/mean-weighting factor here - they also set the geodesic
#'   COST FIELD travelled through (`cost = 1/density`, so denser cells are
#'   cheaper to cross), making the observed depth field itself, not just
#'   its reference, sensitive to `rast`'s values. See this function's own
#'   details above for why that breaks the rearrangement-inequality
#'   optimality proof the other weighted indices rely on.
#' @param n_bins integer; number of bins used for weighted reference construction.
#' @return list(index, W1, Wmax, area, n_valid_cells)
#' @export
gm_geodesic_core_index <- function(rast, weighted = TRUE, n_bins = 100) {
    on.exit(.cleanup_tmpfiles(), add = TRUE)
    prep <- .prep_geodesic_input(rast, "gm_geodesic_core_index")

    if (prep$n_valid == 0) {
        warning("No valid cells; index is not defined.")
        return(.early_return_na(prep, type = "chord", n_bnd = 0L))
    }

    w <- .resolve_weight_raster(rast, prep$valid, weighted)
    # The cost field is 1 / density for both the observed shape and the reference, so both depth fields
    # are in the same units. Passing the raw per-cell weight here while the reference uses w / cell_area
    # made the reference cost cell_area times larger and drove the weighted index to about 1 / cell_area.
    density <- w / prep$cell_area

    # --- Observed weighted geodesic depth field ---
    depth <- .geodesic_depth_field(prep$valid, density, weighted)

    # --- Optimal concentric reference depth field ---
    bins <- .adaptive_density_bins(prep$valid, density, n_bins)
    ref <- .reference_disk_raster_weighted(prep$cell_area, bins$density, bins$count)
    ref_depth <- .geodesic_depth_field(ref$valid, ref$weight, weighted)

    # --- Wasserstein distance ---
    probs <- seq(0, 1, length.out = 2000)

    depth_values <- terra::values(depth)
    depth_values <- depth_values[is.finite(depth_values)]

    ref_values <- terra::values(ref_depth)
    ref_values <- ref_values[is.finite(ref_values)]

    if (length(depth_values) == 0 || length(ref_values) == 0) {
        warning("No finite geodesic depth values; index is not defined.")
        return(.early_return_na(prep, type = "core"))
    }
    if (max(ref_values) <= .Machine$double.eps) {
        warning("Reference raster has no measurable geodesic core; index is not defined.")
        return(.early_return_na(prep, type = "core"))
    }

    q_depth <- stats::quantile(depth_values, probs = probs, names = FALSE)
    q_ref <- stats::quantile(ref_values, probs = probs, names = FALSE)

    W1 <- mean(abs(q_depth - q_ref))
    Wmax <- mean(q_ref) # Max possible W1 (dist to degenerate zero-depth)

    index <- 1 - W1 / Wmax

    list(index = index, W1 = W1, Wmax = Wmax, area = prep$area, n_valid_cells = prep$n_valid)
}
