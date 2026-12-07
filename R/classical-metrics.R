## Six classical, purely boundary/hull/extent-based compactness scores,
## the raster analogue of shapeindices::classical-metrics.R. Unrelated
## to (and much cheaper than) the sampling/moment-based indices
## elsewhere in this package.
##
##   gm_hull_ratio_index         = area / area(convex hull)
##   gm_polsby_popper_index      = 4*pi*area / perimeter^2
##   gm_width_length_ratio_index = min(mbr side) / max(mbr side), mbr =
##                                  minimum-area bounding rectangle at
##                                  any rotation, not the axis-aligned extent
##   gm_reock_index               = area / area(minimum bounding circle)
##   gm_detour_index               = perimeter(equal-area circle) / perimeter(convex hull)
##   gm_exchange_index             = area(shape INTERSECT equal-area circle at centroid) / area
##
## NO `weighted` ARGUMENT: area, perimeter, hull, and minimum bounding
## circle are all properties of the shape's own extent/boundary,
## unaffected by any redistribution of mass within it. `gm_polsby_popper_index()`/
## `gm_reock_index()` specifically can't substitute a weighted area
## either: their (0, 1] boundedness comes from a theorem tying both
## sides of the ratio together (isoperimetric inequality; MBC
## containment), which breaks once one side is an arbitrarily-scaled
## weight instead.
##
## AREA is pixel-counted (`n_valid_cells * cell_area`) throughout, the
## same convention every other index in this package uses. PERIMETER
## uses marching squares (`terra::as.contour()` at the 0.5 level) rather
## than cell-edge/stair-step tracing, which badly overestimates a
## non-axis-aligned boundary's true length; `.contour_perimeter()` pads
## the raster by one cell first, since marching squares needs cells on
## both sides of a boundary to interpolate it and otherwise can't trace
## a shape's own raster-edge-touching side at all. Multi-part shapes are
## dissolved into one polygon (`terra::as.polygons(dissolve = TRUE)`)
## before any hull/perimeter computation.
##
## RESOLUTION-MATCHED REFERENCES: `gm_polsby_popper_index()`,
## `gm_reock_index()`, and `gm_detour_index()` each compare a
## raster-measured quantity against a pure analytical formula (a perfect
## circle's `1`), which a rasterized disk misses even though it should
## score `1` exactly - the raster measurement pipeline itself
## (marching-squares perimeter, pixel-count area, corner-inflated hull
## vertices) has a small systematic bias. Each is corrected by computing
## the identical raw score on an actual rasterized reference disk at the
## input's own cell size and area, and dividing by that instead of the
## analytical constant - the same fix `gm_depth_index()` uses (see that
## file's header). `gm_polsby_popper_index()`'s marching-squares
## perimeter needs its reference phase-averaged over a 25-point sub-cell
## offset grid (`.phase_averaged_ref_pp()`): a single realization has
## high phase sensitivity and a mean that doesn't converge toward `1`
## with resolution. `gm_reock_index()`/`gm_detour_index()` don't have
## that interpolation-noise source (pixel-count area; an exact,
## non-marching-squares hull perimeter) and use a single reference-disk
## realization instead (`.disk_raw_reock()`/`.disk_raw_detour()`).
##
## `gm_hull_ratio_index()`/`gm_exchange_index()` are NOT corrected this
## way: both are self-referential (shape vs. its own convex hull; shape
## vs. itself intersected with a circle at its own centroid), so there's
## no separate analytical formula being compared against - a pixelated
## boundary genuinely isn't perfectly convex, which is a real property
## of the shape, not a measurement artifact.
##
## `gm_exchange_index()`'s known pathology, shared with shapeindices: the
## reference circle is centred at the overall (unweighted) centroid,
## which for well-separated multi-part shapes can sit in the empty gap
## between parts - once the circle is smaller than the distance to the
## nearest part, the index is exactly 0.

## -- minimum enclosing circle, for gm_reock_index() -------------------------

#' @noRd
.circle_from_2 <- function(p1, p2) {
    list(center = (p1 + p2) / 2, r = sqrt(sum((p1 - p2)^2)) / 2)
}

#' Circumcircle of 3 points, falling back to the widest pairwise circle if
#' they're (near-)collinear.
#' @noRd
.circle_from_3 <- function(p1, p2, p3) {
    ax <- p1[1]
    ay <- p1[2]
    bx <- p2[1]
    by <- p2[2]
    cx <- p3[1]
    cy <- p3[2]
    d <- 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by))
    if (abs(d) < 1e-9) {
        cands <- list(.circle_from_2(p1, p2), .circle_from_2(p2, p3), .circle_from_2(p1, p3))
        return(cands[[which.max(purrr::map_dbl(cands, `[[`, "r"))]])
    }
    ux <- ((ax^2 + ay^2) * (by - cy) + (bx^2 + by^2) * (cy - ay) + (cx^2 + cy^2) * (ay - by)) / d
    uy <- ((ax^2 + ay^2) * (cx - bx) + (bx^2 + by^2) * (ax - cx) + (cx^2 + cy^2) * (bx - ax)) / d
    center <- c(ux, uy)
    list(center = center, r = sqrt(sum((p1 - center)^2)))
}

#' @noRd
.point_in_circle <- function(p, circle, eps = 1e-7) {
    sqrt(sum((p - circle$center)^2)) <= circle$r + eps
}

#' Minimum enclosing circle of a point set - the classic iterative
#' Welzl-style incremental algorithm, without the usual random shuffle (so
#' it never touches the caller's RNG state); worst case O(n^3), fine for
#' the vertex counts a convex hull actually has.
#' @param pts an Nx2 coordinate matrix
#' @return list(center, r)
#' @noRd
.min_enclosing_circle <- function(pts) {
    n <- nrow(pts)
    if (n == 1) {
        return(list(center = pts[1, ], r = 0))
    }

    circle <- .circle_from_2(pts[1, ], pts[2, ])
    for (i in seq_len(n)) {
        if (.point_in_circle(pts[i, ], circle)) next
        circle <- list(center = pts[i, ], r = 0)
        for (j in seq_len(i - 1)) {
            if (.point_in_circle(pts[j, ], circle)) next
            circle <- .circle_from_2(pts[i, ], pts[j, ])
            for (k in seq_len(j - 1)) {
                if (.point_in_circle(pts[k, ], circle)) next
                circle <- .circle_from_3(pts[i, ], pts[j, ], pts[k, ])
            }
        }
    }
    circle
}

## -- minimum-area bounding rectangle (rotating calipers), for
## gm_width_length_ratio_index() - the minimum-area rectangle enclosing a
## convex polygon always has one side flush with a hull edge, so testing
## every hull edge's own orientation is exhaustive, not an approximation.

#' Minimum-area bounding rectangle of a convex point set, via rotating
#' calipers over each hull edge's own orientation.
#' @param pts an Nx2 matrix, a convex polygon's own vertices in order (as
#'   returned by `terra::crds()` on a `.convex_hull()` result)
#' @return `list(width, length, corners)` - `corners` is a 4x2 matrix, the
#'   rectangle's own corners in the same coordinate space as `pts`
#' @noRd
.min_area_bounding_rect <- function(pts) {
    pts <- unique(pts)
    n <- nrow(pts)
    best_area <- Inf
    best <- NULL
    for (i in seq_len(n)) {
        j <- if (i == n) 1 else i + 1
        edge <- pts[j, ] - pts[i, ]
        elen <- sqrt(sum(edge^2))
        u <- edge / elen
        v <- c(-u[2], u[1])
        proj_u <- pts %*% u
        proj_v <- pts %*% v
        umin <- min(proj_u)
        umax <- max(proj_u)
        vmin <- min(proj_v)
        vmax <- max(proj_v)
        area <- (umax - umin) * (vmax - vmin)
        if (area < best_area) {
            best_area <- area
            corners <- rbind(
                umin * u + vmin * v, umax * u + vmin * v,
                umax * u + vmax * v, umin * u + vmax * v
            )
            best <- list(
                width = min(umax - umin, vmax - vmin),
                length = max(umax - umin, vmax - vmin),
                corners = corners
            )
        }
    }
    best
}

## -- shared raster-native geometry helpers ---------------------------------

#' Convex hull of a SpatVector. terra deprecated `convHull()` in favour of
#' `hull(type = "convex")` and warns on every `convHull()` call.
#' @noRd
.convex_hull <- function(x) terra::hull(x, type = "convex")

#' The valid-cell footprint as ONE (possibly multi-part) polygon, dissolved
#' across every valid cell - matches shapeindices' own union-before-hull
#' convention for multi-part shapes.
#' @param valid logical terra SpatRaster (TRUE = inside the shape)
#' @return a terra SpatVector, one row, polygons (possibly multi-part)
#' @noRd
.valid_polygons <- function(valid) {
    p <- valid |>
        terra::ifel(1, 0) |>
        terra::as.polygons(dissolve = TRUE)
    p[p[[1]][[1]] == 1, ]
}

#' Raw shape perimeter via marching squares (`terra::as.contour()` at the
#' 0/1 midpoint) - see this file's header for why, over the naive
#' cell-edge/stair-step alternative.
#'
#' Pads the 0/1 raster by one cell before contouring: marching squares
#' needs cell values on both sides of a boundary to interpolate it, and
#' has nothing beyond the raster's own true edge to interpolate against
#' there, so an unpadded shape's own edge-touching side goes untraced
#' (roughly halving its measured perimeter).
#' @param valid logical terra SpatRaster (TRUE = inside the shape)
#' @return numeric, total perimeter length in `rast`'s own CRS units
#' @noRd
.contour_perimeter <- function(valid) {
    cont <- valid |>
        terra::ifel(1, 0) |>
        terra::extend(1, fill = 0) |>
        terra::as.contour(levels = 0.5)
    # muffled: redundant with .check_planar_crs()'s own, clearer warning
    # for a missing CRS, already issued once at the top of the caller
    sum(.muffle_crs_warnings(terra::perim(cont)))
}

## -- resolution-matched references, see this file's header -----------------

#' `gm_polsby_popper_index()`'s reference: the raw `4*pi*area/perimeter^2`
#' score of an actual rasterized disk at the input's own cell size and
#' area, averaged over a grid of sub-cell centre offsets - see file header
#' for why a single realization isn't good enough here specifically,
#' where it's fine for `.disk_raw_detour()`/`.disk_raw_reock()` below.
#'
#' A diagonal offset near the grid's own corners can miss every cell
#' centre entirely when `n_valid` is very small (`terra::as.contour()`
#' has nothing to trace on an all-empty raster); those phases are
#' dropped from the average rather than propagating a crash.
#' @param cell_area scalar
#' @param n_valid target valid-cell count for the reference disk
#' @param n_phase_side sub-cell offsets sampled per axis (25 total at the
#'   default 5)
#' @return mean raw polsby-popper score across the phase grid
#' @noRd
.phase_averaged_ref_pp <- function(cell_area, n_valid, n_phase_side = 5) {
    offsets <- seq(-0.45, 0.45, length.out = n_phase_side)
    phases <- expand.grid(x = offsets, y = offsets)
    scores <- purrr::map_dbl(seq_len(nrow(phases)), \(i) {
        ref_valid <- .reference_disk_raster(cell_area, n_valid, phase = c(phases$x[i], phases$y[i]))
        ref_n <- as.numeric(terra::global(ref_valid, "sum", na.rm = TRUE)[1, 1])
        if (ref_n == 0) {
            return(NA_real_)
        }
        ref_area <- ref_n * cell_area
        ref_perim <- .contour_perimeter(ref_valid)
        if (ref_perim == 0) {
            return(NA_real_)
        }
        (4 * pi * ref_area) / ref_perim^2
    })
    mean(scores, na.rm = TRUE)
}

#' `gm_detour_index()`'s reference: the raw `circle_perimeter/hull_perimeter`
#' score of an actual rasterized disk at the input's own cell size and
#' area - a single realization, unlike `.phase_averaged_ref_pp()` above
#' (low phase sensitivity here, see file header).
#' @param cell_area scalar
#' @param n_valid target valid-cell count for the reference disk
#' @return raw detour score of the reference disk
#' @noRd
.disk_raw_detour <- function(cell_area, n_valid) {
    ref_valid <- .reference_disk_raster(cell_area, n_valid)
    ref_area <- as.numeric(terra::global(ref_valid, "sum", na.rm = TRUE)[1, 1]) * cell_area
    ref_hull <- ref_valid |>
        .valid_polygons() |>
        .convex_hull()
    ref_hull_perimeter <- .muffle_crs_warnings(terra::perim(ref_hull))
    (2 * sqrt(pi * ref_area)) / ref_hull_perimeter
}

#' `gm_reock_index()`'s reference: the raw `area/mbc_area` score of an
#' actual rasterized disk at the input's own cell size and area - a single
#' realization, unlike `.phase_averaged_ref_pp()` above (low phase
#' sensitivity here, see file header).
#' @param cell_area scalar
#' @param n_valid target valid-cell count for the reference disk
#' @return raw reock score of the reference disk
#' @noRd
.disk_raw_reock <- function(cell_area, n_valid) {
    ref_valid <- .reference_disk_raster(cell_area, n_valid)
    ref_area <- as.numeric(terra::global(ref_valid, "sum", na.rm = TRUE)[1, 1]) * cell_area
    ref_hull <- ref_valid |>
        .valid_polygons() |>
        .convex_hull()
    ref_pts <- ref_hull |>
        terra::crds() |>
        unique()
    ref_mec <- .min_enclosing_circle(ref_pts)
    ref_area / (pi * ref_mec$r^2)
}

## -- the six scores ---------------------------------------------------------

#' Convex hull area ratio of a terra raster
#'
#' area / area(convex hull), in `(0, 1]`, `1` = the shape is convex (equals
#' its own convex hull). No `weighted` argument - see this file's own
#' header for why area/hull are structurally unweighted quantities.
#' @param rast a terra SpatRaster, single-layer only (a multi-layer input
#'   errors immediately). The shape is derived directly from `rast`: a
#'   cell is part of the shape iff its own value is strictly greater than
#'   `0` - `NA`, `0`, and any negative value are all holes alike, no
#'   separate mask argument. A negative value fires a warning (not an
#'   error, and it's excluded exactly like `0`/`NA` either way) since it's
#'   a common symptom of an unconverted "NA sentinel" (e.g. `-999` for
#'   missing data) rather than genuinely intended as excluded shape.
#' @return `list(index, area, hull_area, hull, n_valid_cells)`. `hull` is
#'   the convex hull itself, a terra SpatVector, for plotting.
#' @examples
#' r <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 40, ymin = 0, ymax = 40, crs = "local")
#' terra::values(r) <- 0
#' r[10:30, 10:30] <- 1
#' gm_hull_ratio_index(r)$index
#' @export
gm_hull_ratio_index <- function(rast) {
    on.exit(.cleanup_tmpfiles(), add = TRUE)
    .check_single_layer(rast, "gm_hull_ratio_index")
    .check_planar_crs(rast, "gm_hull_ratio_index")
    .check_negative_values(rast, "gm_hull_ratio_index")
    valid <- .valid_cells(rast)
    n_valid <- as.numeric(terra::global(valid, "sum", na.rm = TRUE)[1, 1])
    cell_area <- prod(terra::res(rast))
    area <- n_valid * cell_area

    if (n_valid == 0) {
        warning("No valid cells; index is not defined.")
        return(list(index = NA_real_, area = 0, hull_area = NA_real_, hull = NULL, n_valid_cells = 0L))
    }

    hull <- valid |>
        .valid_polygons() |>
        .convex_hull()
    # transform = FALSE: planar area, matching `area` (cell count x
    # cell area). terra's default reprojects to lon/lat and returns the
    # geodesic area, which differs from the planar one by up to ~1% even
    # in an equal-area CRS (Mollweide) and pushed the index above 1
    hull_area <- .muffle_crs_warnings(terra::expanse(hull, transform = FALSE))
    index <- if (hull_area > 0) area / hull_area else NA_real_
    list(index = index, area = area, hull_area = hull_area, hull = hull, n_valid_cells = as.integer(n_valid))
}

#' Polsby-Popper compactness score of a terra raster
#'
#' `raw / ref_index`, in `(0, 1]`, `1` = a circle, where `raw` is the
#' textbook `4*pi*area/perimeter^2` (perimeter via marching squares) and
#' `ref_index` is that same formula's own score on an actual rasterized
#' disk at `rast`'s own cell size and area.
#'
#' Comparing `raw` against the textbook constant `1` instead would
#' systematically understate compactness: a rasterized disk scores well
#' under `1` on `raw` alone, since marching-squares perimeter
#' overestimates a raster boundary's true length and squaring it in the
#' denominator roughly doubles that error. Dividing by `ref_index`
#' cancels the bias, since both numerator and reference go through the
#' identical perimeter-measurement pipeline. This reference is
#' phase-averaged (25 sub-cell offsets), not a single realization -
#' marching-squares perimeter needs that where the other
#' resolution-matched references in this file don't (see file header).
#' No `analytical_ref` opt-out is provided: the raw closed-form score is
#' measurably the wrong one for a rasterized shape at any finite
#' resolution, not a fallback worth exposing.
#' No `weighted` argument - see this file's own header for why.
#' @inheritParams gm_hull_ratio_index
#' @return `list(index, area, perimeter, ref_index, n_valid_cells)`.
#'   `ref_index` is the reference disk's own raw score - `index` itself is
#'   `(4*pi*area/perimeter^2) / ref_index`, not the raw formula directly.
#' @examples
#' r <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 40, ymin = 0, ymax = 40, crs = "local")
#' terra::values(r) <- 0
#' r[10:30, 10:30] <- 1
#' gm_polsby_popper_index(r)$index
#' @export
gm_polsby_popper_index <- function(rast) {
    on.exit(.cleanup_tmpfiles(), add = TRUE)
    .check_single_layer(rast, "gm_polsby_popper_index")
    .check_planar_crs(rast, "gm_polsby_popper_index")
    .check_negative_values(rast, "gm_polsby_popper_index")
    valid <- .valid_cells(rast)
    n_valid <- as.numeric(terra::global(valid, "sum", na.rm = TRUE)[1, 1])
    cell_area <- prod(terra::res(rast))
    area <- n_valid * cell_area

    if (n_valid == 0) {
        warning("No valid cells; index is not defined.")
        return(list(index = NA_real_, area = 0, perimeter = NA_real_, ref_index = NA_real_, n_valid_cells = 0L))
    }

    perimeter <- .contour_perimeter(valid)
    raw <- if (perimeter > 0) (4 * pi * area) / perimeter^2 else NA_real_
    ref_index <- if (is.na(raw)) NA_real_ else .phase_averaged_ref_pp(cell_area, n_valid)
    index <- if (is.na(raw)) NA_real_ else raw / ref_index
    list(index = index, area = area, perimeter = perimeter, ref_index = ref_index, n_valid_cells = as.integer(n_valid))
}

#' Width-length ratio of a terra raster's minimum-area bounding rectangle
#'
#' The shorter side of the shape's minimum-area bounding rectangle, at
#' ANY rotation, over the longer side, in `(0, 1]`, `1` = that rectangle
#' is a square. Found via rotating calipers over the shape's own convex
#' hull (`.convex_hull()`) - deliberately not the raster's axis-aligned
#' extent: an axis-aligned box scores a shape's elongation relative to how
#' it happens to be oriented on the grid, not relative to the shape
#' itself, so rotating a shape in place, without changing it otherwise,
#' could swing that score anywhere from its true value up to a
#' coincidental `1`. No `weighted` argument - see this file's own header
#' for why.
#'
#' KNOWN LIMITATION: blind to both holes and multi-part dispersal, since
#' only the bounding rectangle's own extent enters the ratio - a shape
#' and the same shape with a large hole punched through it score
#' identically.
#' @inheritParams gm_hull_ratio_index
#' @return `list(index, length, width, mbr, n_valid_cells)`. `mbr` is the
#'   minimum-area bounding rectangle itself, a terra SpatVector, for
#'   plotting.
#' @examples
#' r <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 40, ymin = 0, ymax = 40, crs = "local")
#' terra::values(r) <- 0
#' r[10:30, 10:30] <- 1
#' gm_width_length_ratio_index(r)$index
#' @export
gm_width_length_ratio_index <- function(rast) {
    on.exit(.cleanup_tmpfiles(), add = TRUE)
    .check_single_layer(rast, "gm_width_length_ratio_index")
    .check_planar_crs(rast, "gm_width_length_ratio_index")
    .check_negative_values(rast, "gm_width_length_ratio_index")
    valid <- .valid_cells(rast)
    n_valid <- as.numeric(terra::global(valid, "sum", na.rm = TRUE)[1, 1])

    if (n_valid == 0) {
        warning("No valid cells; index is not defined.")
        return(list(index = NA_real_, length = NA_real_, width = NA_real_, mbr = NULL, n_valid_cells = 0L))
    }

    hull <- valid |>
        .valid_polygons() |>
        .convex_hull()
    pts <- hull |>
        terra::crds() |>
        unique()
    rect <- .min_area_bounding_rect(pts)
    width <- rect$width
    length <- rect$length
    index <- if (length > 0) width / length else NA_real_
    mbr <- terra::vect(rect$corners, type = "polygons", crs = terra::crs(rast))
    list(index = index, length = length, width = width, mbr = mbr, n_valid_cells = as.integer(n_valid))
}

#' Reock compactness score of a terra raster
#'
#' `raw / ref_index`, in `(0, 1]`, `1` = a circle, where `raw` is
#' `area/area(minimum bounding circle)` and `ref_index` is that same
#' formula's own score on an actual rasterized disk at `rast`'s own cell
#' size and area. The minimum bounding circle depends only on the shape's
#' own convex hull vertices, found via a deterministic (no RNG) Welzl-style
#' algorithm - exact, not an approximation.
#'
#' `area` is a pixel COUNT, which undershoots a shape's true continuous
#' area near its own boundary (a boundary cell only counts as "in" when
#' its centre does), while `mbc_area` comes from exact hull vertices - two
#' different measurement conventions for what should be the same disk, so
#' comparing `raw` against the textbook constant `1` would systematically
#' understate compactness. Dividing by `ref_index` instead cancels that
#' mismatch, since both numerator and reference go through the identical
#' pixel-count-area / exact-MBC-area pipeline. No `analytical_ref`
#' opt-out is provided: the raw ratio is measurably the wrong number for
#' a rasterized shape at any finite resolution, not a fallback worth
#' exposing.
#' No `weighted` argument - see this file's own header for why.
#' @inheritParams gm_hull_ratio_index
#' @return `list(index, area, mbc_area, ref_index, mbc, n_valid_cells)`.
#'   `mbc` is the minimum bounding circle itself, a terra SpatVector, for
#'   plotting. `ref_index` is the reference disk's own raw score - `index`
#'   itself is `(area/mbc_area) / ref_index`, not the raw ratio directly.
#' @examples
#' r <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 40, ymin = 0, ymax = 40, crs = "local")
#' terra::values(r) <- 0
#' r[10:30, 10:30] <- 1
#' gm_reock_index(r)$index
#' @export
gm_reock_index <- function(rast) {
    on.exit(.cleanup_tmpfiles(), add = TRUE)
    .check_single_layer(rast, "gm_reock_index")
    .check_planar_crs(rast, "gm_reock_index")
    .check_negative_values(rast, "gm_reock_index")
    valid <- .valid_cells(rast)
    n_valid <- as.numeric(terra::global(valid, "sum", na.rm = TRUE)[1, 1])
    cell_area <- prod(terra::res(rast))
    area <- n_valid * cell_area

    if (n_valid == 0) {
        warning("No valid cells; index is not defined.")
        return(list(index = NA_real_, area = 0, mbc_area = NA_real_, ref_index = NA_real_, mbc = NULL, n_valid_cells = 0L))
    }

    hull <- valid |>
        .valid_polygons() |>
        .convex_hull()
    pts <- hull |>
        terra::crds() |>
        unique()
    mec <- .min_enclosing_circle(pts)
    mbc_area <- pi * mec$r^2
    raw <- if (mbc_area > 0) area / mbc_area else NA_real_
    ref_index <- if (is.na(raw)) NA_real_ else .disk_raw_reock(cell_area, n_valid)
    index <- if (is.na(raw)) NA_real_ else raw / ref_index
    mbc <- matrix(mec$center, nrow = 1) |>
        terra::vect(type = "points", crs = terra::crs(rast)) |>
        terra::buffer(width = mec$r)
    list(index = index, area = area, mbc_area = mbc_area, ref_index = ref_index, mbc = mbc, n_valid_cells = as.integer(n_valid))
}

#' Detour compactness score of a terra raster
#'
#' `raw / ref_index`, in `(0, 1]`, `1` = a circle, where `raw` is the
#' ratio of the equal-area circle's analytical perimeter to the perimeter
#' of the shape's own convex hull, and `ref_index` is that same formula's
#' own score on an actual rasterized disk at `rast`'s own cell size and
#' area. Angel, Parent & Civco (2010) introduce this to measure how hard a
#' shape is to circumnavigate as an obstacle. The hull's own perimeter
#' needs no marching-squares correction (unlike
#' `gm_polsby_popper_index()`'s raw shape perimeter) - `.convex_hull()`'s
#' output is already a proper straight-edged polygon, not a raster-traced
#' boundary.
#'
#' Under centre-based rasterization, a boundary cell's own far corner can
#' sit outside the shape's true continuous boundary by up to half a
#' cell's diagonal, so the hull built from those corners has vertices
#' that genuinely protrude past the true circle - its perimeter comes out
#' larger than the analytical circle's own, even for an actual disk.
#' Dividing by `ref_index` cancels that bias, since both numerator and
#' reference go through the identical hull-perimeter pipeline. No
#' `analytical_ref` opt-out is provided: the raw ratio is measurably the
#' wrong number for a rasterized shape at any finite resolution, not a
#' fallback worth exposing.
#' No `weighted` argument - see this file's own header for why.
#' @inheritParams gm_hull_ratio_index
#' @return `list(index, area, hull_perimeter, ref_index, hull, n_valid_cells)`.
#'   `hull` is the convex hull itself, a terra SpatVector, for plotting.
#'   `ref_index` is the reference disk's own raw score - `index` itself is
#'   `(2*sqrt(pi*area)/hull_perimeter) / ref_index`, not the raw ratio
#'   directly.
#' @examples
#' r <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 40, ymin = 0, ymax = 40, crs = "local")
#' terra::values(r) <- 0
#' r[10:30, 10:30] <- 1
#' gm_detour_index(r)$index
#' @export
gm_detour_index <- function(rast) {
    on.exit(.cleanup_tmpfiles(), add = TRUE)
    .check_single_layer(rast, "gm_detour_index")
    .check_planar_crs(rast, "gm_detour_index")
    .check_negative_values(rast, "gm_detour_index")
    valid <- .valid_cells(rast)
    n_valid <- as.numeric(terra::global(valid, "sum", na.rm = TRUE)[1, 1])
    cell_area <- prod(terra::res(rast))
    area <- n_valid * cell_area

    if (n_valid == 0) {
        warning("No valid cells; index is not defined.")
        return(list(index = NA_real_, area = 0, hull_perimeter = NA_real_, ref_index = NA_real_, hull = NULL, n_valid_cells = 0L))
    }

    hull <- valid |>
        .valid_polygons() |>
        .convex_hull()
    hull_perimeter <- .muffle_crs_warnings(terra::perim(hull))
    circle_perimeter <- 2 * sqrt(pi * area)
    raw <- if (hull_perimeter > 0) circle_perimeter / hull_perimeter else NA_real_
    ref_index <- if (is.na(raw)) NA_real_ else .disk_raw_detour(cell_area, n_valid)
    index <- if (is.na(raw)) NA_real_ else raw / ref_index
    list(index = index, area = area, hull_perimeter = hull_perimeter, ref_index = ref_index, hull = hull, n_valid_cells = as.integer(n_valid))
}

#' Exchange compactness score of a terra raster
#'
#' The share of the shape's own area that falls inside the equal-area
#' circle centred at its (unweighted) centroid, in `[0, 1]`, `1` = a
#' circle. Angel, Parent & Civco (2010) introduce this as a natural
#' metric for gerrymandering. Computed via pixel counting - each valid
#' cell's own centre is tested against the reference circle directly, the
#' raster-native analogue of the vector package's exact polygon
#' intersection. No `weighted` argument - see this file's own header for
#' why.
#'
#' KNOWN LIMITATION: for a multi-part shape, the reference circle is
#' centred at the OVERALL centroid, which for well-separated parts can
#' sit in the empty space between them - once the circle's radius is
#' smaller than the distance to the nearest part, the index is exactly 0,
#' not just low.
#' @inheritParams gm_hull_ratio_index
#' @return `list(index, area, circle_area, circle, n_valid_cells)`.
#'   `circle` is the equal-area reference circle itself, a terra
#'   SpatVector, for plotting.
#' @examples
#' r <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 40, ymin = 0, ymax = 40, crs = "local")
#' terra::values(r) <- 0
#' r[10:30, 10:30] <- 1
#' gm_exchange_index(r)$index
#' @export
gm_exchange_index <- function(rast) {
    on.exit(.cleanup_tmpfiles(), add = TRUE)
    .check_single_layer(rast, "gm_exchange_index")
    .check_planar_crs(rast, "gm_exchange_index")
    .check_negative_values(rast, "gm_exchange_index")
    valid <- .valid_cells(rast)
    n_valid <- as.numeric(terra::global(valid, "sum", na.rm = TRUE)[1, 1])
    cell_area <- prod(terra::res(rast))
    area <- n_valid * cell_area

    if (n_valid == 0) {
        warning("No valid cells; index is not defined.")
        return(list(index = NA_real_, area = 0, circle_area = NA_real_, circle = NULL, n_valid_cells = 0L))
    }

    cc <- .coord_rasters(valid)
    Gx <- as.numeric(terra::global(terra::ifel(valid, cc$x, NA), "mean", na.rm = TRUE)[1, 1])
    Gy <- as.numeric(terra::global(terra::ifel(valid, cc$y, NA), "mean", na.rm = TRUE)[1, 1])

    r_eq <- sqrt(area / pi)
    dist_to_g <- sqrt((cc$x - Gx)^2 + (cc$y - Gy)^2)
    inside <- valid & (dist_to_g <= r_eq)
    n_inside <- as.numeric(terra::global(inside, "sum", na.rm = TRUE)[1, 1])
    inter_area <- n_inside * cell_area
    index <- inter_area / area

    circle <- matrix(c(Gx, Gy), nrow = 1) |>
        terra::vect(type = "points", crs = terra::crs(rast)) |>
        terra::buffer(width = r_eq)
    list(index = index, area = area, circle_area = pi * r_eq^2, circle = circle, n_valid_cells = as.integer(n_valid))
}
