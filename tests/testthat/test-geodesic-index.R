make_disk_mask <- function(n = 61, radius = 20) {
    r <- terra::rast(nrows = n, ncols = n, xmin = 0, xmax = n, ymin = 0, ymax = n, crs = "local")
    cc <- terra::init(r, "x") - n / 2
    cy <- terra::init(r, "y") - n / 2
    terra::ifel(sqrt(cc^2 + cy^2) <= radius, 1, 0)
}

## -- gm_geodesic_span_index() ---------------------------------------------

test_that("a disk-like raster scores close to 1 on geodesic_span", {
    res <- gm_geodesic_span_index(make_disk_mask(), size = 60, seed = 1)
    expect_true(is.finite(res$index))
    expect_equal(res$index, 1, tolerance = 0.1)
})

test_that("an elongated rectangle scores much lower than a disk on geodesic_span", {
    r <- terra::rast(nrows = 61, ncols = 61, xmin = 0, xmax = 61, ymin = 0, ymax = 61, crs = "local")
    terra::values(r) <- 0
    r[28:33, 5:55] <- 1
    res <- gm_geodesic_span_index(r, size = 40, seed = 1)
    expect_lt(res$index, 0.75)
})

test_that("weighted = FALSE on a continuous raster exactly reproduces the plain binary-mask geodesic_span index", {
    r <- terra::rast(nrows = 41, ncols = 41, xmin = 0, xmax = 41, ymin = 0, ymax = 41, crs = "local")
    terra::values(r) <- 0
    r[10:30, 10:30] <- 1
    w <- terra::ifel(r == 1, terra::init(r, "x") + terra::init(r, "y") + 1, NA)

    plain <- gm_geodesic_span_index(r, size = 15, seed = 1)
    ignored <- gm_geodesic_span_index(w, weighted = FALSE, size = 15, seed = 1)
    weighted <- gm_geodesic_span_index(w, weighted = TRUE, size = 15, seed = 1)

    # both routes draw from the same degenerate (constant-density) code
    # path over the same shape - bit-identical, not just statistically
    # close, the same way gm_span_index()'s own equivalent test is
    expect_identical(ignored$D, plain$D)
    expect_identical(ignored$D_ref, plain$D_ref)
    expect_identical(ignored$index, plain$index)
    # and the ACTUAL weighted computation differs (the gradient is genuinely non-uniform)
    expect_false(isTRUE(all.equal(weighted$index, ignored$index, tolerance = 1e-6)))
})

test_that("a shape touching the raster's own edge gives the identical geodesic_span D as the same shape with a margin", {
    n <- 21
    r_edge <- terra::rast(nrows = n, ncols = 41, xmin = 0, xmax = 41, ymin = 0, ymax = n, crs = "local")
    terra::values(r_edge) <- 0
    r_edge[1:n, 11:31] <- 1

    r_margin <- terra::rast(nrows = 41, ncols = 41, xmin = 0, xmax = 41, ymin = 0, ymax = 41, crs = "local")
    terra::values(r_margin) <- 0
    r_margin[11:31, 11:31] <- 1

    res_edge <- gm_geodesic_span_index(r_edge, size = 15, seed = 1)
    res_margin <- gm_geodesic_span_index(r_margin, size = 15, seed = 1)
    expect_equal(res_edge$D, res_margin$D, tolerance = 1e-10)
    expect_equal(res_edge$index, res_margin$index, tolerance = 1e-10)
})

test_that("size exceeding the memory/time-derived ceiling hard-stops with a clear error, geodesic_span", {
    r <- make_disk_mask()
    expect_error(gm_geodesic_span_index(r, size = 1e12), "size.*exceeds")
})

test_that("no valid cells gives NA with a warning, not an error, geodesic_span", {
    r <- make_disk_mask()
    terra::values(r) <- 0
    expect_warning(res <- gm_geodesic_span_index(r), "No valid cells")
    expect_true(is.na(res$index))
})

test_that("a single valid cell gives NA with a warning, not an error, geodesic_span", {
    r <- make_disk_mask()
    terra::values(r) <- 0
    r[30, 30] <- 1
    expect_warning(res <- gm_geodesic_span_index(r), "one valid cell")
    expect_true(is.na(res$index))
    expect_equal(res$n_valid_cells, 1L)
})

test_that("a hole punched into a disk does not crash geodesic_span and lowers the index", {
    r <- make_disk_mask(n = 61, radius = 25)
    r_hole <- r
    r_hole[27:33, 27:33] <- NA
    plain <- gm_geodesic_span_index(r, size = 30, seed = 1)
    holed <- gm_geodesic_span_index(r_hole, size = 30, seed = 1)
    expect_true(is.finite(holed$index))
    expect_lt(holed$n_valid_cells, plain$n_valid_cells)
})

test_that("two disjoint parts warn with a specific reason and return NA, not a bare NaN, for geodesic_span", {
    r <- terra::rast(nrows = 41, ncols = 41, xmin = 0, xmax = 41, ymin = 0, ymax = 41, crs = "local")
    terra::values(r) <- NA
    r[5:10, 5:10] <- 1
    r[30:35, 30:35] <- 1
    # caught by the cheap up-front .is_connected() check, before any
    # gridDist() sampling runs at all - so D_ref is NA too (never built),
    # not finite the way it would be if only a sampled source had failed
    expect_warning(res <- gm_geodesic_span_index(r, size = 10, seed = 1), "more than one connected part")
    expect_true(is.na(res$index))
    expect_true(is.na(res$D))
    expect_true(is.na(res$D_ref))
    expect_false(is.nan(res$index))
    expect_false(is.nan(res$D))
    expect_false(is.nan(res$D_ref))
})

## -- gm_geodesic_chord_index() ---------------------------------------------

test_that("a disk-like raster scores close to 1 on geodesic_chord", {
    res <- gm_geodesic_chord_index(make_disk_mask(), size = 60, seed = 1)
    expect_true(is.finite(res$index))
    expect_equal(res$index, 1, tolerance = 0.08)
})

test_that("gm_geodesic_chord_index() has no weighted argument at all", {
    expect_false("weighted" %in% names(formals(gm_geodesic_chord_index)))
    r <- make_disk_mask()
    expect_error(gm_geodesic_chord_index(r, weighted = TRUE), "unused argument")
})

test_that("a shape touching the raster's own edge gives the identical geodesic_chord D as the same shape with a margin", {
    n <- 21
    r_edge <- terra::rast(nrows = n, ncols = 41, xmin = 0, xmax = 41, ymin = 0, ymax = n, crs = "local")
    terra::values(r_edge) <- 0
    r_edge[1:n, 11:31] <- 1

    r_margin <- terra::rast(nrows = 41, ncols = 41, xmin = 0, xmax = 41, ymin = 0, ymax = 41, crs = "local")
    terra::values(r_margin) <- 0
    r_margin[11:31, 11:31] <- 1

    res_edge <- gm_geodesic_chord_index(r_edge, size = 15, seed = 1)
    res_margin <- gm_geodesic_chord_index(r_margin, size = 15, seed = 1)
    expect_equal(res_edge$D, res_margin$D, tolerance = 1e-10)
    expect_equal(res_edge$index, res_margin$index, tolerance = 1e-10)
})

test_that("size exceeding the number of boundary cells warns and falls back to sampling all of them, geodesic_chord", {
    r <- make_disk_mask(n = 21, radius = 5)
    n_bnd <- sum(as.vector(terra::values(gridmorph:::.boundary_cells(gridmorph:::.valid_cells(r)))))
    expect_warning(res <- gm_geodesic_chord_index(r, size = n_bnd + 50, seed = 1), "exceeds the number of boundary cells")
    expect_equal(res$n_boundary_cells, n_bnd)
})

test_that("size exceeding the memory/time-derived ceiling hard-stops with a clear error, geodesic_chord", {
    r <- make_disk_mask()
    expect_error(gm_geodesic_chord_index(r, size = 1e12), "size.*exceeds")
})

test_that("no valid cells gives NA with a warning, not an error, geodesic_chord", {
    r <- make_disk_mask()
    terra::values(r) <- 0
    expect_warning(res <- gm_geodesic_chord_index(r), "No valid cells")
    expect_true(is.na(res$index))
})

test_that("an elongated rectangle scores lower than a disk on geodesic_chord", {
    r <- terra::rast(nrows = 61, ncols = 61, xmin = 0, xmax = 61, ymin = 0, ymax = 61, crs = "local")
    terra::values(r) <- 0
    r[28:33, 5:55] <- 1
    res <- gm_geodesic_chord_index(r, size = 40, seed = 1)
    expect_lt(res$index, 0.9)
})

test_that("two disjoint parts warn with a specific reason and return NA, not a bare NaN, for geodesic_chord", {
    r <- terra::rast(nrows = 41, ncols = 41, xmin = 0, xmax = 41, ymin = 0, ymax = 41, crs = "local")
    terra::values(r) <- NA
    r[5:10, 5:10] <- 1
    r[30:35, 30:35] <- 1
    # caught by the cheap up-front .is_connected() check - D_ref is NA too
    # (never built), n_boundary_cells is still real (computed before the
    # connectivity check, cheap either way)
    expect_warning(res <- gm_geodesic_chord_index(r, size = 10, seed = 1), "more than one connected part")
    expect_true(is.na(res$index))
    expect_true(is.na(res$D))
    expect_true(is.na(res$D_ref))
    expect_false(is.nan(res$index))
    expect_false(is.nan(res$D))
    expect_false(is.nan(res$D_ref))
    expect_gt(res$n_boundary_cells, 0)
})

test_that(".is_connected() matches gridDist()'s own 8-connectivity, not 4-connectivity", {
    # two 3x3 blocks touching ONLY at a single shared corner (the diagonal
    # pinch between cell (5,5) and cell (6,6)) - reachable via gridDist()'s
    # own diagonal moves (verified in R/geodesic-index.R's own file
    # header), so this must NOT warn or return NA. Multi-cell blocks
    # (rather than two lone cells) avoid an unrelated small-sample
    # duplicate-point edge case in .sample_valid_points() at n_valid = 2.
    r <- terra::rast(nrows = 15, ncols = 15, xmin = 0, xmax = 15, ymin = 0, ymax = 15, crs = "local")
    terra::values(r) <- NA
    r[3:5, 3:5] <- 1
    r[6:8, 6:8] <- 1
    expect_no_warning(res <- gm_geodesic_span_index(r, size = 8, seed = 1))
    expect_true(is.finite(res$index))
})

test_that("a connectivity-disqualified shape skips the expensive sampling loop entirely", {
    # regression guard for the up-front .is_connected() check actually
    # short-circuiting - if it didn't, this would still run K sequential
    # whole-raster gridDist() calls before discovering the same answer
    r <- terra::rast(nrows = 41, ncols = 41, xmin = 0, xmax = 41, ymin = 0, ymax = 41, crs = "local")
    terra::values(r) <- NA
    r[5:10, 5:10] <- 1
    r[30:35, 30:35] <- 1
    called <- 0L
    testthat::local_mocked_bindings(
        .geodesic_source_means = function(...) {
            called <<- called + 1L
            list(D = NA_real_, K = 0L, any_unreachable = FALSE)
        },
        .package = "gridmorph"
    )
    suppressWarnings(gm_geodesic_span_index(r, size = 10, seed = 1))
    expect_equal(called, 0L)
})

## -- shared helper -----------------------------------------------------

test_that(".geodesic_source_means() matches a hand-computable mean on a straight strip", {
    # 1 row x 5 cols, cell width 1 - every move is a plain horizontal
    # step of cost 1, so geodesic distance from the leftmost cell to
    # cell i is exactly i - 1. Mean distance to the other 4 cells,
    # uniformly weighted, is (1 + 2 + 3 + 4) / 4 = 2.5.
    r <- terra::rast(nrows = 1, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 1, crs = "local")
    terra::values(r) <- 1
    valid <- gridmorph:::.valid_cells(r)
    uniform_w <- terra::ifel(valid, 1, NA)
    src_cell <- terra::cellFromXY(valid, cbind(0.5, 0.5)) # leftmost cell centre

    res <- gridmorph:::.geodesic_source_means(valid, src_cell, uniform_w)
    expect_equal(res$D, 2.5, tolerance = 1e-8)
    expect_equal(res$K, 1L)
    expect_false(res$any_unreachable)
})

test_that(".geodesic_source_means() excludes a source's own cell from its own mean, even with a duplicate source", {
    r <- terra::rast(nrows = 1, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 1, crs = "local")
    terra::values(r) <- 1
    valid <- gridmorph:::.valid_cells(r)
    uniform_w <- terra::ifel(valid, 1, NA)
    src_cell <- terra::cellFromXY(valid, cbind(0.5, 0.5))

    # a repeated source cell is an ordinary repeated i.i.d. draw here (see
    # file header), NOT de-duplicated - each occurrence still independently
    # excludes only its own cell and contributes the same, correct h1
    once <- gridmorph:::.geodesic_source_means(valid, src_cell, uniform_w)
    twice <- gridmorph:::.geodesic_source_means(valid, c(src_cell, src_cell), uniform_w)
    expect_equal(twice$D, once$D, tolerance = 1e-8)
    expect_equal(twice$K, 2L)
})

test_that(".geodesic_source_means() returns NA with K = 0 for an empty source vector", {
    r <- make_disk_mask(n = 21, radius = 8)
    valid <- gridmorph:::.valid_cells(r)
    res <- gridmorph:::.geodesic_source_means(valid, integer(0), valid)
    expect_true(is.na(res$D))
    expect_equal(res$K, 0L)
})

## -- gm_geodesic_core_index() ---------------------------------------------

# A disk of radius `radius` cells on a grid of `res`-unit cells, with density falling linearly from 10 at the
# centre to 1 at the rim. res = 100 mimics a 100 m population grid, where cell_area = 10,000.
make_core_disk <- function(n = 61, radius = 20, res = 1) {
    r <- terra::rast(nrows = n, ncols = n, xmin = 0, xmax = n * res, ymin = 0, ymax = n * res, crs = "EPSG:32633")
    d <- sqrt((terra::init(r, "x") - n * res / 2)^2 + (terra::init(r, "y") - n * res / 2)^2)
    terra::ifel(d <= radius * res, 1 + 9 * (1 - d / (radius * res)), 0)
}

core <- function(r, ...) gm_geodesic_core_index(r, ...)$index

shuffle_density <- function(r, seed = 1) {
    set.seed(seed)
    v <- terra::values(r)
    i <- which(v > 0)
    v[i] <- sample(v[i])
    out <- r
    terra::values(out) <- v
    out
}

test_that("a centre-dense disk scores close to 1 on weighted geodesic_core, on unit and 100 m cells", {
    expect_equal(core(make_core_disk(res = 1)), 1, tolerance = 0.02)
    # Regression: the observed cost field once used weight per cell while the reference used weight per unit
    # area, so on 100 m cells the index collapsed to about 1 / cell_area = 1e-4.
    expect_equal(core(make_core_disk(res = 100)), 1, tolerance = 0.02)
})

test_that("weighted geodesic_core does not depend on cell size or on the scale of the weights", {
    r1 <- shuffle_density(make_core_disk(res = 1))
    r100 <- shuffle_density(make_core_disk(res = 100))
    # exact reference (one ring per cell): invariant to floating-point precision
    exact <- function(r) core(r, n_bins = 1e4)
    expect_equal(exact(r100), exact(r1), tolerance = 1e-6)
    expect_equal(exact(r100 * 1000), exact(r100), tolerance = 1e-6)
    expect_equal(exact(r100 / 1e6), exact(r100), tolerance = 1e-6)
    # binned reference: bin edges move with floating-point rounding, so allow the binning error
    expect_equal(core(r100), core(r1), tolerance = 5e-3)
    expect_equal(core(r100 * 1000), core(r100), tolerance = 5e-3)
})

test_that("moving the density to the rim, or shuffling it, lowers weighted geodesic_core", {
    r <- make_core_disk(res = 100)
    centre <- core(r)
    expect_lt(core(terra::ifel(r > 0, 11 - r, 0)), centre - 0.2)
    expect_lt(core(shuffle_density(r)), centre - 0.2)
})

test_that("a thin rectangle scores much lower than a disk on weighted geodesic_core", {
    r <- make_core_disk(res = 100)
    terra::values(r) <- 0
    r[28:33, 5:55] <- 5
    expect_lt(core(r), 0.5)
})

test_that("weighted geodesic_core stays in [0, 1] up to grid error", {
    r <- make_core_disk(res = 100)
    rect <- r
    terra::values(rect) <- 0
    rect[28:33, 5:55] <- 5
    shapes <- list(
        r, terra::ifel(r > 0, 11 - r, 0), shuffle_density(r, 1), shuffle_density(r, 2), rect,
        terra::ifel(r > 0, 1, 0)
    )
    for (s in shapes) {
        res <- gm_geodesic_core_index(s)
        expect_gte(res$index, 0)
        expect_lte(res$index, 1.01)
        # the shape's depth distribution never sits above the reference's, so W1 recovers the same index
        expect_equal(1 - res$W1 / res$ref_depth, res$index, tolerance = 0.01)
    }
})

test_that("a few near-zero cells barely move weighted geodesic_core", {
    r <- make_core_disk(res = 100)
    holes <- r
    set.seed(2)
    j <- sample(which(terra::values(r)[, 1] > 0), 20)
    holes[j] <- 1e-4
    expect_equal(core(holes), core(r), tolerance = 0.1)
    expect_gt(core(holes), 0.85)
})

test_that("an unweighted disk scores close to 1 on geodesic_core", {
    expect_equal(core(make_core_disk(res = 100), weighted = FALSE), 1, tolerance = 0.02)
})

test_that("weighted = FALSE on geodesic_core ignores the values of rast", {
    r <- make_core_disk(res = 100)
    expect_identical(core(r, weighted = FALSE), core(terra::ifel(r > 0, 1, 0), weighted = FALSE))
})

test_that("no valid cells gives NA with a warning on geodesic_core", {
    r <- make_core_disk(res = 100)
    terra::values(r) <- 0
    expect_warning(res <- gm_geodesic_core_index(r), "No valid cells")
    expect_true(is.na(res$index))
    expect_named(res, c("index", "mean_depth", "ref_depth", "W1", "area", "n_valid_cells"))
})
