## =========================================================================
## Running all indices (or a chosen subset) over one raster in one call -
## the raster analogue of shapeindices::shape_indices(). Same `which`-
## driven design, same short index names (so results from the two
## packages line up directly for comparison), same named-numeric-vector
## return shape.
##
## NO SHARED-MESH OPTIMISATION - unlike shapeindices' own wrapper (which
## triangulates once and reuses that CDT mesh across every requested
## index, a genuinely expensive shared cost), gridmorph has no analogous
## expensive shared setup: `.valid_cells()`/`.resolve_weight_raster()` are cheap
## per-call raster derivations, not worth hoisting out. What IS worth
## doing once, not once per requested index: the planar-CRS, negative-
## value, and categorical-weighted checks - calling all sixteen index
## functions independently on the same raster would otherwise print each
## of their warnings up to sixteen times over (single-layer is the one
## exception: it's a hard stop, so it only ever needs to fire once,
## anywhere, to end the whole call).

## canonical order - also what "all" expands to, and what the returned
## vector's own names appear in regardless of the order `which` was given.
## geodesic_span/geodesic_chord appended at the end (not interleaved with
## their nearest conceptual siblings) - same "add new indices at the end,
## don't renumber the existing ones" precedent detour/exchange followed
## when THEY were added. Included in "all" despite costing O(size *
## n_cells) - size sequential whole-raster terra::gridDist() calls (see
## R/geodesic-index.R's own file header) - a substantially higher cost
## than every other index here (all O(size) or cheaper): user's own
## explicit call, "all" should mean all sixteen, not thirteen-plus-three-
## you-have-to-know-to-ask-for.
.ALL_GM_INDICES <- c(
    "depth", "moment_of_inertia", "moment_isotropy", "directional_balance",
    "convexity", "span", "radial_concentration", "hull_ratio", "polsby_popper",
    "width_length_ratio", "reock", "detour", "exchange",
    "geodesic_span", "geodesic_chord", "geodesic_core"
)

## the six classic metrics take no weighted/size/seed/n_bins arguments at
## all - see classical-metrics.R's own file header for why
.GM_CLASSIC_INDICES <- c("hull_ratio", "polsby_popper", "width_length_ratio", "reock", "detour", "exchange")

#' Filters `dots` down to the names a function actually accepts, so one
#' shared `...` can feed all thirteen index functions with only partly-
#' overlapping arguments (e.g. `weighted`/`n_bins`, not accepted by the
#' six classic metrics at all) without `do.call()` erroring on an unused
#' argument.
#' @param fn the target function
#' @param dots a named list
#' @return the subset of `dots` whose names are in `names(formals(fn))`
#' @noRd
.dots_for <- function(fn, dots) dots[names(dots) %in% names(formals(fn))]

#' Resolves `gm_shape_indices()`'s own `which` argument.
#' @param which `"all"`, or a character vector naming a subset of
#'   `.ALL_GM_INDICES`
#' @return character vector, the requested subset in canonical order
#' @noRd
.resolve_which <- function(which) {
    if (identical(which, "all")) {
        return(.ALL_GM_INDICES)
    }
    if (!is.character(which)) {
        stop(
            "`which` must be \"all\" or a character vector of index names; got ",
            class(which)[1], "."
        )
    }
    unknown <- setdiff(which, .ALL_GM_INDICES)
    if (length(unknown) > 0) {
        stop(
            "Unknown index name(s) in `which`: ", paste(unknown, collapse = ", "),
            ". Valid choices: ", paste(.ALL_GM_INDICES, collapse = ", "), ", or \"all\"."
        )
    }
    .ALL_GM_INDICES[.ALL_GM_INDICES %in% which]
}

#' All indices (or a chosen subset) for a single terra raster
#'
#' @param rast a terra SpatRaster - see [gm_depth_index()] for the shared
#'   shape/hole conventions every index in this package uses.
#' @param which `"all"` (default, expands to all sixteen values below), or
#'   a character vector naming a subset - each listed here with the
#'   function it actually calls, since the `which` string and the
#'   function name aren't identical:
#'
#'   * `"depth"` - [gm_depth_index()]
#'   * `"moment_of_inertia"` - [gm_moment_of_inertia_index()]
#'   * `"moment_isotropy"` - [gm_moment_isotropy_index()]
#'   * `"directional_balance"` - [gm_directional_balance_index()]
#'   * `"convexity"` - [gm_convexity_index()]
#'   * `"span"` - [gm_span_index()]
#'   * `"radial_concentration"` - [gm_radial_concentration_index()]
#'   * `"hull_ratio"` - [gm_hull_ratio_index()]
#'   * `"polsby_popper"` - [gm_polsby_popper_index()]
#'   * `"width_length_ratio"` - [gm_width_length_ratio_index()]
#'   * `"reock"` - [gm_reock_index()]
#'   * `"detour"` - [gm_detour_index()]
#'   * `"exchange"` - [gm_exchange_index()]
#'   * `"geodesic_span"` - [gm_geodesic_span_index()] - substantially more
#'     expensive than every index above (`size` sequential whole-raster
#'     `terra::gridDist()` calls, not `O(size)` cheap point/line
#'     operations - see that function's own file header) but included in
#'     `"all"` regardless, on the reasoning that `"all"` should mean all
#'     fifteen, not thirteen-plus-two-you-have-to-know-to-ask-for. Its
#'     sample-size argument is `size`, same name and same statistical
#'     meaning as the other four Monte Carlo indices now - but NOT the
#'     same cost per unit: a `size` that's fast for those four can still
#'     be far too slow, or exceed geodesic's own (much stricter)
#'     memory/time ceiling, for this one - see `...` below.
#'   * `"geodesic_chord"` - [gm_geodesic_chord_index()] - same cost note
#'     and same `size` argument as `"geodesic_span"` above.
#'   * `"geodesic_core"` - [gm_geodesic_core_index()]
#'
#'   The first thirteen names are the same short names
#'   `shapeindices::shape_indices()` uses, so results from the two
#'   packages line up directly for those (`shapeindices` has no
#'   geodesic-distance indices to compare against - see
#'   `shapeindices/explorations/NOTES-future-indices.md`). An
#'   unrecognised name in `which` errors immediately, listing all sixteen
#'   valid values.
#' @param ... passed to whichever of the requested index functions accept
#'   each named argument (silently ignored for
#'   the six classic metrics and `"geodesic_chord"`, none of which have a
#'   weighted form - see each's own file header for why; `size`/`seed`
#'   are accepted by all five Monte Carlo indices now, including the two
#'   geodesic ones - same argument name AND same statistical meaning
#'   everywhere (see R/geodesic-index.R's own file header for why this
#'   used to need a separate `n_points` name and no longer does). Cost
#'   per unit of `size` is NOT unified, though, and this has a real
#'   consequence for `gm_shape_indices()` specifically: `size` is checked
#'   against each requested index's OWN memory/time ceiling
#'   (`.check_mc_size()`), and that check hard-stops - it does not warn
#'   and continue - so a `size` sensible for the three cheap
#'   point/line-based indices can still exceed `gm_geodesic_span_index()`/
#'   `gm_geodesic_chord_index()`'s own much stricter ceiling and abort the
#'   WHOLE call, including the indices computed before it in canonical
#'   order, when `which` includes one of them (`"all"` does). Pick `size`
#'   with the most expensive requested index in mind, not just the
#'   cheapest; `n_bins` is accepted by `gm_depth_index()`/
#'   `gm_moment_of_inertia_index()`/`gm_span_index()`/
#'   `gm_radial_concentration_index()`/`gm_geodesic_span_index()` -
#'   passing it explicitly overrides each of their own individual
#'   defaults, including `gm_span_index()`'s deliberately smaller one).
#' @return named numeric vector, one entry per requested index, in
#'   canonical order
#' @examples
#' r <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 40, ymin = 0, ymax = 40, crs = "local")
#' terra::values(r) <- 0
#' r[10:30, 10:30] <- 1
#' gm_shape_indices(r, size = 1000, seed = 1)
#'
#' # a subset
#' gm_shape_indices(r, which = c("hull_ratio", "polsby_popper", "reock"))
#' @export
gm_shape_indices <- function(rast, which = "all", ...) {
    which <- .resolve_which(which)
    .check_single_layer(rast, "gm_shape_indices")
    .check_planar_crs(rast, "gm_shape_indices")
    .check_negative_values(rast, "gm_shape_indices")
    dots <- list(...)
    # weighted defaults to TRUE, matching every weighted-capable index's
    # own default - warn ONCE here, up front, same treatment as the
    # planar-CRS check just above, rather than once per weighted-capable
    # index called below
    weighted <- if (is.null(dots$weighted)) TRUE else dots$weighted
    if (weighted && terra::is.factor(rast)) .warn_categorical_weighted(rast)

    out <- c()
    # every individual gm_*_index() call re-checks the planar CRS, the
    # negative-value condition, and (for the seven weighted-capable ones)
    # the categorical-raster condition on its own - already told the
    # caller once, above; muffle the redundant repeats of all three
    # (missing-CRS warnings, the negative-value warning, and the
    # categorical-weighted warning only - a geographic CRS already
    # stopped everything at the .check_planar_crs() call above, and
    # .check_single_layer() above needs no muffling of its own: it's a
    # hard stop, so it either already ended the whole call or never fires
    # again below)
    .muffle_crs_warnings(.muffle_categorical_warnings(.muffle_negative_value_warnings({
        if ("depth" %in% which) {
            out["depth"] <- do.call(gm_depth_index, c(list(rast = rast), .dots_for(gm_depth_index, dots)))$index
        }
        if ("moment_of_inertia" %in% which) {
            out["moment_of_inertia"] <- do.call(gm_moment_of_inertia_index, c(list(rast = rast), .dots_for(gm_moment_of_inertia_index, dots)))$index
        }
        if ("moment_isotropy" %in% which) {
            out["moment_isotropy"] <- do.call(gm_moment_isotropy_index, c(list(rast = rast), .dots_for(gm_moment_isotropy_index, dots)))$index
        }
        if ("directional_balance" %in% which) {
            out["directional_balance"] <- do.call(gm_directional_balance_index, c(list(rast = rast), .dots_for(gm_directional_balance_index, dots)))$index
        }
        if ("convexity" %in% which) {
            out["convexity"] <- do.call(gm_convexity_index, c(list(rast = rast), .dots_for(gm_convexity_index, dots)))$index
        }
        if ("span" %in% which) {
            out["span"] <- do.call(gm_span_index, c(list(rast = rast), .dots_for(gm_span_index, dots)))$index
        }
        if ("radial_concentration" %in% which) {
            out["radial_concentration"] <- do.call(gm_radial_concentration_index, c(list(rast = rast), .dots_for(gm_radial_concentration_index, dots)))$index
        }
        if ("hull_ratio" %in% which) out["hull_ratio"] <- gm_hull_ratio_index(rast)$index
        if ("polsby_popper" %in% which) out["polsby_popper"] <- gm_polsby_popper_index(rast)$index
        if ("width_length_ratio" %in% which) out["width_length_ratio"] <- gm_width_length_ratio_index(rast)$index
        if ("reock" %in% which) out["reock"] <- gm_reock_index(rast)$index
        if ("detour" %in% which) out["detour"] <- gm_detour_index(rast)$index
        if ("exchange" %in% which) out["exchange"] <- gm_exchange_index(rast)$index
        if ("geodesic_span" %in% which) {
            out["geodesic_span"] <- do.call(gm_geodesic_span_index, c(list(rast = rast), .dots_for(gm_geodesic_span_index, dots)))$index
        }
        if ("geodesic_chord" %in% which) {
            out["geodesic_chord"] <- do.call(gm_geodesic_chord_index, c(list(rast = rast), .dots_for(gm_geodesic_chord_index, dots)))$index
        }
        if ("geodesic_core" %in% which) {
            out["geodesic_core"] <- do.call(gm_geodesic_core_index, c(list(rast = rast), .dots_for(gm_geodesic_core_index, dots)))$index
        }
    })))

    out[which]
}
