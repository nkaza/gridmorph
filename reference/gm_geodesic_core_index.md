# Geodesic core index for a terra raster

How deep inside the shape its mass sits, measured along paths that stay
inside the shape, relative to an equal-area disk with the same density
values arranged in concentric rings, densest at the centre.

## Usage

``` r
gm_geodesic_core_index(rast, weighted = TRUE, n_bins = 100)
```

## Arguments

- rast:

  a terra SpatRaster, single-layer only (a multi-layer input errors
  immediately). The shape is derived directly from `rast`: a cell is
  part of the shape iff its own value is strictly greater than `0` -
  `NA`, `0`, and any negative value are all holes alike, no separate
  mask argument. A negative value fires a warning (not an error, and
  it's excluded exactly like `0`/`NA` either way) since it's a common
  symptom of an unconverted "NA sentinel" (e.g. `-999` for missing data)
  rather than genuinely intended as excluded shape.

- weighted:

  logical, default `TRUE`. When `TRUE`, `rast`'s cell values are a
  per-cell density (same convention as
  [`gm_depth_index()`](https://nkaza.github.io/gridmorph/reference/gm_depth_index.md))
  and set both the friction surface (`cost = density / mean density`)
  and the population weight of each cell's depth. When `FALSE`, every
  valid cell has equal weight and the depth is plain geodesic distance.

- n_bins:

  integer; number of bins used for weighted reference construction.

## Value

list(index, mean_depth, ref_depth, W1, area, n_valid_cells).
`mean_depth` and `ref_depth` are in units of cell size (unweighted) or
cell size times relative density (weighted).

## Details

**Unweighted.** A cell's depth is its geodesic (8-connected step)
distance to the shape's boundary. In the continuum this equals the
straight-line distance to the boundary, so the unweighted index is close
to
[`gm_depth_index()`](https://nkaza.github.io/gridmorph/reference/gm_depth_index.md)
with `weighted = FALSE`; it differs mainly through the grid metric.

**Weighted.** Each cell is a friction surface with cost equal to its
density divided by the shape's mean density, and a cell's depth is the
least-cost path to the boundary. Depth is then the population (per unit
width) that a resident must cross to leave the shape. Depths are
averaged over population, not over cells. Since cost goes to 0 as
density goes to 0, nearly empty cells (for example resampling residue of
1e-4 people) act as cheap gaps rather than walls: a few of them change
the index little, while a connected corridor of them (a river or park
reaching the centre) lowers it, as it should.

**Index.** `index = mean_depth / ref_depth`, the population-weighted
mean depth of the shape over that of the reference. It is `>= 0` by
construction and close to 1 for a centre-dense disk. The upper bound of
1 is empirical, not proven: because the cost depends on the density
arrangement itself, the rearrangement argument behind
[`gm_depth_index()`](https://nkaza.github.io/gridmorph/reference/gm_depth_index.md)'s
bound does not apply. In tests (disks with centre-dense, rim-dense and
shuffled densities, rectangles, and 12 cities) the shape's
population-weighted depth quantiles never exceeded the reference's
beyond grid error, so a centre-dense disk can score slightly above 1
(about 1.003).

`W1` is the first Wasserstein distance between the two
population-weighted depth distributions, evaluated at midpoint
quantiles, as a diagnostic. When the shape's depth quantiles never
exceed the reference's, `1 - W1 / ref_depth` equals `index`. Unlike
span/chord, disconnected components are allowed: each part's depth is
measured to its own boundary.

The index does not depend on cell size or on the scale of `rast`'s
values on resampled synthetic shapes. On real, fragmented grids coarser
cells fill small gaps and raise the index somewhat, as they do for
[`gm_depth_index()`](https://nkaza.github.io/gridmorph/reference/gm_depth_index.md).
