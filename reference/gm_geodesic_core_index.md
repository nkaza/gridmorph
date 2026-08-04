# Geodesic core index for a terra raster

Compares the distribution of weighted geodesic depths in the observed
raster against an optimally concentrated equal-area reference via the
first Wasserstein distance. Unlike span/chord, disconnected components
are allowed and penalized naturally via depth fragmentation.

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

  logical, default `TRUE`. Unlike every other index in this package,
  `rast`'s own cell values (a per-cell DENSITY, same convention as
  [`gm_depth_index()`](https://nkaza.github.io/gridmorph/reference/gm_depth_index.md)'s
  own `weighted` doc) aren't just a ring-sorting/mean-weighting factor
  here - they also set the geodesic COST FIELD travelled through
  (`cost = 1/density`, so denser cells are cheaper to cross), making the
  observed depth field itself, not just its reference, sensitive to
  `rast`'s values. See this function's own details above for why that
  breaks the rearrangement-inequality optimality proof the other
  weighted indices rely on.

- n_bins:

  integer; number of bins used for weighted reference construction.

## Value

list(index, W1, Wmax, area, n_valid_cells)

## Details

**The "optimal" reference is empirically strong, not
rearrangement-inequality-proven.** The reference places the observed
density histogram into concentric rings (densest at the centre), the
same construction
[`gm_moment_of_inertia_index()`](https://nkaza.github.io/gridmorph/reference/gm_moment_of_inertia_index.md)/[`gm_depth_index()`](https://nkaza.github.io/gridmorph/reference/gm_depth_index.md)
use for their own weighted references - but those two are backed by the
Hardy-Littlewood rearrangement inequality specifically because they
weight a FIXED, arrangement-independent kernel (distance to a fixed
centroid/boundary). Here the kernel isn't fixed: weighted geodesic depth
is computed under a cost field of `1/density`, so density's own
arrangement changes what "depth" even means at every point, not just
which points count more - rearrangement inequality doesn't cover that
self-referential case, and no closed-form proof of optimality is
claimed. On a disk, concentric-rings-densest-at-centre beats both its
own exact inversion (densest at the rim) and random full permutations of
the same density histogram on mean geodesic depth - a real, if not
exhaustive, margin (radially-symmetric and fully-random alternatives
were compared; off-centre or other structured arrangements weren't ruled
out). Treat `Wmax`/`index` as a well-motivated, well-tested comparison,
not a provably tight bound the way
[`gm_moment_of_inertia_index()`](https://nkaza.github.io/gridmorph/reference/gm_moment_of_inertia_index.md)'s
`(0, 1]` is.
