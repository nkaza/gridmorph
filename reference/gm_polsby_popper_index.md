# Polsby-Popper compactness score of a terra raster

`raw / ref_index`, in `(0, 1]`, `1` = a circle, where `raw` is the
textbook `4*pi*area/perimeter^2` (perimeter via marching squares) and
`ref_index` is that same formula's own score on an actual rasterized
disk at `rast`'s own cell size and area.

## Usage

``` r
gm_polsby_popper_index(rast)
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

## Value

`list(index, area, perimeter, ref_index, n_valid_cells)`. `ref_index` is
the reference disk's own raw score - `index` itself is
`(4*pi*area/perimeter^2) / ref_index`, not the raw formula directly.

## Details

Comparing `raw` against the textbook constant `1` instead would
systematically understate compactness: a rasterized disk scores well
under `1` on `raw` alone, since marching-squares perimeter overestimates
a raster boundary's true length and squaring it in the denominator
roughly doubles that error. Dividing by `ref_index` cancels the bias,
since both numerator and reference go through the identical
perimeter-measurement pipeline. This reference is phase-averaged (25
sub-cell offsets), not a single realization - marching-squares perimeter
needs that where the other resolution-matched references in this file
don't (see file header). No `analytical_ref` opt-out is provided: the
raw closed-form score is measurably the wrong one for a rasterized shape
at any finite resolution, not a fallback worth exposing. No `weighted`
argument - see this file's own header for why.

## Examples

``` r
r <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 40, ymin = 0, ymax = 40, crs = "local")
terra::values(r) <- 0
r[10:30, 10:30] <- 1
gm_polsby_popper_index(r)$index
#> [1] 0.8989195
```
