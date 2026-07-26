# Geodesic chord index for a terra raster

Mean GEODESIC distance between two random points on the boundary,
relative to an equal-area circle (Raster analogue of Angel et al.'s
Traversal Index). Sampled uniformly without replacement.

## Usage

``` r
gm_geodesic_chord_index(rast, size = 40, seed = NULL)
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

- size:

  number of boundary points to sample as sources.

- seed:

  optional RNG seed.

## Value

list(index, D, D_ref, area, n_valid_cells, n_boundary_cells)
