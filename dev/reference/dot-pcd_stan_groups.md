# Group the rows of the primarycensored Stan model data

Rows that share `pwindow`, `L` and `D` form a group, and rows of a group
with the same delay interval are combined by summing `n`. Each group has
its sorted unique interval end points, and each interval has the
positions of its ends among them.

## Usage

``` r
.pcd_stan_groups(d, d_upper, n, pwindow, L, D)
```

## Arguments

- d, d_upper, n, pwindow, L, D:

  Delays, delay upper bounds, counts, primary windows and truncation
  points, one per row.

## Value

A list of the grouped likelihood fields of the Stan data, see the data
block of `pcens_model.stan`.
