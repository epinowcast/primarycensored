# Primary event censored CDF normalised over the truncation limits

Computes (F(q) - F(L)) / (F(D) - F(L)), pooling the CDF points with
[`.pcens_cdf_pooled()`](https://primarycensored.epinowcast.org/dev/reference/dot-pcens_cdf_pooled.md)
when settings vary or a long `q` repeats, and clamps values outside \[L,
D\] to 0 or 1.

## Usage

``` r
.normalise_cdf(object, q, pwindow, L, D, use_numeric = FALSE)
```

## Arguments

- object:

  A `pcens` object as created by
  [`new_pcens()`](https://primarycensored.epinowcast.org/dev/reference/new_pcens.md).

- q:

  Vector of quantiles

- pwindow:

  Primary event window. Use `pwindow = 0` for an exactly observed
  primary event, in which case the delay CDF is used directly.

- L:

  Minimum delay (lower truncation point). Defaults to `-Inf`, meaning no
  left truncation. For any finite value of L the distribution is
  left-truncated at L.

- D:

  Upper truncation point, on the delay from the start of the primary
  event window to the exact secondary event time. Only delays below D
  can be observed. This is before secondary censoring, so a recorded
  delay is at most `D - swindow` when D is a multiple of `swindow`. With
  daily data and `D = 10` the largest is 9. Defaults to Inf, meaning no
  upper truncation.

- use_numeric:

  Logical, if TRUE forces use of numeric integration even for
  distributions with analytical solutions. This is primarily useful for
  testing purposes or for settings where the analytical solution breaks
  down.

## Value

Normalised CDF values as a numeric vector
