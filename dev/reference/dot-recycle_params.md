# Match observation settings to the evaluation points

fitdistrplus checks the density and CDF on short test vectors, so the
settings are recycled to their length. A setting shared by every row is
reduced to one value, which takes the faster path for a single value in
[`pcens_pmf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_pmf.md)
and
[`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md).

## Usage

``` r
.recycle_params(params, n)
```

## Arguments

- params:

  A data frame of per-observation settings.

- n:

  Number of evaluation points.

## Value

`params` as a list of settings, each of length 1 or `n`.
