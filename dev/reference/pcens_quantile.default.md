# Default method for computing primary event censored quantiles

This method inverts the primary event censored CDF by root-finding via
[`stats::uniroot()`](https://rdrr.io/r/stats/uniroot.html) with
`extendInt = "upX"`. The censored CDF is monotone in `q`, so
[`stats::uniroot()`](https://rdrr.io/r/stats/uniroot.html) extends its
starting bracket outward as needed and handles infinite `L` or `D`
without special casing.

## Usage

``` r
# Default S3 method
pcens_quantile(
  object,
  p,
  pwindow,
  L = -Inf,
  D = Inf,
  use_numeric = FALSE,
  init = 5,
  tol = 1e-08,
  max_iter = 10000,
  ...
)
```

## Arguments

- object:

  A `primarycensored` object as created by
  [`new_pcens()`](https://primarycensored.epinowcast.org/dev/reference/new_pcens.md).

- p:

  A vector of probabilities at which to compute the quantiles.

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

  Logical; if TRUE forces the use of numeric inversion even if an
  analytical solution is available (not yet implemented).

- init:

  Half-width of the initial search interval used when one or both
  truncation bounds are infinite. The starting interval is taken as
  `[-init, init]` (or `[L, L + 2 * init]` / `[D - 2 * init, D]` when
  only one bound is finite) and then extended outward by
  [`stats::uniroot()`](https://rdrr.io/r/stats/uniroot.html) as needed.
  Defaults to 5, which brackets the bulk of most commonly used delay
  distributions.

- tol:

  Numeric tolerance passed to
  [`stats::uniroot()`](https://rdrr.io/r/stats/uniroot.html).

- max_iter:

  Maximum number of
  [`stats::uniroot()`](https://rdrr.io/r/stats/uniroot.html) iterations.

- ...:

  Additional arguments passed to underlying functions.

## Value

A numeric vector containing the computed primary event censored
quantiles.

## See also

Low level primary event censored distribution objects and methods
[`new_pcens()`](https://primarycensored.epinowcast.org/dev/reference/new_pcens.md),
[`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md),
[`pcens_cdf.default()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.default.md),
[`pcens_cdf.pcens_pbeta_dunif()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_pbeta_dunif.md),
[`pcens_cdf.pcens_pchisq_dunif()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_pchisq_dunif.md),
[`pcens_cdf.pcens_pdiscretehazard()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_pdiscretehazard.md),
[`pcens_cdf.pcens_pdiscretestep()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_pdiscretestep.md),
[`pcens_cdf.pcens_pexp_dunif()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_pexp_dunif.md),
[`pcens_cdf.pcens_pgamma_dunif()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_pgamma_dunif.md),
[`pcens_cdf.pcens_pgengamma.orig_dunif()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_pgengamma.orig_dunif.md),
[`pcens_cdf.pcens_pgengamma_dunif()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_pgengamma_dunif.md),
[`pcens_cdf.pcens_pinvchisq_dunif()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_pinvchisq_dunif.md),
[`pcens_cdf.pcens_pinvgamma_dunif()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_pinvgamma_dunif.md),
[`pcens_cdf.pcens_plnorm_dunif()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_plnorm_dunif.md),
[`pcens_cdf.pcens_pnorm_dunif()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_pnorm_dunif.md),
[`pcens_cdf.pcens_ppareto_dunif()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_ppareto_dunif.md),
[`pcens_cdf.pcens_pweibull_dunif()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_pweibull_dunif.md),
[`pcens_cdf_exptilt`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf_exptilt.md),
[`pcens_cdf_gumbel`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf_gumbel.md),
[`pcens_cdf_tlogis`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf_tlogis.md),
[`pcens_pmf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_pmf.md),
[`pcens_pmf.default()`](https://primarycensored.epinowcast.org/dev/reference/pcens_pmf.default.md),
[`pcens_quantile()`](https://primarycensored.epinowcast.org/dev/reference/pcens_quantile.md),
[`update.pcens()`](https://primarycensored.epinowcast.org/dev/reference/update.pcens.md)

## Examples

``` r
# Create a primarycensored object with gamma delay and uniform primary
pcens_obj <- new_pcens(
  pdist = pgamma,
  dprimary = dunif,
  primary_args = list(min = 0, max = 1),
  shape = 3,
  scale = 2
)

# Compute quantile for a single probability
pcens_quantile(pcens_obj, p = 0.8, pwindow = 1)
#> [1] 9.069147

# Compute quantiles for multiple probabilities
pcens_quantile(pcens_obj, p = c(0.25, 0.5, 0.75), pwindow = 1)
#> [1] 3.951257 5.853359 8.351001

# Compute quantiles for multiple probabilities with truncation
pcens_quantile(pcens_obj, p = c(0.25, 0.5, 0.75), pwindow = 1, D = 10)
#> [1] 3.666380 5.270768 7.092986

# Compute quantiles with left truncation
pcens_quantile(pcens_obj, p = c(0.25, 0.5, 0.75), pwindow = 1, L = 1, D = 10)
#> [1] 3.689124 5.285634 7.102640
```
