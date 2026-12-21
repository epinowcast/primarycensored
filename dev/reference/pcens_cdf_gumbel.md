# Methods for delays with a truncated Gumbel primary

Analytical primary event censored CDFs for normal, exponential and gamma
delay distributions with a truncated Gumbel primary event window, the
[`dtgumbel()`](https://primarycensored.epinowcast.org/dev/reference/tgumbel.md)
primary distribution. They honour `use_numeric`, and use a numerical
method where the series below is not accurate.

## Usage

``` r
# S3 method for class 'pcens_pnorm_dtgumbel'
pcens_cdf(object, q, pwindow, use_numeric = FALSE)

# S3 method for class 'pcens_pexp_dtgumbel'
pcens_cdf(object, q, pwindow, use_numeric = FALSE)

# S3 method for class 'pcens_pgamma_dtgumbel'
pcens_cdf(object, q, pwindow, use_numeric = FALSE)
```

## Arguments

- object:

  A `primarycensored` object as created by
  [`new_pcens()`](https://primarycensored.epinowcast.org/dev/reference/new_pcens.md).

- q:

  Vector of quantiles

- pwindow:

  Primary event window. Use `pwindow = 0` for an exactly observed
  primary event, in which case the delay CDF is used directly.

- use_numeric:

  Logical, if TRUE forces use of numeric integration even for
  distributions with analytical solutions. This is primarily useful for
  testing purposes or for settings where the analytical solution breaks
  down.

## Value

Vector of computed primary event censored CDFs

## Details

The CDF is a series of the transforms of
[pcens_cdf_exptilt](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf_exptilt.md)
at the tilts \\n / \beta\\, derived in
[`vignette("analytic-solutions")`](https://primarycensored.epinowcast.org/dev/articles/analytic-solutions.md).
The relative error of the series is estimated for each `q`, and the
numerical method is used for that `q` where the estimate is above 1e-8.
It is also used for every `q` where \\\mu / \beta\\ is above `log(15)`
or the window is narrow relative to \\\beta\\, and for exponential and
gamma delays whose rate is not above the largest tilt.

Other delays use the numerical method of
[`pcens_cdf.default()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.default.md),
which integrates this primary in a variable in which the integrand is
smooth, so it also resolves a window density that is a narrow spike. For
lognormal, Weibull and generalised gamma delays the series is slower
than the numerical method, so it is not used.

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
[`pcens_cdf_tlogis`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf_tlogis.md),
[`pcens_pmf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_pmf.md),
[`pcens_pmf.default()`](https://primarycensored.epinowcast.org/dev/reference/pcens_pmf.default.md),
[`pcens_quantile()`](https://primarycensored.epinowcast.org/dev/reference/pcens_quantile.md),
[`pcens_quantile.default()`](https://primarycensored.epinowcast.org/dev/reference/pcens_quantile.default.md),
[`update.pcens()`](https://primarycensored.epinowcast.org/dev/reference/update.pcens.md)

## Examples

``` r
pnorm_obj <- new_pcens(
  pdist = pnorm, dprimary = dtgumbel,
  primary_args = list(mu = 0.5, beta = 0.5), mean = 3, sd = 2
)
pcens_cdf(pnorm_obj, q = c(-1, 3, 8), pwindow = 2)
#> [1] 0.01008243 0.35544404 0.98021388

# Gamma delay with a rate above the largest tilt of the series
pgamma_obj <- new_pcens(
  pdist = pgamma, dprimary = dtgumbel,
  primary_args = list(mu = 0, beta = 3), shape = 20, rate = 8
)
pcens_cdf(pgamma_obj, q = c(1, 2.5, 4), pwindow = 1)
#> [1] 1.832016e-05 2.212803e-01 9.373849e-01
```
