# Method for Chi-square delay with uniform primary

The chi-square distribution with `df` degrees of freedom is the gamma
distribution with `shape = df / 2` and `scale = 2`, so this uses
[`pcens_cdf.pcens_pgamma_dunif()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_pgamma_dunif.md).
A non-central chi-square (`ncp` not zero) has no such form and uses the
numerical
[`pcens_cdf.default()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.default.md)
method.

## Usage

``` r
# S3 method for class 'pcens_pchisq_dunif'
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

## See also

Low level primary event censored distribution objects and methods
[`new_pcens()`](https://primarycensored.epinowcast.org/dev/reference/new_pcens.md),
[`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md),
[`pcens_cdf.default()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.default.md),
[`pcens_cdf.pcens_pbeta_dunif()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.pcens_pbeta_dunif.md),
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
[`pcens_quantile.default()`](https://primarycensored.epinowcast.org/dev/reference/pcens_quantile.default.md),
[`update.pcens()`](https://primarycensored.epinowcast.org/dev/reference/update.pcens.md)

## Examples

``` r
pcens_obj <- new_pcens(
  pdist = pchisq,
  dprimary = dunif,
  primary_args = list(min = 0, max = 1),
  df = 4
)
pcens_cdf(pcens_obj, q = c(1, 4, 8), pwindow = 1)
#> [1] 0.0326533 0.5207711 0.8876164
```
