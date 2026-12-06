# Analytical primary event censored CDF for the generalised gamma

Shared implementation for the Stacy parameterisation used by both
generalised gamma
[`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
methods.

## Usage

``` r
.pcens_cdf_gengamma_unif(q, pwindow, shape, scale, k)
```

## Arguments

- q:

  Vector of quantiles

- pwindow:

  Primary event window. Use `pwindow = 0` for an exactly observed
  primary event, in which case the delay CDF is used directly.

- shape, scale, k:

  Generalised gamma parameters in the Stacy parameterisation of
  [`flexsurv::pgengamma.orig()`](https://chjackson.github.io/flexsurv/reference/GenGamma.orig.html).

## Value

Vector of computed primary event censored CDFs
