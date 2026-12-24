# Analytical primary event censored CDF for the generalised gamma

Shared implementation for the Stacy parameterisation used by both
generalised gamma
[`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
methods.

## Usage

``` r
.pcens_cdf_gengamma_unif(
  q,
  pwindow,
  shape,
  scale,
  k,
  log_scale = log(scale),
  survival = FALSE
)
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

- log_scale:

  Log of `scale`, for scales that underflow.

- survival:

  Whether to also return the survival function, see
  [`.uniform_window_ccdf()`](https://primarycensored.epinowcast.org/dev/reference/dot-uniform_window_ccdf.md).

## Value

Vector of computed primary event censored CDFs
