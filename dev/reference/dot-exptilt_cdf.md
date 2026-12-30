# Exponentially tilted CDF

Uses the closed forms where they apply and the numerical method
elsewhere.

## Usage

``` r
.exptilt_cdf(object, q, pwindow, rho)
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

- rho:

  The tilt, the `r` of the exponential growth primary.

## Value

Vector of CDFs.
