# Survival function for an exponentially tilted primary in the upper tail

Where the survival function is below 1e-4 and the window starts past the
lower bound of the delay, this is the integral over the window of the
delay survival function times the primary density. The integrand is
positive, so it keeps its relative precision in the upper tail. It uses
the 32 point Gauss-Legendre rule, on several panels where the integrand
is steep. `primarycensored_exptilt_lccdf()` in Stan uses an 8 point
rule, which needs fewer evaluations for most delays. Elsewhere it is one
minus the CDF.

## Usage

``` r
.exptilt_ccdf(object, q, pwindow, rho, cdf)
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

- cdf:

  CDF values at `q`.

## Value

Vector of survival function values.
