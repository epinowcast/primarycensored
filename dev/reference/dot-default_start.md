# Default starting values for a parametric fit

Moment matching on the naive delays where it has a closed form (gamma,
lognormal, exponential, normal and logistic), and the Weibull shape from
the coefficient of variation, `cv^-1.086`. Other distributions use the
estimates of
[`fitdistrplus::mledist()`](https://lbbe-software.github.io/fitdistrplus/reference/mledist.html)
on the naive delays, which uses the default starting values of
fitdistrplus.

## Usage

``` r
.default_start(delays, distr, fix_names = NULL)
```

## Arguments

- delays:

  Naive delays, such as interval midpoints less the mean primary event
  time.

- distr:

  Name of the distribution, as in
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md).

- fix_names:

  Names of parameters held fixed, which are left out.

## Value

A named list of starting values.
