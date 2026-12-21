# Starting values from fitdistrplus for other distributions

Starting values from fitdistrplus for other distributions

## Usage

``` r
.mledist_start(delays, distr)
```

## Arguments

- delays:

  Naive delays, such as interval midpoints less the mean primary event
  time.

- distr:

  Name of the distribution, as in
  [`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md).

## Value

A named list of starting values, the estimates of
[`fitdistrplus::mledist()`](https://lbbe-software.github.io/fitdistrplus/reference/mledist.html)
on `delays`.
