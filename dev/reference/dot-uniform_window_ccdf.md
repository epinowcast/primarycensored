# Uniform primary survival function in the upper tail

Where the survival function is below 1e-4 and the window starts above
the delay mean, the survival function is \\(H(d) - H(d - w)) / w\\,
which keeps its relative precision in the upper tail. Elsewhere it is
one minus the CDF.

## Usage

``` r
.uniform_window_ccdf(d, w, upper_fn, params, share, lower, cdf)
```

## Arguments

- d:

  Delays.

- w:

  Primary event windows, one per delay.

- upper_fn:

  Function of delays greater than or equal to `lower` and `params`
  returning \\H(t) = t S(t) - E \tilde S(t)\\, where \\S\\ and \\\tilde
  S\\ are the upper tails of \\F\\ and \\\tilde F\\.

- params:

  Named list of delay parameters, including the delay mean \\E\\ as
  `mean`.

- share:

  Whether terms may be shared between window ends, as in
  [`.uniform_endpoint_diff()`](https://primarycensored.epinowcast.org/dev/reference/dot-uniform_endpoint_diff.md).
  Only valid for a scalar window and scalar `params`.

- lower:

  Lower end of the delay support, \\L\\: 0, or `-Inf` for a delay on the
  reals.

- cdf:

  CDF values at `d`, one per delay.

## Value

Numeric vector of survival function values, one per delay.
