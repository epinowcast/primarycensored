# Check the data for fitdistdoublecens() and add a missing `L` column

Check the data for fitdistdoublecens() and add a missing `L` column

## Usage

``` r
.check_fit_data(
  censdata,
  left,
  right,
  pwindow,
  L,
  D,
  truncation_check_multiplier
)
```

## Arguments

- censdata:

  A data frame with columns 'left' and 'right' representing the lower
  and upper bounds of the censored observations. Unlike
  [`fitdistrplus::fitdistcens()`](https://lbbe-software.github.io/fitdistrplus/reference/fitdistcens.html)
  `NA` is not supported for either the upper or lower bounds. Use
  `left == right` for an exactly observed secondary event.

- left:

  Column name for lower bound of observed values (default: "left").

- right:

  Column name for upper bound of observed values (default: "right").

- pwindow:

  Column name for primary window (default: "pwindow"). Use a primary
  window of 0 for an exactly observed primary event.

- L:

  Column name for minimum delay (lower truncation point). For any finite
  L the distribution is left-truncated at L; use `L = -Inf` for no left
  truncation. This is useful for modelling generation intervals where
  day 0 is excluded, particularly when used in renewal models. (default:
  "L"). If the column is not present in censdata, L = -Inf is assumed.

- D:

  Column name for maximum delay (upper truncation point). If finite, the
  distribution is truncated at D. If set to Inf, no upper truncation is
  applied. (default: "D"). Observations whose secondary censoring
  interval straddles `D` (`left < D <= right`) are accepted: the upper
  endpoint is internally clipped to `D` and the likelihood becomes
  `P(X in [left, min(right, D)] | L <= X <= D)`. This is a no-op for the
  standard parametric case where `right <= D`. Observations with
  `left >= D` are rejected because under truncation at `D` no event with
  latent value `>= D` is observable.

- truncation_check_multiplier:

  Numeric multiplier to use for checking if the truncation time D is
  appropriate relative to the maximum delay. Set to NULL to skip the
  check. Default is 2.

## Value

`censdata`, with an `L` column.
