# Primary event censored CDF at pooled points

Evaluates
[`pcens_cdf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf.md)
once at the unique finite points of each set of rows sharing a `pwindow`
and the values of any distribution parameters given per row, as the CDF
depends on no other setting.

## Usage

``` r
.pcens_cdf_pooled(
  object,
  points,
  pwindow,
  use_numeric = FALSE,
  survival = FALSE
)
```

## Arguments

- object:

  A `pcens` object.

- points:

  List of numeric vectors of points, recycled with `pwindow`.

- pwindow:

  Primary event window.

- use_numeric:

  Logical, if TRUE forces use of numeric integration even for
  distributions with analytical solutions. This is primarily useful for
  testing purposes or for settings where the analytical solution breaks
  down.

- survival:

  Whether to also return the survival function. It keeps its relative
  precision in the upper tail where the method has such a form, and is
  one minus the CDF otherwise.

## Value

A list like `points` of CDF values, which are 0 at `-Inf` and 1 at
`Inf`. With `survival = TRUE` a list like it of survival function values
is in its `"ccdf"` attribute.
