# Primary event censored CDF for an exponentially tilted primary

Shared implementation of the
[pcens_cdf_exptilt](https://primarycensored.epinowcast.org/dev/reference/pcens_cdf_exptilt.md)
methods.

## Usage

``` r
.pcens_cdf_exptilt(object, q, pwindow, use_numeric)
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

Vector of CDFs. If `object$survival` is `TRUE` the survival function
from
[`.exptilt_ccdf()`](https://primarycensored.epinowcast.org/dev/reference/dot-exptilt_ccdf.md)
is in its `"ccdf"` attribute.
