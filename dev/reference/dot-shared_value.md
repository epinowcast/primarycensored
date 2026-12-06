# Reduce a setting shared by all rows to a single value

Lets constant columns take the faster path for a single value in
[`pcens_pmf()`](https://primarycensored.epinowcast.org/dev/reference/pcens_pmf.md)
and
[`pprimarycensored()`](https://primarycensored.epinowcast.org/dev/reference/pprimarycensored.md).

## Usage

``` r
.shared_value(setting)
```

## Arguments

- setting:

  A setting, of length 1 or one per row.

## Value

`setting`, or its first value when all values are equal.
