# Validate truncation bounds L and D

Internal function to validate that L (lower truncation) and D (upper
truncation) parameters are valid. L must be less than D. L may be
negative or `-Inf` for delay distributions with support below zero.

## Usage

``` r
.check_truncation_bounds(L, D, vector = FALSE)
```

## Arguments

- L:

  Lower truncation bound (may be negative or `-Inf`)

- D:

  Upper truncation bound

- vector:

  Logical; if `TRUE`, `L` and `D` may be vectors, and the first row with
  `L >= D` is reported.

## Value

Invisible NULL if valid, otherwise stops with an error message.
