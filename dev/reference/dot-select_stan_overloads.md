# Choose which definitions of overloaded Stan functions to keep

Stan allows several definitions of a function with the same name and
different argument types, but cmdstanr cannot expose such functions to
R. This keeps one definition of each overloaded name, the first unless
`overloads` says otherwise.

## Usage

``` r
.select_stan_overloads(defs, overloads = list())
```

## Arguments

- defs:

  A data frame of definitions from
  [`.stan_function_defs()`](https://primarycensored.epinowcast.org/dev/reference/dot-stan_function_defs.md).

- overloads:

  A named list choosing which definitions to keep of functions that have
  several definitions with different argument types (overloads). Each
  element is named after a function and is either the position of the
  definitions to keep, in the order they appear in the Stan files, or a
  string matched against their signatures. Only one definition of each
  overloaded function is kept by default, the first, as cmdstanr cannot
  expose overloaded functions to R. For example,
  `list(primarycensored_lpmf = 2)` or
  `list(primarycensored_lpmf = "array[] int n")` keeps the grouped
  `primarycensored_lpmf()` in place of the per-delay one, and
  `list(primarycensored_lpmf = 1:2)` keeps both. The code does not
  compile if another loaded function calls a definition that is left
  out, so to keep only a later definition load that function with
  `dependencies = TRUE` rather than loading all functions.

## Value

A logical vector, `TRUE` for the definitions to keep.
