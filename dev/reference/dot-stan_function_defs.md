# Locate the Stan function definitions in Stan code

Locate the Stan function definitions in Stan code

## Usage

``` r
.stan_function_defs(content)
```

## Arguments

- content:

  Character vector containing Stan code

## Value

A data frame with one row per definition, in order, giving the function
`name`, the `start` and `end` lines of the definition and its
`signature` (the header up to the opening brace).
