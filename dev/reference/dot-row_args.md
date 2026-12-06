# Distribution parameters given per row

A parameter is given per row when its length is the number of rows, `n`,
and above 1. Other lengths are passed to the distribution functions as
they are, as are all parameters of a function with a `vector_param`
attribute, such as
[`pdiscretestep()`](https://primarycensored.epinowcast.org/dev/reference/pdiscretestep.md),
which takes whole vectors.

## Usage

``` r
.row_args(object, n)
```

## Arguments

- object:

  A `pcens` object.

- n:

  Number of rows.

## Value

A list of the delay (`args`) and primary (`primary_args`) parameters of
`object` given per row, each named, with unnamed parameters named by
their position in the form `args[[2]]`.
