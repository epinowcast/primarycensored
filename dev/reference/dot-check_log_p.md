# Check that the delay CDF is not on the log scale

The delay CDF is integrated over the primary event window, so log values
would give a wrong result.

## Usage

``` r
.check_log_p(args)
```

## Arguments

- args:

  Named list of delay distribution parameters.

## Value

`NULL` invisibly. Called for its error.
