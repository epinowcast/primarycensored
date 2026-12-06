# Check settings have length one or the length of the input

Settings are not partially recycled, so each must have length 1 or the
length of the input.

## Usage

``` r
.check_setting_lengths(n, settings, input)
```

## Arguments

- n:

  Length of the input.

- settings:

  Named list of settings to check.

- input:

  Name of the input, used in the error message.

## Value

Invisible NULL if valid, otherwise stops with an error message.
