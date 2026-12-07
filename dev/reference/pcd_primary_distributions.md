# Supported primary event distributions

A dataset containing information about the supported primary event
distributions in primarycensored. Distributions beyond these are not
supported in the stan code but any user functions can be used in the R
code.

## Usage

``` r
pcd_primary_distributions
```

## Format

A data.frame with 4 rows and 5 columns:

- name:

  Distribution name

- dprimary:

  R density function name

- pprimary:

  R distribution function name

- aliases:

  Alternative names/identifiers

- stan_id:

  Stan distribution ID used in the stan code

## See also

Utility functions for working with distributions
[`add_name_attribute()`](https://primarycensored.epinowcast.org/dev/reference/add_name_attribute.md),
[`pcd_dist_name()`](https://primarycensored.epinowcast.org/dev/reference/pcd_dist_name.md),
[`pcd_distributions`](https://primarycensored.epinowcast.org/dev/reference/pcd_distributions.md)
