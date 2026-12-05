# `repfdr` inputs

Feature by state data frames that define the input for
[`repfdr::repfdr()`](https://rdrr.io/pkg/repfdr/man/repfdr.html)

## Usage

``` r
REPFDR_INPUTS
```

## Format

List of data frames:

- `zs_info`:

  feature-level metadata for training-regulated features included in
  graphical analysis

- `zs_smoothed`:

  feature by state data frame where values are smoothed timewise
  z-scores

- `nominal_ps`:

  feature by state data frame where values are timewise nominal p-values

- `effects`:

  feature by state data frame where values are timewise effects or log
  fold-changes
