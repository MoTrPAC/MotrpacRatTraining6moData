# Combined immunoassay data used for visualization

Normalized, imputed, and filtered multiplexed immunoassay data used for
visualization. Data are equivalent to the data provided in
[IMMUNO_NORM_DATA_NESTED](https://motrpac.github.io/MotrpacRatTraining6moData/reference/IMMUNO_NORM_DATA_NESTED.md).
[IMMUNO_NORM_DATA_NESTED](https://motrpac.github.io/MotrpacRatTraining6moData/reference/IMMUNO_NORM_DATA_NESTED.md)
is compatible with the differential analysis functions while this format
is compatible with visualization functions.

## Usage

``` r
IMMUNO_NORM_DATA_FLAT
```

## Format

A data frame with analytes in rows and participant IDs (PIDs) in columns

## Source

`mawg-data/pass1b-06/immunoassay/data/release/pass1b-06*_mfi-log2-filt-imputed-na-outliers.txt`
