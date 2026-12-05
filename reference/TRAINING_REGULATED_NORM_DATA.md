# Normalized data for training-regulated features

Combined normalized sample-level data for all training-regulated
features at 5% FDR (see
[TRAINING_REGULATED_FEATURES](https://motrpac.github.io/MotrpacRatTraining6moData/reference/TRAINING_REGULATED_FEATURES.md)).
Specifically used to speed up plotting of training-regulated features in
[`MotrpacRatTraining6mo::plot_feature_trajectories()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/plot_feature_trajectories.html).

## Usage

``` r
TRAINING_REGULATED_NORM_DATA

TRAINING_REGULATED_NORM_DATA_NO_OUTLIERS
```

## Format

A data frame with features in rows and participant IDs (PIDs) in columns
(in addition to feature metadata columns)

An object of class `data.frame` with 35872 rows and 76 columns.

## Details

Sample-level data were compiled using
[`MotrpacRatTraining6mo::load_sample_data()`](https://motrpac.github.io/MotrpacRatTraining6mo/reference/load_sample_data.html)
with `normalized=TRUE, training_regulated_only=TRUE`.
TRAINING_REGULATED_NORM_DATA_NO_OUTLIERS excludes outliers defined in
[OUTLIERS](https://motrpac.github.io/MotrpacRatTraining6moData/reference/OUTLIERS.md)
while TRAINING_REGULATED_NORM_DATA does not.
