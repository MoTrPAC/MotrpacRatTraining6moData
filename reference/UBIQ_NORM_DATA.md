# Normalized protein ubiquitynation data

Median-MAD normalized protein ubiquitynation (UBIQ) data used for
visualization and differential analysis

## Usage

``` r
UBIQ_HEART_NORM_DATA

UBIQ_LIVER_NORM_DATA
```

## Format

A data frame with phosphosites in rows (`feature_ID`) and samples in
columns (`viallabel`)

An object of class `data.frame` with 9344 rows and 64 columns.

## Source

`pass1b-06/analysis/proteomics-untargeted/prot-ph/normalized-data/*med-mad-normalized-protein-corrected-logratio.txt`

## Details

Log2 TMT ratios to the common reference were used as quantitative values
for all proteomics features (proteins, phosphosites, acetylsite, and
ubiquitylsites). Proteomics features not fully quantified in at least
two plexes within a tissue and non-rat contaminants were removed. Log2
TMT ratios were sample-normalized by median-centering and mean absolute
deviation scaling. Plex batch effects were removed using linear models
implemented by the
[`limma::removeBatchEffect()`](https://rdrr.io/pkg/limma/man/removeBatchEffect.html).
The ubiquitynation datasets were corrected for changes in protein
abundances by fitting a global linear model between the ubiquitylsite
and the cognate protein and extracting the residuals.
