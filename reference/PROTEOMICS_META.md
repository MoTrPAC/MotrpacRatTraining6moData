# Proteomics sample-level metadata

TMT channel and plex information for each proteomics assay

## Usage

``` r
PHOSPHO_META

PROT_META

ACETYL_META

UBIQ_META
```

## Format

A data frame with 5 variables:

- `tmt11_channel`:

  character, TMT channel

- `tmt_plex`:

  character, TMT plex

- `tissue`:

  character, tissue abbreviation, one of
  [TISSUE_ABBREV](https://motrpac.github.io/MotrpacRatTraining6moData/reference/TISSUE_ABBREV.md)

- `viallabel`:

  character, sample identifier

- `assay`:

  character, assay abbreviation, one of
  [ASSAY_ABBREV](https://motrpac.github.io/MotrpacRatTraining6moData/reference/ASSAY_ABBREV.md)

An object of class `data.frame` with 462 rows and 5 columns.

An object of class `data.frame` with 120 rows and 5 columns.

An object of class `data.frame` with 132 rows and 5 columns.

## Details

Sample information specific to each proteomics assay. This includes the
TMT channel assigned to the sample (`tmt11_channel`) and the plex group
in which the sample was assigned (`tmt_plex`).
