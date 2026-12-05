# KEGG and Reactome parent pathways

List where names are KEGG or Reactome terms IDs and values are the
parent pathway(s)

## Usage

``` r
PATHWAY_PARENTS
```

## Format

List of length 21697

## Details

Pathway hierarchies for KEGG were retrieved with
[`KEGGREST::keggGet()`](https://rdrr.io/pkg/KEGGREST/man/keggGet.html),
e.g. `keggGet(kegg_query)[[1]]$CLASS`. Reactome pathway parents were
extracted from
<https://reactome.org/download/current/ReactomePathwaysRelation.txt>.
