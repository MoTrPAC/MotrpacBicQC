# Check olink metadata proteins file

check whether metadata-proteins.txt file is following guidelines

## Usage

``` r
check_metadata_proteins(
  df,
  return_n_issues = FALSE,
  validate_uniprot = FALSE,
  verbose = TRUE
)
```

## Arguments

- df:

  (data.frame) metadata_proteins df

- return_n_issues:

  (logical) if `TRUE` returns the number of issues.

- validate_uniprot:

  (logical) if `TRUE`, checks that every `uniprot_entry` is the
  accession of an active UniProt entry, using
  [`validate_uniprot_ids_with_uniprot()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_uniprot_ids_with_uniprot.md).
  Needs an internet connection. A full Olink Explore HT panel takes a
  few seconds

- verbose:

  (logical) `TRUE` (default) shows messages

## Value

(int) number of issues identified

## Examples

``` r
{
if (FALSE) { # \dontrun{
check_metadata_proteins(df = metadata_proteins)
} # }
}
```
