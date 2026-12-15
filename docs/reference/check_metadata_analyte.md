# Check analyte metadata file

Checks whether the metadata_analyte file follows the required
guidelines.

## Usage

``` r
check_metadata_analyte(
  df,
  return_n_issues = FALSE,
  validate_uniprot = FALSE,
  verbose = TRUE
)
```

## Arguments

- df:

  (data.frame) The metadata_analyte data frame to check.

- return_n_issues:

  (logical) If `TRUE`, returns the number of issues found.

- validate_uniprot:

  (logical) If `TRUE`, checks that every `analyte_id` whose
  `database_id` is `uniprot` is the accession of an active UniProt
  entry, using
  [`validate_uniprot_ids_with_uniprot()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_uniprot_ids_with_uniprot.md).
  Other databases (such as `kegg` or `refmet`) are not checked. Needs an
  internet connection.

- verbose:

  (logical) If `TRUE` (default), displays messages during the checking
  process.

## Value

(int) The number of issues identified if `return_n_issues` is `TRUE`.

## Examples

``` r
if (FALSE) { # \dontrun{
check_metadata_analyte(df = metadata_analyte)
} # }
```
