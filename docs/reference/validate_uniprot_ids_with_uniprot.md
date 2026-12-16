# Validate UniProt IDs

Checks that every ID in a vector is the accession of an active UniProtKB
entry.

## Usage

``` r
validate_uniprot_ids_with_uniprot(ids)
```

## Arguments

- ids:

  A character vector of potential UniProt IDs.

## Value

`TRUE` if every ID is the accession of an active UniProt entry; `FALSE`
if any ID has an invalid format, is not found in UniProt, is inactive,
or could not be checked. A message lists the IDs in each group.

## Details

The IDs are cleaned first: `NA`, empty and whitespace-only values are
dropped, values that join several accessions with `_` (for example
`P69905_P68871`) are split, and white space around each ID is removed.
Each unique ID then goes through three steps:

1.  **Format check (offline).** An ID that does not follow the official
    UniProt accession format is reported as invalid and is never sent to
    UniProt.

2.  **Batch query.** The well-formed IDs are sent to the UniProt REST
    API, up to 1,000 per request. UniProt returns only the active
    entries.

3.  **Classify the rest.** Each ID that the batch query did not return
    is looked up on its own and reported as either not found in UniProt,
    or inactive (deleted, merged or demerged, with the accessions that
    replace it). Both count as failures.

If UniProt rate-limits a request (HTTP 429), has a server error (HTTP
5xx) or cannot be reached, the request is retried once (for a 429, after
the number of seconds UniProt asks for). If it still fails, no more
requests are sent and the IDs left unchecked are reported as "could not
check", not as invalid.

## Note

This function needs an internet connection to reach the UniProt REST API
(<https://rest.uniprot.org>). It sends one request per 1,000 IDs, plus
one request for each ID that is not an active entry.

## Examples

``` r
# \donttest{
# Active entries (insulin and hemoglobin subunit alpha): returns TRUE
ids1 <- c("P01308", "P69905", NA, "", " ")
if(validate_uniprot_ids_with_uniprot(ids1)) print("Valid UNIPROT IDs")
#>    UniProt did not answer (no connection). Retrying in 5 seconds
#> [1] "Valid UNIPROT IDs"
# "iamwrong" does not have the UniProt accession format: returns FALSE
ids2 <- c("P01308", "P69905", NA, "", " ", "iamwrong")
if(!validate_uniprot_ids_with_uniprot(ids2)) print("Invalid UNIPROT IDs")
#>  - (-) UNIPROT ENTRIES with an invalid accession format (n = 1): FAIL
#>       - iamwrong
#> [1] "Invalid UNIPROT IDs"
# }
```
