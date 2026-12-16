# extract ASSAY from input folder path

extract ASSAY from input folder path. The assay folder (right after the
tissue folder) must be exactly one of the assay codes: for example,
`STER_typo` is not recognized as `STER`.

## Usage

``` r
validate_assay(input_results_folder)
```

## Arguments

- input_results_folder:

  (char) input_results_folder path

## Value

(vector) ASSAY code
