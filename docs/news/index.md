# Changelog

## MotrpacBicQC 2.1.0 (2026-12-14)

### New Features

- **New targeted metabolomics assay `STER`** (Targeted Steroids,
  `metab-t-ster`) for the University of Michigan (`umichigan`). It is
  submitted in its own `STER/` assay folder with NAMED files only, like
  the other targeted assays

### Bug Fixes

- **Targeted vs untargeted is now decided by the assay, not by the
  site**:
  [`validate_metabolomics()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_metabolomics.md),
  [`load_metabolomics_batch()`](https://motrpac.github.io/MotrpacBicQC/reference/load_metabolomics_batch.md)
  and
  [`write_metabolomics_releases()`](https://motrpac.github.io/MotrpacBicQC/reference/write_metabolomics_releases.md)
  treated every `umichigan`, `broad_met` and `gtech` submission as
  untargeted. A targeted assay from one of these sites (such as `STER`)
  was asked for UNNAMED files and written to the
  `metabolomics-untargeted` release folder. They now use the assay’s
  `omics_code` in `assay_codes`. Nothing changes for the existing assays
- **[`validate_assay()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_assay.md)
  accepted folder names that only start with an assay code** (for
  example, `RPNEG_typo` was read as `RPNEG`). The assay folder must now
  match a code exactly. All 1,251 recognized submission folders in the
  BIC copies give the same result as before
- **[`validate_yyyymmdd_dates()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_yyyymmdd_dates.md)
  rejected every year after 2026**, so QC would have failed on any 2027
  date. The upper limit is now the current year (taken from the
  computer’s date), so it no longer needs a yearly update
- **Dates written without dashes crashed the QC run**: an
  `extraction_date` or `acquisition_date` column such as `20260101` is
  read as numbers, and
  [`validate_yyyymmdd_dates()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_yyyymmdd_dates.md)
  stopped with “non-character argument”. These dates are now reported as
  invalid (expected format `YYYY-MM-DD`), in both metabolomics and
  clinical chemistry QC. Other badly formatted dates (such as
  `2026-Jan-01`) are still reported, but no longer also print R warnings
  (“NAs introduced by coercion”), and a column of R `Date` values no
  longer stops the check
- **QC failed unless the package was attached with
  [`library()`](https://rdrr.io/r/base/library.html)**: package
  functions used the bundled tables `assay_codes`,
  `bic_animal_tissue_code` and `valid_sample_types` by their bare names.
  Calling, for example,
  [`MotrpacBicQC::validate_metabolomics()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_metabolomics.md)
  without
  [`library(MotrpacBicQC)`](https://motrpac.github.io/MotrpacBicQC)
  stopped with “object ‘bic_animal_tissue_code’ not found”, and an
  object with the same name in the user’s workspace was used in place of
  the package table. This affected every `validate_*()` and
  `write_*_releases()` function. They now use `MotrpacBicQC::`, and a
  new test checks every package function for bare dataset names
  (`R CMD check` does not report them)
- **[`validate_uniprot_ids_with_uniprot()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_uniprot_ids_with_uniprot.md)
  rewritten** (used by
  [`check_metadata_proteins()`](https://motrpac.github.io/MotrpacBicQC/reference/check_metadata_proteins.md)
  and
  [`validate_olink()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_olink.md)
  with `validate_uniprot = TRUE`):
  - **False failures caused by UniProt’s rate limit**: the function sent
    one request per accession, and UniProt now answers “Too Many
    Requests” (HTTP 429) after about 100 requests. Every accession after
    that was reported as `NOT VALID`, so a full Olink Explore HT
    submission got thousands of false failures. The accessions are now
    sent to the UniProt REST API in batches of 1,000 (a few seconds for
    an Explore HT panel)
  - **Inactive entries passed as valid**: deleted, merged and demerged
    UniProt entries answered with HTTP 200, so they were counted as
    valid. They are now listed as inactive, with the accessions that
    replace them, and count as a QC issue
  - Accessions are checked against the official UniProt accession format
    first. Malformed ones (for example `NT-proBNP`) are reported without
    contacting UniProt
  - If UniProt cannot be reached (rate limit, server error or no
    connection), the request is retried once. If it still fails, the
    accessions are reported as “not checked” instead of “not valid”
  - The examples used a deleted entry and checked the wrong vector.
    Fixed and wrapped in `\donttest{}`
- **[`check_metadata_proteins()`](https://motrpac.github.io/MotrpacBicQC/reference/check_metadata_proteins.md)
  UniProt messages updated**: it no longer warns that the check “might
  take several minutes”, and the failure summary no longer says every
  failing ID was “not found in Uniprot” (the IDs can also have a bad
  format, be inactive, or be unchecked; the lines above the summary say
  which). With `verbose = FALSE`, the UniProt details are no longer
  printed. The help page for `validate_uniprot` is updated to match
- **Clinical chemistry: `validate_uniprot = TRUE` did nothing**: the
  UniProt check in
  [`check_metadata_analyte()`](https://motrpac.github.io/MotrpacBicQC/reference/check_metadata_analyte.md)
  (and so in
  [`validate_lab()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_lab.md))
  was commented out when the `uniprot_entry` column was replaced by
  `analyte_id` and `database_id`. It now checks the `analyte_id` values
  whose `database_id` is `uniprot`. Other databases (`kegg`, `refmet`)
  are not checked. All current Duke clinical chemistry submissions use
  only `kegg` and `refmet`. An older 2022 copy listed KEGG IDs as
  `uniprot` (for example, Insulin as `K04526`), and the check now
  reports them
- [`check_metadata_analyte()`](https://motrpac.github.io/MotrpacBicQC/reference/check_metadata_analyte.md)
  now reports missing values (`NA` or empty cells) in `analyte_id` and
  `database_id`. Before, an empty cell (read as `""`, not `NA`) passed,
  and an empty `uniprot` ID was reported as an active UniProt entry. A
  missing `database_id` column is no longer reported as “`assay_name`
  column missing”
- [`check_metadata_analyte()`](https://motrpac.github.io/MotrpacBicQC/reference/check_metadata_analyte.md):
  a duplicated `analyte_id` now counts as a QC issue. Before, the check
  printed “FAIL” but did not add it to the issue count, so the
  submission could still pass

### Changes

- Documentation is now built with roxygen2 8.1.2: `NAMESPACE` has one
  `importFrom()` per package, and `DESCRIPTION` records the roxygen2
  version in `Config/roxygen2/version` instead of `RoxygenNote`.
  Developers need roxygen2 \>= 8.1.2 (`install.packages("roxygen2")`)
- `LICENSE` is now the two-line stub that `License: MIT + file LICENSE`
  requires (the full MIT text moved to `LICENSE.md`). This removes the
  `R CMD check` NOTE “License stub is invalid DCF”

### Tests

- Offline tests (with mocked requests) for the format check, batches,
  classification and retries, and network tests for an active, an
  inactive and a non-existent accession. The
  [`check_metadata_proteins()`](https://motrpac.github.io/MotrpacBicQC/reference/check_metadata_proteins.md)
  UniProt test now uses real accessions
- The RefMet API test no longer expects `refmet_id`, which the
  Metabolomics Workbench API stopped returning (the package does not use
  it)

## MotrpacBicQC 2.0.0 (2026-09-23)

### Changes

- **`inspectdf` dependency removed**: `inspectdf` was archived from CRAN
  on 2026-04-10, which made the package impossible to install from a
  clean library (any dependency resolution against the CRAN source
  index, e.g. `pak` in GitHub Actions, failed with “Can’t find package
  called inspectdf”)
- **New
  [`plot_na_percentage()`](https://motrpac.github.io/MotrpacBicQC/reference/plot_na_percentage.md)**:
  bar plot with the percentage of `NA` values per column, computed with
  [`naniar::miss_var_summary()`](https://naniar.njtierney.com/reference/miss_var_summary.html)
  (`naniar` was already a dependency). It replaces the
  `inspectdf::inspect_na() %>% show_plot()` chart in the metabolomics,
  olink, and proteomics QC plots, producing the same chart (same values,
  column order, and text labels)

### Bug Fixes

- **Olink QC plots failed with ggplot2 4.0**: the id-count plots of
  [`plot_basic_olink_qc()`](https://motrpac.github.io/MotrpacBicQC/reference/plot_basic_olink_qc.md)
  labelled the bars with `aes(label = n)` instead of `olink_count`, so
  ggplot2 resolved `n` to a function. ggplot2 4.0 rejects that
  (“Aesthetics are not valid data columns”), so the olink QC plots
  failed for any dataset with 200 samples or fewer

### Tests

- Unit tests for
  [`plot_na_percentage()`](https://motrpac.github.io/MotrpacBicQC/reference/plot_na_percentage.md)
  and end-to-end tests of
  [`plot_basic_metabolomics_qc()`](https://motrpac.github.io/MotrpacBicQC/reference/plot_basic_metabolomics_qc.md)
  (bundled data) and
  [`plot_basic_olink_qc()`](https://motrpac.github.io/MotrpacBicQC/reference/plot_basic_olink_qc.md)
  (synthetic data) writing the QC pdfs

## MotrpacBicQC 1.9.0 (2026-09-22)

### New Features

- **New clinical chemistry assay codes**: two entries added to
  `assay_codes` to aggregate all the clinical assays by the kind of
  molecule measured:
  - `metab-t-clinical`: Clinical Chemistry - Metabolites
  - `prot-clinical`: Clinical Chemistry - Proteins
- **New `metabolomics-clinical-chemistry` omics code**, with two
  entries:
  - `metab-t-conv`: Conventional metabolites - Normalized
  - `metab-t-imm-crt`: Immunoassay Cortisol (CRT) - Normalized
- All four new entries are reported by `duke` and have an empty
  `submission_code` (as the `immunoassay` entry already does), since
  they do not correspond to a submission folder

### Changes

- **`assay_name` values no longer contain commas**: the six names with a
  comma (which required quoting the field in `assay_codes.csv`) now use
  `" - "`. For example, `Clinical Chemistry, Immunoassay Insulin (INS)`
  is now `Clinical Chemistry - Immunoassay Insulin (INS)`

## MotrpacBicQC 1.8.0 (2026-08-11)

### New Features

- **Combined human phases**: several human phases can now be reported in
  `metadata_phase.txt` (pipe separated) and the tranche information is
  concatenated for the file names:
  - `HUMAN-MAIN-TR01|HUMAN-MAIN-TR02|HUMAN-MAIN-TR03`:
    `human-main-tr01-tr02-tr03`
  - `HUMAN-PRECOVID|HUMAN-MAIN-TR01|HUMAN-MAIN-TR02`:
    `human-precovid-main-tr01-tr02`
- Phases are emitted in canonical order (`HUMAN-PRECOVID` first,
  tranches in ascending order), so the same set of phases always
  generates the same release file names, no matter the order reported in
  `metadata_phase.txt`.
- **Every `HUMAN-MAIN` release is written to the `human-main` folder**,
  no matter how many tranches are combined, and whether `HUMAN-PRECOVID`
  is combined with them (`human-main-tr01`, `human-main-tr01-tr02-tr03`,
  and `human-precovid-main-tr01-tr02` all go to `human-main`). The full
  phase details is still used for the file names, so the content of the
  release folder identifies the combined phases.
- **New
  [`validate_multiple_phases()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_multiple_phases.md)**:
  validates any pipe separated combination of phases, dispatching to the
  animal (`PASS1A-##|PASS1C-##`) or human rules.
  [`set_phase()`](https://motrpac.github.io/MotrpacBicQC/reference/set_phase.md)
  now calls this function instead of
  [`validate_two_phases()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_two_phases.md).
- **New
  [`get_phase_release_folder()`](https://motrpac.github.io/MotrpacBicQC/reference/get_phase_release_folder.md)**:
  returns the `PHASE` folder of the release (including the `pass1c-06`
  and `human-main` exceptions). The metabolomics, olink, proteomics, and
  lab release writers now share this single function instead of each one
  repeating the same rule.

### Bug Fixes

- **Combined human phases are no longer treated as PASS1A/1C**: any pipe
  separated phase was previously routed to the PASS1A/1C validation, so
  `HUMAN-MAIN-TR01|HUMAN-MAIN-TR02` failed with a misleading “Project
  phase is not found in the folder structure” error, and
  [`generate_phase_details()`](https://motrpac.github.io/MotrpacBicQC/reference/generate_phase_details.md)
  silently produced invalid values such as `pass1ac-HUMAN-MAIN-TR01`
  (dropping the last phase). This affected `validate_*()` and
  `write_*_releases()` in the metabolomics, olink, proteomics, and lab
  modules
- Human and animal phases combined in `metadata_phase.txt` (e.g.
  `PASS1A-06|HUMAN-MAIN-TR01`) now throw an explicit error
- Combined phases are now format validated: every human phase must be
  `HUMAN-PRECOVID` or `HUMAN-MAIN-TR##`, duplicated phases are rejected,
  and empty phases (leading, trailing, or duplicated `|` separators) are
  detected
- **Only the animal `PASS1A-##|PASS1C-##` pair is accepted**:
  [`validate_two_phases()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_two_phases.md)
  only extracts the first and last `PASS1A`/`PASS1C` tokens, so a third
  phase went through unnoticed and generated an invalid phase details.
  For example, `PASS1A-06|PASS1B-06|PASS1C-06` was accepted and
  generated `pass1ac-06|PASS1B-06`

### Changes

- **`refmet_name` validation is no longer run when writing releases**:
  the Metabolomics Workbench API validation (one request per metabolite)
  now belongs to
  [`validate_metabolomics()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_metabolomics.md),
  which still runs it by default. A new `refmet_validation` argument
  controls it across the metabolomics functions:
  - `validate_metabolomics(refmet_validation = TRUE)` (default):
    unchanged behavior
  - `check_metadata_metabolites(refmet_validation = TRUE)` (default):
    unchanged behavior
  - `load_metabolomics_batch(refmet_validation = FALSE)` (default):
    skips the API calls
  - `write_metabolomics_releases(refmet_validation = FALSE)` (default):
    skips the API calls
- `refmet_validation = FALSE` skips **only** the API calls. The
  `refmet_name` column-presence and uniqueness checks always run, and a
  skipped validation never adds to the issue count.
- Writing a release no longer requires network access by default. Run
  [`validate_metabolomics()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_metabolomics.md)
  on the batch before writing the release to validate the `refmet_name`
  ids, or use `write_metabolomics_releases(refmet_validation = TRUE)` to
  restore the previous behavior.
- The “Too many issues identified” warning now states when the
  `refmet_name` validation was not included in the reported count.

## MotrpacBicQC 1.7.0 (2026-04-21)

### Bug Fixes

- **[`validate_refmetname()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_refmetname.md)**:
  - Accept slash-delimited names (e.g. `Leucine/Isoleucine`,
    `Citric acid/Isocitric acid`) as valid when RefMet returns one of
    the components
    ([\#273](https://github.com/MoTrPAC/MotrpacBicQC/issues/273))
  - No longer crashes the QC run on Metabolomics Workbench API/network
    errors; unverified names are reported as `Error RN3`
  - No longer crashes on `NA`, empty, or whitespace-only `refmet_name`
    values; reported as `Error RN0`
  - Validate input: error loudly when called with anything other than a
    `data.frame` (or a list coercible to one with a `refmet_name`
    column), instead of silently returning 0
  - Skip internal standards (`[iSTD]`) during validation
  - Default `verbose = TRUE` for consistency with other
    `check_*`/`validate_*` functions

## MotrpacBicQC 1.6.0 (2026-04-16)

### Bug Fixes

- **Windows Path Support**: Fixed path validation across the package to
  support Windows backslash (`\`) paths in
  [`validate_phase()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_phase.md),
  [`validate_assay()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_assay.md),
  [`validate_batch()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_batch.md),
  and
  [`get_full_path2batch()`](https://motrpac.github.io/MotrpacBicQC/reference/get_full_path2batch.md)
- Added `normalizePath(winslash = "/")` to metabolomics, lab, and olink
  QC entry points

### New Features

- **New Sample Types**: Added `QC-Reference-Male`,
  `QC-Reference-Female`, and `QC-PlateControl` sample types
- **`valid_sample_types` Data Object**: Unified sample type definitions
  into a single shared data object used across metabolomics, lab, and
  olink QC modules

### Removed

- Removed deprecated metabolomics merge functions:
  `combine_metabolomics_batch()`, `merge_metabolomics_metadata()`,
  `merge_phenotype_metabolomics()`, and `merge_all_metabolomics()`

### Tests

- Added tests for Windows backslash paths, new sample types, and
  `valid_sample_types`

------------------------------------------------------------------------

## MotrpacBicQC 1.5.0 (2026-04-08)

### Bug Fixes

- **HUMAN Phase Validation**: Fixed critical bug where `HUMAN-MAIN_TR01`
  (with underscore) was incorrectly accepted as a valid phase. Enforced
  strict `HUMAN-MAIN-TR##` format validation across
  [`set_phase()`](https://motrpac.github.io/MotrpacBicQC/reference/set_phase.md),
  [`check_viallabel_dmaqc()`](https://motrpac.github.io/MotrpacBicQC/reference/check_viallabel_dmaqc.md),
  and all QC/release writer functions

- **Phase Folder Parsing**: Fixed
  [`validate_phase()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_phase.md)
  to extract only `HUMAN` from folder paths, preventing
  `HUMAN-MAIN-TR##` from being parsed as a folder name. Added lookahead
  `(?=/|$)` to match `HUMAN` only as a complete path segment

- **Hyphen Counting in Phase Parsing**: Replaced buggy
  `lengths(gregexpr())` with
  [`stringr::str_count()`](https://stringr.tidyverse.org/reference/str_count.html)
  in
  [`check_viallabel_dmaqc()`](https://motrpac.github.io/MotrpacBicQC/reference/check_viallabel_dmaqc.md).
  The previous approach returned 1 for strings with no hyphens (e.g.,
  plain `HUMAN`), causing incorrect branch selection

- **LAB_CONV Assay Classification**: Fixed `assay_codes.csv` to classify
  LAB_CONV as “Clinical Chem,Clinical Chemistry” instead of
  “Metabolomics,Metabolome”

### Improvements

- **Uppercase Enforcement**:
  [`set_phase()`](https://motrpac.github.io/MotrpacBicQC/reference/set_phase.md)
  now requires the phase string in `metadata_phase.txt` to be UPPER
  CASE, stopping with a clear error if lowercase is detected

- **Phase Error Messages**: Improved
  [`validate_phase()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_phase.md)
  error messages to list all expected phase formats and append
  contextual guidance when a HUMAN folder is detected

- **HUMAN Phase Branch Handling**:
  [`check_viallabel_dmaqc()`](https://motrpac.github.io/MotrpacBicQC/reference/check_viallabel_dmaqc.md)
  now explicitly handles all HUMAN hyphen variants: 0 hyphens (plain
  `HUMAN`, tranche “00”), 1 hyphen (must be exactly `HUMAN-PRECOVID`), 2
  hyphens (must match `HUMAN-MAIN-TR##`), and 3+ hyphens (warning)

- **Release Folder Logic**: Updated all QC writers (lab, metabolomics,
  olink, proteomics) to set `phase_folder_release` to `human-main` only
  when `phase_details` matches `^human-main-tr\\d{2}$`

### New Features

- **PROT_AC Legacy Batch Support**:
  [`validate_batch()`](https://motrpac.github.io/MotrpacBicQC/reference/validate_batch.md)
  now accepts both `BATCH#_YYYYMMDD` and legacy `BATCH_YYYYMMDD` (no
  batch number) formats for PROT_AC paths

- **Vignette Overhaul**: Revamped vignette styling with modular CSS,
  table of contents, Prism code highlighting, and improved print support

### Tests

- Added comprehensive unit tests for HUMAN phase validation covering
  valid formats, invalid formats (underscore, lowercase, wrong tranche,
  extra hyphens), folder-phase parsing, uppercase enforcement, and
  [`set_phase()`](https://motrpac.github.io/MotrpacBicQC/reference/set_phase.md)
  metadata content validation

------------------------------------------------------------------------

## MotrpacBicQC 1.4.0 (2025-12-12)

### Bug Fixes

- **PDF Plot Generation**: Fixed critical issue where PDF plots were not
  being created when running `validate_lab` from scripts. Changed from
  `invisible(gridExtra::grid.arrange())` to
  [`gridExtra::arrangeGrob()`](https://rdrr.io/pkg/gridExtra/man/arrangeGrob.html) +
  [`grid::grid.draw()`](https://rdrr.io/r/grid/grid.draw.html) pattern,
  which properly renders to PDF device without printing `TableGrob`
  output to console

- **DMAQC Extra Samples**: Fixed bug where extra samples (submitted but
  not expected in DMAQC) were reported but not counted as issues. Now
  properly sets `ic = "FAIL"` when extra samples are detected

- **Release Writer**: Fixed bug in `write_lab_releases` where results
  data was accessed as `lab_df$r` instead of the correct `lab_df$r_o`
  (matching the key returned by `load_lab_batch`)

### Improvements

- **DMAQC Validation Summary**: Added informative summary message
  showing expected, submitted, and matched sample counts (e.g., “DMAQC
  summary: 761 expected, 967 submitted, 761 matched”)

- **DMAQC Extra Samples Message**: Improved message to show count of
  extra samples (e.g., “CAS SITE IS PROVIDING 206 SAMPLE IDS THAT ARE
  NOT IN DMAQC”)

- **Code Optimization**: Simplified multiple
  [`grepl()`](https://rdrr.io/r/base/grep.html) calls with alternation
  pattern (e.g., `grepl("PH|AC|UB|OX", assay)` instead of chained `|`
  operators)

------------------------------------------------------------------------

## MotrpacBicQC 1.3.0 (2025-12-06)

### New Features

- **Human Study Support**: Enhanced handling of HUMAN phase formats,
  including main and pre-COVID tranches, for more accurate validation of
  human study submissions

### Bug Fixes

- **DMAQC Validation**: Fixed a critical bug where DMAQC validation
  failures were not being counted in the total issues. The
  `check_viallabel_dmaqc` function returns a string status (`"OK"`,
  `"FAIL"`), which was incorrectly checked with
  [`is.numeric()`](https://rdrr.io/r/base/numeric.html). Now properly
  increments the issue count when validation fails
- **Proteomics**: Fixed missing sample labels when reference (Ref)
  channels are absent in proteomics datasets
- **Metabolomics**: Fixed incorrect variable assignment in
  `write_metabolomics_releases` where cleaned sample metadata was
  incorrectly assigned to `m_s_u` instead of `m_s_n`
- **LAB QC Plots**: Fixed plot layout issues in `plot_basic_lab_qc` that
  caused plots to print to console instead of saving to PDF. Refactored
  to use
  [`gridExtra::grid.arrange()`](https://rdrr.io/pkg/gridExtra/man/arrangeGrob.html)
  properly

### Improvements

- **QC Date Format**: Standardized QC date format to `YYYYMMDD` across
  all validation modules (`validate_lab`, `validate_metabolomics`,
  `validate_olink`, `validate_proteomics`), ensuring consistency in
  output filenames and reports
- **Phase Parsing**: Improved phase parsing in `check_viallabel_dmaqc`
  to handle complex HUMAN phase formats (e.g., `HUMAN-MAIN-TR04`)
  correctly
- **Release Writer**: Added handling for `human-main` phase in release
  folder logic for proper directory structure generation
- **PDF Output**: Improved plot output flow—suppresses console noise
  when saving to PDF and logs saved file locations

### Internal Changes

- Updated `.Rbuildignore` to use explicit regex patterns for more
  reliable build process
- Various code refactoring for better maintainability

------------------------------------------------------------------------

## MotrpacBicQC 1.2.0 (2025-07-30)

### New Features

- **Assay Codes**: Added new assay code for Whole Genome Sequencing
  (WGS) to `inst/extdata/assay_codes.csv`

### Improvements

- **Assay Codes Updates**: Populated `submission_code` values for
  several existing transcriptomics and epigenomics entries; corrected
  typo for ‘Phosphoproteomics’
- **File Location Enforcement**: Modified `set_phase` function to
  enforce that `metadata_phase.txt` must be located directly within the
  batch folder (changed `recursive` parameter from `TRUE` to `FALSE`)

------------------------------------------------------------------------

## MotrpacBicQC 1.1.0 (2025-05-01)

### Improvements

- Updated the data object `assay_codes`:
  - Updated `omics_text` values to omics technologies
  - Added `ome_text` for the “omes”: the complete set of a given
    biological entity (all genes, all proteins, etc.)
  - Added `assay` as a copy of `assay_code`

------------------------------------------------------------------------

## MotrpacBicQC 1.0.0 (2025-04-23)

### New Features

- Updated the data object `assay_codes` with 2 new variables:
  - `assay_short_text`: Abbreviated name specific to the assay for use
    in graphs and tables
  - `ome_text`: Omic class measured by the given assay

### Improvements

- Updated style of the vignettes

------------------------------------------------------------------------

## MotrpacBicQC 0.9.9 (2025-04-22)

- Fixed minor issue with `dl_read_gcp`

------------------------------------------------------------------------

## MotrpacBicQC 0.9.8 (2025-04-10)

- Updated `dl_read_gcp`: now supports `gcloud` in addition to `gsutil`

------------------------------------------------------------------------

## MotrpacBicQC 0.9.7 (2025-03-16)

### New Features

- **Clinical Chemistry Support**: Added QC support for clinical
  chemistry assays: glucagon, insulin, cortisol, and creatine kinase
- Conventional metabolites (previously `metab-t-conv`) now expected as a
  new assay within this category (`lab-conv`)

### Bug Fixes

- Numerous bug fixes and enhancements

------------------------------------------------------------------------

## MotrpacBicQC 0.9.6 (2024-09-23)

- Download and read file from GCP function can create recursive folders
  ([@christopherjin](https://github.com/christopherjin))
- Adjustments in metabolomics metadata sample files QC to enable
  processing of old submissions (before batch related variables were
  required)

------------------------------------------------------------------------

## MotrpacBicQC 0.9.5 (2024-05-22)

- **Proteomics**: Added QC support for TMT-18

------------------------------------------------------------------------

## MotrpacBicQC 0.9.4 (2024-05-16)

- Enhanced and improved `dl_read_gcp`:
  - Check if `gsutil` path is correct and report back to the user if it
    is not
  - Handle spaces in folder names (although not recommended)
  - Improved error source detection
  - Improved verbosity and feedback to the user

------------------------------------------------------------------------

## MotrpacBicQC 0.9.3 (2024-03-25)

- **Critical Update**: Fixed `validate_refmetname` to ensure checking
  the refmet standardized name; updated refmet tests
- Updated
  [`get_and_validate_mdd()`](https://motrpac.github.io/MotrpacBicQC/reference/get_and_validate_mdd.md):
  - Updated REST service URL
  - Updated documentation
  - Removed dependency on data.table
- Enhanced: only one `metadata_phase` file allowed
- Enhanced `dl_read_gcp`: replaced data.table by read_delim
- Enhanced `open_file`: accepts only tab-delimited files

------------------------------------------------------------------------

## MotrpacBicQC 0.9.2 (2024-03-04)

- **Critical Update**: Resolved an issue where the validation of refmet
  names was compromised due to updates to the Metabolomics Workbench
  REST service. This version introduces adjustments to ensure accurate
  validation of refmet names.

------------------------------------------------------------------------

## MotrpacBicQC 0.9.1 (2024-02-02)

- New assay: `PROT_OX`
- Fixed package conflicts
- OLINK: write release adjustments

------------------------------------------------------------------------

## MotrpacBicQC 0.9.0 (2024-01-04)

### New Features

- Added support for OLINK datasets (check `olink_qc` vignette to find
  out more)

### Improvements

- Adjusted function to download data from GCP (`dl_read_gcp`):
  automatically detects the operating system (arguments `ignore_std_err`
  and `ignore_std_out` deprecated)
- Multiple fixes and enhancements

------------------------------------------------------------------------

## MotrpacBicQC 0.8.9 (2023-07-07)

- Fixed bug preventing the processing of BICRESULTS folders (proteomics)
- Made clear that the `metadata_phase.txt` file is required
- Other enhancements

------------------------------------------------------------------------

## MotrpacBicQC 0.8.8 (2023-06-15)

- Added 24-hour time support for the `acquisition_date`
  (`MM/DD/YYYY HH:MM:SS`)

------------------------------------------------------------------------

## MotrpacBicQC 0.8.7 (2023-05-22)

- Added QC for the new required batching variables
- Replaced deprecated `ggplot` function
- Fixed issues with `dl_read_gcp`
- Other adjustments

------------------------------------------------------------------------

## MotrpacBicQC 0.8.6 (2023-04-21)

- Minor adjustments

------------------------------------------------------------------------

## MotrpacBicQC 0.8.5 (2023-03-18)

- New tissue codes, abbreviations, and colors available for lateral
  Gastrocnemius and vena cava

------------------------------------------------------------------------

## MotrpacBicQC 0.8.4 (2023-02-20)

- Added new `dl_read_gcp`
- Replaced dplyr `summarise` function (deprecated) by `reframe`
- Fixed bug affecting `proteomics_plots`

------------------------------------------------------------------------

## MotrpacBicQC 0.8.3 (2023-02-08)

- Fixed typo

------------------------------------------------------------------------

## MotrpacBicQC 0.8.1 and 0.8.2 (2023-02-08)

- Fixed bug affecting IMM assays

------------------------------------------------------------------------

## MotrpacBicQC 0.8.0 (2023-02-05)

### New Features

- New metabolomics targeted assays (IMM_GLC, IMM_INS, IMM_CTR)

### Bug Fixes

- Removed exception of non-unique raw files allowed for CONV assays, and
  added to IMM assays

### Improvements

- Improved metabolomics documentation

------------------------------------------------------------------------

## MotrpacBicQC 0.7.9 (2023-01-12)

- Added exception: unique raw files are now not required for
  metabolomics CONV assay
- Updated `assay_codes`: immunoassay/IMMUNO added. The table now also
  includes assay hex colours and assay abbreviation

------------------------------------------------------------------------

## MotrpacBicQC 0.7.8 (2022-12-13)

- Bug fix

------------------------------------------------------------------------

## MotrpacBicQC 0.7.7 (2022-12-08)

- Better handling of large proteomics datasets:
  - Proteomics RII plots are skipped if the dataset is too large
  - Larger PDF size for proteomics ratio plots
- Several improvements and enhancements

------------------------------------------------------------------------

## MotrpacBicQC 0.7.6 (2022-10-27)

- Improved DMAQC validation

------------------------------------------------------------------------

## MotrpacBicQC 0.7.5 (2022-10-21)

- Updated `write_proteomics` according to latest updates on data/file
  structure
- Fixed bugs affecting `metabolomics_qc` and checks on `file_manifest`

------------------------------------------------------------------------

## MotrpacBicQC 0.7.4 (2022-10-09)

- Metabolomics plots: check if enough compounds to generate plots
- Updated `assay_codes`: conventional assays code added (CONV)

------------------------------------------------------------------------

## MotrpacBicQC 0.7.3 (2022-10-02)

- Adjustments to generate data releases (deal with pass1a/1c)
- Version number will be added to upcoming releases

------------------------------------------------------------------------

## MotrpacBicQC 0.7.2 (2022-09-22)

- Updated a package’s dependency

------------------------------------------------------------------------

## MotrpacBicQC 0.7.1 (2022-09-17)

Updates affecting the proteomics validation:

- `validate_proteomics`: renamed argument `run_by_bic` to
  `check_only_results`. Default is still `FALSE` (does not affect CAS)
- Adjusted size of PDF output depending on the number of samples
- Support `BICRESULTS_YYYYMMDD` folder validation (similar to the
  currently supported `RESULTS_YYYYMMDD` and `PROCESSED_YYYYMMDD`
  folders). This folder is the output of the proteomics pipeline run by
  the BIC

------------------------------------------------------------------------

## MotrpacBicQC 0.7.0 (2022-08-25)

- Updated MoTrPAC color abbreviations

------------------------------------------------------------------------

## MotrpacBicQC 0.6.9 (2022-07-09)

- Metabolomics: new density plots
- Code optimizations
- Bug fixes affecting file manifest checks

------------------------------------------------------------------------

## MotrpacBicQC 0.6.8 (2022-04-11)

- Refactored the DMAQC validation. A new file will be required when:
  - Two phases are combined in the same batch (e.g.,
    `PASS1A-06|PASS1C-06`)
  - The phase content is different from the input folder name (e.g.,
    `PASS1C-06` might be submitted but the input folder name is
    `PASS1A-06`)

------------------------------------------------------------------------

## MotrpacBicQC 0.6.7 (2022-03-11)

- DMAQC validation: print out missing vial labels
- Metabolomics QC: added mz/rt density plots

------------------------------------------------------------------------

## MotrpacBicQC 0.6.6 (2022-03-03)

- Improved reporting and handling of required files
- Fixed minor bugs

------------------------------------------------------------------------

## MotrpacBicQC 0.6.5 (2022-02-28)

- Metabolomics: fixed manifest checks

------------------------------------------------------------------------

## MotrpacBicQC 0.6.4 (2022-02-27)

- Metabolomics: adjusted metabolomic plots to deal with a large number
  of samples
- Metabolomics new plot: sum of intensity/concentration
- Metabolomics: detects negative values
- Metabolomics: updated vignette

------------------------------------------------------------------------

## MotrpacBicQC 0.6.3 (2022-02-25)

- Proteomics: support for TMT-16
- Metabolomics: improved verbosity for wrong tissue code

------------------------------------------------------------------------

## MotrpacBicQC 0.6.2 (2021-12-07)

- Fixed bug affecting the validation of refmet_names
- Updated data objects (immunoassay added)

------------------------------------------------------------------------

## MotrpacBicQC 0.6.1 (2021-09-06)

- Refactored the validation of refmet_name. It now checks one at a time
  using the RefMet API. It also validates multipeak isoforms
- The function
  [`get_and_validate_mdd()`](https://motrpac.github.io/MotrpacBicQC/reference/get_and_validate_mdd.md)
  downloads the entire RefMet database (warning: \>15MB)
- The `metabolomics_data_dictionary` data object will be deprecated soon

------------------------------------------------------------------------

## MotrpacBicQC 0.6.0 (2021-09-06)

- Support DMAQC validation of human submissions

------------------------------------------------------------------------

## MotrpacBicQC 0.5.9 (2021-08-10)

- Adjustments for PASS1C-06
- Bug fixes affecting HUMAN phase processing

------------------------------------------------------------------------

## MotrpacBicQC 0.5.8 (2021-08-06)

- New Metabolomics QC plots: number and proportion of named vs unnamed
  features identified

------------------------------------------------------------------------

## MotrpacBicQC 0.5.7 (2021-08-05)

- New proteomics QC plots for protein coverage

------------------------------------------------------------------------

## MotrpacBicQC 0.5.6 (2021-07-22)

- Bug fix

------------------------------------------------------------------------

## MotrpacBicQC 0.5.5 (2021-07-21)

- Added human tissue codes

------------------------------------------------------------------------

## MotrpacBicQC 0.5.4 (2021-07-16)

- Improved version for checking the file manifest from metabolomics
  submissions
- Enabled DMAQC validation for submissions combining multiple phases
  (e.g. PASS1A-06 + PASS1C-06)

------------------------------------------------------------------------

## MotrpacBicQC 0.5.3 (2021-06-25)

- Metabolomics QC: new metabolomics QC plots, including number of IDs
  per sample, intensity distribution, and percentage of NA values
- Markdown: replaced `prettydoc` by `rmdformats`
- New assay code: CONV (Targeted Conventional metabolites or clinical
  analytes, provided by Duke)

------------------------------------------------------------------------

## MotrpacBicQC 0.5.2 (2021-06-23)

- New Phase: HUMAN (name of the new project folder for the human
  studies)
- Proteomics QC: new proteomics QC plot, number of unique IDs per sample
- Proteomics QC: improved QC plots

------------------------------------------------------------------------

## MotrpacBicQC 0.5.1 (2021-05-03)

- New metabolomics `sample_type`: `QC-ReCAS`, Global reference
  biological material prepared at CAS

------------------------------------------------------------------------

## MotrpacBicQC 0.5.0 (2021-04-29)

- Updated data dictionary (GTech’s KEGG revision)

------------------------------------------------------------------------

## MotrpacBicQC 0.4.9 (2021-04-27)

- Bug fixes
- Updated README

------------------------------------------------------------------------

## MotrpacBicQC 0.4.8 (2021-04-20)

- Proteomics QC: enabled option to check data processed at the BIC
- Bug fixes (color code)

------------------------------------------------------------------------

## MotrpacBicQC 0.4.7 (2021-04-02)

- Proteomics QC: updated warnings affecting `gene_symbol` and
  `entrez_id` when missing IDs
- Fixed issue affecting Windows machines (Pierre J-B)
- Several color code fixes for assay (Nicole G)
- Bug fixes

------------------------------------------------------------------------

## MotrpacBicQC 0.4.6 (2021-03-26)

- New QC checks for the new proteomics requirements

------------------------------------------------------------------------

## MotrpacBicQC 0.4.5 (2021-03-25)

- Updated metabolomics data dictionary, including:
  - Broad Metabolomics revision (39 new KEGG IDs + minor corrections)
  - Targeted refmet_name
- Fixed text in warning in case of missing manifest file
- Added and improved tests

------------------------------------------------------------------------

## MotrpacBicQC 0.4.4 (2021-03-22)

- Fixed and improved check for new required manifest file for untargeted
  metabolomics datasets

------------------------------------------------------------------------

## MotrpacBicQC 0.4.3 (2021-03-16)

- Updated `tissue_cols` data object (Nicole Gay)

------------------------------------------------------------------------

## MotrpacBicQC 0.4.2 (2021-03-10)

- Fixed bug in `validate_metabolomics` affecting unnamed sample check

------------------------------------------------------------------------

## MotrpacBicQC 0.4.1 (2021-03-08)

- Improved QC for the required manifest file (proteomics and
  metabolomics)

------------------------------------------------------------------------

## MotrpacBicQC 0.4.0 (2021-03-04)

- Metabolomics data dictionary available as a data object:
  `metabolomics_data_dictionary`
- The function
  [`get_and_validate_mdd()`](https://motrpac.github.io/MotrpacBicQC/reference/get_and_validate_mdd.md)
  still works, but does not pull the data from Metabolomics Workbench.
  Just returns `metabolomics_data_dictionary`
- Bug fix: the manifest issue count now properly displays the number of
  issues detected

------------------------------------------------------------------------

## MotrpacBicQC 0.3.9 (2021-02-10)

- Bug fix: restored previous version of `bic_animal_tissue_code`

------------------------------------------------------------------------

## MotrpacBicQC 0.3.8 (2021-02-03)

- Added new assays

------------------------------------------------------------------------

## MotrpacBicQC 0.3.5 (2020-10-20)

- Bug fix on DMAQC to deal with missing data in DMAQC table
- Proteomics: addressed 130C missing channel issue affecting the Broad
- Proteomics: added additional QC check point to validate that all
  values in vial_label column are unique
- Proteomics: `write_proteomics` updated (only required columns
  selected)
- Fixed bugs and typos

------------------------------------------------------------------------

## MotrpacBicQC 0.3.4 (2020-10-15)

- Added check point when expected files are not available in the
  manifest file

------------------------------------------------------------------------

## MotrpacBicQC 0.3.3 (2020-10-14)

- Fixed bugs affecting manifest files
- Adjustments when files don’t meet requirements

------------------------------------------------------------------------

## MotrpacBicQC 0.3.2 (2020-10-06)

- Check new required manifest file in both proteomics and metabolomics
  submissions
- Raw file manifest now optional

------------------------------------------------------------------------

## MotrpacBicQC 0.3.1 (2020-10-04)

- Proteomics write proteomics
- Proteomics load metabolomics

------------------------------------------------------------------------

## MotrpacBicQC 0.3.0 (2020-09-21)

- Proteomics QC support

------------------------------------------------------------------------

## MotrpacBicQC 0.2.2 (2020-08-09)

- New assays

------------------------------------------------------------------------

## MotrpacBicQC 0.2.1 (2020-06-03)

- Bug fixes
