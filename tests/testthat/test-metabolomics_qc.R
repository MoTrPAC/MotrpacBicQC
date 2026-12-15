context("Test check_metabolomics functions")

test_that("check_metadata_metabolites returns the right number of issues", {
  expect_equal(check_metadata_metabolites(df = metadata_metabolites_named, name_id = "named", return_n_issues = TRUE, verbose = TRUE), 1)
  expect_equal(check_metadata_metabolites(df = metadata_metabolites_unnamed, name_id = "unnamed", return_n_issues = TRUE, verbose = FALSE), 0)
  expect_equal(check_metadata_metabolites(df = metadata_metabolites_unnamed, name_id = "named", return_n_issues = TRUE, verbose = FALSE), 2)
})

test_that("refmet_validation = FALSE skips the API calls without counting issues", {
  # Same input as above: the only issue reported with the default
  # `refmet_validation = TRUE` comes from the Metabolomics Workbench API calls,
  # so skipping them must report zero issues (never a failure).
  expect_equal(check_metadata_metabolites(df = metadata_metabolites_named, name_id = "named", return_n_issues = TRUE, refmet_validation = FALSE, verbose = FALSE), 0)

  # The local checks are unaffected: a missing `refmet_name` column is still
  # reported when the API validation is skipped.
  expect_equal(check_metadata_metabolites(df = metadata_metabolites_unnamed, name_id = "named", return_n_issues = TRUE, refmet_validation = FALSE, verbose = FALSE), 2)

  expect_message(
    check_metadata_metabolites(df = metadata_metabolites_named, name_id = "named", return_n_issues = TRUE, refmet_validation = FALSE, verbose = TRUE),
    "Metabolomics Workbench validation skipped"
  )
})

test_that("check_metadata_sample returns the right number of issues", {
  expect_equal(check_metadata_samples(df = metadata_sample_named, cas = "umichigan", return_n_issues = TRUE, verbose = FALSE), 2)
  expect_equal(check_metadata_samples(df = metadata_sample_unnamed, cas = "umichigan", return_n_issues = TRUE, verbose = FALSE), 2)
})

test_that("check_metadata_samples accepts QC-Reference-Male and QC-Reference-Female", {
  df <- data.frame(
    sample_id        = c("S1", "S2", "QCM1", "QCF1", "QCR1"),
    sample_type      = c("Sample", "Sample", "QC-Reference-Male", "QC-Reference-Female", "QC-Reference"),
    sample_order     = 1:5,
    raw_file         = paste0("file", 1:5, ".raw"),
    extraction_date  = rep("2024-01-01", 5),
    acquisition_date = rep("2024-01-02", 5),
    lc_column_id     = rep("col1", 5),
    stringsAsFactors = FALSE
  )
  expect_equal(check_metadata_samples(df = df, cas = "umichigan", return_n_issues = TRUE, verbose = FALSE), 0)
})

test_that("check_results returns the right number of issues", {
  expect_equal( check_results(r_m = results_named, m_m = metadata_metabolites_named, m_s = metadata_sample_named, return_n_issues = TRUE, verbose = FALSE), 0)
  expect_equal( check_results(r_m = results_unnamed, m_m = metadata_metabolites_unnamed, m_s = metadata_sample_unnamed, return_n_issues = TRUE, verbose = FALSE), 0)
  expect_equal( check_results(r_m = results_unnamed, m_m = metadata_metabolites_named, m_s = metadata_sample_unnamed, return_n_issues = TRUE, verbose = FALSE), 1)
})

test_that("Check that validate_dates_times function works correctly", {
  # Notice that there are many WRONG dates here
  df <- data.frame(id = 1:6,
                   datetime = c("12/31/2023 11:59 PM", "01/01/2024 00:00 AM", 
                                "02/29/2024 12:00 PM", "13/01/2024 01:00 PM", 
                                "02/28/2024 24:00 PM", "02/30/2024 12:00 PM"))
  
  expect_equal(MotrpacBicQC::validate_dates_times(df, "datetime", verbose = FALSE), 1)
  
  # Now everything fixed:
  df$datetime <- c("12/31/2023 11:59 PM", "01/01/2024 00:00 AM", 
                   "02/28/2024 12:00 PM", "12/01/2024 01:00 PM", 
                   "02/25/2024 23:00 PM", "02/27/2024 12:00 PM")
  
  expect_equal(MotrpacBicQC::validate_dates_times(df, "datetime", verbose = FALSE), 0)
  
  # Test that the function returns 0 when all date-times are in the correct format
  df$datetime <- c("01/31/2024 11:59:59 PM", "02/01/2024 12:00:00 AM", 
                   "02/29/2024 12:00:00 PM", "03/01/2024 01:00:00 PM", 
                   "02/28/2024 12:00:00 PM", "")
  
  expect_equal(MotrpacBicQC::validate_dates_times(df, "datetime", verbose = FALSE), 2)
  
  df$datetime <- c("01/31/2024 11:59:59 PM", "02/01/2024 12:00:00 AM", 
                   "02/29/2024 12:00:00 PM", "03/01/2024 01:00:00 PM", 
                   NA, "")
  
  expect_equal(MotrpacBicQC::validate_dates_times(df, "datetime", verbose = FALSE), 3)
  
  expect_error(MotrpacBicQC::validate_dates_times(df, "nonexistent_column", verbose = FALSE))
})

test_that("Check that validate_lc_column_id function works correctly", {
  # Data frame for testing
  df <- data.frame(id = 1:5,
                   lc_column_id = c("ABC", " DEF", "GHI", "JKL", "MNO"))
  
  expect_equal(MotrpacBicQC::validate_lc_column_id(df, "lc_column_id", verbose = FALSE), 1)
  
  df$lc_column_id <- c("ABC", "DEF", "GHI", "JKL", NA)
  
  expect_equal(MotrpacBicQC::validate_lc_column_id(df, column_name = "lc_column_id", verbose = FALSE), 1)
  
  expect_error(MotrpacBicQC::validate_lc_column_id(df = df, column_name = "nonexistent_column", verbose = FALSE))
})

testthat::test_that("validate_lc_column_id function works correctly", {
  
  # Test data
  df <- data.frame(
    lc_column_id = c("LC01", "LC02", "LC03", "LC 04", "LC05", NA, ""),
    other_column = 1:7
  )
  
  # Verify outcomes
  testthat::expect_equal(MotrpacBicQC::validate_lc_column_id(df, "lc_column_id", verbose = FALSE), 3)
  
})

testthat::test_that("validate_lc_column_id function handles missing column", {
  
  # Test data
  df <- data.frame(other_column = 1:3)
  
  # Run function under test and verify error
  testthat::expect_error(MotrpacBicQC::validate_lc_column_id(df, "lc_column_id", verbose = TRUE),
                         "Column lc_column_id does not exist in the data frame.")
  
})

testthat::test_that("validate_lc_column_id function handles excess unique values", {
  
  # Test data
  df <- data.frame(
    lc_column_id = c("LC01", "LC02", "LC03", "LC04", "LC05", "LC06", "LC07"),
    other_column = 1:7
  )
  
  # Verify outcomes
  testthat::expect_equal(MotrpacBicQC::validate_lc_column_id(df, "lc_column_id", verbose = FALSE), 0)
  
})

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Test case 1: The column exists and there are no NA or empty values
testthat::test_that("validate_na_empty function handles no NA or empty values", {
  df <- data.frame(
    existing_column = c("value1", "value2", "value3")
  )
  testthat::expect_equal(MotrpacBicQC::validate_na_empty(df, "existing_column", verbose = FALSE), 0)
})

# Test case 2: The column exists and there are NA values
testthat::test_that("validate_na_empty function handles NA values", {
  df <- data.frame(
    existing_column = c("value1", NA, "value3")
  )
  testthat::expect_equal(MotrpacBicQC::validate_na_empty(df, "existing_column", verbose = FALSE), 1)
})

# Test case 3: The column exists and there are empty values
testthat::test_that("validate_na_empty function handles empty values", {
  df <- data.frame(
    existing_column = c("value1", "", "value3")
  )
  testthat::expect_equal(MotrpacBicQC::validate_na_empty(df, "existing_column", verbose = FALSE), 1)
})

# Test case 4: The column does not exist
testthat::test_that("validate_na_empty function handles non-existing column", {
  df <- data.frame(
    existing_column = c("value1", "value2", "value3")
  )
  testthat::expect_error(MotrpacBicQC::validate_na_empty(df, "non_existing_column", verbose = FALSE), 
                         "This column non_existing_column does not exist")
})


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Test case 1: The column exists and all dates are in the correct format and range
testthat::test_that("validate_yyyymmdd_dates function handles correct dates", {
  df <- data.frame(
    existing_column = c("2023-01-01", "2023-12-31", "2024-02-29")
  )
  testthat::expect_equal(MotrpacBicQC::validate_yyyymmdd_dates(df, "existing_column", verbose = FALSE), 0)
})

# Test case 2: The column exists and contains dates with incorrect format
testthat::test_that("validate_yyyymmdd_dates function handles incorrect format", {
  df <- data.frame(
    existing_column = c("2023-01-01", "20231231", "2024-02-29")
  )
  testthat::expect_equal(MotrpacBicQC::validate_yyyymmdd_dates(df, "existing_column", verbose = FALSE), 1)
})

# Test case 3: The column exists and contains dates with incorrect components
testthat::test_that("validate_yyyymmdd_dates function handles incorrect components", {
  df <- data.frame(
    existing_column = c("2023-01-01", "2023-13-31", "2024-02-30")
  )
  testthat::expect_equal(MotrpacBicQC::validate_yyyymmdd_dates(df, "existing_column", verbose = FALSE), 1)
})

# Test case 4: The column does not exist
testthat::test_that("validate_yyyymmdd_dates function handles non-existing column", {
  df <- data.frame(
    existing_column = c("2023-01-01", "2023-12-31", "2024-02-29")
  )
  testthat::expect_error(MotrpacBicQC::validate_yyyymmdd_dates(df, "non_existing_column", verbose = FALSE), 
                         "Column non_existing_column not found in the data frame.")
})

# Test case 5: The column exists and contains dates with / instead of -
testthat::test_that("validate_yyyymmdd_dates function handles dates with / instead of -", {
  df <- data.frame(
    existing_column = c("2023/01/01", "2023-12-31", "2024-02-29")
  )
  testthat::expect_equal(MotrpacBicQC::validate_yyyymmdd_dates(df, "existing_column", verbose = FALSE), 1)
})

# Test case 6: the upper limit is the current year (it used to be fixed at 2026)
testthat::test_that("validate_yyyymmdd_dates accepts dates up to the current year", {
  # Today's date is always valid
  today <- format(Sys.Date(), "%Y-%m-%d")
  testthat::expect_equal(validate_yyyymmdd_dates(data.frame(d = today), "d", verbose = FALSE), 0)

  # In January 2027 (fixed clock), 2027 dates are valid and 2028 dates are not
  testthat::skip_if_not_installed("mockery")
  mockery::stub(validate_yyyymmdd_dates, "Sys.Date", function() as.Date("2027-01-15"))
  df <- data.frame(d = c("2026-12-31", "2027-01-10"))
  testthat::expect_equal(validate_yyyymmdd_dates(df, "d", verbose = FALSE), 0)
  testthat::expect_equal(validate_yyyymmdd_dates(data.frame(d = "2028-01-01"), "d", verbose = FALSE), 1)
})

# Test case 7: dates written without dashes are read from the file as numbers.
# They must be reported as an issue, not crash the check
testthat::test_that("validate_yyyymmdd_dates reports dates without dashes read as numbers", {
  f <- tempfile(fileext = ".txt")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("sample_id\textraction_date", "S1\t20260101", "S2\t20260102"), f)
  df <- read.delim(f, stringsAsFactors = FALSE)
  testthat::expect_true(is.numeric(df$extraction_date))
  testthat::expect_message(
    n <- validate_yyyymmdd_dates(df, "extraction_date", verbose = TRUE),
    "Invalid dates detected: 20260101, 20260102"
  )
  testthat::expect_equal(n, 1)

  # Other badly formatted dates are reported without R coercion warnings
  for (bad in list("2026-Jan-01", "2026-01-01 12:30", 20260101123045)) {
    testthat::expect_warning(
      n <- validate_yyyymmdd_dates(data.frame(d = bad), "d", verbose = FALSE),
      regexp = NA
    )
    testthat::expect_equal(n, 1)
  }

  # A column of R dates (for example from a direct call) is checked as text
  testthat::expect_equal(validate_yyyymmdd_dates(data.frame(d = as.Date("2026-01-01")), "d", verbose = FALSE), 0)
})




test_that("plot_basic_metabolomics_qc runs end to end with the new NA plot", {
  # Same inputs that validate_metabolomics() builds for a targeted site
  # (id_type is always required by the plots)
  results <- results_named
  results$id_type <- "named"
  results <- results[c("metabolite_name", "id_type", setdiff(colnames(results_named), "metabolite_name"))]

  results_long <- results %>%
    tidyr::pivot_longer(cols = -c(metabolite_name, id_type),
                        names_to = "sample_id", values_to = "intensity")
  results_long <- merge(metadata_sample_named, results_long, by = "sample_id")
  results_long$sample_id <- as.factor(as.character(results_long$sample_id))
  results_long$sample_type <- as.factor(results_long$sample_type)
  results_long <- results_long[which(results_long$intensity != 0), ]
  results_long <- results_long[!is.na(results_long$intensity), ]

  out <- tempfile("qc-metab-")
  dir.create(out)
  on.exit(unlink(out, recursive = TRUE), add = TRUE)

  expect_no_error(
    plot_basic_metabolomics_qc(results = results,
                               results_long = results_long,
                               metametab = NULL,
                               out_qc_folder = out,
                               output_prefix = "test-metab",
                               printPDF = TRUE,
                               untargeted = FALSE,
                               verbose = FALSE)
  )
  pdfs <- list.files(out, pattern = "^test-metab.*\\.pdf$")
  expect_gt(length(pdfs), 0)
  expect_true(all(file.size(file.path(out, pdfs)) > 0))
})


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Targeted vs untargeted is decided by the assay, not by the site
# (umichigan submits untargeted assays and the targeted STER panel)

test_that("validate_assay recognizes the STER folder, and only the exact folder name", {
  expect_equal(validate_assay("HUMAN/T02/STER/BATCH1_20270105/PROCESSED_20270105"), "STER")
  expect_equal(validate_assay("HUMAN\\T02\\STER\\BATCH1_20270105"), "STER")
  expect_equal(validate_assay("PASS1A-06/T55/RPNEG"), "RPNEG")
  expect_equal(validate_assay("PASS1A-06/T55/AC_MAYO/BATCH1_20190822/PROCESSED_20200205"), "AC_MAYO")
  expect_error(validate_assay("HUMAN/T02/STER_typo/BATCH1_20270105"), "ASSAY not found")
  expect_error(validate_assay("PASS1A-06/T55/RPNEGX/BATCH1_20190822"), "ASSAY not found")
})

test_that("is_untargeted_assay follows assay_codes, not the site", {
  expect_true(is_untargeted_assay("RPNEG"))     # umichigan, untargeted
  expect_false(is_untargeted_assay("STER"))     # umichigan, targeted
  expect_false(is_untargeted_assay("AA"))       # duke, targeted
  expect_true(is_untargeted_assay("HILICPOS"))  # broad_met, untargeted
  expect_error(is_untargeted_assay("NOPE"), "not available in `assay_codes`")
  expect_error(is_untargeted_assay("LAB_GLC"), "not a metabolomics assay")
  # PROT_PR has one row per site in assay_codes: still "not a metabolomics assay"
  expect_error(is_untargeted_assay("PROT_PR"), "not a metabolomics assay")

  # The untargeted assays are exactly the ones that existed before STER
  # (written out here, independently of `assay_codes`)
  for (a in c("HILICPOS", "LRPNEG", "LRPPOS", "RPPOS", "RPNEG", "IONPNEG")) expect_true(is_untargeted_assay(a))
  for (a in c("3HIB", "AA", "AC_DUKE", "ACOA", "BAIBA", "CER_DUKE", "KA", "NUC", "OA", "SPHM",
              "OXYLIPNEG", "ETAMIDPOS", "AC_MAYO", "AMINES", "CER_MAYO", "TCA", "STER")) {
    expect_false(is_untargeted_assay(a))
  }

  metab <- assay_codes[grepl("^metabolomics-(un)?targeted$", assay_codes$omics_code), ]
  expect_equal(vapply(metab$submission_code, is_untargeted_assay, logical(1)),
               stats::setNames(metab$omics_code == "metabolomics-untargeted", metab$submission_code))
})

# Writes a submission with NAMED files (and UNNAMED files if `unnamed = TRUE`)
# from the bundled example data, and returns the path to its PROCESSED folder
make_named_submission <- function(root, assay, unnamed = FALSE) {
  batch <- file.path(root, "PASS1A-06", "T31", assay, "BATCH1_20260101")
  processed <- file.path(batch, "PROCESSED_20260101")
  dir.create(file.path(processed, "NAMED"), recursive = TRUE)
  writeLines("PASS1A-06", file.path(batch, "metadata_phase.txt"))
  write_tsv <- function(df, f) write.table(df, file.path(processed, f), sep = "\t", row.names = FALSE, quote = FALSE)
  write_tsv(metadata_metabolites_named, "NAMED/metadata_metabolites_named.txt")
  write_tsv(metadata_sample_named, "NAMED/metadata_sample_named.txt")
  write_tsv(results_named, "NAMED/results_metabolites_named.txt")
  writeLines("#METABOLOMICS WORKBENCH", file.path(processed, "NAMED", "metadata_experimentalDetails_named.txt"))
  if (unnamed) {
    dir.create(file.path(processed, "UNNAMED"))
    write_tsv(metadata_metabolites_unnamed, "UNNAMED/metadata_metabolites_unnamed.txt")
    write_tsv(metadata_sample_unnamed, "UNNAMED/metadata_sample_unnamed.txt")
    write_tsv(results_unnamed, "UNNAMED/results_metabolites_unnamed.txt")
    writeLines("#METABOLOMICS WORKBENCH", file.path(processed, "UNNAMED", "metadata_experimentalDetails_unnamed.txt"))
  }
  processed
}

test_that("validate_metabolomics: umichigan STER is targeted, umichigan RPNEG is untargeted", {
  root <- tempfile("metab-assay-type-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)

  run_qc <- function(assay, cas) {
    folder <- make_named_submission(file.path(root, cas), assay)
    msgs <- capture_messages(
      n <- validate_metabolomics(input_results_folder = folder, cas = cas,
                                 return_n_issues = TRUE, refmet_validation = FALSE)
    )
    list(n = n, msgs = paste(msgs, collapse = ""))
  }
  ster <- run_qc("STER", "umichigan")
  rpneg <- run_qc("RPNEG", "umichigan")
  aa <- run_qc("AA", "duke")

  # STER: no UNNAMED files expected, same result as a targeted Duke assay
  expect_false(grepl("unnamed` not available", ster$msgs))
  expect_equal(ster$n, aa$n)

  # RPNEG: the missing UNNAMED files are still reported
  expect_match(rpneg$msgs, "`metadata_metabolites_unnamed` not available", fixed = TRUE)
  expect_gt(rpneg$n, ster$n)
})

test_that("write_metabolomics_releases: umichigan STER goes to metabolomics-targeted, named files only", {
  root <- tempfile("metab-release-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  folder <- make_named_submission(file.path(root, "submission"), "STER")
  dir.create(file.path(root, "release"))

  suppressMessages(
    write_metabolomics_releases(input_results_folder = folder, cas = "umichigan",
                                folder_root = file.path(root, "release"), verbose = FALSE)
  )
  out <- list.files(file.path(root, "release"), recursive = TRUE)
  expect_length(out, 4)
  expect_true(all(grepl("/metabolomics-targeted/t31-plasma/metab-t-ster/", out)))
  expect_true(all(grepl("_named-", out)))

  # load_metabolomics_batch does not load UNNAMED tables for STER
  dfs <- suppressMessages(load_metabolomics_batch(folder, cas = "umichigan", verbose = FALSE))
  expect_false(any(c("m_m_u", "r_m_u") %in% names(dfs)))
})

test_that("umichigan RPNEG (untargeted) still loads and releases the UNNAMED files", {
  root <- tempfile("metab-release-u-")
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  folder <- make_named_submission(file.path(root, "submission"), "RPNEG", unnamed = TRUE)
  dir.create(file.path(root, "release"))

  dfs <- suppressMessages(load_metabolomics_batch(folder, cas = "umichigan", verbose = FALSE))
  expect_true(all(c("m_m_u", "r_m_u") %in% names(dfs)))
  expect_gt(nrow(dfs$m_m_u), 0)

  suppressMessages(
    write_metabolomics_releases(input_results_folder = folder, cas = "umichigan",
                                folder_root = file.path(root, "release"), verbose = FALSE)
  )
  out <- list.files(file.path(root, "release"), recursive = TRUE)
  expect_length(out, 8)
  expect_true(all(grepl("/metabolomics-untargeted/t31-plasma/metab-u-rpneg/", out)))
  expect_equal(sum(grepl("_unnamed-", out)), 4)
})

test_that("is_untargeted_assay uses the package table, not an `assay_codes` object of the user", {
  # A bare `assay_codes` would find this global object when the package is
  # attached (as in R CMD check). Never overwrite an existing object
  skip_if(exists("assay_codes", envir = globalenv(), inherits = FALSE))
  assign("assay_codes", data.frame(omics_code = "metabolomics-untargeted", submission_code = "STER"),
         envir = globalenv())
  on.exit(rm("assay_codes", envir = globalenv()), add = TRUE)
  expect_false(is_untargeted_assay("STER"))
})
