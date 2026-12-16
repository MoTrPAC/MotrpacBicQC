library(testthat)
library(MotrpacBicQC)

context("QC and Data Processing Functions")

# --- Dummy Data Setup ---

dummy_analyte <- data.frame(
  analyte_name   = c("A1", "A2", "A3", "A1"),  # duplicate "A1"
  analyte_id  = c("P12345", "Q67890", "A11111", "P12345"),
  database_id = c("uniprot", "uniprot", "uniprot", "uniprot"),
  assay_name     = rep("assay1", 4),
  unit = c("ng/mL", "ng/mL", "ng/mL", "ng/mL"),
  stringsAsFactors = FALSE
)

dummy_analyte_unique <- data.frame(
  analyte_name   = c("A1", "A2", "A3"),
  analyte_id  = c("P12345", "Q67890", "A11111"),
  database_id = c("uniprot", "uniprot", "uniprot"),
  assay_name     = rep("assay1", 3),
  unit = c("ng/mL", "ng/mL", "ng/mL"),
  stringsAsFactors = FALSE
)

dummy_samples <- data.frame(
  sample_id      = c("S1", "S2", "S3", "S3"),  # duplicate "S3"
  sample_type    = c("Sample", "QC-Pooled", "QC-Pooled", "Sample"),
  sample_order   = c(1, 2, 3, 4),
  raw_file       = c("file1.txt", "file2.txt", "file3.txt", "file4.txt"),
  extraction_date= c("20200101", "20200102", "20200103", "20200104"),
  acquisition_date = c("20200105", "20200106", "20200107", "20200108"),
  stringsAsFactors = FALSE
)

# --- Tests for check_metadata_analyte ---

test_that("check_metadata_analyte detects duplicate analyte_name", {
  issues <- check_metadata_analyte(dummy_analyte, return_n_issues = TRUE, verbose = FALSE)
  expect_true(issues >= 1)
})

test_that("check_metadata_analyte passes with unique analyte_name", {
  issues <- check_metadata_analyte(dummy_analyte_unique, return_n_issues = TRUE, verbose = FALSE)
  expect_equal(issues, 0)
})

# Analytes as the sites submit them: KEGG, RefMet and UniProt IDs in one file
analyte_mixed <- data.frame(
  analyte_name = c("Glucose", "Lactate", "CK", "Insulin"),
  analyte_id   = c("C00031", "Lactic acid", "P06732", "P01308"),
  database_id  = c("kegg", "refmet", "uniprot", "UniProt "),
  assay_name   = "assay1",
  unit         = "mg/dL",
  stringsAsFactors = FALSE
)

test_that("check_metadata_analyte validates only the uniprot analyte_id values", {
  skip_if_not_installed("mockery")
  checked <- NULL
  mockery::stub(check_metadata_analyte, "validate_uniprot_ids_with_uniprot",
                function(ids) { checked <<- ids; TRUE })
  expect_message(n <- check_metadata_analyte(analyte_mixed, return_n_issues = TRUE,
                                             validate_uniprot = TRUE, verbose = TRUE),
                 "all ids are active UniProt entries: OK")
  expect_equal(n, 0)
  expect_identical(checked, c("P06732", "P01308"))  # database_id is matched ignoring case and spaces

  # A failing UniProt check is one issue; verbose = FALSE prints nothing
  mockery::stub(check_metadata_analyte, "validate_uniprot_ids_with_uniprot", function(ids) {
    message("UniProt details")
    FALSE
  })
  expect_silent(n <- check_metadata_analyte(analyte_mixed, return_n_issues = TRUE,
                                            validate_uniprot = TRUE, verbose = FALSE))
  expect_equal(n, 1)

  # No uniprot rows: UniProt is not contacted
  mockery::stub(check_metadata_analyte, "validate_uniprot_ids_with_uniprot",
                function(ids) stop("UniProt should not be called"))
  kegg_only <- analyte_mixed[analyte_mixed$database_id == "kegg", ]
  expect_message(n <- check_metadata_analyte(kegg_only, return_n_issues = TRUE,
                                             validate_uniprot = TRUE, verbose = TRUE),
                 "nothing to validate with UniProt")
  expect_equal(n, 0)

  # validate_uniprot = FALSE (default): UniProt is not contacted
  expect_equal(check_metadata_analyte(analyte_mixed, return_n_issues = TRUE, verbose = FALSE), 0)
})

test_that("check_metadata_analyte reports a KEGG id labelled as uniprot (offline)", {
  # Seen in a 2022 submission: Insulin = K04526 with database_id = uniprot.
  # The accession format check fails before any request is sent to UniProt
  bad <- analyte_mixed[analyte_mixed$analyte_name == "Insulin", ]
  bad$analyte_id <- "K04526"
  msgs <- paste(capture_messages(
    n <- check_metadata_analyte(bad, return_n_issues = TRUE, validate_uniprot = TRUE, verbose = TRUE)
  ), collapse = "")
  expect_equal(n, 1)
  expect_match(msgs, "invalid accession format (n = 1)", fixed = TRUE)
  expect_match(msgs, "`analyte_id` (uniprot): some ids are not active UniProt entries", fixed = TRUE)
})

test_that("check_metadata_analyte: missing analyte_id values and database_id column", {
  na_id <- analyte_mixed
  na_id$analyte_id[1] <- NA
  expect_equal(check_metadata_analyte(na_id, return_n_issues = TRUE, verbose = FALSE), 1)

  # read.delim() reads an empty cell as "", not NA: also a missing value
  f <- tempfile(fileext = ".txt")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("analyte_name\tanalyte_id\tdatabase_id\tassay_name\tunit",
               "CK\t\tuniprot\ta\tu", "Glucose\tC00031\t \ta\tu"), f)
  blanks <- read.delim(f, stringsAsFactors = FALSE)
  msgs <- paste(capture_messages(
    n <- check_metadata_analyte(blanks, return_n_issues = TRUE, verbose = TRUE)
  ), collapse = "")
  expect_equal(n, 2)
  expect_match(msgs, "`analyte_id`: missing (NA or empty) values detected: FAIL", fixed = TRUE)
  expect_match(msgs, "`database_id`: missing (NA or empty) values detected: FAIL", fixed = TRUE)

  # The empty uniprot id is not sent to UniProt
  skip_if_not_installed("mockery")
  mockery::stub(check_metadata_analyte, "validate_uniprot_ids_with_uniprot",
                function(ids) stop("UniProt should not be called"))
  expect_message(n <- check_metadata_analyte(blanks, return_n_issues = TRUE,
                                             validate_uniprot = TRUE, verbose = TRUE),
                 "nothing to validate with UniProt")
  expect_equal(n, 2)

  expect_message(check_metadata_analyte(analyte_mixed[, names(analyte_mixed) != "database_id"],
                                        return_n_issues = TRUE, verbose = TRUE),
                 "`database_id` column missing: FAIL", fixed = TRUE)
})

# --- Tests for check_metadata_samples_lab ---

test_that("check_metadata_samples_lab detects non-unique sample_id", {
  issues <- check_metadata_samples_lab(dummy_samples, return_n_issues = TRUE, verbose = FALSE)
  expect_true(issues >= 1)
})

test_that("check_metadata_analyte validates analyte metadata correctly", {
  # Create a valid metadata_analyte dataframe
  valid_df <- data.frame(
    analyte_name = c("Analyte1", "Analyte2", "Analyte3"),
    analyte_id = c("P12345", "P23456", "P34567"),
    database_id = c("uniprot", "uniprot", "uniprot"),
    assay_name = c("Assay1", "Assay2", "Assay3"),
    unit = c("ng/mL", "ng/mL", "ng/mL"),
    stringsAsFactors = FALSE
  )

  # Test with valid data
  expect_equal(check_metadata_analyte(valid_df, return_n_issues = TRUE, verbose = FALSE), 0)

  # Test with missing analyte_name column
  invalid_df <- valid_df[, c("analyte_id", "assay_name")]
  expect_equal(check_metadata_analyte(invalid_df, return_n_issues = TRUE, verbose = FALSE), 3)

  # Test with a duplicated row: analyte_name and analyte_id are both duplicated
  duplicate_df <- rbind(valid_df, valid_df[1,])
  expect_equal(check_metadata_analyte(duplicate_df, return_n_issues = TRUE, verbose = FALSE), 2)

  # Test with a duplicated analyte_id only
  dup_id_df <- valid_df
  dup_id_df$analyte_id[2] <- dup_id_df$analyte_id[1]
  expect_message(n <- check_metadata_analyte(dup_id_df, return_n_issues = TRUE),
                 "`analyte_id` non-unique values detected \\(n duplications = 1\\). FAIL")
  expect_equal(n, 1)

  # Two missing analyte_id values count as missing, not as duplicates
  na_id_df <- valid_df
  na_id_df$analyte_id[1:2] <- NA
  expect_equal(check_metadata_analyte(na_id_df, return_n_issues = TRUE, verbose = FALSE), 1)

  # Test with NA values
  na_df <- valid_df
  na_df$analyte_name[1] <- NA
  expect_gt(check_metadata_analyte(na_df, return_n_issues = TRUE, verbose = FALSE), 0)
})

test_that("check_metadata_samples_lab validates sample metadata correctly", {
  # Create a valid metadata_sample dataframe
  valid_df <- data.frame(
    sample_id = c("Sample1", "Sample2", "Sample3", "QC1"),
    sample_type = c("Sample", "Sample", "Sample", "QC-Pooled"),
    sample_order = c(1, 2, 3, 4),
    raw_file = c("file1.raw", "file2.raw", "file3.raw", "file4.raw"),
    extraction_date = c("2023-01-01", "2023-01-01", "2023-01-01", "2023-01-01"),
    acquisition_date = c("2023-01-02", "2023-01-02", "2023-01-02", "2023-01-02"),
    stringsAsFactors = FALSE
  )

  # Test with valid data
  expect_equal(check_metadata_samples_lab(valid_df, return_n_issues = TRUE, verbose = FALSE), 0)

  # Test with missing sample_id column
  invalid_df <- valid_df[, !names(valid_df) %in% "sample_id"]
  expect_gt(check_metadata_samples_lab(invalid_df, return_n_issues = TRUE, verbose = FALSE), 0)

  # Test with invalid sample_type
  invalid_type_df <- valid_df
  invalid_type_df$sample_type[1] <- "InvalidType"
  expect_gt(check_metadata_samples_lab(invalid_type_df, return_n_issues = TRUE, verbose = FALSE), 0)

  # Test with non-numeric sample_order
  non_numeric_df <- valid_df
  non_numeric_df$sample_order[1] <- "a"
  expect_gt(check_metadata_samples_lab(non_numeric_df, return_n_issues = TRUE, verbose = FALSE), 0)

  # Test with NA in raw_file
  na_raw_file_df <- valid_df
  na_raw_file_df$raw_file[1] <- NA
  expect_gt(check_metadata_samples_lab(na_raw_file_df, return_n_issues = TRUE, verbose = FALSE), 0)

  # Test with QC-Reference-Male and QC-Reference-Female
  ref_sex_df <- valid_df
  ref_sex_df$sample_type <- c("Sample", "QC-Reference-Male", "QC-Reference-Female", "QC-Reference")
  expect_equal(check_metadata_samples_lab(ref_sex_df, return_n_issues = TRUE, verbose = FALSE), 0)
})

test_that("load_lab_batch loads data correctly", {
  # Mock the required functions using local_mocked_bindings instead of with_mock
  local_mocked_bindings(
    validate_phase = function(...) "PASS1B",
    validate_processFolder = function(...) "PROCESSED_20230101",
    validate_assay = function(...) "CK",
    validate_tissue = function(...) "T01",
    validate_lab = function(...) 0,
    open_file = function(input_results_folder, filepattern, verbose) {
      if(grepl("metadata_analyte", filepattern)) {
        return(list(
          flag = TRUE,
          filename = "metadata_analyte_test.txt",
          df = data.frame(
            analyte_name = c("Analyte1", "Analyte2"),
            analyte_id = c("P12345", "P23456"),
            database_id = c("uniprot", "uniprot"),
            assay_name = c("Assay1", "Assay2")
          )
        ))
      } else if(grepl("metadata_sample", filepattern)) {
        return(list(
          flag = TRUE,
          filename = "metadata_sample_test.txt",
          df = data.frame(
            sample_id = c("Sample1", "Sample2"),
            sample_type = c("Sample", "QC-Pooled"),
            sample_order = c(1, 2),
            raw_file = c("file1.raw", "file2.raw"),
            extraction_date = as.Date(c("2023-01-01", "2023-01-01")),
            acquisition_date = as.Date(c("2023-01-02", "2023-01-02"))
          )
        ))
      } else if(grepl("results", filepattern)) {
        return(list(
          flag = TRUE,
          filename = "results_test.txt",
          df = data.frame(
            analyte_name = c("Analyte1", "Analyte2"),
            Sample1 = c(10.5, 11.2),
            Sample2 = c(12.3, 13.1)
          )
        ))
      }
    }
  )

  result <- load_lab_batch(input_results_folder = "mock/path", verbose = FALSE)

  expect_type(result, "list")
  expect_equal(names(result), c("m_a", "m_s", "r_o"))
  expect_equal(nrow(result$m_a), 2)
  expect_equal(nrow(result$m_s), 2)
  expect_equal(nrow(result$r_o), 2)
})

test_that("validate_lab correctly identifies issues", {
  skip_if_not_installed("mockery")

  local_mocked_bindings(
    validate_cas = function(...) NULL,
    validate_processFolder = function(...) "PROCESSED_20230101",
    validate_assay = function(...) "CK",
    validate_phase = function(...) "PASS1B",
    validate_tissue = function(...) "T01",
    validate_batch = function(...) "BATCH1_20230101",
    check_metadata_phase_file = function(...) TRUE,
    set_phase = function(...) "PASS1B",
    generate_phase_details = function(...) "pass1b",
    open_file = function(input_results_folder, filepattern, verbose) {
      if(grepl("metadata_analyte", filepattern)) {
        return(list(
          flag = TRUE,
          filename = "metadata_analyte_test.txt",
          df = data.frame(
            analyte_name = c("Analyte1", "Analyte2"),
            analyte_id = c("P12345", "P23456"),
            database_id = c("uniprot", "uniprot"),
            assay_name = c("Assay1", "Assay2")
          )
        ))
      } else if(grepl("metadata_sample", filepattern)) {
        return(list(
          flag = TRUE,
          filename = "metadata_sample_test.txt",
          df = data.frame(
            sample_id = c("Sample1", "Sample2"),
            sample_type = c("Sample", "QC-Pooled"),
            sample_order = c(1, 2),
            raw_file = c("file1.raw", "file2.raw"),
            extraction_date = as.Date(c("2023-01-01", "2023-01-01")),
            acquisition_date = as.Date(c("2023-01-02", "2023-01-02"))
          )
        ))
      } else if(grepl("results", filepattern)) {
        return(list(
          flag = TRUE,
          filename = "results_test.txt",
          df = data.frame(
            analyte_name = c("Analyte1", "Analyte2"),
            Sample1 = c(10.5, 11.2),
            Sample2 = c(12.3, 13.1)
          )
        ))
      }
    },
    check_metadata_analyte = function(...) 0,
    check_metadata_samples_lab = function(...) 0,
    check_results_assays = function(...) 0,
    check_crossfile_validation = function(...) 0,
    check_failedsamples = function(...) NULL
  )

  mockery::stub(validate_lab, "normalizePath", function(...) "/mock/path/HUMAN/T01/LAB_CK/BATCH1_20230101/PROCESSED_20230101")
  mockery::stub(validate_lab, "regmatches", function(...) "HUMAN/T01/LAB_CK/BATCH1_20230101/PROCESSED_20230101")
  mockery::stub(validate_lab, "list.files", function(...) character(0))
  mockery::stub(validate_lab, "purrr::is_empty", function(...) FALSE)

  # Run the test
  result <- validate_lab(
    input_results_folder = "mock/path",
    cas = "duke",
    return_n_issues = TRUE,
    verbose = FALSE
  )

  # Check the result for success case
  expect_type(result, "double")
  expect_lte(result, 10)  # Should report few or no issues
})

test_that("validate_lab identifies issues with missing files", {
  
  skip_if_not_installed("mockery")

  # Mock the required functions
  local_mocked_bindings(
    validate_cas = function(...) NULL,
    validate_processFolder = function(...) "PROCESSED_20230101",
    validate_assay = function(...) "CK",
    validate_phase = function(...) "PASS1B",
    validate_tissue = function(...) "T01",
    validate_batch = function(...) "BATCH1_20230101",
    check_metadata_phase_file = function(...) TRUE,
    set_phase = function(...) "PASS1B",
    generate_phase_details = function(...) "pass1b",
    open_file = function(input_results_folder, filepattern, verbose) {
      if(grepl("metadata_analyte", filepattern)) {
        return(list(flag = FALSE))  # Missing file
      } else if(grepl("metadata_sample", filepattern)) {
        return(list(
          flag = TRUE,
          filename = "metadata_sample_test.txt",
          df = data.frame(
            sample_id = c("Sample1", "Sample2"),
            sample_type = c("Sample", "QC-Pooled"),
            sample_order = c(1, 2),
            raw_file = c("file1.raw", "file2.raw"),
            extraction_date = as.Date(c("2023-01-01", "2023-01-01")),
            acquisition_date = as.Date(c("2023-01-02", "2023-01-02"))
          )
        ))
      } else if(grepl("results", filepattern)) {
        return(list(
          flag = TRUE,
          filename = "results_test.txt",
          df = data.frame(
            analyte_name = c("Analyte1", "Analyte2"),
            Sample1 = c(10.5, 11.2),
            Sample2 = c(12.3, 13.1)
          )
        ))
      }
    },
    check_metadata_samples_lab = function(...) 0,
    check_results_assays = function(...) 0,
    check_failedsamples = function(...) NULL
  )

  # Use mockery for base R and external package functions
  mockery::stub(validate_lab, "normalizePath", function(...) "/mock/path/HUMAN/T01/LAB_CK/BATCH1_20230101/PROCESSED_20230101")
  mockery::stub(validate_lab, "regmatches", function(...) "HUMAN/T01/LAB_CK/BATCH1_20230101/PROCESSED_20230101")
  mockery::stub(validate_lab, "list.files", function(...) character(0))
  mockery::stub(validate_lab, "purrr::is_empty", function(...) FALSE)

  # Run the test
  result <- validate_lab(
    input_results_folder = "mock/path",
    cas = "duke",
    return_n_issues = TRUE,
    verbose = FALSE
  )

  # Check the result for failure case
  expect_type(result, "double")
  expect_gt(result, 10)  # Should report significant issues
})

