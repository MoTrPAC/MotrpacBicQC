context("Package datasets are used with the MotrpacBicQC:: prefix")

# A bare dataset name in package code (for example `assay_codes`) only works
# after library(MotrpacBicQC), and an object with the same name in the user's
# workspace is used instead. R CMD check does not report these, so this test
# looks for them
test_that("package functions do not use bundled datasets without MotrpacBicQC::", {
  skip_if_not_installed("codetools")
  ns <- asNamespace("MotrpacBicQC")
  datasets <- ls(getNamespaceInfo(ns, "lazydata"), all.names = TRUE)
  expect_true(all(c("assay_codes", "bic_animal_tissue_code", "valid_sample_types") %in% datasets))

  bare <- character()
  for (fn in ls(ns, all.names = TRUE)) {
    f <- get(fn, envir = ns)
    if (!is.function(f)) next
    used <- intersect(codetools::findGlobals(f, merge = FALSE)$variables, datasets)
    if (length(used)) bare <- c(bare, paste0(fn, "(): ", paste(used, collapse = ", ")))
  }
  expect(length(bare) == 0,
         paste0("Add the MotrpacBicQC:: prefix to these datasets: ", paste(bare, collapse = "; ")))
})
