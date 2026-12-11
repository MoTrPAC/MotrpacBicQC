context("Test validate_uniprot_ids_with_uniprot")

# Offline tests: the requests to UniProt are mocked -------------------------

test_that("is_uniprot_accession follows the official UniProt format", {
  valid <- c("P01308", "Q86VQ6", "O95397", "A0A087WWS6", "P0DY56", "A2BC19", "A0A999Z9Z9")
  invalid <- c("NT-proBNP", "P1", "p01308", "P01308-2", "INVALID", "P01308X",
               "XP01308", " P01308", "", "A0A087WWS6A", "Q67890X")
  expect_true(all(is_uniprot_accession(valid)))
  expect_false(any(is_uniprot_accession(invalid)))
})

test_that("IDs are cleaned and malformed IDs are never sent to UniProt", {
  skip_if_not_installed("mockery")
  urls <- character(0)
  mockery::stub(validate_uniprot_ids_with_uniprot, "uniprot_request", function(url, ...) {
    urls <<- c(urls, url)
    list(status = 200L, body = "Entry\nP01308\nP69905\nQ86VQ6\n")
  })
  ids <- c("P01308_P69905", " Q86VQ6 ", NA, "", " ", "NT-proBNP", "P01308")
  expect_message(result <- validate_uniprot_ids_with_uniprot(ids),
                 "invalid accession format \\(n = 1\\)")
  expect_false(result)
  expect_length(urls, 1)
  expect_match(urls, "accessions=P01308,P69905,Q86VQ6&", fixed = TRUE)
  expect_false(grepl("NT-proBNP", urls))
})

test_that("Only malformed IDs: no request is sent", {
  skip_if_not_installed("mockery")
  mockery::stub(validate_uniprot_ids_with_uniprot, "uniprot_request",
                function(...) stop("UniProt should not be contacted"))
  expect_false(suppressMessages(validate_uniprot_ids_with_uniprot(c("P1", "INVALID_ID"))))
  expect_true(validate_uniprot_ids_with_uniprot(c(NA, "", " ")))
})

test_that("IDs are sent in batches of 1,000", {
  skip_if_not_installed("mockery")
  ids <- sprintf("P%05d", 1:2500)
  batch_sizes <- integer(0)
  mockery::stub(validate_uniprot_ids_with_uniprot, "uniprot_request", function(url, ...) {
    batch <- strsplit(sub(".*accessions=([^&]*)&.*", "\\1", url), ",")[[1]]
    batch_sizes <<- c(batch_sizes, length(batch))
    list(status = 200L, body = paste(c("Entry", batch), collapse = "\n"))
  })
  expect_true(validate_uniprot_ids_with_uniprot(ids))
  expect_equal(batch_sizes, c(1000L, 1000L, 500L))
})

test_that("IDs missing from the batch are classified as inactive or not found", {
  skip_if_not_installed("mockery")
  responses <- list(
    "O95397" = list(status = 200L, body = '{"entryType":"Inactive","primaryAccession":"O95397","inactiveReason":{"inactiveReasonType":"DELETED"}}'),
    "Q6F5E7" = list(status = 303L, body = '{"entryType":"Inactive","primaryAccession":"Q6F5E7","inactiveReason":{"inactiveReasonType":"MERGED","mergeDemergeTo":["Q86VQ6"]}}'),
    "P01562" = list(status = 200L, body = '{"entryType":"Inactive","primaryAccession":"P01562","inactiveReason":{"inactiveReasonType":"DEMERGED","mergeDemergeTo":["A0A087WWS6","P0DY56"]}}'),
    "A0A999Z9Z9" = list(status = 404L, body = '{"messages":["Resource not found"]}')
  )
  fake_uniprot <- function(url, follow_redirects = TRUE) {
    if (grepl("accessions=", url, fixed = TRUE)) return(list(status = 200L, body = "Entry\nP01308\n"))
    expect_false(follow_redirects)
    responses[[sub(".*/uniprotkb/([^.]*)\\.json$", "\\1", url)]]
  }

  # Inactive entries: FALSE, listed with their replacements
  mockery::stub(validate_uniprot_ids_with_uniprot, "uniprot_request", fake_uniprot)
  msgs <- capture_messages(result <- validate_uniprot_ids_with_uniprot(c("P01308", "O95397", "Q6F5E7", "P01562")))
  expect_false(result)
  msgs <- paste(msgs, collapse = "")
  expect_match(msgs, "inactive in UniProt (n = 3): FAIL", fixed = TRUE)
  expect_false(grepl("not found", msgs))
  expect_match(msgs, "O95397: DELETED", fixed = TRUE)
  expect_match(msgs, "Q6F5E7: MERGED, replaced by Q86VQ6", fixed = TRUE)
  expect_match(msgs, "P01562: DEMERGED, replaced by A0A087WWS6, P0DY56", fixed = TRUE)

  # An ID that never existed: FALSE
  msgs <- capture_messages(result <- validate_uniprot_ids_with_uniprot(c("P01308", "O95397", "A0A999Z9Z9")))
  expect_false(result)
  msgs <- paste(msgs, collapse = "")
  expect_match(msgs, "not found in UniProt (n = 1): FAIL\n\t\t - A0A999Z9Z9", fixed = TRUE)
  expect_match(msgs, "O95397: DELETED", fixed = TRUE)
})

test_that("When UniProt cannot be reached, IDs are reported as not checked, not as invalid", {
  skip_if_not_installed("mockery")
  n_requests <- 0
  mockery::stub(validate_uniprot_ids_with_uniprot, "uniprot_request", function(...) {
    n_requests <<- n_requests + 1
    list(status = 429L, body = "")
  })
  ids <- sprintf("P%05d", 1:1500)
  msgs <- paste(capture_messages(result <- validate_uniprot_ids_with_uniprot(ids)), collapse = "")
  expect_false(result)
  expect_equal(n_requests, 1) # stops after the first failed request
  expect_match(msgs, "Could not reach UniProt (HTTP 429): 1500 UNIPROT ENTRIES NOT CHECKED: FAIL", fixed = TRUE)
  expect_false(grepl("not found|invalid", msgs))

  mockery::stub(validate_uniprot_ids_with_uniprot, "uniprot_request",
                function(...) list(status = NA_integer_, body = ""))
  expect_message(expect_false(validate_uniprot_ids_with_uniprot("P01308")),
                 "Could not reach UniProt (no connection)", fixed = TRUE)
})

test_that("uniprot_request retries once after HTTP 429, waiting Retry-After seconds", {
  skip_if_not_installed("mockery")
  fake_response <- function(status, body = "", headers = list()) {
    structure(list(url = "https://rest.uniprot.org", status_code = as.integer(status),
                   headers = headers, content = charToRaw(body)), class = "response")
  }

  # 429, then 200
  queue <- list(fake_response(429, headers = list("retry-after" = "60")),
                fake_response(200, "Entry\nP01308\n"))
  waits <- numeric(0)
  mockery::stub(uniprot_request, "httr::GET", function(...) {
    response <- queue[[1]]
    queue <<- queue[-1]
    response
  })
  mockery::stub(uniprot_request, "Sys.sleep", function(time) waits <<- c(waits, time))
  expect_message(res <- uniprot_request("https://rest.uniprot.org/x"), "Retrying in 60 seconds")
  expect_equal(res$status, 200L)
  expect_equal(res$body, "Entry\nP01308\n")
  expect_equal(waits, 60)

  # 429 twice: gives up after one retry and returns the 429
  queue <- list(fake_response(429, headers = list("retry-after" = "60")),
                fake_response(429, headers = list("retry-after" = "60")),
                fake_response(200))
  waits <- numeric(0)
  res <- suppressMessages(uniprot_request("https://rest.uniprot.org/x"))
  expect_equal(res$status, 429L)
  expect_equal(waits, 60)
  expect_length(queue, 1)

  # 404 is a real answer: no retry
  queue <- list(fake_response(404), fake_response(200))
  waits <- numeric(0)
  expect_silent(res <- uniprot_request("https://rest.uniprot.org/x"))
  expect_equal(res$status, 404L)
  expect_length(waits, 0)

  # No connection, twice: status NA
  mockery::stub(uniprot_request, "httr::GET", function(...) stop("Could not resolve host"))
  waits <- numeric(0)
  res <- suppressMessages(uniprot_request("https://rest.uniprot.org/x"))
  expect_true(is.na(res$status))
  expect_equal(waits, 5)
})


# Network tests: a few requests to the real UniProt REST API ----------------

test_that("UniProt: active entries are valid", {
  skip_if_offline(host = "rest.uniprot.org")
  expect_silent(result <- validate_uniprot_ids_with_uniprot(c("P01308", "P69905_P68871")))
  expect_true(result)
})

test_that("UniProt: deleted and merged entries are reported as inactive", {
  skip_if_offline(host = "rest.uniprot.org")
  msgs <- paste(capture_messages(result <- validate_uniprot_ids_with_uniprot(c("P01308", "O95397", "Q6F5E7"))),
                collapse = "")
  expect_false(result)
  expect_match(msgs, "inactive in UniProt (n = 2): FAIL", fixed = TRUE)
  expect_match(msgs, "O95397: DELETED", fixed = TRUE)
  expect_match(msgs, "Q6F5E7: MERGED, replaced by Q86VQ6", fixed = TRUE)
})

test_that("UniProt: an accession that never existed is not found", {
  skip_if_offline(host = "rest.uniprot.org")
  expect_message(result <- validate_uniprot_ids_with_uniprot(c("P01308", "A0A999Z9Z9")),
                 "not found in UniProt (n = 1)", fixed = TRUE)
  expect_false(result)
})
