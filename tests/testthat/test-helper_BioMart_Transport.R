source(file.path(repo_root(), "Code", "03-helpers", "helper_BioMart_Transport.R"))

test_that("405 errors are recognised", {
  expect_true(is_biomart_405_error("HTTP 405 Method Not Allowed."))
  expect_true(is_biomart_405_error("method not allowed"))
  expect_false(is_biomart_405_error("HTTP 500 Internal Server Error"))
  expect_false(is_biomart_405_error("Timeout was reached"))
})

test_that("GET transport sends the query as URL parameter (not as body)", {
  skip_if_not_installed("httr2")
  captured <- NULL
  testthat::local_mocked_bindings(
    req_perform = function(req, ...) { captured <<- req; httr2::response(status_code = 200, body = charToRaw("ok")) },
    .package = "httr2"
  )
  out <- biomart_submit_query_get("https://example.org/biomart/martservice", "<Query/>", list())
  expect_equal(out, "ok")
  expect_equal(captured$method %||% httr2::req_get_method(captured), "GET")
  expect_match(captured$url, "query=")
  expect_null(captured$body)
})

test_that("enable_biomart_get_transport patches biomaRt once and is idempotent", {
  skip_if_not_installed("biomaRt")
  old <- biomaRt:::.submitQueryXML
  on.exit({ utils::assignInNamespace(".submitQueryXML", old, ns = "biomaRt"); options(osp.biomart_get_transport = NULL) })
  options(osp.biomart_get_transport = NULL)
  expect_message(first <- enable_biomart_get_transport(), "switched biomaRt queries to GET")
  expect_true(first)
  expect_identical(body(biomaRt:::.submitQueryXML), body(biomart_submit_query_get))
  expect_false(enable_biomart_get_transport())
})

test_that("is_biomart_http2_error recognises HTTP/2 stream failures only", {
  expect_true(is_biomart_http2_error("Stream error in the HTTP/2 framing layer [apr2022.archive.ensembl.org]"))
  expect_true(is_biomart_http2_error("HTTP/2 stream 0 was not closed cleanly: INTERNAL_ERROR (err 2)"))
  expect_false(is_biomart_http2_error("HTTP 500 Internal Server Error."))
  expect_false(is_biomart_http2_error("HTTP 405 Method Not Allowed."))
})
