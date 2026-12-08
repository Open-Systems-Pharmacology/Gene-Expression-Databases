source(file.path(repo_root(), "Code", "03-helpers", "helper_DB_Connect.R"))

test_that("missing file errors and is NOT created", {
  p <- tempfile(fileext = ".expressionDB")
  expect_error(connect_existing_db(p), "not found")
  expect_false(file.exists(p))
})

test_that("empty and non-SQLite files are rejected", {
  empty <- tempfile(); file.create(empty)
  expect_error(preflight_check_db(empty), "empty")
  junk <- tempfile(); writeLines(rep("not a database at all", 3), junk)
  expect_error(preflight_check_db(junk), "not a SQLite")
  expect_error(preflight_check_db(tempdir()), "not found")
  expect_error(preflight_check_db(NA_character_), "single non-empty")
})

test_that("valid DB connects read-only and required tables are checked", {
  p <- tempfile(fileext = ".expressionDB")
  c0 <- DBI::dbConnect(RSQLite::SQLite(), p)
  DBI::dbWriteTable(c0, "tab_genes", data.frame(gene_id = 1))
  DBI::dbDisconnect(c0)
  conn <- connect_existing_db(p, required_tables = "tab_genes")
  expect_equal(nrow(DBI::dbReadTable(conn, "tab_genes")), 1)
  expect_error(DBI::dbWriteTable(conn, "x", data.frame(a = 1)))
  DBI::dbDisconnect(conn)
  expect_error(connect_existing_db(p, required_tables = c("tab_genes", "tab_nope")), "tab_nope")
  rw <- connect_existing_db(p, read_only = FALSE)
  DBI::dbWriteTable(rw, "x", data.frame(a = 1)); DBI::dbDisconnect(rw)
})
