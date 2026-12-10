source(file.path(repo_root(), "Code", "03-helpers", "helper_SQL_Commands.R"))
source(file.path(repo_root(), "Code", "03-helpers", "helper_Age.R"))

test_that("write_tab writes with registered column types and overwrites", {
  conn <- DBI::dbConnect(RSQLite::SQLite(), ":memory:"); on.exit(DBI::dbDisconnect(conn))
  tab <- CREATE_TABLE$TAB[1]
  types <- CREATE_TABLE$TYPE[CREATE_TABLE$TAB == tab][[1]]
  df <- as.data.frame(setNames(replicate(length(types), "x", simplify = FALSE), names(types)))
  write_tab(conn, tab, df)
  write_tab(conn, tab, rbind(df, df))  # overwrite, not append
  expect_equal(nrow(DBI::dbReadTable(conn, tab)), 2)
  write_tab(conn, "custom", data.frame(a = 1L), field_types = c(a = "bigint"))
  expect_equal(DBI::dbReadTable(conn, "custom")$a, 1L)
})

test_that("strip_quotes removes double quotes from the given columns only", {
  conn <- DBI::dbConnect(RSQLite::SQLite(), ":memory:"); on.exit(DBI::dbDisconnect(conn))
  DBI::dbWriteTable(conn, "t", data.frame(a = c('"x"', 'y"z'), b = c('"keep"', '"keep"')))
  strip_quotes(conn, "t", "a")
  res <- DBI::dbReadTable(conn, "t")
  expect_equal(res$a, c("x", "yz"))
  expect_equal(res$b, c('"keep"', '"keep"'))
  strip_quotes(conn, "t", c("a", "b"))
  expect_equal(DBI::dbReadTable(conn, "t")$b, c("keep", "keep"))
})

test_that("age helpers parse stage strings", {
  expect_equal(age_decade_max(c("SECOND DECADE", "TENTH DECADE", "3 WEEK", NA)), c(20, 100, 0, 0))
  expect_equal(normalize_age_text(c("FIRST MONTH", "NINTH MONTH", "DAY 12", "ADULT")),
               c("1", "9", "12 DAY", "ADULT"))
  expect_equal(age_start_in_years(c("73 DAY", "52 WEEK", "6 MONTH", "5 YEAR", "ADULT", NA)),
               c(73 / 365, 1, 0.5, 5, 0, 0))
})
