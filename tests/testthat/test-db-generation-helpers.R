source(file.path(repo_root(), "Code", "03-helpers", "helper_SQL_Commands.R"))
source(file.path(repo_root(), "Code", "03-helpers", "helper_Age.R"))
source(file.path(repo_root(), "Code", "03-helpers", "helper_DB_Checks.R"))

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
               c("1 MONTH", "9 MONTH", "12 DAY", "ADULT"))
  expect_equal(age_start_in_years(c("73 DAY", "52 WEEK", "6 MONTH", "5 YEAR", "ADULT", NA)),
               c(73 / 365, 1, 0.5, 5, 0, 0))
})

test_that("gestation months and trimesters are parsed into prenatal ranges", {
  ages <- c("FIRST MONTH OF GESTATION (COW)", "SECOND MONTH OF GESTATION (COW)", "SIXTH MONTH OF GESTATION (COW)",
            "THIRD TRIMESTER OF GESTATION (COW)")
  key <- normalize_age_text(ages)
  expect_equal(key[1], "0 MONTH OF GESTATION (COW)")
  start <- age_start_in_years(key)
  span <- age_span_years(key)
  expect_equal(start, c(0, 1, 5, 6) / 12)
  expect_equal(span, c(1, 1, 1, 3) / 12)
  # counted back from birth (-9/12) as done in GeneratePKsimDB()
  expect_equal(-9 / 12 + start, c(-9, -8, -4, -3) / 12)
  expect_equal(-9 / 12 + start + span, c(-8, -7, -3, 0) / 12)
  # post-natal stages are point values
  expect_equal(age_span_years(c("17-MONTH-OLD STAGE (COW)", "SECOND DECADE STAGE (HUMAN)")), c(0, 0))
})

test_that("check_pksim_db reports unmapped tissues, unparsed ages and orphan records", {
  conn <- DBI::dbConnect(RSQLite::SQLite(), ":memory:"); on.exit(DBI::dbDisconnect(conn))
  DBI::dbWriteTable(conn, "tab_expression_data_tissues", data.frame(tissue = c("LIVER", "UVEA"), information = "Organ"))
  DBI::dbWriteTable(conn, "tab_container_tissue", data.frame(container = "Liver", tissue = "LIVER"))
  DBI::dbWriteTable(conn, "tab_expression_data_ages", data.frame(
    age_id = 1:4, age = c("17-MONTH-OLD STAGE (COW)", "PRIME ADULT STAGE", "9TH WEEK POST-FERTILIZATION STAGE", "2-YEAR-OLD STAGE"),
    age_min = c(0, 0, -0.58, 2), age_max = c(0, 0, -0.58, 2)))
  DBI::dbWriteTable(conn, "tab_expression_data_records", data.frame(
    data_source_id = 1:2, tissue = c("UVEA", "LIVER"), age_id = c(1L, 99L)))
  expect_warning(res <- check_pksim_db(conn, "Test"), "no container", fixed = FALSE)
  res <- suppressWarnings(check_pksim_db(conn, "Test"))
  expect_equal(res$unmapped_tissues$tissue, "UVEA")
  expect_equal(res$unmapped_tissues$records, 1)
  expect_equal(res$unparsed_ages$age, "17-MONTH-OLD STAGE (COW)")  # PRIME ADULT STAGE has no number: not flagged
  expect_equal(res$orphan_records$reference, "age_id")
  # clean database: no warning
  DBI::dbExecute(conn, "DELETE FROM tab_expression_data_tissues WHERE tissue = 'UVEA'")
  DBI::dbExecute(conn, "DELETE FROM tab_expression_data_records")
  DBI::dbExecute(conn, "UPDATE tab_expression_data_ages SET age_min = 1.4, age_max = 1.4 WHERE age_id = 1")
  expect_no_warning(check_pksim_db(conn, "Test"))
})
