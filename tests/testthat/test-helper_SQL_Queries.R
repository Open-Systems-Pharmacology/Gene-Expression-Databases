test_that("get_proteins_by_name matches exactly and flags has_data", {
  conn <- make_fixture_conn(); on.exit(DBI::dbDisconnect(conn))
  res <- get_proteins_by_name(c("CYP3A4", "NODATA"), conn)
  expect_equal(sort(res$gene_id), c(1, 3))
  expect_equal(res$has_data[res$gene_id == 1], 1L)
  expect_equal(res$has_data[res$gene_id == 3], 0L)
  expect_equal(res$symbol[res$gene_id == 1], "CYP3A4")
  expect_equal(res$matched_name_type[res$gene_id == 1], "SYMBOL")
  # matching works across naming conventions and reports which one was hit
  by_id <- get_proteins_by_name(c("ENSG1", "Cytochrome 3A4"), conn)
  expect_equal(by_id$matched_name_type, "GENE_ID,OFFICIAL_FULL_NAME")
  expect_equal(by_id$gene_id_str, "ENSG1")
  # partial names must not match
  expect_equal(nrow(get_proteins_by_name("CYP3", conn)), 0)
})

test_that("get_proteins_by_name handles no match with typed has_data", {
  conn <- make_fixture_conn(); on.exit(DBI::dbDisconnect(conn))
  res <- get_proteins_by_name("DOES_NOT_EXIST", conn)
  expect_equal(nrow(res), 0)
  expect_type(res$has_data, "integer")
})

test_that("get_expression_data_by_gene_id keeps records without age info", {
  conn <- make_fixture_conn(); on.exit(DBI::dbDisconnect(conn))
  res <- get_expression_data_by_gene_id(1, conn)
  expect_equal(nrow(res), 2)
  expect_true(is.na(res$age_min[res$tissue == "kidney"]))
  expect_equal(res$age_min[res$tissue == "liver"], 20)
  expect_equal(res$norm_value[res$tissue == "liver"], (5 / 100) / 2)
})

test_that("age filter drops out-of-range ages but keeps NA-age records", {
  conn <- make_fixture_conn(); on.exit(DBI::dbDisconnect(conn))
  inside <- get_expression_data_by_gene_id(1, conn, ages_min = 18, ages_max = 65)
  expect_equal(nrow(inside), 2)
  outside <- get_expression_data_by_gene_id(1, conn, ages_min = 50, ages_max = 65)
  expect_equal(outside$tissue, "kidney")
})

test_that("records_filter and unit_filter work", {
  conn <- make_fixture_conn(); on.exit(DBI::dbDisconnect(conn))
  res <- get_expression_data_by_gene_id(1, conn, records_filter = "GTEx")
  expect_equal(res$data_base_rec_id, "Other_2")
  expect_equal(nrow(get_expression_data_by_gene_id(1, conn, unit_filter = "RPKM")), 0)
})

test_that("get_hint returns empty string when missing", {
  conn <- make_fixture_conn(); on.exit(DBI::dbDisconnect(conn))
  DBI::dbWriteTable(conn, "tab_tissue_hint", data.frame(tissue = "liver", INFORMATION = "Liver info"))
  expect_equal(get_hint(conn, "tab_tissue_hint", "tissue", "liver"), "Liver info")
  expect_equal(get_hint(conn, "tab_tissue_hint", "tissue", "none"), "")
})

test_that("get_database_rec_properties returns property strings", {
  conn <- make_fixture_conn(); on.exit(DBI::dbDisconnect(conn))
  DBI::dbWriteTable(conn, "tab_database_rec_properties", data.frame(
    data_base = "Bgee", data_base_rec_id = "GTEx_1", PROPERTY = "k", PROPERTY_VALUE = "v"))
  expect_equal(get_database_rec_properties(conn, "Bgee", "GTEx_1"), "k: v")
})

test_that("validate_query errors on missing columns", {
  conn <- make_fixture_conn(); on.exit(DBI::dbDisconnect(conn))
  expect_silent(validate_query(conn, "tab_genes", "gene_id"))
  expect_error(validate_query(conn, "tab_genes", "nope"), "Missing columns")
})
