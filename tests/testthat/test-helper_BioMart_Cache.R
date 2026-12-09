source(file.path(repo_root(), "Code", "03-helpers", "helper_BioMart_Cache.R"))

make_pin_tree <- function(lines) {
  root <- tempfile("pins-")
  dir.create(file.path(root, "Code", "01-biomart-prep"), recursive = TRUE)
  writeLines(lines, file.path(root, "Code", "01-biomart-prep", "PrepareBioMarts.R"))
  root
}
pins <- c(
  "# pinned BioMart configuration",
  "Dog = {",
  "  ensembl <- connect_ensembl_mart(",
  "    dataset = \"clfamiliaris_gene_ensembl\",",
  "    hosts = c(",
  "      \"https://may2021.archive.ensembl.org\",",
  "      \"https://www.ensembl.org\"",
  "    ),",
  "    expected_version_pattern = \"^CanFam3\\\\.1$\"",
  "  )",
  "}"
)

test_that("cache key changes when a host on a continuation line changes", {
  k1 <- compute_biomart_cache_key(make_pin_tree(pins))
  changed <- sub("may2021", "may2022", pins, fixed = TRUE)
  expect_false(identical(k1, compute_biomart_cache_key(make_pin_tree(changed))))
})

test_that("cache key reacts to dataset and version pattern, ignores comments", {
  k1 <- compute_biomart_cache_key(make_pin_tree(pins))
  expect_false(identical(k1, compute_biomart_cache_key(make_pin_tree(sub("CanFam3", "CanFam4", pins, fixed = TRUE)))))
  expect_false(identical(k1, compute_biomart_cache_key(make_pin_tree(sub("clfamiliaris", "cfamiliaris", pins, fixed = TRUE)))))
  edited_comment <- c(pins, "# see https://www.ensembl.org for details")
  edited_comment[1] <- "# another comment"
  expect_identical(k1, compute_biomart_cache_key(make_pin_tree(edited_comment)))
})

test_that("real PrepareBioMarts.R produces a stable non-empty key including all hosts", {
  k <- compute_biomart_cache_key(repo_root())
  expect_true(nzchar(k))
  expect_identical(k, compute_biomart_cache_key(repo_root()))
})

test_that("missing config yields empty key", {
  expect_identical(compute_biomart_cache_key(tempfile()), "")
})

test_that("species refresh decision: resume only with a verified key", {
  target <- c("Human", "Dog", "Rat")
  tabs <- c("Human_Annotations", "Human_ADME", "Dog_Annotations", "Dog_ADME")  # Rat missing
  expect_equal(biomart_species_to_refresh(target, tabs, "abc", "abc"), "Rat")           # verified: resume
  expect_equal(biomart_species_to_refresh(target, tabs, "", "abc"), target)             # no stored key
  expect_equal(biomart_species_to_refresh(target, tabs, "old", "abc"), target)          # outdated key
  expect_equal(biomart_species_to_refresh(target, tabs, "", ""), target)                # unreadable pins
  full <- c(tabs, "Rat_Annotations", "Rat_ADME")
  expect_equal(biomart_species_to_refresh(target, full, "old", "abc"), target)          # complete but stale
  expect_length(biomart_species_to_refresh(target, full, "abc", "abc"), 0)              # complete and verified
})

test_that("cache key round-trips through the metadata table", {
  conn <- DBI::dbConnect(RSQLite::SQLite(), ":memory:"); on.exit(DBI::dbDisconnect(conn))
  expect_identical(read_biomart_cache_key(conn, "meta", "k"), "")
  write_biomart_cache_key(conn, "meta", "k", "v1")
  write_biomart_cache_key(conn, "meta", "k", "v2")
  expect_identical(read_biomart_cache_key(conn, "meta", "k"), "v2")
})

test_that("clear_biomart_cache_key removes the stored key and tolerates a missing table", {
  conn <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(conn), add = TRUE)
  expect_false(clear_biomart_cache_key(conn, "meta", "k"))

  write_biomart_cache_key(conn, "meta", "k", "abc")
  expect_identical(read_biomart_cache_key(conn, "meta", "k"), "abc")
  clear_biomart_cache_key(conn, "meta", "k")
  expect_identical(read_biomart_cache_key(conn, "meta", "k"), "")

  # an interrupted refresh with changed pins leaves no valid key -> everything is refreshed
  expect_identical(
    biomart_species_to_refresh(c("Human", "Rat"), c("Human_Annotations", "Human_ADME"), "", "new"),
    c("Human", "Rat")
  )
})
