source(file.path(repo_root(), "Code", "03-helpers", "helper_BioMart_Cache.R"))
source(file.path(repo_root(), "Code", "03-helpers", "helper_Species.R"))

source(file.path(repo_root(), "Code", "03-helpers", "helper_BioMart_Pins.R"))

test_that("cache key changes when any host, dataset or expected assembly of a pin changes", {
  entries <- get_biomart_entries()
  k1 <- compute_biomart_cache_key(entries)

  # a host in the middle of the list (not just the first one)
  changed <- entries
  changed$Rat$hosts[3] <- "https://example.archive.ensembl.org"
  expect_false(identical(k1, compute_biomart_cache_key(changed)))

  changed <- entries
  changed$Dog$dataset <- "cfamiliaris_gene_ensembl"
  expect_false(identical(k1, compute_biomart_cache_key(changed)))

  changed <- entries
  changed$Dog$expected <- sub("ROS_Cfam_1", "CanFam3", changed$Dog$expected, fixed = TRUE)
  expect_false(identical(k1, compute_biomart_cache_key(changed)))

  # the NA default host is part of the key
  changed <- entries
  changed$Human$hosts[1] <- "https://www.ensembl.org"
  expect_false(identical(k1, compute_biomart_cache_key(changed)))
})

test_that("cache key is stable and independent of entry order", {
  entries <- get_biomart_entries()
  k <- compute_biomart_cache_key(entries)
  expect_true(nzchar(k))
  expect_identical(k, compute_biomart_cache_key(get_biomart_entries()))
  expect_identical(k, compute_biomart_cache_key(rev(entries)))
})

test_that("cache key covers the processing code, not only the pins", {
  src <- tempfile(fileext = ".R"); on.exit(unlink(src), add = TRUE)
  writeLines(c("# header", "attrs <- c(\"ensembl_gene_id\", \"start_position\")",
               "ADMEgene <- c(\"^CYP\", \"^UGT\")"), src)
  k <- compute_biomart_cache_key(processing_files = src)
  expect_false(identical(k, compute_biomart_cache_key()))

  # downloaded attributes changed
  writeLines(c("# header", "attrs <- c(\"ensembl_gene_id\", \"end_position\")",
               "ADMEgene <- c(\"^CYP\", \"^UGT\")"), src)
  expect_false(identical(k, compute_biomart_cache_key(processing_files = src)))

  # ADME pattern list changed
  writeLines(c("# header", "attrs <- c(\"ensembl_gene_id\", \"start_position\")",
               "ADMEgene <- c(\"^CYP\", \"^UGT\", \"^SULT\")"), src)
  expect_false(identical(k, compute_biomart_cache_key(processing_files = src)))

  # comments, blank lines and indentation do not matter
  writeLines(c("# another header", "", "attrs   <-  c(\"ensembl_gene_id\", \"start_position\")",
               "  # note", "ADMEgene <- c(\"^CYP\", \"^UGT\")"), src)
  expect_identical(k, compute_biomart_cache_key(processing_files = src))

  expect_error(compute_biomart_cache_key(processing_files = file.path(tempdir(), "missing.R")),
               "not found")
})

test_that("empty pin list yields empty key", {
  expect_identical(compute_biomart_cache_key(list()), "")
})

test_that("pin table is complete and consistent with the species table", {
  entries <- get_biomart_entries()
  expect_setequal(names(entries), ALL_SPECIE)
  for (e in entries) {
    expect_identical(e$dataset, get_species_dataset(e$species))
    expect_type(e$hosts, "character")
    expect_gt(length(e$hosts), 0)
    expect_no_error(grepl(e$expected, "x"))
  }
  # Bgee 16.0 assemblies that motivated the re-pinning (BGEE_16_MIGRATION.md)
  expect_match("ROS_Cfam_1.0", entries$Dog$expected)
  expect_match("mRatBN7.2", entries$Rat$expected)
  expect_match("Oar_v3.1", entries$Sheep$expected)
  expect_false(any(grepl("may2021", unlist(lapply(entries, function(e) e$hosts)))))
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
