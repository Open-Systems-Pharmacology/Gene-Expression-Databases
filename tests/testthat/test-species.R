source(file.path(repo_root(), "Code", "03-helpers", "helper_Species.R"))

test_that("species table covers every pipeline species exactly once", {
  expect_setequal(SPECIES_INFO$specie, ALL_SPECIE)
  expect_false(anyDuplicated(SPECIES_INFO$specie) > 0)
  expect_false(anyNA(SPECIES_INFO))
})

test_that("lookup works and rejects unknown species", {
  expect_equal(get_species_latin("Dog"), "Canis_lupus_familiaris")
  expect_equal(get_species_dataset("Human"), "hsapiens_gene_ensembl")
  expect_error(get_species_latin("Yeti"), "Unsupported SPECIE")
  expect_error(get_species_latin(c("Dog", "Rat")), "Unsupported SPECIE")
})

test_that("datasets agree with the BioMart pins in PrepareBioMarts.R (no drift)", {
  src <- paste(readLines(file.path(repo_root(), "Code", "01-biomart-prep", "PrepareBioMarts.R"),
                         warn = FALSE), collapse = "\n")
  hits <- regmatches(src, gregexpr(
    "[A-Za-z_]+ = \\{\\s*ensembl <- connect_ensembl_mart\\(\\s*dataset = \"[^\"]+\"", src))[[1]]
  expect_gt(length(hits), 0)
  for (h in hits) {
    specie <- sub(" = .*", "", h)
    dataset <- sub(".*dataset = \"([^\"]+)\"", "\\1", h)
    expect_equal(get_species_dataset(specie), dataset, info = specie)
  }
})
