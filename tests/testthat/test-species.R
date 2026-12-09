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

test_that("datasets agree with the BioMart pins in helper_BioMart_Pins.R (no drift)", {
  source(file.path(repo_root(), "Code", "03-helpers", "helper_BioMart_Pins.R"))
  entries <- get_biomart_entries()
  expect_gt(length(entries), 0)
  for (e in entries) {
    expect_equal(get_species_dataset(e$species), e$dataset, info = e$species)
  }
})
