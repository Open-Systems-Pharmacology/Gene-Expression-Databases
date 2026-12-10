PharmaSpecies <- c(
  "Mouse", "Rat", "Rabbit", "Guineapig", "Dog", "Minipig",
  "Monkey_mulatta", "Monkey_fascicularis", "Monkey_PigTailed"
)

AnimalHealthSpecies <- c(
  "Cattle", "Horse", "Cat", "Chicken",
  "Goat", "Sheep", "Turkey", "Zebrafish"
)

ALL_SPECIE <- c("Human", PharmaSpecies, AnimalHealthSpecies)

# Single source of truth for species -> Latin name (Bgee) and Ensembl BioMart dataset.
# The BioMart host/version pins stay in PrepareBioMarts.R; tests/testthat checks that
# the dataset names there agree with this table.
SPECIES_INFO <- as.data.frame(matrix(c(
  "Human", "Homo_sapiens", "hsapiens_gene_ensembl",
  "Mouse", "Mus_musculus", "mmusculus_gene_ensembl",
  "Rat", "Rattus_norvegicus", "rnorvegicus_gene_ensembl",
  "Rabbit", "Oryctolagus_cuniculus", "ocuniculus_gene_ensembl",
  "Guineapig", "Cavia_porcellus", "cporcellus_gene_ensembl",
  "Dog", "Canis_lupus_familiaris", "clfamiliaris_gene_ensembl",
  "Minipig", "Sus_scrofa", "sscrofa_gene_ensembl",
  "Monkey_mulatta", "Macaca_mulatta", "mmulatta_gene_ensembl",
  "Monkey_fascicularis", "Macaca_fascicularis", "mfascicularis_gene_ensembl",
  "Monkey_PigTailed", "Macaca_nemestrina", "mnemestrina_gene_ensembl",
  "Cattle", "Bos_taurus", "btaurus_gene_ensembl",
  "Horse", "Equus_caballus", "ecaballus_gene_ensembl",
  "Cat", "Felis_catus", "fcatus_gene_ensembl",
  "Chicken", "Gallus_gallus", "ggallus_gene_ensembl",
  "Goat", "Capra_hircus", "chircus_gene_ensembl",
  "Sheep", "Ovis_aries", "oaries_gene_ensembl",
  "Turkey", "Meleagris_gallopavo", "mgallopavo_gene_ensembl",
  "Zebrafish", "Danio_rerio", "drerio_gene_ensembl"
), ncol = 3, byrow = TRUE, dimnames = list(NULL, c("specie", "specie_lat", "dataset"))),
stringsAsFactors = FALSE)

get_species_info <- function(SPECIE) {
  row <- SPECIES_INFO[SPECIES_INFO$specie == SPECIE, , drop = FALSE]
  if (length(SPECIE) != 1 || nrow(row) != 1) {
    stop("Unsupported SPECIE '", paste(SPECIE, collapse = ","), "'. Must be one of: ",
         paste(SPECIES_INFO$specie, collapse = ", "), call. = FALSE)
  }
  row
}
get_species_latin <- function(SPECIE) get_species_info(SPECIE)$specie_lat
get_species_dataset <- function(SPECIE) get_species_info(SPECIE)$dataset
