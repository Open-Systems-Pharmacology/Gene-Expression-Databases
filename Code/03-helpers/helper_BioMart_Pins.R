# Single source of truth for the pinned Ensembl BioMart datasets.
#
# Used by PrepareBioMarts() (download), by compute_biomart_cache_key() (cache fingerprint) and by
# Code/05-utilities/validate_biomart_version_guards.R (version guard check). Changing a dataset, a host or an
# expected assembly here invalidates the BioMart cache automatically.
#
# A pin is only valid if the gene IDs of the pinned assembly match the gene IDs of the Bgee release used
# (see BGEE_16_MIGRATION.md; measured 2026-12-08 for Bgee 16.0):
#   Dog ROS_Cfam_1.0 100 %, Chicken GRCg7b 100 %, Rat mRatBN7.2 (Ensembl 105-112 archives) 100 %,
#   Sheep Oar_v3.1 (archives apr2022/oct2022/may2024) 100 %, Cat Felis_catus_9.0 (apr2022) 100 %,
#   Cattle: Bgee 16.0 uses a newer annotation than any reachable BioMart; ARS-UCD2.0 matches 80 %.
# `hosts` are tried in order; NA means the biomaRt default host. `expected` is a regular expression
# for the dataset's assembly name as listed by BioMart.

# Hosts that serve the current Ensembl release
BIOMART_CURRENT_HOSTS <- c(
  NA_character_,
  "https://www.ensembl.org",
  "https://useast.ensembl.org",
  "https://uswest.ensembl.org",
  "https://asia.ensembl.org"
)

get_biomart_entries <- function() {
  pin <- function(species, dataset, hosts, expected) {
    list(species = species, dataset = dataset, hosts = hosts, expected = expected)
  }
  entries <- list(
    pin("Cat", "fcatus_gene_ensembl",
        c("https://apr2022.archive.ensembl.org", "https://www.ensembl.org"),
        "^Felis_catus_9\\.0$"),
    pin("Cattle", "btaurus_gene_ensembl",
        c("https://www.ensembl.org", "https://sep2025.archive.ensembl.org"),
        "^ARS-UCD2\\.0$"),
    pin("Chicken", "ggallus_gene_ensembl",
        c(NA_character_, "https://www.ensembl.org", "https://oct2022.archive.ensembl.org"),
        "^bGalGal1\\.mat\\.broiler\\.GRCg7b$"),
    pin("Dog", "clfamiliaris_gene_ensembl",
        c(NA_character_, "https://www.ensembl.org", "https://sep2025.archive.ensembl.org"),
        "^ROS_Cfam_1\\.0$"),
    pin("Goat", "chircus_gene_ensembl",
        BIOMART_CURRENT_HOSTS,
        "^ARS1$"),
    pin("Guineapig", "cporcellus_gene_ensembl",
        c("https://may2025.archive.ensembl.org", "https://www.ensembl.org"),
        "^Cavpor3\\.0$"),
    pin("Horse", "ecaballus_gene_ensembl",
        BIOMART_CURRENT_HOSTS,
        "^EquCab3\\.0$"),
    pin("Human", "hsapiens_gene_ensembl",
        BIOMART_CURRENT_HOSTS,
        "^GRCh38\\.p14$"),
    pin("Minipig", "sscrofa_gene_ensembl",
        BIOMART_CURRENT_HOSTS,
        "^Sscrofa11\\.1$"),
    pin("Monkey_fascicularis", "mfascicularis_gene_ensembl",
        BIOMART_CURRENT_HOSTS,
        "^Macaca_fascicularis_6\\.0$"),
    pin("Monkey_mulatta", "mmulatta_gene_ensembl",
        BIOMART_CURRENT_HOSTS,
        "^Mmul_10$"),
    pin("Monkey_PigTailed", "mnemestrina_gene_ensembl",
        BIOMART_CURRENT_HOSTS,
        "^Mnem_1\\.0$"),
    pin("Mouse", "mmusculus_gene_ensembl",
        BIOMART_CURRENT_HOSTS,
        "^GRCm39$"),
    pin("Rabbit", "ocuniculus_gene_ensembl",
        BIOMART_CURRENT_HOSTS,
        "^OryCun2\\.0$"),
    pin("Rat", "rnorvegicus_gene_ensembl",
        c("https://jul2023.archive.ensembl.org", "https://oct2022.archive.ensembl.org", "https://feb2023.archive.ensembl.org", "https://apr2022.archive.ensembl.org", "https://jul2022.archive.ensembl.org", "https://jan2024.archive.ensembl.org", "https://may2024.archive.ensembl.org"),
        "^mRatBN7\\.2$"),
    pin("Sheep", "oaries_gene_ensembl",
        c("https://oct2022.archive.ensembl.org", "https://apr2022.archive.ensembl.org", "https://may2024.archive.ensembl.org"),
        "^Oar_v3\\.1$"),
    pin("Turkey", "mgallopavo_gene_ensembl",
        BIOMART_CURRENT_HOSTS,
        "^Turkey_5\\.1$"),
    pin("Zebrafish", "drerio_gene_ensembl",
        c("https://oct2024.archive.ensembl.org", "https://www.ensembl.org"),
        "^GRCz11$")
  )
  stats::setNames(entries, vapply(entries, function(e) e$species, character(1)))
}
