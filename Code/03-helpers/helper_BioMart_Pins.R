# Single source of truth for the pinned Ensembl BioMart datasets, one pin table per Bgee release.
#
# Used by PrepareBioMarts() (download), by compute_biomart_cache_key() (cache fingerprint) and by
# Code/05-utilities/validate_biomart_version_guards.R (version guard check). Changing a dataset, a host or an
# expected assembly here invalidates the BioMart cache automatically.
#
# A pin is only valid if the gene IDs of the pinned assembly match the gene IDs of the Bgee release in use,
# so the pins are selected by `release` (the `RELEASE` of MakeAllDBs.R):
#   "15_2": assemblies of Bgee 15.2 (https://www.bgee.org/species/<taxon id>): Cat Felis_catus_9.0,
#     Cattle ARS-UCD1.2, Chicken GRCg6a, Dog CanFam3.1, Rat Rnor_6.0.
#     All other species keep the hosts of the previous pipeline (current Ensembl or the dated archive).
#     Ensembl has retired its archives before release 105 (may2021 now redirects to the archive overview, the
#     oldest archive is dec2021). CanFam3.1 and Rnor_6.0 are Ensembl <= 104 assemblies and may therefore not
#     be reachable any more: the version guard then fails loudly instead of silently using another assembly.
#     Pins marked "unverified" could not be checked live (archive timeouts, 2026-12-10).
#   "16_0": measured 2026-12-08 for Bgee 16.0 (see BGEE_16_MIGRATION.md):
#     Dog ROS_Cfam_1.0 100 %, Chicken GRCg7b 100 %, Rat mRatBN7.2 (Ensembl 105-112 archives) 100 %,
#     Sheep Oar_v3.1 (archives apr2022/oct2022/may2024) 100 %, Cat Felis_catus_9.0 (apr2022) 100 %,
#     Cattle: Bgee 16.0 uses a newer annotation than any reachable BioMart; ARS-UCD2.0 matches 80 %.
# `hosts` are tried in order; NA means the biomaRt default host. `expected` is a regular expression
# for the dataset's assembly name as listed by BioMart.

BIOMART_DEFAULT_RELEASE <- "15_2"
BIOMART_RELEASES <- c("15_2", "16_0")

# Hosts that serve the current Ensembl release
BIOMART_CURRENT_HOSTS <- c(
  NA_character_,
  "https://www.ensembl.org",
  "https://useast.ensembl.org",
  "https://uswest.ensembl.org",
  "https://asia.ensembl.org"
)

# Where Bgee 15.2 uses another genome assembly than Bgee 16.0
BIOMART_PINS_15_2 <- list(
  Cat = list(species = "Cat", dataset = "fcatus_gene_ensembl",
             hosts = "https://apr2022.archive.ensembl.org",
             expected = "^Felis_catus_9\\.0$"),
  Cattle = list(species = "Cattle", dataset = "btaurus_gene_ensembl",
                hosts = "https://jul2023.archive.ensembl.org", # unverified
                expected = "^ARS-UCD1\\.2$"),
  Chicken = list(species = "Chicken", dataset = "ggallus_gene_ensembl",
                 hosts = "https://apr2022.archive.ensembl.org",
                 expected = "^GRCg6a$"),
  Dog = list(species = "Dog", dataset = "clfamiliaris_gene_ensembl",
             hosts = c("https://may2021.archive.ensembl.org",
                       "https://dec2021.archive.ensembl.org"), # unverified
             expected = "^CanFam3\\.1$"),
  Rat = list(species = "Rat", dataset = "rnorvegicus_gene_ensembl",
             hosts = c("https://may2021.archive.ensembl.org",
                       "https://dec2021.archive.ensembl.org"), # unverified
             expected = "^Rnor_6\\.0$"),
  Sheep = list(species = "Sheep", dataset = "oaries_gene_ensembl",
               hosts = c(NA_character_, "https://www.ensembl.org"),
               expected = "^ARS-UI_Ramb_v3\\.0$")
)

get_biomart_entries <- function(release = BIOMART_DEFAULT_RELEASE) {
  if (!release %in% BIOMART_RELEASES) {
    stop("No BioMart pins defined for Bgee release '", release, "'. Known: ",
         paste(BIOMART_RELEASES, collapse = ", "), call. = FALSE)
  }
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
  names(entries) <- vapply(entries, function(e) e$species, character(1))
  if (identical(release, "15_2")) {
    entries[names(BIOMART_PINS_15_2)] <- BIOMART_PINS_15_2
  }
  return(entries)
}
