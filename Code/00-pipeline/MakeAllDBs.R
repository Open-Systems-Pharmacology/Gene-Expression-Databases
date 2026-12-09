# Preparations to run the script ###
# (no rm(list = ls()): do not wipe the caller's workspace when this script is source()'d)
# set working and export directory
setwd(here::here())
PATH <- getwd()

# define release version
RELEASE <- "16_0"

# load dependency functions ####
# support function that builds the Bgee organ/age lookup tables (definition only)
source(paste0(PATH, "/Code/03-helpers/helper_All_Bgee_organs.R"))
source(paste0(PATH, "/Code/03-helpers/helper_SQL_Commands.R"))
source(paste0(PATH, "/Code/03-helpers/helper_Species.R"))
source(paste0(PATH, "/Code/03-helpers/helper_Age.R"))
source(paste0(PATH, "/Code/03-helpers/helper_DB_Checks.R"))
source(paste0(PATH, "/Code/03-helpers/helper_BioMart_Pins.R"))
source(paste0(PATH, "/Code/03-helpers/helper_BioMart_Cache.R"))
source(paste0(PATH, "/Code/03-helpers/helper_BioMart_Transport.R"))
source(paste0(PATH, "/Code/01-biomart-prep/PrepareBioMarts.R"))
source(paste0(PATH, "/Code/02-db-generation/GeneratePKsimDB.R")) # Main code

# set timeout to enable download of large files ####
# is needed to allow download of large data sets
options(timeout = 60 * 60 * 2)  # 2 hours — sufficient for large Bgee downloads

# Fail fast: the compression step at the end of the pipeline needs bash ####
if (.Platform$OS.type == "windows" &&
    system("bash --version", ignore.stdout = TRUE, ignore.stderr = TRUE) != 0L) {
  stop(
    "bash is not available on PATH. Install Git for Windows (https://gitforwindows.org/) ",
    "or WSL and make sure 'bash' is accessible before running this pipeline."
  )
}

# Number of parallel workers: never exceed the available cores (each job is RAM hungry,
# oversubscription makes the whole pipeline slower) ####
n_workers <- function(n_jobs) {
  max(1L, min(as.integer(n_jobs), parallel::detectCores(logical = FALSE), na.rm = TRUE))
}

# depending on your system you might need to set a proxy to enable data download
# Sys.setenv("http_proxy" = "http://PROXY:PORT")
# Sys.setenv("ftp_proxy" = "http://PROXY:PORT")

# Build Bgee organ/age lookup tables (BgeeOrgans.txt, BgeeAges.txt) ####
# These are cached in BgeeDBs/ and only need rebuilding when the Bgee release changes.
build_bgee_lookup_tables(PATH)

# Get gene annotation information ####
# Human information needs to be added first,
# is the basis for gene homology of other species
biomart_db <- file.path(PATH, "BioMarts", "All_Species_BioMarts.DB")
biomart_cache_metadata_table <- "tab_biomart_cache_metadata"
biomart_cache_key_name <- "pinned_config_md5"

expected_tables <- c(
  paste0(ALL_SPECIE, "_Annotations"),
  paste0(ALL_SPECIE, "_ADME")
)
biomart_cache_complete <- FALSE
existing_tables <- character(0)
current_biomart_cache_key <- compute_biomart_cache_key(
  processing_files = paste0(PATH, "/Code/01-biomart-prep/PrepareBioMarts.R")
)
stored_biomart_cache_key <- ""
has_expected_tables <- FALSE

if (file.exists(biomart_db)) {
  biomart_conn <- DBI::dbConnect(RSQLite::SQLite(), biomart_db, synchronous = NULL)
  tryCatch({
    existing_tables <- DBI::dbListTables(biomart_conn)
    has_expected_tables <- all(expected_tables %in% existing_tables)
    # always read the stored key: a partial cache may only be resumed if its key is verified
    stored_biomart_cache_key <- read_biomart_cache_key(
      biomart_conn,
      biomart_cache_metadata_table,
      biomart_cache_key_name
    )
  }, finally = try(DBI::dbDisconnect(biomart_conn), silent = TRUE))
}

biomart_cache_complete <- has_expected_tables &&
  nzchar(current_biomart_cache_key) &&
  identical(stored_biomart_cache_key, current_biomart_cache_key)

if (biomart_cache_complete) {
  message("BioMart cache already complete for all species; skipping PrepareBioMarts().")
} else {
  target_species <- c("Human", PharmaSpecies, AnimalHealthSpecies)
  species_to_refresh <- biomart_species_to_refresh(
    target_species, existing_tables, stored_biomart_cache_key, current_biomart_cache_key
  )
  message("Refreshing BioMart annotations for: ", paste(species_to_refresh, collapse = ", "))

  # Invalidate a stale key before any table is overwritten (see clear_biomart_cache_key())
  if (nzchar(stored_biomart_cache_key) && !identical(stored_biomart_cache_key, current_biomart_cache_key)) {
    biomart_conn <- DBI::dbConnect(RSQLite::SQLite(), biomart_db, synchronous = NULL)
    tryCatch(
      clear_biomart_cache_key(biomart_conn, biomart_cache_metadata_table, biomart_cache_key_name),
      finally = try(DBI::dbDisconnect(biomart_conn), silent = TRUE)
    )
  }

  for (Specie in species_to_refresh) {
    PrepareBioMarts(SPECIE = Specie)
  }

  if (nzchar(current_biomart_cache_key) && file.exists(biomart_db)) {
    biomart_conn <- DBI::dbConnect(RSQLite::SQLite(), biomart_db, synchronous = NULL)
    tryCatch({
      write_biomart_cache_key(
        biomart_conn,
        biomart_cache_metadata_table,
        biomart_cache_key_name,
        current_biomart_cache_key
      )
    }, finally = try(DBI::dbDisconnect(biomart_conn), silent = TRUE))
  }
}

# make PKsimDB for pharmacological species and their ADME genes ####
# run with foreach in parallel
library(foreach)
cl <- parallel::makePSOCKcluster(n_workers(length(PharmaSpecies)))
doParallel::registerDoParallel(cl, cores = n_workers(length(PharmaSpecies)))
# the cluster is stopped explicitly, also if a worker fails
tryCatch({
foreach::foreach(
  mol = seq_along(PharmaSpecies),
  .export = c("PharmaSpecies", "RELEASE", "PATH",
              "GeneratePKsimDB", "ALL_SPECIE",
              "SPECIES_INFO", "get_species_info", "get_species_latin",
              "CREATE_TABLE", "VIEW_TABLE", "INDIZES",
              "write_tab", "strip_quotes", ".DECADE_MAX", ".AGE_TEXT_REPLACEMENTS",
              ".AGE_UNIT_DIVISOR", "age_decade_max", "normalize_age_text",
              "age_start_in_years", "age_span_years", "check_pksim_db"),
  .packages = c("DBI", "RSQLite", "dplyr", "BgeeDB",
                "biomaRt", "tibble", "readr",
                "tidyr", "tidyselect", "stringr",
                "rlang", "here")
) %dopar% {
  Specie <- PharmaSpecies[mol]
  # for (Specie in PharmaSpecies) {
  GeneratePKsimDB(
    SPECIE = Specie,
    COMPUTE_IN_RAM = TRUE,
    ADME_ONLY = TRUE,
    RELEASE = RELEASE
  )
  GeneratePKsimDB(
    SPECIE = Specie,
    COMPUTE_IN_RAM = TRUE,
    ADME_ONLY = FALSE,
    RELEASE = RELEASE
  )
}
}, finally = parallel::stopCluster(cl))
# run with foreach in parallel
library(foreach)
# make PKsimDB for animal health species and their ADME genes ####
cl <- parallel::makePSOCKcluster(n_workers(length(AnimalHealthSpecies)))
doParallel::registerDoParallel(cl, cores = n_workers(length(AnimalHealthSpecies)))
# the cluster is stopped explicitly, also if a worker fails
tryCatch({
foreach::foreach(
  mol = seq_along(AnimalHealthSpecies),
  .export = c("AnimalHealthSpecies", "RELEASE", "PATH",
              "GeneratePKsimDB", "ALL_SPECIE",
              "SPECIES_INFO", "get_species_info", "get_species_latin",
              "CREATE_TABLE", "VIEW_TABLE", "INDIZES",
              "write_tab", "strip_quotes", ".DECADE_MAX", ".AGE_TEXT_REPLACEMENTS",
              ".AGE_UNIT_DIVISOR", "age_decade_max", "normalize_age_text",
              "age_start_in_years", "age_span_years", "check_pksim_db"),
  .packages = c("DBI", "RSQLite", "dplyr", "BgeeDB",
                "biomaRt", "tibble", "readr",
                "tidyr", "tidyselect", "stringr",
                "rlang", "here")
) %dopar% {
  Specie <- AnimalHealthSpecies[mol]
  # for (Specie in AnimalHealthSpecies) {
  GeneratePKsimDB(
    SPECIE = Specie,
    COMPUTE_IN_RAM = TRUE,
    ADME_ONLY = TRUE,
    RELEASE = RELEASE
  )
  GeneratePKsimDB(
    SPECIE = Specie,
    COMPUTE_IN_RAM = TRUE,
    ADME_ONLY = FALSE,
    RELEASE = RELEASE
  )
}
}, finally = parallel::stopCluster(cl))

# Make databases for human  ####
GeneratePKsimDB(SPECIE = "Human", COMPUTE_IN_RAM = TRUE, ADME_ONLY = TRUE,  RELEASE = RELEASE)
GeneratePKsimDB(SPECIE = "Human", COMPUTE_IN_RAM = TRUE, ADME_ONLY = FALSE, RELEASE = RELEASE)

# Compress ADME Databases for upload
system("bash Code/05-utilities/helper_compress_DBs.sh")

# Run technical validation that data from Bgee is correctly transfered to PK-Sim DB
source(paste0(PATH, "/Code/04-qualification/level1-technical-validation/Qualification_BgeeDB_2_PKSimDB.R"))

# Run comparison between previous and new expression profiles of ADME genes in OSP-Model-Library
source(paste0(PATH, "/Code/04-qualification/level2-human-old-vs-new/Qualification_PKSimDB.R"))

# Run cross-species comparison for selected ADME genes in key preclinical species
source(paste0(PATH, "/Code/04-qualification/level3-cross-species/Qualification_CrossSpecies.R"))

# Clean up ####
mem_info <- gc(reset = TRUE)
cat("memory used: ", round(sum(mem_info[, 2]), 1), " Mb\n")
