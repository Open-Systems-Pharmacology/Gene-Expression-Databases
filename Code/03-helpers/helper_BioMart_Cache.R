# Helpers for the BioMart annotation cache (All_Species_BioMarts.DB).
# The cache is only trusted if it was built with the same pinned configuration
# (datasets, hosts, expected assembly versions) as the current helper_BioMart_Pins.R.

# Source text of a file as it matters for the key: full-line comments, blank lines and
# indentation / repeated blanks are dropped, so documentation and formatting edits do not
# invalidate the cache, while every code edit does.
normalize_source_for_key <- function(file) {
  if (!file.exists(file)) {
    stop("File for the BioMart cache key not found: ", file, call. = FALSE)
  }
  lines <- readLines(file, warn = FALSE)
  lines <- lines[!grepl("^\\s*#", lines)]
  lines <- gsub("\\s+", " ", trimws(lines))
  lines[nzchar(lines)]
}

# Fingerprint of everything that determines the content of the cached annotation tables:
#  1. the complete pin configuration (species, dataset, EVERY host in order, expected assembly)
#     from helper_BioMart_Pins.R, and
#  2. the processing code in `processing_files` (default: PrepareBioMarts.R), i.e. the downloaded
#     attributes, the homolog join, the string cleaning and the ADME gene pattern list.
# Hashing structured pin entries means host strings, NA default hosts and version patterns can
# not be missed; hashing the processing code means changed annotations are never served from a
# stale cache. Any code edit in these files therefore triggers a (slow) BioMart refresh.
compute_biomart_cache_key <- function(entries = get_biomart_entries(),
                                      processing_files = character()) {
  if (length(entries) == 0) {
    return("")
  }
  config_lines <- vapply(entries, function(e) {
    paste(
      e$species, e$dataset,
      paste(ifelse(is.na(e$hosts), "<default>", e$hosts), collapse = ","),
      e$expected,
      sep = "|"
    )
  }, character(1))
  processing_lines <- unlist(lapply(processing_files, function(file) {
    c(paste0("## ", basename(file)), normalize_source_for_key(file))
  }))

  tmp <- tempfile("biomart-cache-key-")
  on.exit(unlink(tmp), add = TRUE)
  writeLines(c(sort(config_lines), processing_lines), tmp, useBytes = TRUE)
  as.character(unname(tools::md5sum(tmp)))
}

read_biomart_cache_key <- function(conn, table_name, key_name) {
  if (!DBI::dbExistsTable(conn, table_name)) {
    return("")
  }

  result <- tryCatch(
    DBI::dbGetQuery(
      conn,
      paste0("SELECT cache_key FROM ", table_name, " WHERE key_name = ? LIMIT 1"),
      params = list(key_name)
    ),
    error = function(e) data.frame(cache_key = character(0))
  )

  if (nrow(result) == 0) {
    return("")
  }
  as.character(result$cache_key[1])
}

write_biomart_cache_key <- function(conn, table_name, key_name, cache_key) {
  DBI::dbExecute(
    conn,
    paste0(
      "CREATE TABLE IF NOT EXISTS ", table_name,
      " (key_name TEXT PRIMARY KEY, cache_key TEXT NOT NULL, updated_at TEXT NOT NULL)"
    )
  )

  DBI::dbExecute(
    conn,
    paste0(
      "INSERT INTO ", table_name, " (key_name, cache_key, updated_at) VALUES (?, ?, ?) ",
      "ON CONFLICT(key_name) DO UPDATE SET cache_key = excluded.cache_key, updated_at = excluded.updated_at"
    ),
    params = list(key_name, cache_key, as.character(Sys.time()))
  )
}

# Remove the stored key. Called before a full refresh with changed pins: while species tables are being
# overwritten the old key must not stay valid, otherwise an interrupted refresh (A -> B) followed by a
# run with the old pins (A) would accept mixed A/B annotations as complete.
clear_biomart_cache_key <- function(conn, table_name, key_name) {
  if (!DBI::dbExistsTable(conn, table_name)) {
    return(invisible(FALSE))
  }
  DBI::dbExecute(conn, paste0("DELETE FROM ", table_name, " WHERE key_name = ?"), params = list(key_name))
  invisible(TRUE)
}

# Which species must be (re-)downloaded?
# - cache complete and key verified -> none
# - key verified (cache built with the current pins) but some species missing -> only the
#   missing ones (safe resume of an interrupted run)
# - key missing or different (or no pins readable) -> ALL species, because existing tables
#   may stem from other hosts/versions and must not be stamped with the current key
biomart_species_to_refresh <- function(target_species, existing_tables, stored_key, current_key) {
  key_verified <- nzchar(current_key) && identical(stored_key, current_key)
  missing_species <- target_species[vapply(target_species, function(species) {
    !(paste0(species, "_Annotations") %in% existing_tables &&
      paste0(species, "_ADME") %in% existing_tables)
  }, logical(1))]
  if (key_verified) missing_species else target_species
}
