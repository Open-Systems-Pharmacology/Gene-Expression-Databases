# Helpers for the BioMart annotation cache (All_Species_BioMarts.DB).
# The cache is only trusted if it was built with the same pinned configuration
# (datasets, hosts, expected assembly versions) as the current helper_BioMart_Pins.R.

# Fingerprint of the complete pin configuration (species, dataset, EVERY host in order, expected
# assembly) from helper_BioMart_Pins.R. Hashing the structured entries instead of the source text means
# host strings, NA default hosts and version patterns can not be missed, and comment edits do not matter.
compute_biomart_cache_key <- function(entries = get_biomart_entries()) {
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

  tmp <- tempfile("biomart-cache-key-")
  on.exit(unlink(tmp), add = TRUE)
  writeLines(sort(config_lines), tmp, useBytes = TRUE)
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
