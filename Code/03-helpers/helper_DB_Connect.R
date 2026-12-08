# Helper: preflight checks before opening an existing SQLite / expressionDB file.
# SQLite silently creates an empty database when dbConnect() is given a missing path,
# which later surfaces as misleading "no such table" errors. Always go through
# connect_existing_db() when the DB is expected to exist.

# Check that `path` is an existing, non-empty SQLite file (optionally with required tables).
# Returns `path` invisibly or stops with an informative message.
preflight_check_db <- function(path, required_tables = character(0)) {
  if (!is.character(path) || length(path) != 1 || is.na(path) || !nzchar(path)) {
    stop("Database path must be a single non-empty string.", call. = FALSE)
  }
  if (!file.exists(path) || dir.exists(path)) {
    stop("Database file not found: ", path, call. = FALSE)
  }
  if (file.size(path) == 0) {
    stop("Database file is empty (0 bytes): ", path, call. = FALSE)
  }
  header <- readBin(path, what = "raw", n = 16)
  if (!identical(rawToChar(header[1:15]), "SQLite format 3")) {
    stop("File is not a SQLite database: ", path, call. = FALSE)
  }
  if (length(required_tables) > 0) {
    conn <- DBI::dbConnect(RSQLite::SQLite(), path, flags = RSQLite::SQLITE_RO)
    on.exit(DBI::dbDisconnect(conn), add = TRUE)
    missing <- setdiff(required_tables, DBI::dbListTables(conn))
    if (length(missing) > 0) {
      stop("Database ", path, " is missing required tables: ",
           paste(missing, collapse = ", "), call. = FALSE)
    }
  }
  invisible(path)
}

# Open an existing database after the preflight checks. Read-only by default, so a
# missing file can never be created by accident. Extra arguments go to DBI::dbConnect().
connect_existing_db <- function(path, required_tables = character(0), read_only = TRUE, ...) {
  preflight_check_db(path, required_tables)
  if (read_only) {
    DBI::dbConnect(RSQLite::SQLite(), path, flags = RSQLite::SQLITE_RO, ...)
  } else {
    DBI::dbConnect(RSQLite::SQLite(), path, ...)
  }
}
