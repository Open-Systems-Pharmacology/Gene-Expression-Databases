# Consistency checks for a generated PK-Sim expression database.
# Used by GeneratePKsimDB() after the tables are written; problems are reported as warnings so that a
# long multi-species run is not aborted, but they must be reviewed before a database is released.

# Stage names that carry a number + unit ("17-MONTH-OLD STAGE", "9TH WEEK POST-FERTILIZATION STAGE",
# "SECOND DECADE STAGE", "THIRD MONTH OF GESTATION") and hence must have a non-zero age.
.NUMERIC_AGE_PATTERN <- "^[0-9]+[A-Z]*[ -](DAY|WEEK|MONTH|YEAR)|DECADE|TRIMESTER|MONTH OF GESTATION"

#' Check a PK-Sim expression database
#'
#' 1. Tissues of tab_expression_data_tissues without an entry in tab_container_tissue
#'    (their data can never be assigned to a PK-Sim container).
#' 2. Stages whose name contains a number + unit (or a decade / trimester / gestation month) but whose
#'    age_min and age_max are both 0 (age parsing failed).
#' 3. Records that reference a missing age_id or tissue.
#'
#' @param conn DBI connection to the PK-Sim expression database.
#' @param species Label used in the messages.
#' @return Invisibly a list with the data frames `unmapped_tissues`, `unparsed_ages`,
#'   `orphan_records` (empty data frames if the check passes).
check_pksim_db <- function(conn, species = "") {
  unmapped_tissues <- DBI::dbGetQuery(conn, "
    SELECT t.tissue,
           (SELECT COUNT(*) FROM tab_expression_data_records r WHERE r.tissue = t.tissue) AS records
    FROM tab_expression_data_tissues t
    WHERE t.tissue NOT IN (SELECT tissue FROM tab_container_tissue WHERE tissue IS NOT NULL)
    ORDER BY t.tissue")

  ages <- DBI::dbGetQuery(conn, "SELECT age_id, age, age_min, age_max FROM tab_expression_data_ages")
  unparsed_ages <- ages[
    grepl(.NUMERIC_AGE_PATTERN, ages$age) & !is.na(ages$age_min) & ages$age_min == 0 & ages$age_max == 0, ,
    drop = FALSE
  ]

  orphan_records <- DBI::dbGetQuery(conn, "
    SELECT 'age_id' AS reference, COUNT(*) AS n FROM tab_expression_data_records
      WHERE age_id IS NOT NULL AND age_id NOT IN (SELECT age_id FROM tab_expression_data_ages)
    UNION ALL
    SELECT 'tissue', COUNT(*) FROM tab_expression_data_records
      WHERE tissue IS NOT NULL AND tissue NOT IN (SELECT tissue FROM tab_expression_data_tissues)")
  orphan_records <- orphan_records[orphan_records$n > 0, , drop = FALSE]

  label <- if (nzchar(species)) paste0("[", species, "] ") else ""
  if (nrow(unmapped_tissues) > 0) {
    warning(label, nrow(unmapped_tissues), " tissue(s) have no container in tab_container_tissue.txt ",
      "(add them to Code/03-helpers/tab_container_tissue.txt): ",
      paste(unmapped_tissues$tissue, collapse = ", "), call. = FALSE
    )
  }
  if (nrow(unparsed_ages) > 0) {
    warning(label, nrow(unparsed_ages), " stage(s) with a numeric name but age_min = age_max = 0 ",
      "(extend helper_Age.R): ", paste(unparsed_ages$age, collapse = ", "), call. = FALSE
    )
  }
  if (nrow(orphan_records) > 0) {
    warning(label, "tab_expression_data_records references missing rows: ",
      paste0(orphan_records$reference, " (", orphan_records$n, ")", collapse = ", "), call. = FALSE
    )
  }
  invisible(list(
    unmapped_tissues = unmapped_tissues, unparsed_ages = unparsed_ages, orphan_records = orphan_records
  ))
}
