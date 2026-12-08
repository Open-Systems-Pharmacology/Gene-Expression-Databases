# Helpers to turn Bgee developmental stage strings (e.g. "SECOND DECADE", "3 WEEK-OLD",
# "FIRST MONTH") into numeric ages in years. Used by GeneratePKsimDB() for tab_expression_data_ages.

.DECADE_MAX <- c(
  "FIRST DECADE" = 10, "SECOND DECADE" = 20, "THIRD DECADE" = 30, "FOURTH DECADE" = 40,
  "FIFTH DECADE" = 50, "SIXTH DECADE" = 60, "SEVENTH DECADE" = 70, "EIGHTH DECADE" = 80,
  "NINTH DECADE" = 90, "TENTH DECADE" = 100
)

# ordered, applied one after the other
.AGE_TEXT_REPLACEMENTS <- c(
  "FIRST MONTH" = "1", "SECOND MONTH" = "2", "THIRD MONTH" = "3", "FOURTH MONTH" = "4",
  "FIFTH MONTH" = "5", "SIXTH MONTH" = "6", "SEVENTH MONTH" = "7", "EIGHTH MONTH" = "8",
  "NINTH MONTH" = "9",
  "DAY 12" = "12 DAY", "DAY 14" = "14 DAY", "DAY 16" = "16 DAY", "DAY 20" = "20 DAY",
  "DAY 21" = "21 DAY"
)

# divisor to convert "<n> <unit>" into years
.AGE_UNIT_DIVISOR <- c(DAY = 365, WEEK = 52, MONTH = 12, YEAR = 1)

# Upper age bound (years) of "<ordinal> DECADE" stages, 0 for all other stages
age_decade_max <- function(age) {
  hits <- vapply(
    names(.DECADE_MAX),
    function(p) stringr::str_detect(string = age, pattern = p) * .DECADE_MAX[[p]],
    numeric(length(age))
  )
  rowSums(matrix(hits, nrow = length(age)), na.rm = TRUE)
}

# "FIRST MONTH" -> "1", "DAY 12" -> "12 DAY", ...
normalize_age_text <- function(age) {
  for (pattern in names(.AGE_TEXT_REPLACEMENTS)) {
    age <- stringr::str_replace(string = age, pattern = pattern, replacement = .AGE_TEXT_REPLACEMENTS[[pattern]])
  }
  age
}

# Start of the stage in years from strings like "3 WEEK", "2 MONTH", "5 YEAR", "10 DAY"
age_start_in_years <- function(age) {
  parts <- vapply(
    names(.AGE_UNIT_DIVISOR),
    function(unit) {
      readr::parse_number(stringr::str_extract(string = age, pattern = paste0("^[\\d].*", unit))) /
        .AGE_UNIT_DIVISOR[[unit]]
    },
    numeric(length(age))
  )
  rowSums(matrix(parts, nrow = length(age)), na.rm = TRUE)
}
