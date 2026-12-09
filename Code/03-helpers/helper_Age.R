# Helpers to turn Bgee developmental stage strings (e.g. "SECOND DECADE", "3 WEEK-OLD",
# "FIRST MONTH") into numeric ages in years. Used by GeneratePKsimDB() for tab_expression_data_ages.

.DECADE_MAX <- c(
  "FIRST DECADE" = 10, "SECOND DECADE" = 20, "THIRD DECADE" = 30, "FOURTH DECADE" = 40,
  "FIFTH DECADE" = 50, "SIXTH DECADE" = 60, "SEVENTH DECADE" = 70, "EIGHTH DECADE" = 80,
  "NINTH DECADE" = 90, "TENTH DECADE" = 100
)

# ordered, applied one after the other
# Gestation stages: "<ordinal> MONTH OF GESTATION" is the n-th month after conception, i.e. it starts
# (n - 1) months after conception; "<ordinal> TRIMESTER OF GESTATION" starts 0 / 3 / 6 months after
# conception. The unit is kept ("MONTH") so that age_start_in_years() can parse the number.
.AGE_TEXT_REPLACEMENTS <- c(
  "FIRST MONTH OF GESTATION" = "0 MONTH OF GESTATION", "SECOND MONTH OF GESTATION" = "1 MONTH OF GESTATION",
  "THIRD MONTH OF GESTATION" = "2 MONTH OF GESTATION", "FOURTH MONTH OF GESTATION" = "3 MONTH OF GESTATION",
  "FIFTH MONTH OF GESTATION" = "4 MONTH OF GESTATION", "SIXTH MONTH OF GESTATION" = "5 MONTH OF GESTATION",
  "SEVENTH MONTH OF GESTATION" = "6 MONTH OF GESTATION", "EIGHTH MONTH OF GESTATION" = "7 MONTH OF GESTATION",
  "NINTH MONTH OF GESTATION" = "8 MONTH OF GESTATION",
  "FIRST TRIMESTER OF GESTATION" = "0 MONTH TRIMESTER OF GESTATION",
  "SECOND TRIMESTER OF GESTATION" = "3 MONTH TRIMESTER OF GESTATION",
  "THIRD TRIMESTER OF GESTATION" = "6 MONTH TRIMESTER OF GESTATION",
  # other ordinal months (unit kept)
  "FIRST MONTH" = "1 MONTH", "SECOND MONTH" = "2 MONTH", "THIRD MONTH" = "3 MONTH", "FOURTH MONTH" = "4 MONTH",
  "FIFTH MONTH" = "5 MONTH", "SIXTH MONTH" = "6 MONTH", "SEVENTH MONTH" = "7 MONTH", "EIGHTH MONTH" = "8 MONTH",
  "NINTH MONTH" = "9 MONTH",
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

# "SECOND MONTH OF GESTATION" -> "1 MONTH OF GESTATION", "DAY 12" -> "12 DAY", ...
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

# Length of the stage in years for stages that cover a period: one month for "<n> MONTH OF GESTATION",
# one quarter for "TRIMESTER OF GESTATION", 0 for all other stages (point value). Expects normalized text.
age_span_years <- function(age) {
  dplyr::case_when(
    stringr::str_detect(age, "TRIMESTER OF GESTATION") ~ 3 / 12,
    stringr::str_detect(age, "MONTH OF GESTATION") ~ 1 / 12,
    TRUE ~ 0
  )
}
