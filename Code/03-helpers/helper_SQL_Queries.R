# Helper: get proteins by name
# Name matching is exact (gene_name %in% name). Aggregation happens in SQL and only the
# small matched set is collected; the has-data check is restricted to the matched
# gene ids instead of scanning all variants/expression values.
get_proteins_by_name <- function(name, conn) {
  tab_gene_names <- dplyr::tbl(conn, "tab_gene_names")
  tab_gene_variants <- dplyr::tbl(conn, "tab_gene_variants")
  tab_expression_data_values <- dplyr::tbl(conn, "tab_expression_data_values")

  # Only rows whose gene_name exactly equals one of the requested names are fetched
  # (gene_name holds symbols, gene ids, full names and other aliases). The matched set
  # is small, so it is aggregated locally.
  first_non_na <- function(x) if (all(is.na(x))) NA_character_ else max(x, na.rm = TRUE)
  matched <- tab_gene_names |>
    dplyr::filter(gene_name %in% !!name) |>
    dplyr::select(gene_id, gene_name, name_type) |>
    dplyr::collect()

  proteinsbyname <- if (nrow(matched) == 0) {
    dplyr::tibble(
      gene_id = integer(), gene_name = character(), matched_name_type = character(),
      symbol = character(), gene_id_str = character(), official_full_name = character()
    )
  } else {
    matched |>
      dplyr::group_by(gene_id) |>
      dplyr::summarise(
        # naming convention(s) of the column(s) the query actually matched on
        matched_name_type = paste(sort(unique(name_type)), collapse = ","),
        symbol = first_non_na(gene_name[name_type == "SYMBOL"]),
        gene_id_str = first_non_na(gene_name[name_type == "GENE_ID"]),
        official_full_name = first_non_na(gene_name[name_type == "OFFICIAL_FULL_NAME"]),
        # keep last: summarise() expressions see earlier results by name
        gene_name = min(gene_name),
        .groups = "drop"
      ) |>
      dplyr::select(gene_id, gene_name, matched_name_type, symbol, gene_id_str, official_full_name)
  }

  matched_ids <- proteinsbyname$gene_id
  has_data_ids <- if (length(matched_ids) == 0) {
    integer(0)
  } else {
    tab_gene_variants |>
      dplyr::filter(gene_id %in% !!matched_ids) |>
      dplyr::semi_join(tab_expression_data_values, by = "variant_id") |>
      dplyr::distinct(gene_id) |>
      dplyr::pull(gene_id)
  }

  proteinsbyname |>
    dplyr::mutate(has_data = as.integer(gene_id %in% has_data_ids))
}

# Helper: get expression data by gene id
get_expression_data_by_gene_id <- function(
    P_ID, conn,
    records_filter = NULL,
    ages_min = NULL,
    ages_max = NULL,
    unit_filter = NULL) {
  tab_genes <- dplyr::tbl(conn, "tab_genes")
  tab_gene_variants <- dplyr::tbl(conn, "tab_gene_variants")
  tab_expression_data_records <- dplyr::tbl(conn, "tab_expression_data_records")
  tab_expression_data_ages <- dplyr::tbl(conn, "tab_expression_data_ages")
  tab_expression_data_values <- dplyr::tbl(conn, "tab_expression_data_values")
  tab_global_statistics <- dplyr::tbl(conn, "tab_global_statistics")

  # Apply filters if provided
  if (!is.null(records_filter)) {
    tab_expression_data_records <- tab_expression_data_records |>
      dplyr::filter(!stringr::str_detect(data_base_rec_id, stringr::fixed(records_filter)))
  }
  apply_age_filter <- !is.null(ages_min) && !is.null(ages_max)
  if (!is.null(unit_filter)) {
    tab_expression_data_values <- tab_expression_data_values |> dplyr::filter(unit == unit_filter)
  }

  # Single lazy query: LEFT JOIN on ages keeps records without age info
  # (age_min/age_max become NA), replacing the former two-query + bind_rows.
  result <- tab_genes |>
    dplyr::filter(gene_id %in% !!P_ID) |>
    dplyr::inner_join(tab_gene_variants, by = "gene_id") |>
    dplyr::inner_join(tab_expression_data_values, by = "variant_id") |>
    dplyr::inner_join(tab_expression_data_records, by = "data_source_id") |>
    dplyr::left_join(tab_expression_data_ages, by = "age_id")

  # The age filter must apply AFTER the left join: records with an age outside
  # the range are dropped, records without any age (NA age_id) are kept.
  if (apply_age_filter) {
    result <- result |>
      dplyr::filter(
        is.na(age_id) |
          ((age_min == 0 | age_min >= ages_min) & (age_max == 0 | age_max <= ages_max))
      )
  }

  result |>
    dplyr::inner_join(tab_global_statistics, by = "unit") |>
    dplyr::filter(!is.na(tissue)) |>
    dplyr::mutate(
      ratio = sample_count / total_count,
      norm_value = (sample_count / total_count) / avg
    ) |>
    dplyr::select(
      gene_id, variant_name, data_base, data_base_rec_id, gender, tissue, health_state, sample_source,
      age_min, age_max, sample_count, total_count, ratio, norm_value, unit
    ) |>
    dplyr::collect()
}

# Helper: get container tissue mapping
# Uses lazy evaluation to avoid loading full table into memory
get_container_tissue_mapping <- function(conn) {
  dplyr::tbl(conn, "tab_container_tissue") |>
    dplyr::select(container, tissue) |>
    dplyr::collect()
}

# Helper: get hint information
# Uses lazy evaluation and SQL WHERE clause to fetch only required rows
get_hint <- function(conn, table_name, column, value) {
  table <- dplyr::tbl(conn, table_name)
  info <- table |>
    dplyr::filter(.data[[column]] == !!value) |>
    dplyr::collect()
  if (nrow(info) == 0 || !"INFORMATION" %in% colnames(info)) {
    return("")
  }
  info$INFORMATION[1]
}
# Example usage:
# gender_hint <- get_hint(conn, "tab_gender_hint", "gender", "male")
# tissue_hint <- get_hint(conn, "tab_tissue_hint", "tissue", "liver")
# health_state_hint <- get_hint(conn, "tab_health_state_hint", "health_state", "healthy")
# sample_source_hint <- get_hint(conn, "tab_sample_source_hint", "sample_source", "blood")
# unit_hint <- get_hint(conn, "tab_unit_hint", "unit", "TPM")
# name_type_hint <- get_hint(conn, "tab_name_type_hint", "name_type", "symbol")

# Helper: get database record properties
# Uses lazy evaluation and SQL WHERE clauses for efficient filtering
get_database_rec_properties <- function(conn, database, rec_id) {
  dplyr::tbl(conn, "tab_database_rec_properties") |>
    dplyr::filter(data_base == !!database, data_base_rec_id == !!rec_id) |>
    dplyr::mutate(property_string = paste(PROPERTY, PROPERTY_VALUE, sep = ": ")) |>
    dplyr::collect() |>
    dplyr::pull(property_string)
}

# Helper: get database record infos
# Uses lazy evaluation and SQL WHERE clauses for efficient filtering
get_database_rec_infos <- function(conn, database, rec_id) {
  dplyr::tbl(conn, "tab_database_rec_info") |>
    dplyr::filter(data_base == !!database, data_base_rec_id == !!rec_id) |>
    dplyr::select(-data_base, -data_base_rec_id) |>
    dplyr::collect() |>
    tidyr::pivot_longer(everything(), names_to = "column", values_to = "value") |>
    dplyr::mutate(info_string = paste(column, value, sep = ": ")) |>
    dplyr::pull(info_string)
}

# Helper: validate query columns
# Uses DBI::dbListFields() to check columns without loading table data
validate_query <- function(conn, table_name, columns) {
  existing_columns <- DBI::dbListFields(conn, table_name)
  missing <- setdiff(columns, existing_columns)
  if (length(missing) > 0) {
    stop(paste("Missing columns in", table_name, ":", paste(missing, collapse = ", ")))
  }
}

# Helper: clear cache (if using environments or lists for caching)
clear_cache <- function(cache_env) {
  rm(list = ls(envir = cache_env), envir = cache_env)
}
