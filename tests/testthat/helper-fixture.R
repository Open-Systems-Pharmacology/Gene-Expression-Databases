# Tiny in-memory SQLite fixture mimicking the expressionDB schema used by helper_SQL_Queries.R
repo_root <- function() {
  p <- normalizePath(getwd())
  while (!file.exists(file.path(p, "Code", "03-helpers", "helper_SQL_Queries.R"))) {
    parent <- dirname(p)
    if (parent == p) stop("Repository root not found")
    p <- parent
  }
  p
}
source(file.path(repo_root(), "Code", "03-helpers", "helper_SQL_Queries.R"))

make_fixture_conn <- function() {
  conn <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  w <- function(name, df) DBI::dbWriteTable(conn, name, df)
  w("tab_genes", data.frame(gene_id = 1:3))
  w("tab_gene_names", data.frame(
    gene_id = c(1, 1, 1, 2, 2, 3),
    gene_name = c("CYP3A4", "ENSG1", "Cytochrome 3A4", "ABCB1", "ENSG2", "NODATA"),
    name_type = c("SYMBOL", "GENE_ID", "OFFICIAL_FULL_NAME", "SYMBOL", "GENE_ID", "SYMBOL")
  ))
  w("tab_gene_variants", data.frame(variant_id = 1:3, gene_id = 1:3, variant_name = c("v1", "v2", "v3")))
  w("tab_expression_data_values", data.frame(
    variant_id = c(1, 1, 2), data_source_id = c(10, 11, 10),
    unit = "TPM", sample_count = c(5, 10, 2)
  ))
  # record 10 has an age, record 11 has none (NA age_id)
  w("tab_expression_data_records", data.frame(
    data_source_id = c(10, 11), data_base = "Bgee", data_base_rec_id = c("GTEx_1", "Other_2"),
    gender = "male", tissue = c("liver", "kidney"), health_state = "healthy",
    sample_source = "biopsy", age_id = c(100, NA)
  ))
  w("tab_expression_data_ages", data.frame(age_id = 100, age_min = 20, age_max = 40))
  w("tab_global_statistics", data.frame(unit = "TPM", total_count = 100, avg = 2))
  conn
}
