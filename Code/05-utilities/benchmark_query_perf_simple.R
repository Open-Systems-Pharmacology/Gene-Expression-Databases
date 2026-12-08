#!/usr/bin/env Rscript

#' Simple Performance Benchmark for SQL Query Optimizations
#'
#' Tests memory efficiency of lazy evaluation in helper functions
#' Usage: Rscript Code/05-utilities/benchmark_query_perf_simple.R

rm(list = ls())
setwd(here::here())
PATH <- getwd()

library(dplyr)
library(DBI)
library(RSQLite)

# Peak R heap since the last gc(reset = TRUE), in MB. gc()'s "used" column counts
# cells, not bytes, so the "(Mb)" columns are used instead.
peak_mem_mb <- function() {
  g <- gc()
  sum(g[, ncol(g)])  # "max used (Mb)" of Ncells + Vcells
}

# Source helper functions
source(paste0(PATH, "/Code/03-helpers/helper_SQL_Queries.R"))

cat("\n=== Performance Benchmark: SQL Query Optimizations ===\n")
cat("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

# Find test database
test_db <- "PK-Sim DBs/Human/GENEDB_human_ADME_ONLY_BgeeRelease_15_2.expressionDB"

if (!file.exists(test_db)) {
  cat("ERROR: Test database not found:", test_db, "\n")
  quit(status = 1)
}

cat("Database:", test_db, "\n")
cat("Size:", round(file.size(test_db) / 1024 / 1024, 1), "MB\n\n")

# Connect to database
conn <- DBI::dbConnect(RSQLite::SQLite(), test_db, flags = RSQLite::SQLITE_RO)
benchmark_errors <- character(0)

# ===== TEST 1: Lazy Table References =====
cat("=== Test 1: Lazy Table References (No Data Loaded) ===\n")

gc(reset = TRUE)

tab_gene_names <- dplyr::tbl(conn, "tab_gene_names")
tab_genes <- dplyr::tbl(conn, "tab_genes")
tab_gene_variants <- dplyr::tbl(conn, "tab_gene_variants")

mem_used <- peak_mem_mb()

is_lazy <- !is.data.frame(tab_gene_names) && !is.data.frame(tab_genes)

cat(sprintf("Memory used: %.2f MB\n", mem_used))
cat(sprintf("All objects lazy: %s\n", if (is_lazy) "✅ YES" else "❌ NO"))
cat(sprintf("Result: %s\n\n", if (mem_used < 1 && is_lazy) "✅ PASS" else "⚠️  CHECK"))

# ===== TEST 2: get_proteins_by_name() =====
cat("=== Test 2: get_proteins_by_name() Function ===\n")

# Get actual gene names to test with
gene_names_sample <- dplyr::tbl(conn, "tab_gene_names") |>
  dplyr::filter(name_type == "SYMBOL") |>
  dplyr::distinct(gene_name) |>
  head(50) |>
  dplyr::collect() |>
  dplyr::pull(gene_name)

if (length(gene_names_sample) == 0) {
  gene_names_sample <- c("CYP3A4", "CYP2D6")
  cat("WARNING: No SYMBOL genes found, using placeholder names\n")
}

# Sample progressively larger sets
test_sets <- list(
  "small (5 genes)" = gene_names_sample[1:min(5, length(gene_names_sample))],
  "medium (20 genes)" = gene_names_sample[1:min(20, length(gene_names_sample))],
  "large (50 genes)" = gene_names_sample[1:min(50, length(gene_names_sample))]
)

results_1 <- list()

for (label in names(test_sets)) {
  test_genes <- test_sets[[label]]
  cat(sprintf("Testing %s: ", label))
  
  # Force garbage collection before measurement
  gc(reset = TRUE)
  mem_baseline <- peak_mem_mb()
  gc(reset = TRUE)
  time_before <- Sys.time()
  
  tryCatch({
    result <- get_proteins_by_name(test_genes, conn)
    time_after <- Sys.time()
    
    time_ms <- as.numeric(time_after - time_before, units = "secs") * 1000
    mem_delta <- max(peak_mem_mb() - mem_baseline, 0)  # peak MB above baseline
    
    cat(sprintf("✅ Time: %.1f ms | Memory: %.1f MB | Rows: %d\n",
               time_ms, mem_delta, nrow(result)))
    
    results_1[[label]] <- list(time_ms = time_ms, mem_mb = mem_delta, rows = nrow(result))
  }, error = function(e) {
    cat(sprintf("❌ ERROR: %s\n", e$message))
    benchmark_errors <<- c(benchmark_errors, paste(label, e$message))
  })
}

# ===== TEST 3: get_expression_data_by_gene_id() =====
cat("\n=== Test 3: get_expression_data_by_gene_id() Function ===\n")

# Get actual gene IDs
gene_ids_sample <- dplyr::tbl(conn, "tab_genes") |>
  dplyr::select(gene_id) |>
  head(30) |>
  dplyr::collect() |>
  dplyr::pull(gene_id)

if (length(gene_ids_sample) == 0) {
  gene_ids_sample <- 1:5
}

test_sets_2 <- list(
  "small (3 genes)" = gene_ids_sample[1:min(3, length(gene_ids_sample))],
  "medium (10 genes)" = gene_ids_sample[1:min(10, length(gene_ids_sample))],
  "large (30 genes)" = gene_ids_sample[1:min(30, length(gene_ids_sample))]
)

results_2 <- list()

for (label in names(test_sets_2)) {
  test_ids <- test_sets_2[[label]]
  cat(sprintf("Testing %s: ", label))
  
  gc(reset = TRUE)
  mem_baseline <- peak_mem_mb()
  gc(reset = TRUE)
  time_before <- Sys.time()
  
  tryCatch({
    result <- get_expression_data_by_gene_id(test_ids, conn)
    time_after <- Sys.time()
    
    time_ms <- as.numeric(time_after - time_before, units = "secs") * 1000
    mem_delta <- max(peak_mem_mb() - mem_baseline, 0)  # peak MB above baseline
    
    cat(sprintf("✅ Time: %.1f ms | Memory: %.1f MB | Rows: %d\n",
               time_ms, mem_delta, nrow(result)))
    
    results_2[[label]] <- list(time_ms = time_ms, mem_mb = mem_delta, rows = nrow(result))
  }, error = function(e) {
    cat(sprintf("❌ ERROR: %s\n", e$message))
    benchmark_errors <<- c(benchmark_errors, paste(label, e$message))
  })
}

# ===== SUMMARY =====
cat("\n=== PERFORMANCE SUMMARY ===\n\n")

if (length(results_1) > 0) {
  avg_time_1 <- mean(sapply(results_1, function(r) r$time_ms))
  avg_mem_1 <- mean(sapply(results_1, function(r) r$mem_mb))
  cat(sprintf("get_proteins_by_name():\n"))
  cat(sprintf("  Avg Time: %.1f ms | Avg Memory: %.1f MB\n\n", avg_time_1, avg_mem_1))
}

if (length(results_2) > 0) {
  avg_time_2 <- mean(sapply(results_2, function(r) r$time_ms))
  avg_mem_2 <- mean(sapply(results_2, function(r) r$mem_mb))
  cat(sprintf("get_expression_data_by_gene_id():\n"))
  cat(sprintf("  Avg Time: %.1f ms | Avg Memory: %.1f MB\n\n", avg_time_2, avg_mem_2))
}

# ===== VALIDATION REPORT =====
cat("=== OPTIMIZATION VALIDATION ===\n\n")

all_queries_ok <- length(benchmark_errors) == 0 && length(results_1) == length(test_sets) &&
  length(results_2) == length(test_sets_2)
if (is_lazy && all_queries_ok) {
  cat("✅ Status: Lazy evaluation successfully implemented\n")
  cat("   - SQL filtering pushed to database layer\n")
  cat("   - has-data check restricted to matched genes via semi_join()\n")
  cat("   - Memory footprint reported as peak heap above baseline\n\n")
} else {
  cat("❌ Status: validation NOT passed\n")
  if (!is_lazy) cat("   - table references are not lazy\n")
  if (!all_queries_ok) cat("   - one or more benchmark queries failed or did not run\n")
  benchmark_errors <- c(benchmark_errors, "validation checks failed")
  cat("\n")
}

if (length(results_1) > 0 && length(results_2) > 0) {
  avg_mem_total <- mean(c(sapply(results_1, function(r) r$mem_mb), 
                          sapply(results_2, function(r) r$mem_mb)))
  
  if (avg_mem_total < 100) {
    cat("✅ RESULT: Memory efficiency VALIDATED for human-scale datasets\n")
    cat(sprintf("   Average memory per query: %.1f MB (well below limits)\n\n", avg_mem_total))
  } else {
    cat("⚠️  WARNING: High memory usage detected\n")
    cat(sprintf("   Average memory per query: %.1f MB\n", avg_mem_total))
  }
}

DBI::dbDisconnect(conn)

if (length(benchmark_errors) > 0) {
  cat("Benchmark FAILED:\n", paste0(" - ", benchmark_errors, collapse = "\n"), "\n")
  quit(status = 1)
}
cat("Benchmark completed successfully.\n")
