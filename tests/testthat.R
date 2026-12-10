# Run with: Rscript tests/testthat.R   (from repository root)
library(testthat)
test_dir("tests/testthat", reporter = "summary", stop_on_failure = TRUE)
