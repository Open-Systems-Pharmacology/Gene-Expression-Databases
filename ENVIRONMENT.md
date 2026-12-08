# R environment (pinned with renv)

`renv.lock` records the exact package versions the pipeline and the test suite were verified with:

| Component | Version |
|---|---|
| R | 4.4.1 |
| Bioconductor | 3.20 |
| biomaRt | 2.62.1 |
| BgeeDB | 2.32.0 |
| httr2 | 1.2.1 |
| dplyr / dbplyr | 1.2.1 / 2.5.1 |
| DBI / RSQLite | 1.2.3 / 2.4.3 |
| testthat | 3.3.2 |

134 packages in total (direct dependencies of `Code/` and `tests/` plus everything they pull in).

## Reproduce the environment

From the repository root, in R 4.4.1:

```r
install.packages("renv")
renv::restore(lockfile = "renv.lock")   # installs the pinned versions into a project library
```

The lockfile is a record only: `renv::init()` / `renv::activate()` has deliberately **not** been run, so
opening R in this folder does not switch libraries. Run `renv::activate()` yourself if you want sessions in
this folder to use the pinned project library.

Update the lockfile after intentionally changing package versions:

```r
renv::snapshot(lockfile = "renv.lock", packages = c(
  "BgeeDB", "biomaRt", "DBI", "doParallel", "dplyr", "foreach", "ggplot2", "ggrepel", "here",
  "httr2", "readr", "renv", "rlang", "RSQLite", "scales", "stringr", "testthat", "tibble",
  "tidyr", "tidyselect"
))
```

## Why R 4.4.1 / Bioconductor 3.20 and not newer

- Newer Bioconductor releases (3.22: biomaRt 2.66.2; 3.24: biomaRt 2.70.7, BgeeDB 2.40.0) require **R >= 4.5**.
  No built R >= 4.5 is available on the analysis host (the R 4.6.0 folder only contains sources).
- Upgrading would not fix the Ensembl BioMart problem: all biomaRt versions up to 2.70.7 still send `getBM()`
  queries as HTTP POST, which Ensembl's BioMart now rejects with HTTP 405.
  `Code/03-helpers/helper_BioMart_Transport.R` switches biomaRt to GET for the running session when that happens.
- Re-check this when a newer biomaRt is released (its `.submitQueryXML()` should use GET), then bump the lockfile
  and remove the workaround.

## Note on `Code/04-qualification/renv.lock`

That file is not a valid renv lockfile (lower-case `packages` key, `Requirements` fields) and cannot be used
with `renv::restore()`. Use the root `renv.lock` instead.
