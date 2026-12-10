# R environment (pinned with renv)

`renv.lock` records the exact package versions the pipeline and the test suite were verified with:

| Component | Version |
|---|---|
| R | 4.4.1 |
| Bioconductor | 3.20 |
| biomaRt | 2.62.1 |
| BgeeDB | 2.40.0 (needed for Bgee release 16.0) |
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

- Newer Bioconductor releases (3.22: biomaRt 2.66.2; 3.24: biomaRt 2.70.7, BgeeDB 2.40.0) declare **R >= 4.5**
  for the whole release, but the individual packages used here do not need it. No built R >= 4.5 is available on
  the analysis host (the R 4.6.0 folder only contains sources).
- **BgeeDB 2.40.0 is required for Bgee release 16.0** (`release_v2.tsv` lists `minimumVersionBgeeDB`). It has
  `Depends: R (>= 3.6.0)` and all its imports (zellkonverter, anndata, HDF5Array, bread, ...) are already
  installed, so it is installed on top of the Bioconductor 3.20 set from the release tarball:

  ```sh
  curl -O https://bioconductor.org/packages/release/bioc/src/contrib/BgeeDB_2.40.0.tar.gz
  R CMD INSTALL --no-test-load BgeeDB_2.40.0.tar.gz
  ```

  (`BiocManager::install("BgeeDB")` refuses on R 4.4.1 because the current Bioconductor release needs R >= 4.5.)
  `renv::restore()` cannot fetch it from Bioconductor 3.20; install the tarball afterwards.
- Upgrading biomaRt would not fix the Ensembl BioMart problem: all biomaRt versions up to 2.70.7 still send
  `getBM()` queries as HTTP POST, which Ensembl's BioMart now rejects with HTTP 405.
  `Code/03-helpers/helper_BioMart_Transport.R` switches biomaRt to GET for the running session when that happens.
- Re-check this when a newer biomaRt is released (its `.submitQueryXML()` should use GET), then bump the lockfile
  and remove the workaround.

## Bgee release 16.0 (default since this change)

Background and per-species assembly issues: see [BGEE_16_MIGRATION.md](BGEE_16_MIGRATION.md).

Bgee 16.0 (2026-11-25) re-annotated several species. The BioMart pin of a species is only valid if the gene IDs of
the pinned Ensembl assembly match the Bgee gene IDs. Measured on 2026-12-08 by comparing the gene IDs of
`download/calls/expr_calls/<Species>_expr_simple.tsv.gz` with the BioMart datasets:

| Species | Bgee 16.0 assembly (IDs) | Pinned BioMart | Match |
|---|---|---|---|
| Human, Mouse, Minipig, Horse, Rabbit, Guineapig, Goat, Zebrafish, Cat\*, M. mulatta/fascicularis/nemestrina, Baboon, Turkey | current | current host (Cat: `apr2022` archive) | 100 % (Human/Mouse 99.9 %) |
| Dog | ROS_Cfam_1.0 (`ENSCAFG00845…`) | current host (Ensembl 114-116 identical) | 100 % |
| Chicken | bGalGal1 GRCg7b (`ENSGALG0001…`) | current host / `oct2022` | 100 % |
| Rat | mRatBN7.2 | `jul2023` archive (current host is GRCr8) | 100 % (GRCr8: 76.6 %) |
| Sheep | Oar_v3.1 (`ENSOARG00000…`) | `apr2022` / `oct2022` / `may2024` archives (current host is ARS-UI_Ramb_v3.0) | 100 % (current: 0 %) |
| Cattle | newer annotation than any reachable BioMart | current host ARS-UCD2.0 | **80.3 %** (ARS-UCD1.2 archives: 60.7 %) |

\* Cat keeps Felis_catus_9.0 in Bgee 16.0; only archives up to `apr2022` serve it.

Open point: the ~20 % of Bgee 16.0 cattle genes without a BioMart match have no names/homologs in the database.
Re-check when Ensembl publishes a cattle annotation matching Bgee. The Ensembl archives `jul2023`, `jan2024`,
`may2024`, `oct2024` are intermittently unreachable (timeouts / HTTP 500); `connect_ensembl_mart()` retries each
host 4 times.

Bgee 15.2 can still be selected (`RELEASE = "15_2"`), but Dog, Cat and Cattle then need the Ensembl archive
`may2021`, which is no longer served.

## Note on `Code/04-qualification/renv.lock`

That file is not a valid renv lockfile (lower-case `packages` key, `Requirements` fields) and cannot be used
with `renv::restore()`. Use the root `renv.lock` instead.
