# Contributing

Contributions follow the OSP R development resources:

- [R coding standards](https://dev.open-systems-pharmacology.org/r-development-resources/coding_standards_r)
- [Best practices](https://dev.open-systems-pharmacology.org/r-development-resources/best-practices-r)
- [Collaboration guide](https://dev.open-systems-pharmacology.org/r-development-resources/collaboration_guide)

## Rules for every change

1. Each change is linked to an **issue** and made on its **own branch**; the pull request is limited to
   that change. Keep pull requests small (rule of thumb: at most about 30 files and 1,500 changed lines,
   no generated outputs). Open it as a draft until it is ready.
2. Each change is **tested** (`testthat`, `tests/testthat/test-<file>.R`) and, if it affects user experience
   or outputs, **documented** and noted in `NEWS.md`.
3. Code style: tidyverse style formatted with [`air`](https://posit-dev.github.io/air/), linted with `lintr`;
   `camelCase` for functions and variables, `ALL_CAPS` for constants, kebab-case file names, `<-` for
   assignment, `TRUE`/`FALSE`, explicit `return()`, no global variables, no magic numbers or hard-coded
   strings (use constants), lines of about 80 characters, cyclomatic complexity of a function at most 15.
   Comments explain *why*, not *what*.
4. Commits: readable history, subject line under 50 characters in sentence case, `Fixes #<issue>` when it
   closes an issue. The PR title stands on its own.
5. Review comments of humans and AI reviewers (CodeRabbit, Copilot) are fixed, or resolved with a comment.
6. GitHub Actions use GitHub-hosted runners (`ubuntu-latest`).
7. Generated outputs (qualification plots / csv, databases, tarballs) are not committed; they are attached
   to the GitHub release.

## Repository-specific rules

- Pin R packages with `renv` (`renv.lock`); document the R / Bioconductor / BgeeDB versions in `ENVIRONMENT.md`.
- Database access: parameterised `DBI` queries (`params = `), never string-interpolated values.
- Release/version guards of external sources must not fall back silently. The Bgee release is set by `RELEASE`
  in `Code/00-pipeline/MakeAllDBs.R` (and as the default in `Code/02-db-generation/GeneratePKsimDB.R`); the
  Ensembl BioMart hosts and assemblies are set in `Code/01-biomart-prep/PrepareBioMarts.R`. PR #16 moves the
  BioMart pins into one shared helper; keep each pin in a single place.

## Known deviations of the existing code

The code base predates these rules. It uses `snake_case` names, non-kebab-case file names, scripts instead of
a package layout and a few very long functions (`GeneratePKsimDB()`, `PrepareBioMarts()`). New and changed
code must follow the rules above; the existing code is brought into line step by step (restructure
into an R package, tracked by issues #13 and #30).

Temporary exception to rule 2: this pull request introduces the tooling only and `tests/` does not exist
on `master` yet. Rule 2 applies in full as soon as the test harness is merged (pull request #16 adds
`tests/`); until then a change without tests states why in its description.

## Releasing generated outputs

Databases and qualification outputs are not committed. After a rebuild, archive them and attach them to the
GitHub release with `Code/05-utilities/helper_upload_release_asset.sh <tag> <asset-path> [release-name]`
(needs `GH_TOKEN`), e.g. the database tarballs under `PK-Sim DBs/` and a tarball of
`Code/04-qualification/results/`.

## Running the tests (once `tests/` is available)

```r
Rscript tests/testthat.R
```
