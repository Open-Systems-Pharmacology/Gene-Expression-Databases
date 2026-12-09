# R standards

This repository follows the OSP R development resources. They are the single source of truth,
this file only lists what is specific to this repository.

- [R coding standards](https://dev.open-systems-pharmacology.org/r-development-resources/coding_standards_r)
- [Best practices](https://dev.open-systems-pharmacology.org/r-development-resources/best-practices-r)
- [Collaboration guide](https://dev.open-systems-pharmacology.org/r-development-resources/collaboration_guide)

See [CONTRIBUTING.md](../CONTRIBUTING.md) for how they apply here (including the known deviations of the
existing code that are being removed step by step).

## Repository-specific rules

- Pin R packages with `renv` (`renv.lock`); document the R / Bioconductor / BgeeDB versions in `ENVIRONMENT.md`.
- Database access: parameterised `DBI` queries (`params = `), never string-interpolated values.
- Release/version guards of external sources (Bgee release, Ensembl BioMart host and assembly) must not fall
  back silently; the pins are kept in one place: `Code/01-biomart-prep/PrepareBioMarts.R` today, the shared pin helper once PR #16 is merged.
- GitHub Actions use GitHub-hosted runners (`ubuntu-latest`).
