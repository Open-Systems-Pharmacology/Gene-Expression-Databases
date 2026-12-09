# Repository instructions

Tool-agnostic instructions for contributors and coding assistants working on Gene-Expression-Databases
(PK-Sim expression databases built from Bgee RNA-seq and Ensembl BioMart annotations).

- Coding standards, collaboration rules and the PR checklist: [CONTRIBUTING.md](../CONTRIBUTING.md), which
  links the OSP R development resources (coding standards, best practices, collaboration guide).
- R standards and repository-specific rules: [CONTRIBUTING.md](../CONTRIBUTING.md).
- Tool-specific material (e.g. the Cline memory-bank workflow) lives in [cline/](cline/).

## Reproducibility guardrails (Bgee + BioMart)

These rules apply to changes in `Code/01-biomart-prep/`, `Code/02-db-generation/`, `Code/03-helpers/`,
`Code/04-qualification/` and `Code/05-utilities/`.

1. **Bgee release pinning is mandatory.** The Bgee release is a reproducibility boundary. Never switch to
   "latest" implicitly; a release update must be explicit in code, docs and outputs.
2. **BioMart mapping must be release/assembly-safe.** Use explicit hosts and versions for production queries.
   A fallback host is accepted only if the expected version/assembly guard matches; never accept mapping
   drift silently after a host change.
3. **Species mapping must stay complete** for all supported species; dataset and attribute availability is
   validated before full runs.
4. **Ontology-aware mapping stays stable.** Changes to the tissue/container mapping or the annotation
   interpretation document their expected effect and come with validation evidence.
5. **Backwards compatibility is the default** for ID mapping and annotation fields; breaking changes are
   documented in the PR and in `NEWS.md`.

## Pull requests

- One issue, one branch, one PR limited to that change (see CONTRIBUTING.md).
- State the scope category: `core-sql-memory`, `biomart-mapping`, `bgee-generation`, `qualification`,
  `docs`, `tooling` (or a combination).
- BioMart/Bgee-affecting PRs include evidence: what was pinned (host, release, dataset), what was validated
  (species coverage, version guards, representative checks) and why behaviour is unchanged or intentionally
  changed.
- Do not mix generated artifacts (qualification plots/csv, databases, tarballs) into logic PRs.
- Apply mapping changes with `Code/05-utilities/helper_update_container_mapping.R` and cover each mapping
  change with a scripted, deterministic check or test (the DB checks arrive with the data-quality PR) instead
  of ad hoc inspection.

## Automation

All new or modified GitHub Actions workflows use the shared ARC runner:
`runs-on: ['atmos-aws-arc-runner-set']`.
