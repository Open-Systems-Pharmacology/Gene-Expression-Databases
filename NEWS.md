# Gene-Expression-Databases (development version)

* Contributing rules, pull request template and tooling configuration (`air`, `lintr`) following the OSP R
  development resources (#30).
* SQL queries of the generation and qualification steps are optimised (single lazy query, parameterised `DBI`
  access) and validation databases are checked before they are opened (#12, #21, #24).
* The BioMart download is hardened: resilient transport with retries, release and assembly pins in one helper,
  and a cache key that also covers the BioMart processing code, so code edits no longer reuse a stale cache
  (#24).
* The pipeline moves to Bgee release 16.0 (BgeeDB 2.40, BioMart pins for the 16.0 assemblies, `renv.lock`,
  `ENVIRONMENT.md`, `BGEE_16_MIGRATION.md`). Bgee 15.2 is retired: `GeneratePKsimDB()` stops for it, because the
  Ensembl archives its Dog, Cat and Cattle gene IDs need are no longer served (#25).
