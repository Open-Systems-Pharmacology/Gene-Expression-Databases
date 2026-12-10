# Gene-Expression-Databases (development version)

* Contributing rules, pull request template and tooling configuration (`air`, `lintr`) following the OSP R
  development resources (#30).
* SQL queries of the generation and qualification steps are optimised (single lazy query, parameterised `DBI`
  access) and validation databases are checked before they are opened (#12, #21, #24).
* The BioMart download is hardened: resilient transport with retries, release and assembly pins in one helper,
  and a cache key that also covers the BioMart processing code, so code edits no longer reuse a stale cache
  (#24).
* BioMart pins are selected by Bgee release (`get_biomart_entries(release)`): the default 15.2 pipeline checks
  the Bgee 15.2 assemblies; the Bgee 16.0 assemblies apply only when `RELEASE` is `"16_0"` (#24).
