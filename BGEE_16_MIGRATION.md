# Why the pipeline moved from Bgee 15.2 to Bgee 16.0

Written for maintainers and reviewers of the expression databases. Figures were measured on 2026-12-08 by comparing
the gene IDs of Bgee (`download/calls/expr_calls/<Species>_expr_simple.tsv.gz`) with the gene IDs of the Ensembl
BioMart datasets the pipeline uses for gene names, identifiers and human homologs.

## Why the move was needed

Every database needs a BioMart whose **gene IDs are identical to the Bgee gene IDs**. Without a match, expression
values cannot be linked to gene symbols, synonyms, Entrez IDs or human homologs, and the ADME gene lists find nothing.

1. **The BioMart archive that Bgee 15.2 depends on is gone.** Dog, Cat and Cattle in Bgee 15.2 use older Ensembl
   annotations (CanFam3.1, Felis_catus_9.0, ARS-UCD1.2) that the pipeline fetched from the `may2021` Ensembl archive.
   That archive no longer serves BioMart ("Unexpected format to the list of available marts"), and the current
   BioMart uses newer assemblies with different gene IDs. `MakeAllDBs.R` therefore stopped at the first of these species.
2. **Workarounds for 15.2 were lossy.** Mapping 15.2 dog genes to the new assembly through Entrez IDs or symbols reaches
   only about 83 % unique ADME genes, and building the old annotation from Ensembl FTP release files adds a second,
   unmaintained data path.
3. **Bgee 16.0 (released 2026-11-25) re-annotated most species to assemblies that the current Ensembl BioMart serves.**
   Human, mouse, minipig, horse, *M. fascicularis* and baboon rose from 67-98 % to 99.9-100 % ID match with the
   current BioMart. Dog moved to ROS_Cfam_1.0 and matches Ensembl 114-116 at 100 %.
4. **Side effect to be aware of:** Bgee 16.0 values are re-quantified, not just re-annotated (example: one dog library,
   read count 9 to 760 and TPM 0.22 to 30.5). All databases must be rebuilt and re-qualified; they are not comparable
   one to one with the 15.2 databases.

Technical requirement: Bgee 16.0 needs BgeeDB >= 2.40.0 (see `ENVIRONMENT.md` for installing it on R 4.4.1).

## Assembly issues per species

"Match" is the share of Bgee gene IDs found in the pinned BioMart dataset.

| Species | Bgee 15.2 assembly | Bgee 16.0 assembly | Issue and pinned BioMart for 16.0 | Match 16.0 |
|---|---|---|---|---|
| Dog | CanFam3.1 (`ENSCAFG00000…`, Ensembl <= 104) | ROS_Cfam_1.0 (`ENSCAFG00845…`) | 15.2 needed the retired `may2021` archive. 16.0 matches the current host (Ensembl 114-116 identical). | 100 % |
| Cat | Felis_catus_9.0 | Felis_catus_9.0 (unchanged) | The current BioMart is Fca126 (0 % match). Only archives up to `apr2022` serve Felis_catus_9.0, so `apr2022` stays pinned. | 100 % |
| Cattle | ARS-UCD1.2 (27,529 genes) | newer, larger annotation (35,932 genes) | No reachable BioMart matches the 16.0 annotation. ARS-UCD2.0 (current host) matches best; the ARS-UCD1.2 archives match 60.7 %. About 20 % of cattle genes have no names or homologs. **Accepted by the maintainer on 2026-12-08.** | 80.3 % |
| Chicken | GRCg6a | bGalGal1 / GRCg7b (`ENSGALG0001…`) | The old pin (GRCg6a, `apr2022`) matches 0 % of 16.0. Current host and `oct2022` match. | 100 % |
| Rat | mRatBN7.2 | mRatBN7.2 | The current BioMart is GRCr8 and matches only 76.6 %. Pinned to the mRatBN7.2 archives (Ensembl 105-112; `jul2023` first, several fallbacks because the archive hosts are flaky). | 100 % |
| Sheep | Oar_v3.1 (`ENSOARG00000…`) | Oar_v3.1 | The previous pin (ARS-UI_Ramb_v3.0, current host) matched **0 %** in both releases, so the old sheep database had no usable gene names. Pinned to the Oar_v3.1 archives (`oct2022`, `apr2022`, `may2024`). | 100 % |
| Human, Mouse | current-ish | current | Match the current host (mouse 93 % and human 98 % under 15.2). | 99.9 % |
| Minipig, Horse, *M. fascicularis* | older annotation | current | Under 15.2 they matched 71-76 % of the current BioMart. | 100 % |
| Baboon (olive) | older annotation | current | 67 % under 15.2. | 100 % |
| Rabbit, Guineapig, Goat, Zebrafish, *M. mulatta*, *M. nemestrina* | current | current | Unchanged. | 100 % |
| Turkey | not measured (download failed) | current | New in the 16.0 comparison. | 100 % |

Pins live in `Code/01-biomart-prep/PrepareBioMarts.R`; each one also checks the dataset's assembly name, so a
silent change of the Ensembl assembly stops the build instead of producing mismatched annotation.

## Open points

- **Cattle:** re-check when Ensembl publishes an annotation that matches Bgee's cattle genes.
- **Archive reliability:** the Ensembl archives `jul2023` to `oct2024` time out or answer HTTP 500/HTTP/2 stream errors
  intermittently. `connect_ensembl_mart()` retries each host 4 times and downloads fall back to GET over HTTP/1.1.
- **Databases still on 15.2:** the tarballs in `PK-Sim DBs/` are rebuilt only when the pipeline is re-run on 16.0 and
  re-qualified (levels 1-3).
