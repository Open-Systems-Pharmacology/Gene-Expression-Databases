# Impact of the TPM detection cutoff on ADME genes

## Decision

A gene/tissue expression value is stored in the PK-Sim database only if Bgee calls it `present` **and** its TPM passes `MIN_TPM` (`GeneratePKsimDB(MIN_TPM = 5)`). The cutoff is applied per library (sample). A gene drops out of the database ("set to 0" in PK-Sim) when no present sample in any tissue passes it.

| Item | Value |
|---|---|
| **Current setting** | **`TPM >= 5`**, a moderate cutoff chosen to balance tissue-specific (low-abundance) expression against noise reduction. Set globally for ADME and all other genes. |
| Previous setting | `TPM >= 1` (commit c25ef7e, issue #15), approximating the Human Protein Atlas limit of 1 nTPM; briefly `> 1` in 7276789. Databases built before this change used 1 or no cutoff. |
| Status | Working default, **not yet scientifically validated**. The planned validation (impact analysis per gene class, comparison with the old PK-Sim RT-PCR database and with OSP model-library predictions) is in [TPM_THRESHOLD_VALIDATION_PLAN.md](TPM_THRESHOLD_VALIDATION_PLAN.md). |
| Effect at the selected cutoff | 1.8 % of the ADME genes that were kept at `> 1` are set to 0 (median over species; maximum 9.9 %), and 24 % of the gene-tissue pairs are lost (median; range 9-35 %). |

## Method

- Source: raw `rna_seq` table of the Bgee 16.0 caches in `BgeeDBs/` (all libraries, no PK-Sim aggregation), filtered to `Detection.flag = present` and excluding `multicellular organism`, as in `GeneratePKsimDB()`.
- ADME genes: the species' `AnnotationTable_ADME` (ADME gene list mapped through BioMart homology). "ADME genes in list" counts all of them, "with expression at TPM > 1" those kept at the previous cutoff (matches the databases built with it, e.g. Cattle 1262, Dog 1235, Rat 1277).
- **Genes zeroed** = genes kept at `> 1` that have no sample at or above the alternative cutoff in any tissue. Percentages relate to the genes kept at `> 1`.
- **Gene-tissue pairs lost** = (gene, tissue) combinations kept at `> 1` whose best sample is below the alternative cutoff; the gene itself may survive through another tissue.
- Reproduce with `Code/05-utilities/tpm_threshold_impact.R`; raw numbers in `Code/05-utilities/tpm_threshold_impact.csv` (also contains the `>=` / `>` variants of 1, 2, 5, 10 and absolute counts).

## ADME genes set to 0 (no expression left in any tissue)

| Species | ADME genes in list | with expression at TPM > 1 (previous default) | > 2 | **≥ 5 (selected)** | > 5 | ≥ 10 (= > 10) |
|---|---|---|---|---|---|---|
| Cat | 1167 | 1139 | 15 (1.3 %) | 48 (4.2 %) | 48 (4.2 %) | 113 (9.9 %) |
| Cattle | 1297 | 1262 | 2 (0.2 %) | 10 (0.8 %) | 10 (0.8 %) | 26 (2.1 %) |
| Chicken | 1068 | 1063 | 3 (0.3 %) | 14 (1.3 %) | 14 (1.3 %) | 23 (2.2 %) |
| Dog | 1246 | 1235 | 4 (0.3 %) | 20 (1.6 %) | 20 (1.6 %) | 41 (3.3 %) |
| Goat | 1263 | 1217 | 18 (1.5 %) | 58 (4.8 %) | 58 (4.8 %) | 113 (9.3 %) |
| Guinea pig | 1154 | 1144 | 7 (0.6 %) | 27 (2.4 %) | 27 (2.4 %) | 57 (5.0 %) |
| Horse | 1290 | 1278 | 11 (0.9 %) | 41 (3.2 %) | 41 (3.2 %) | 66 (5.2 %) |
| Human | 2535 | 2174 | 68 (3.1 %) | 216 (9.9 %) | 216 (9.9 %) | 368 (16.9 %) |
| Minipig | 1242 | 1240 | 5 (0.4 %) | 14 (1.1 %) | 14 (1.1 %) | 31 (2.5 %) |
| Monkey (M. fascicularis) | 1145 | 1139 | 2 (0.2 %) | 8 (0.7 %) | 8 (0.7 %) | 27 (2.4 %) |
| Monkey (M. mulatta) | 1195 | 1189 | 3 (0.3 %) | 17 (1.4 %) | 17 (1.4 %) | 31 (2.6 %) |
| Monkey (pig-tailed) | 1200 | 946 | 6 (0.6 %) | 52 (5.5 %) | 52 (5.5 %) | 180 (19.0 %) |
| Mouse | 1321 | 1321 | 0 (0.0 %) | 4 (0.3 %) | 4 (0.3 %) | 7 (0.5 %) |
| Rabbit | 1126 | 1112 | 2 (0.2 %) | 19 (1.7 %) | 19 (1.7 %) | 45 (4.0 %) |
| Rat | 1285 | 1277 | 3 (0.2 %) | 23 (1.8 %) | 23 (1.8 %) | 40 (3.1 %) |
| Sheep | 1003 | 1000 | 2 (0.2 %) | 6 (0.6 %) | 6 (0.6 %) | 28 (2.8 %) |
| Turkey | 975 | 966 | 4 (0.4 %) | 22 (2.3 %) | 22 (2.3 %) | 50 (5.2 %) |
| Zebrafish | 1251 | 1247 | 6 (0.5 %) | 32 (2.6 %) | 32 (2.6 %) | 80 (6.4 %) |

## Gene-tissue pairs lost (share of pairs kept at TPM > 1)

| Species | ADME genes in list | with expression at TPM > 1 (previous default) | > 2 | **≥ 5 (selected)** | > 5 | ≥ 10 (= > 10) |
|---|---|---|---|---|---|---|
| Cat | 1167 | 1139 | 7.6 % | 26.3 % | 26.3 % | 45.7 % |
| Cattle | 1297 | 1262 | 9.0 % | 24.8 % | 24.8 % | 40.4 % |
| Chicken | 1068 | 1063 | 5.5 % | 17.5 % | 17.5 % | 31.1 % |
| Dog | 1246 | 1235 | 6.1 % | 20.0 % | 20.0 % | 36.7 % |
| Goat | 1263 | 1217 | 7.3 % | 24.6 % | 24.6 % | 41.6 % |
| Guinea pig | 1154 | 1144 | 9.2 % | 25.4 % | 25.4 % | 40.1 % |
| Horse | 1290 | 1278 | 9.9 % | 26.9 % | 26.9 % | 42.6 % |
| Human | 2535 | 2174 | 9.6 % | 24.3 % | 24.3 % | 38.5 % |
| Minipig | 1242 | 1240 | 12.6 % | 34.7 % | 34.7 % | 51.9 % |
| Monkey (M. fascicularis) | 1145 | 1139 | 4.7 % | 19.4 % | 19.4 % | 42.7 % |
| Monkey (M. mulatta) | 1195 | 1189 | 6.9 % | 21.1 % | 21.1 % | 34.9 % |
| Monkey (pig-tailed) | 1200 | 946 | 0.9 % | 9.0 % | 9.0 % | 36.0 % |
| Mouse | 1321 | 1321 | 9.2 % | 26.0 % | 26.0 % | 41.2 % |
| Rabbit | 1126 | 1112 | 5.4 % | 20.5 % | 20.5 % | 34.8 % |
| Rat | 1285 | 1277 | 8.6 % | 25.8 % | 25.8 % | 41.6 % |
| Sheep | 1003 | 1000 | 6.1 % | 24.0 % | 24.0 % | 41.2 % |
| Turkey | 975 | 966 | 5.9 % | 18.5 % | 18.5 % | 33.2 % |
| Zebrafish | 1251 | 1247 | 6.5 % | 23.8 % | 23.8 % | 42.3 % |

## Reading the numbers

- At `>= 5` (identical to `> 5` here) the ADME gene list stays largely intact: Mouse loses 0.3 % of its genes, most species 1-5 % (Cat 4.2 %, Goat 4.8 %, Macaca nemestrina 5.5 %), Human the most with 9.9 % (216 genes). Between 9 % (Macaca nemestrina) and 35 % (Minipig) of the gene-tissue pairs are lost.
- Higher cutoffs mainly remove low-abundance expression in individual tissues. Because PK-Sim uses relative expression per tissue, such pairs become zero expression for that compartment.
- Species are affected unequally (library depth differs), so a global cutoff changes cross-species comparability; this is one reason for the validation plan.
- The 0.7 correlation threshold of the level-3 cross-species qualification should be re-examined with the new cutoff.
- The level-1 qualification compares TPM values of one reference library with the database; genes below the cutoff are absent from the database and drop out of the comparison (they are removed by the join).
