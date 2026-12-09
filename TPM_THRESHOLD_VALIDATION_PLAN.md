# Issue draft: Scientifically validate the global TPM detection cutoff

**Suggested title:** Validate the TPM detection cutoff (currently `MIN_TPM = 5`) against the old PK-Sim expression database and the OSP model library

**Suggested labels:** enhancement, data-quality, qualification
**Status:** to be worked on later. Until then `GeneratePKsimDB(MIN_TPM = 5)` is a working default (moderate cutoff, balancing tissue-specific expression against noise).

## Background

An expression value is stored only if Bgee calls it `present` **and** `TPM >= MIN_TPM`. The cutoff is applied per library and **globally**: to ADME genes (enzymes, transporters) and to all other genes alike, in all 18 species.
History: no cutoff -> `>= 1` (issue #15, HPA-like limit) -> `>= 5` (working decision, moderate).
First impact numbers (ADME genes set to 0, gene-tissue pairs lost per species at 1/2/5/10): [TPM_THRESHOLD_IMPACT.md](TPM_THRESHOLD_IMPACT.md). At `>= 5` about 24 % (9-35 %) of the gene-tissue pairs of the ADME genes are lost, and 0.3-9.9 % of the ADME genes are set to 0 (Human highest).
The choice is not yet scientifically motivated: PK-Sim uses these values as relative expression per tissue in PBPK models, so a cutoff changes predicted tissue distribution, metabolism and transport.

## Questions to answer

1. Which cutoff separates real (also tissue-specific, low-abundance) expression from noise, per gene class and species?
2. Do the values agree with the old PK-Sim expression database (RT-PCR) better or worse for different cutoffs?
3. Does the cutoff change PK predictions of models in the OSP PBPK model library, and is a global value justified or are class / species / tissue specific values needed?

## Work plan

### Phase 0 - Preparation
- [ ] Rebuild all 18 databases on Bgee 16.0 with the fixed age parsing and tissue mapping (prerequisite; the databases in `PK-Sim DBs/` are stale).
- [ ] Define the cutoff grid: `MIN_TPM` in {0 (present only), 1, 2, 5, 10} plus alternatives (see Phase 1e). Build ADME-only databases for **Human, Mouse, Rat, Dog, Minipig, Monkey (M. fascicularis)** per grid value first (species used in the model library), all other species only if the analysis shows a species-specific effect.
- [ ] Fix the analysis code in `Code/05-utilities/` (reuse `tpm_threshold_impact.R`), versioned and reproducible; document the Bgee release and the PK-Sim/ospsuite versions used.

### Phase 1 - Impact and noise analysis (data only, Bgee caches)
a. **Impact per gene class and tissue.** Extend the ADME-only table of TPM_THRESHOLD_IMPACT.md to ADME gene classes (CYP, UGT, SULT, CES, ABC, SLC/SLCO, others), to the PK-relevant tissues/containers (liver, small and large intestine, kidney, lung, brain, heart, skin, muscle, fat, plasma), and to **non-ADME genes** (the cutoff is global).
b. **Distribution near the cutoff.** Per-library TPM distributions of present calls; fraction of calls in [1,5), [5,10), >= 10 per species; relation to library depth (read counts) and number of libraries per tissue (species are affected unequally).
c. **Noise estimate (reproducibility).** For each (gene, tissue) with several libraries: fraction of low-TPM present calls that are reproduced in other libraries of the same tissue/stage; call-consistency vs TPM bin. The cutoff where reproducibility plateaus is the empirical noise floor.
d. **Tissue specificity.** Number and examples of tissue-specific genes (e.g. tissue specificity index) that exist only below the cutoff; list known tissue-restricted ADME genes (e.g. intestinal or kidney-specific transporters) and check that they are retained.
e. **Alternative rules** to compare with the global per-library cutoff: per (gene, tissue) aggregation (median/mean over libraries >= cutoff), relative cutoff (percentile or fraction of the gene's maximum), nTPM-like normalisation across libraries, a different value for ADME vs non-ADME genes.
f. **Effect on PK-Sim relative expression.** Rank/relative-expression stability across cutoffs (Spearman of the per-gene tissue profiles, change of the normalised expression of the tissue of interest, number of genes whose dominant tissue changes).

### Phase 2 - Comparison with the old PK-Sim expression database (RT-PCR)
- [ ] Map old-DB tissues and Bgee tissues to PK-Sim containers via `tab_container_tissue.txt` (document unmatched tissues and the Bgee fetal/adult stage mismatch of the old DB, see level-2 qualification).
- [ ] For each cutoff: detection concordance with the PCR data (sensitivity/specificity, ROC over the cutoff) and quantitative agreement (Spearman / Pearson on log relative expression per container, per gene class), extending `Code/04-qualification/level2-human-old-vs-new/`.
- [ ] Repeat for other species that have an old PCR-based database; document where no reference exists.
- [ ] Note limitations: different technologies (PCR vs RNA-seq), different dynamic range, old database coverage of genes and tissues.

### Phase 3 - Verification with the OSP PBPK model library
- [ ] Select library models (https://github.com/Open-Systems-Pharmacology/OSP-PBPK-Model-Library) that use the expression database: compounds whose clearance or distribution depends on enzymes/transporters (e.g. CYP3A4, CYP2D6, CYP2C9, P-gp, OATP substrates and inhibitors), covering several species and tissues. Record per model which genes/tissues are used.
- [ ] Build a script (R, `ospsuite`) that swaps the expression database per cutoff (or loads the per-cutoff expression), re-runs the simulations and exports PK parameters (AUC, Cmax, tmax, half-life, fraction metabolised/excreted).
- [ ] Compare with the observed data of the library: GMFE / fold-error of AUC and Cmax per cutoff, and the change relative to the current default (`>= 5`) and to the old database. Flag models whose predictions change by more than a defined tolerance (e.g. > 1.25-fold) and identify the responsible gene/tissue pair.
- [ ] Check the qualification results of the library (acceptance criteria of each model) remain fulfilled.

### Phase 4 - Decision and implementation
- [ ] Decide: one global value, class / species / tissue specific values, or an alternative rule (Phase 1e); write the decision with the evidence of Phases 1-3 into TPM_THRESHOLD_IMPACT.md and the README.
- [ ] If the default changes: update `MIN_TPM` (and a possible class-specific setting) in `GeneratePKsimDB()`, re-run the unit tests and the level 1-3 qualification, **re-check the 0.7 correlation threshold of level 3**, rebuild and re-release all databases.
- [ ] Add the final analysis scripts and a compact result report to `Code/05-utilities/` (or a new `Code/06-analysis/` folder).

## Deliverables
- Reproducible analysis scripts and result tables (impact per class/tissue, noise estimate, PCR concordance, model-library comparison).
- A short report with the recommendation and its justification.
- Updated default / code / documentation, rebuilt databases (only if the cutoff changes).

## Acceptance criteria
- The final cutoff (or rule) is justified by (i) a noise estimate, (ii) agreement with the old PCR database, and (iii) PK predictions of the library models not degrading beyond the agreed tolerance.
- The impact on ADME genes and on non-ADME genes is quantified and documented per species.
- Level 1-3 qualification passes with the final setting.

## Risks / open points
- The old PCR database covers few species, genes and tissues; agreement may not be quantifiable for all species.
- Fetal/adult mismatch and tissue mapping decisions (container mapping is a manual, biased process) propagate into the comparison.
- Library models were qualified with the old expression database; differences may reflect the data source change rather than the cutoff, so the comparison must include a "present only" (no TPM cutoff) arm.
- Bgee reports per-library TPM, not normalised TPM; the HPA limit of 1 nTPM is only an approximation.

## References
- [TPM_THRESHOLD_IMPACT.md](TPM_THRESHOLD_IMPACT.md), `Code/05-utilities/tpm_threshold_impact.R`
- Issue #15 (initial cutoff), [BGEE_16_MIGRATION.md](BGEE_16_MIGRATION.md)
- Human Protein Atlas transcriptomics method (1 nTPM limit)
