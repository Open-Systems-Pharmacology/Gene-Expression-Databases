# Impact of the TPM detection cutoff on the ADME genes of every species (see TPM_THRESHOLD_IMPACT.md).
# Reads the raw Bgee 16.0 caches in BgeeDBs/ (read-only), writes tpm_threshold_impact.csv next to this script.
# Runtime: ~15 min, the Human cache (56 GB) dominates.
suppressMessages({library(DBI);library(RSQLite);library(dplyr)})
root <- file.path(here::here(), "BgeeDBs")
out <- file.path(here::here(), "Code", "05-utilities")
dirs <- sort(Sys.glob(file.path(root, "*_Bgee_16_0")))
# small first, human last
sz <- file.size(Sys.glob(file.path(dirs, "*.db"))); dirs <- dirs[order(sz)]
thr <- c(1, 2, 5, 10)
res <- list()
for (d in dirs) {
  sp <- sub("_Bgee_16_0$", "", basename(d)); f <- Sys.glob(file.path(d, "*.db"))[1]
  t0 <- Sys.time(); cat(sp, "...\n", file = tempfile(), append = TRUE)
  con <- dbConnect(SQLite(), f, flags = SQLITE_RO)
  if (!"AnnotationTable_ADME" %in% dbListTables(con)) { cat(sp, "no ADME table\n", file = tempfile(), append = TRUE); dbDisconnect(con); next }
  adme <- dbGetQuery(con, "select distinct variant_name g from AnnotationTable_ADME")$g
  gt <- dbGetQuery(con, 'select "Gene.ID" g, "Anatomical.entity.name" t, max(TPM) m from rna_seq where "Detection.flag"=\'present\' and "Anatomical.entity.name" != \'multicellular organism\' group by 1,2')
  dbDisconnect(con)
  gt <- gt[gt$g %in% adme, ]
  gmax <- tapply(gt$m, gt$g, max)
  base_g <- sum(gmax > 1); base_gt <- sum(gt$m > 1)
  for (t in thr) for (op in c(">", ">=")) {
    keep <- if (op == ">") gt$m > t else gt$m >= t
    kg <- if (op == ">") gmax > t else gmax >= t
    res[[length(res) + 1]] <- data.frame(species = sp, n_adme = length(adme), adme_with_present_call = length(gmax),
      rule = paste0("TPM ", op, " ", t), adme_genes_kept = sum(kg), adme_genes_zeroed_vs_gt1 = base_g - sum(kg & gmax > 1),
      gene_tissue_pairs_kept = sum(keep), pairs_zeroed_vs_gt1 = base_gt - sum(keep & gt$m > 1))
  }
  write.csv(do.call(rbind, res), file.path(out, "tpm_threshold_impact.csv"), row.names = FALSE)
  cat(sp, "done", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n", file = tempfile(), append = TRUE)
}
cat("ALL DONE\n", file = tempfile(), append = TRUE)
