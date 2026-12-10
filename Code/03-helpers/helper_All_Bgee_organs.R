#### Get information on annotated organs from all species
## This information is needed to map the organ information from data source to the
## PK-Sim internal organ compartment nomenclature (found in TAB_CONTAINER_TISSUE.txt)
## If names are not matched the expression data can not be linked to the PK-Sim organ compartment!

#' Build Bgee organ and age lookup tables for all species
#'
#' Downloads Bgee RNA-Seq annotation for all species and writes
#' BgeeOrgans.txt and BgeeAges.txt to BgeeDBs/. These files must exist
#' before GeneratePKsimDB can map tissues to PK-Sim container names.
#' Results are cached; re-running overwrites the files.
#'
#' @param PATH Character. Absolute path to the repository root.
#' @return Invisibly NULL. Side effect: writes BgeeOrgans.txt and BgeeAges.txt.
build_bgee_lookup_tables <- function(PATH) {
  source(paste0(PATH, "/Code/03-helpers/helper_Species.R"))

  ALL_SPECIE_LOCAL <- c("Human", PharmaSpecies, AnimalHealthSpecies)

  dir.create(file.path(PATH, "BgeeDBs"), showWarnings = FALSE)
  old_wd <- setwd(file.path(PATH, "BgeeDBs"))
  on.exit(setwd(old_wd), add = TRUE)

  Organs <- tibble::tibble()
  Ages <- Organs

  for (SPECIE in ALL_SPECIE_LOCAL) {
    SPECIE_LAT <- get_species_latin(SPECIE)

    bgee <- BgeeDB::Bgee$new(species = SPECIE_LAT, dataType = "rna_seq")
    print(paste0("Collecting Bgee annotation for: ", SPECIE))

    annotation_bgee <- BgeeDB::getAnnotation(bgee)
    TMP1 <- tibble::tibble(annotation_bgee[[1]]) |>
      dplyr::select(Anatomical.entity.name, Anatomical.entity.ID)

    TMP2 <- tibble::tibble(annotation_bgee[[1]]) |>
      dplyr::select(Stage.name, Stage.ID)

    Organs <- rbind(Organs, TMP1) |> dplyr::distinct()
    Ages   <- rbind(Ages,   TMP2) |> dplyr::distinct()
  }

  utils::write.table(
    Organs |>
      dplyr::mutate(Anatomical.entity.name = toupper(Anatomical.entity.name)) |>
      dplyr::arrange(Anatomical.entity.name) |>
      dplyr::distinct(),
    file      = "BgeeOrgans.txt",
    row.names = FALSE,
    sep       = ";",
    quote     = FALSE,
    append    = FALSE
  )
  utils::write.table(
    Ages |>
      dplyr::mutate(Stage.name = toupper(Stage.name)) |>
      dplyr::arrange(Stage.ID) |>
      dplyr::distinct(),
    file      = "BgeeAges.txt",
    row.names = FALSE,
    sep       = ";",
    quote     = FALSE,
    append    = FALSE
  )
  invisible(NULL)
}

