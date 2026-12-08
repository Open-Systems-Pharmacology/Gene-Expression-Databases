# Workaround for Ensembl BioMart rejecting HTTP POST (HTTP 405 Method Not Allowed).
#
# Since the Ensembl site move (www.ensembl.org/biomart now redirects to the current
# archive host) biomaRt <= 2.62.1 fails in getBM(): it submits every query via POST
# (httr2::req_body_form), which the BioMart service now answers with 405, while the
# same query as GET works. biomaRt 2.62.1 is the newest version for R 4.4 / Bioconductor 3.20.
#
# enable_biomart_get_transport() replaces biomaRt's internal query submit function in the
# running R session (the installed package is not modified) with a GET based one.
# It is only activated on demand (see getBM_retry() in PrepareBioMarts.R) and can be
# removed once a biomaRt release handles the new service.

biomart_submit_query_get <- function(host, query, http_config = list()) {
  req <- httr2::request(host)
  req <- httr2::req_url_query(req, query = query)
  req <- httr2::req_timeout(req, max(getOption("timeout", default = 300), 300))
  if (length(http_config) > 0) {
    req <- do.call(httr2::req_options, c(list(req), as.list(http_config)))
  }
  # httr2 follows redirects (e.g. www.ensembl.org -> jun2026.archive.ensembl.org) and
  # raises an error for HTTP error statuses
  httr2::resp_body_string(httr2::req_perform(req))
}

enable_biomart_get_transport <- function() {
  if (isTRUE(getOption("osp.biomart_get_transport"))) {
    return(invisible(FALSE))
  }
  ns <- asNamespace("biomaRt")
  if (!exists(".submitQueryXML", envir = ns, inherits = FALSE)) {
    stop("biomaRt does not provide .submitQueryXML(); GET transport workaround cannot be applied ",
         "(biomaRt version ", as.character(utils::packageVersion("biomaRt")), ").", call. = FALSE)
  }
  utils::assignInNamespace(".submitQueryXML", biomart_submit_query_get, ns = "biomaRt")
  options(osp.biomart_get_transport = TRUE)
  message("BioMart rejected POST (HTTP 405): switched biomaRt queries to GET.")
  invisible(TRUE)
}

# TRUE if an error message from biomaRt is the "405 Method Not Allowed" case
is_biomart_405_error <- function(message) {
  grepl("\\b405\\b|Method Not Allowed", message, ignore.case = TRUE)
}
