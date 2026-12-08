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
  # Some Ensembl archive hosts break HTTP/2 streams mid-download ("INTERNAL_ERROR"); HTTP/1.1 is
  # selected on demand (option osp.biomart_http1, see is_biomart_http2_error())
  if (isTRUE(getOption("osp.biomart_http1"))) {
    req <- httr2::req_options(req, http_version = 2L) # CURL_HTTP_VERSION_1_1
  }
  # httr2 follows redirects (e.g. www.ensembl.org -> jun2026.archive.ensembl.org) and
  # raises an error for HTTP error statuses
  httr2::resp_body_string(httr2::req_perform(req))
}

enable_biomart_get_transport <- function(reason = "BioMart rejected POST (HTTP 405)") {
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
  message(reason, ": switched biomaRt queries to GET.")
  invisible(TRUE)
}

# TRUE if an error message from biomaRt is the "405 Method Not Allowed" case
is_biomart_405_error <- function(message) {
  grepl("\\b405\\b|Method Not Allowed", message, ignore.case = TRUE)
}

# TRUE if an error message from biomaRt/curl is an HTTP/2 stream or framing error
is_biomart_http2_error <- function(message) {
  grepl("HTTP/2|framing layer|INTERNAL_ERROR", message, ignore.case = TRUE)
}
