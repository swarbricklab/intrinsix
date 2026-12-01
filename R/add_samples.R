# Incremental calling: add new samples to an already-called cohort without
# shifting the existing calls. PAM50 normalisation (Zhao4 / median-centring) is
# cohort-dependent, so simply re-calling the whole enlarged cohort can move
# borderline calls for prior samples. The Perou Lab recommendation is to recall
# ONE new sample at a time against the fixed reference cohort and keep only that
# sample's call. pam50_add_samples() automates that loop.

#' Add new samples to an already-called cohort (one-at-a-time recall)
#'
#' Calls each new sample against the reference cohort plus *only that sample*,
#' keeping the reference cohort's existing calls fixed. This follows the Perou Lab
#' recommendation: because PAM50 normalisation depends on the cohort "denominator",
#' adding samples in a single batch can shift prior borderline calls, so each new
#' sample is recalled individually against the stable reference.
#'
#' By default this returns PAM50 subtype calls + scores. Set `claudin_low = TRUE`
#' to also recall claudin-low one sample at a time (adds `call_clow`,
#' `silhouette_width` and `sil_width_bin` columns) —
#' claudin-low is whole-cohort clustering and therefore cohort-dependent too, so
#' prior CLOW assignments are likewise held fixed. This is much slower (a full
#' intrinsic clustering per new sample) and requires `new_expr`/`reference_expr`
#' to contain the intrinsic genes; off by default.
#'
#' @param reference_expr Reference expression (matrix genes x samples, or a
#'   SummarizedExperiment / AnnData / `.h5ad` path; see [pam50_subtype()]), columns
#'   = the already-called samples.
#' @param reference_samples Sample sheet for the reference cohort (an `id_col` and,
#'   for Zhao, a `subtype_col`).
#' @param new_expr Expression of the new samples (same accepted types as
#'   `reference_expr`).
#' @param layer For SE/AnnData/h5ad inputs, the assay/layer to use (see
#'   [pam50_subtype()]).
#' @param new_samples Sample sheet for the new samples (same columns as
#'   `reference_samples`).
#' @param reference_calls Optional pre-computed calls for the reference cohort:
#'   either `pam50_subtype()$calls` (native column names) or a `pam50_calls.tsv`
#'   from [pam50_run()] read with the sample id as row names (clean names; any
#'   sample-metadata columns are ignored). If `NULL`, computed once with the same
#'   settings.
#' @param claudin_low Logical; also recall claudin-low incrementally (adds a
#'   `call_clow` column). Slow (a clustering per new sample). Default `FALSE`.
#' @param gene_col,pam50_id_col,entrez_col For SE/AnnData/h5ad inputs, the
#'   `var`/`rowData` columns giving the gene symbols, the (drift-proof) classifier
#'   pcrIDs, and/or NCBI Entrez IDs; see [pam50_subtype()]. When `pam50_id_col` or
#'   `entrez_col` is set the PAM50 genes are selected via stable IDs on both cohorts.
#' @param subtype_col,zhao,calibration,collapse,id_col,map_symbols Passed to
#'   [pam50_subtype()]; the defaults match it (Zhao on when `subtype_col` is given).
#' @return A data frame of calls for the full cohort: the reference calls
#'   (unchanged) followed by one row per new sample, under the same clean, unique
#'   column names as [pam50_run()]'s `pam50_calls.tsv` (`score_basal`..
#'   `score_normal`, `call`, `confidence`, `ror_s`, `ror_s_group`,
#'   `proliferation_score`, `ror_p`, `ror_p_group`, `er_signature`,
#'   `her2_signature`, plus `call_clow`, `silhouette_width`, `sil_width_bin` with
#'   `claudin_low = TRUE`), then a logical `added` column (`FALSE` = reference,
#'   `TRUE` = newly added). Row names are the sample ids.
#' @seealso [pam50_subtype()]
#' @export
pam50_add_samples <- function(reference_expr, reference_samples,
                              new_expr, new_samples,
                              reference_calls = NULL, subtype_col = NULL,
                              zhao = !is.null(subtype_col),
                              calibration = if (zhao) -1 else NA,
                              collapse = "mean", id_col = "sample_id",
                              map_symbols = TRUE, claudin_low = FALSE, layer = NULL,
                              gene_col = NULL, pam50_id_col = NULL, entrez_col = NULL) {
  ref <- .resolve_input(reference_expr, reference_samples, layer, id_col,
                        gene_col = gene_col, pam50_id_col = pam50_id_col, entrez_col = entrez_col)
  reference_expr <- as.matrix(ref$expr); reference_samples <- ref$samples
  nw <- .resolve_input(new_expr, new_samples, layer, id_col,
                       gene_col = gene_col, pam50_id_col = pam50_id_col, entrez_col = entrez_col)
  new_expr <- as.matrix(nw$expr); new_samples <- nw$samples

  # Drift-proof PAM50 IDs (from pam50_id_col): positional on the resolved rows, so
  # name them by gene symbol now to survive the gene intersection/reorder below.
  ref_pam50_ids <- ref$pam50_ids
  if (!is.null(ref_pam50_ids)) names(ref_pam50_ids) <- rownames(reference_expr)

  # Expression columns are the source of truth; align the sheets to them.
  ref_ids <- colnames(reference_expr)
  new_ids <- colnames(new_expr)
  if (any(new_ids %in% ref_ids)) {
    stop("new sample id(s) collide with reference sample ids: ",
         paste(intersect(new_ids, ref_ids), collapse = ", "), call. = FALSE)
  }
  rownames(reference_samples) <- reference_samples[[id_col]]
  rownames(new_samples) <- new_samples[[id_col]]
  reference_samples <- reference_samples[ref_ids, , drop = FALSE]
  new_samples <- new_samples[new_ids, , drop = FALSE]

  # Common genes + sample-sheet columns.
  genes <- intersect(rownames(reference_expr), rownames(new_expr))
  if (length(genes) == 0L) stop("reference_expr and new_expr share no genes.", call. = FALSE)
  reference_expr <- reference_expr[genes, , drop = FALSE]
  new_expr <- new_expr[genes, , drop = FALSE]
  cols <- intersect(colnames(reference_samples), colnames(new_samples))

  # Re-align the drift-proof IDs to the common genes (now aligned to every matrix
  # below, since aug_expr = cbind(reference_expr, new col) keeps this row order).
  pam50_ids <- if (!is.null(ref_pam50_ids)) unname(ref_pam50_ids[genes]) else NULL

  sub_args <- list(subtype_col = subtype_col, zhao = zhao, calibration = calibration,
                   collapse = collapse, cluster = claudin_low, id_col = id_col,
                   map_symbols = map_symbols, pam50_ids = pam50_ids)

  # Reference calls (kept fixed). Compute once if not supplied.
  if (is.null(reference_calls)) {
    ref_res <- do.call(pam50_subtype,
                       c(list(reference_expr, samples = reference_samples), sub_args))
    reference_calls <- ref_res$calls
  }

  # One new sample at a time against the fixed reference.
  new_rows <- vector("list", length(new_ids))
  for (j in seq_along(new_ids)) {
    nid <- new_ids[j]
    aug_expr <- cbind(reference_expr, new_expr[, nid, drop = FALSE])
    aug_samples <- rbind(reference_samples[, cols, drop = FALSE],
                         new_samples[nid, cols, drop = FALSE])
    res_j <- do.call(pam50_subtype, c(list(aug_expr, samples = aug_samples), sub_args))
    new_rows[[j]] <- res_j$calls[nid, , drop = FALSE]
    message(sprintf("added %s -> %s", nid, res_j$calls[nid, "Call"]))
  }
  new_calls <- do.call(rbind, new_rows)

  # Rename both to the clean, unique schema before combining: the native layout
  # has `Her2` twice, so combining by name would drop the HER2 signature.
  reference_calls <- .clean_calls(reference_calls)
  new_calls <- .clean_calls(new_calls)
  if (!identical(colnames(reference_calls), colnames(new_calls))) {
    stop(sprintf(paste0("reference and new calls have different columns (reference: %s; ",
                        "new: %s). Supply reference_calls computed with the same ",
                        "settings (e.g. claudin_low)."),
                 paste(colnames(reference_calls), collapse = ", "),
                 paste(colnames(new_calls), collapse = ", ")), call. = FALSE)
  }
  out <- rbind(reference_calls, new_calls)
  out$added <- c(rep(FALSE, nrow(reference_calls)), rep(TRUE, nrow(new_calls)))
  out
}
