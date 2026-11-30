# Clean call schema shared by `pam50_run()` and `pam50_add_samples()`.
#
# The classifier core (.classify_core) keeps the Perou-native column names, which
# include `Her2` twice (the Her2 centroid score and the HER2 signature). Anything
# that selects or combines columns by name silently loses one of them, so every
# tabular output is renamed to this unique, snake_case schema first.

.native_call_cols <- c(
  "Basal", "Her2", "LumA", "LumB", "Normal", "Call", "Confidence",
  "ROR-S (Subtype Only)", "ROR-S Group (Subtype Only)", "Proliferation Score",
  "ROR-P (Subtype + Proliferation)", "ROR-P Group (Subtype + Proliferation)",
  "ER", "Her2"
)

.clean_call_cols <- c(
  "score_basal", "score_her2", "score_luma", "score_lumb", "score_normal",
  "call", "confidence", "ror_s", "ror_s_group", "proliferation_score",
  "ror_p", "ror_p_group", "er_signature", "her2_signature"
)

# Optional clustering annotations, in output order.
.clean_cluster_cols <- c("call_clow", "silhouette_width", "sil_width_bin")

#' Rename a call table to the clean, unique schema
#'
#' Accepts either the Perou-native layout (as in `pam50_subtype()$calls`: the 14
#' fixed classifier columns first, then optional `Call_CLOW` / `silhouette_width`)
#' or a table already in the clean schema (e.g. a `pam50_calls.tsv` written by
#' `intrinsix run`, whose sample-metadata columns are dropped here). Returns only
#' the classifier columns (plus clustering annotations when present), row names
#' preserved.
#' @noRd
.clean_calls <- function(calls) {
  n_core <- length(.native_call_cols)
  if (ncol(calls) >= n_core &&
      identical(colnames(calls)[seq_len(n_core)], .native_call_cols)) {
    out <- calls[, seq_len(n_core), drop = FALSE]
    colnames(out) <- .clean_call_cols
    if (!is.null(calls$Call_CLOW)) out$call_clow <- calls$Call_CLOW
    if (!is.null(calls$silhouette_width)) {
      out$silhouette_width <- calls$silhouette_width
      out$sil_width_bin <- ifelse(calls$silhouette_width < 0, "Negative", "Positive")
    }
    return(out)
  }
  if (all(.clean_call_cols %in% colnames(calls))) {
    keep <- c(.clean_call_cols, intersect(.clean_cluster_cols, colnames(calls)))
    return(calls[, keep, drop = FALSE])
  }
  stop("intrinsix: unrecognised call-table layout; expected the classifier's native ",
       "columns (Basal, Her2, ..., ER, Her2) or the clean schema (score_basal, ..., ",
       "her2_signature).", call. = FALSE)
}
