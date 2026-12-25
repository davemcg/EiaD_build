# outlier_qc_audit.R -- auditing an *unvalidated* reference (first model build)
# Needs: source("tmp/outlier_qc.R") first.  NOT YET RUN.

# What can and can't be audited? Per group: size, how many were scored, and by which holdout.
# Groups with n_scored == 0 (or tiny n) need a bigger n_folds / smaller min_group, or manual review.
qc_coverage <- function(model, meta = NULL, study_col = NULL, id_col = "sample_accession") {
  meta <- as_meta(meta)
  r <- model$reference_qc
  if (!is.null(meta) && !is.null(study_col))
    r <- dplyr::left_join(r, meta |> dplyr::select(dplyr::all_of(c(id_col, study_col))) |> dplyr::distinct(),
                          by = c("sample_accession" = id_col))
  out <- r |> dplyr::group_by(group) |>
    dplyr::summarise(n = dplyr::n(), n_scored = sum(issue != "unscored"),
                     holdout = paste(sort(unique(holdout)), collapse = "+"),
                     n_flagged = sum(!issue %in% c("ok", "unseen_group", "unscored")),
                     dplyr::across(dplyr::any_of(study_col), ~ dplyr::n_distinct(.x), .names = "n_studies"),
                     .groups = "drop")
  dplyr::arrange(out, n_scored, n)
}

# Ranked review table of the reference itself (swaps carry a suggested label)
qc_review <- function(model, meta = NULL, id_col = "sample_accession", study_col = NULL, only_flagged = TRUE) {
  meta <- as_meta(meta)
  r <- model$reference_qc |>
    dplyr::mutate(n_signals = rowSums(dplyr::across(c(swap, off)), na.rm = TRUE),
                  suggested_label = ifelse(issue == "label_swap", knn_pred, NA_character_))
  if (!is.null(meta) && !is.null(study_col))
    r <- dplyr::left_join(r, meta |> dplyr::select(dplyr::all_of(c(id_col, study_col))) |> dplyr::distinct(),
                          by = c("sample_accession" = id_col))
  if (only_flagged) r <- dplyr::filter(r, !issue %in% c("ok", "unseen_group", "unscored"))
  dplyr::arrange(r, match(issue, c("label_swap", "off_group_other")),
                 dplyr::desc(n_signals), dplyr::desc(fences_out))
}

# Are flags concentrated in particular studies? (batch / whole-study mislabel signature)
qc_study_table <- function(model, meta, study_col, id_col = "sample_accession") {
  meta <- as_meta(meta)
  model$reference_qc |>
    dplyr::left_join(meta |> dplyr::select(dplyr::all_of(c(id_col, study_col))) |> dplyr::distinct(),
                     by = c("sample_accession" = id_col)) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(study_col)), group) |>
    dplyr::summarise(n = dplyr::n(), n_scored = sum(issue != "unscored"),
                     n_flag = sum(!issue %in% c("ok", "unseen_group", "unscored")),
                     frac = n_flag / pmax(n_scored, 1), .groups = "drop") |>
    dplyr::filter(n_flag > 0) |> dplyr::arrange(dplyr::desc(frac), dplyr::desc(n_flag))
}

# Iterative audit: build -> drop high-confidence problems -> rebuild. Never relabels.
#   drop        which issue types are removed between rounds
#   min_fences  non-swap issues must be at least this many fences out to be dropped
#   ...         passed to qc_build (e.g. fold_col = "study_accession", params)
qc_audit <- function(counts, meta, group_col, rounds = 3,
                     drop = "label_swap", min_fences = 1.5,
                     id_col = "sample_accession", ...) {
  keep <- colnames(counts); flags <- list()
  for (r in seq_len(rounds)) {
    message("---- audit round ", r, " (", length(keep), " samples) ----")
    model <- qc_build(counts[, keep], meta, group_col, id_col = id_col, ...)
    bad <- model$reference_qc |>
      dplyr::filter(issue %in% drop, issue == "label_swap" | dplyr::coalesce(fences_out, 0) >= min_fences)
    if (nrow(bad) == 0) { message("No further high-confidence flags."); break }
    flags[[r]] <- dplyr::mutate(bad, round = r)
    keep <- setdiff(keep, bad$sample_accession)
  }
  list(model = model, flags = dplyr::bind_rows(flags), kept = keep)
}
