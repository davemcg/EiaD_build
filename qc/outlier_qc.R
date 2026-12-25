# outlier_qc.R -- core: build a metamoRph PCA reference and score samples against it
# Interactive use:  source("tmp/outlier_qc.R"); source("tmp/outlier_qc_plots.R"); source("tmp/outlier_qc_audit.R")
#
# Detects, per sample, relative to its *labelled group*:
#   label_swap      most nearest reference neighbours carry a different label
#   off_group_other far from own group's centroid (group-scaled distance past a Tukey fence)
#   unseen_group    label not present in the reference (>= min_group samples)
#   unscored        own group had no reference left in the held-out fit (can't be judged)
#
# Input is assumed to be linear CPM (genes x samples). See qc_build(input = ).
# NOT YET RUN -- written without an R session available. Expect to debug.

suppressPackageStartupMessages({
  library(metamoRph); library(dplyr); library(FNN); library(ggplot2)
})

# If the `conflicted` package is active, Bioconductor packages (Matrix, S4Vectors, BiocGenerics, ...)
# make base verbs ambiguous (unname, setdiff, table, ...) and it errors instead of choosing.
# Resolve every conflict once: dplyr wins for dplyr verbs, otherwise base, otherwise stats.
resolve_conflicts <- function() {
  if (!("package:conflicted" %in% search())) return(invisible(NULL))
  sc <- conflicted::conflict_scout()
  for (nm in names(sc)) {
    pk <- sub("^package:", "", unlist(sc[[nm]]))
    win <- intersect(c("dplyr", "base", "stats"), pk)[1]
    if (!is.na(win)) tryCatch(conflicted::conflict_prefer(nm, win, quiet = TRUE), error = function(e) NULL)
  }
  invisible(NULL)
}
resolve_conflicts()

# ---- thresholds (stored in the model so build and check always agree) ----
qc_params <- function(n_pcs = 30, knn_k = 1, min_group = 5, n_folds = 10, fence_k = 4,
                      # n_folds=10: each fit keeps ~90% of a group, so groups of ~12-15 samples stay above min_group
                      swap_own = 0.2, swap_top = 0.6)   # swap: <=20% of neighbours share my label, >=60% agree on another
  as.list(environment())

# accept data.frame, tibble, or Bioconductor DataFrame (e.g. colData) metadata
as_meta <- function(m) if (is.null(m)) NULL else tibble::as_tibble(as.data.frame(m, optional = TRUE))

fence <- function(x, k) { x <- x[is.finite(x)]; q <- quantile(x, c(.25, .75)); unname(q[2] + k * diff(q)) }

# group centroids (PC space) from reference rows `ids`
fit_groups <- function(S, lab, ids, P) {
  ids <- ids[!is.na(lab[ids])]; g <- lab[ids]
  tab <- table(g); keep <- names(tab)[tab >= P$min_group]
  if (length(keep) < 2) stop("Need >= 2 groups with >= min_group samples")
  cent <- t(sapply(keep, function(k) apply(S[ids[g == k], , drop = FALSE], 2, median)))
  list(groups = keep, cent = cent, ref_S = S[ids, , drop = FALSE], ref_lab = g)
}

# raw per-sample signals against a fit
score_raw <- function(fit, S, grp, P) {
  n <- nrow(S); gi <- match(grp, fit$groups); rows <- which(!is.na(gi))
  out <- tibble(sample_accession = rownames(S), group = grp, d_own = NA_real_)
  if (length(rows))
    out$d_own[rows] <- sqrt(rowSums((S[rows, , drop = FALSE] - fit$cent[gi[rows], , drop = FALSE])^2))
  # label swap: label vote among nearest reference neighbours
  nb <- matrix(fit$ref_lab[knnx.index(fit$ref_S, S, k = min(P$knn_k, nrow(fit$ref_S)))], nrow = n)
  out$knn_pred     <- apply(nb, 1, function(r) names(which.max(table(r))))
  out$knn_top_vote <- apply(nb, 1, function(r) max(table(r)) / length(r))
  out$knn_own_vote <- vapply(seq_len(n), function(i)   # NA when own group has no reference in this fit
    if (is.na(grp[i]) || !(grp[i] %in% fit$groups)) NA_real_ else mean(nb[i, ] == grp[i]), numeric(1))
  out
}

# raw signals -> group-scaled score, flags, and one `issue` label
finish <- function(model, raw) {
  P <- model$params
  raw |> left_join(model$grp_stats, by = "group") |>
    mutate(d_ratio = d_own / med_d,
           known  = group %in% model$groups,
           scored = !is.na(knn_own_vote),            # FALSE if own group had no reference in the held-out fit
           swap   = coalesce(known & scored & knn_own_vote <= P$swap_own & knn_top_vote >= P$swap_top &
                             knn_pred != group, FALSE),
           off    = known & coalesce(log(d_ratio) > model$fence$d, FALSE),
           issue  = case_when(!known ~ "unseen_group", swap ~ "label_swap", off ~ "off_group_other",
                              !scored ~ "unscored", TRUE ~ "ok"),
           fences_out = d_ratio / exp(model$fence$d)) |>
    select(sample_accession, group, issue, fences_out, swap, off, d_ratio, knn_pred,
           knn_own_vote, knn_top_vote)
}

# ============================================================
# qc_build
#   counts    genes x samples (linear CPM if input = "cpm", raw counts if "counts")
#   meta      data.frame with id_col + group_col
#   fold_col  optional meta column (e.g. "study_accession"): cross-fit leaving whole
#             studies out, so each study is judged only by the others
#   pca       optional existing run_pca() object (must use matching sample_scale)
#   pca_args  overrides for run_pca, e.g. list(ntop = 2000)
# returns an "mm_qc" model; model$reference_qc is the cross-fitted audit of the reference
# ============================================================
qc_build <- function(counts, meta, group_col, id_col = "sample_accession",
                     input = c("cpm", "counts"), fold_col = NULL,
                     pca = NULL, pca_args = list(), params = qc_params()) {
  input <- match.arg(input); P <- params; meta <- as_meta(meta)
  if (input == "cpm" && max(counts) < 30)
    warning("max value < 30: looks already log-transformed; consider pca_args = list(log1p = FALSE)")
  meta <- meta[match(colnames(counts), meta[[id_col]]), ]
  keep <- !is.na(meta[[group_col]]) & (is.null(pca) | colnames(counts) %in% rownames(pca$PCA$x))
  if (any(!keep)) message(sum(!keep), " samples dropped (no group label / not in pca)")
  counts <- counts[, keep]; meta <- meta[keep, ]
  if (is.null(pca)) {
    args <- modifyList(list(method = "irlba", irlba_n = 30, ntop = 2000, clip_max = 10,
                            sample_scale = if (input == "cpm") "none" else "cpm"), pca_args)
    pca <- do.call(run_pca, c(list(counts, meta), args))
  }
  pcs <- colnames(pca$PCA$x)[seq_len(min(P$n_pcs, ncol(pca$PCA$x)))]
  S <- pca$PCA$x[colnames(counts), pcs, drop = FALSE]
  lab <- setNames(as.character(meta[[group_col]]), colnames(counts))

  # cross-fitted reference scores: each sample scored against a fit that excludes it
  set.seed(1)
  if (is.null(fold_col)) {
    fold <- integer(length(lab)); single <- rep(TRUE, length(lab))
    for (g in unique(lab)) { i <- which(lab == g); fold[i] <- sample(rep_len(seq_len(P$n_folds), length(i))) }
  } else {
    # study-level holdout: a whole study lands in one fold, so each study is judged only by the others.
    st <- as.character(meta[[fold_col]]); u <- unique(st)
    fold <- unname(setNames(sample(rep_len(seq_len(P$n_folds), length(u))), u)[st])
    # ...but a group confined to one study (e.g. GTEx body tissues) would have no reference left,
    # so those groups get random sample-level folds instead.
    n_st <- tapply(st, lab, function(s) length(unique(s)))
    single <- unname(n_st[lab] < 2)
    for (g in unique(lab[single])) { i <- which(lab == g); fold[i] <- sample(rep_len(seq_len(P$n_folds), length(i))) }
    message(sum(single), " samples in ", length(unique(lab[single])),
            " single-study groups use sample-level holdout (weaker: own-study neighbours can vouch for them)")
  }
  cv <- bind_rows(lapply(seq_len(P$n_folds), function(f) {
    te <- which(fold == f); fit <- fit_groups(S, lab, which(fold != f), P)
    score_raw(fit, S[te, , drop = FALSE], lab[te], P) }))

  fit <- fit_groups(S, lab, seq_along(lab), P)
  grp_stats <- cv |> filter(group %in% fit$groups) |> group_by(group) |>
    summarise(n_ref = n(), med_d = median(d_own, na.rm = TRUE), .groups = "drop")
  tmp <- cv |> left_join(grp_stats, by = "group") |> mutate(d_ratio = d_own / med_d)
  model <- structure(list(
    pca = pca, pcs = pcs, fit = fit, groups = fit$groups, grp_stats = grp_stats,
    group_col = group_col, fold_col = fold_col, params = P,
    fence = list(d = fence(log(tmp$d_ratio), P$fence_k))), class = "mm_qc")
  model$reference_qc <- finish(model, cv)
  model$reference_qc$holdout <- unname(setNames(ifelse(single, "sample", "study"), colnames(counts))[model$reference_qc$sample_accession])
  print(model)
  invisible(model)
}

print.mm_qc <- function(x, ...) {
  cat("mm_qc model:", nrow(x$fit$ref_S), "reference samples,", length(x$groups), "groups,",
      length(x$pcs), "PCs\nCross-fitted reference issue rates:\n")
  print(round(prop.table(table(x$reference_qc$issue)), 3)); invisible(x)
}

# ============================================================
# qc_check: score new samples. meta optional (without it every sample is
# 'unseen_group' but you still get knn_pred = what it looks like).
# ============================================================
qc_check <- function(model, counts, meta = NULL, id_col = "sample_accession") {
  meta <- as_meta(meta)
  p <- model$pca$params
  if (p$sample_scale == "none" && p$log1p && max(counts) < 30)
    warning("max value < 30: query looks already log-transformed")
  proj <- metamoRph(counts, model$pca$PCA$rotation, model$pca$center_scale,
                    sample_scale = p$sample_scale, log1p = p$log1p)
  S <- as.matrix(proj)[, model$pcs, drop = FALSE]
  grp <- rep(NA_character_, ncol(counts))
  if (!is.null(meta) && model$group_col %in% names(meta))
    grp <- as.character(meta[[model$group_col]][match(colnames(counts), meta[[id_col]])])
  res <- finish(model, score_raw(model$fit, S, grp, model$params))
  if (!is.null(meta)) res <- left_join(res, meta |> select(any_of(c(id_col, "study_accession"))) |> distinct(),
                                       by = c("sample_accession" = id_col))
  res <- res |> arrange(match(issue, c("label_swap", "off_group_other", "unseen_group", "unscored", "ok")),
                        desc(fences_out))
  structure(list(scores = res, pcs = S), class = "mm_qc_check")
}

print.mm_qc_check <- function(x, ...) {
  cat(sum(!x$scores$issue %in% c("ok", "unscored")), "/", nrow(x$scores), "samples need review\n")
  print(dplyr::count(x$scores, issue)); invisible(x)
}
