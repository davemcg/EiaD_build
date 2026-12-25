library(org.Hs.eg.db)
library(AnnotationDbi)
library(SummarizedExperiment)
library(tidyverse)
library(metamoRph)

# 
# Build all sample ref pca (with ENSG and SYMBOL notation)
# Build eye only  sample ref pca (with ENSG and SYMBOL notation)
# ---- parameters ---------------------------------------------------------------
se_path      <- "~/data/vogda/eiad/se_h5/se_gene_human.20261202.hdf5/"
out_dir      <- path.expand("~/data/vogda/eiad/reference_pca")
tissue_col   <- "Tissue"
study_col    <- "study_accession"
sex_col      <- "Sex"
donor_col    <- NULL            # e.g. the GTEx subject-id column; if set, donors in the
n_per_tissue <- 25
seed         <- 20261203
version      <- "2026-12-03"
clip_max     <- 10
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- load + align metadata ----------------------------------------------------
eiad <- HDF5Array::loadHDF5SummarizedExperiment(se_path)
sample_mat <- assay(eiad, "counts") |> as.matrix()

gene_count_meta <- tibble(sample_accession = colnames(sample_mat)) |>
  left_join(colData(eiad) |> as_tibble() |>
              # these fields duplicate rows for the odd GTEx metadata
              dplyr::select(-sample_title, -gtex_sra_run_accession, -run_accession) |>
              distinct(),
            by = "sample_accession")
stopifnot(nrow(gene_count_meta) == ncol(sample_mat),
          !anyDuplicated(gene_count_meta$sample_accession))

meta_df <- as.data.frame(gene_count_meta)
rownames(meta_df) <- meta_df$sample_accession

# ---- matrices: ENSG (version-stripped) and gene symbol -------------------------
ens <- sub("\\..*$", "", rownames(sample_mat))          # strips .version and _PAR_Y
sym <- mapIds(org.Hs.eg.db, keys = unique(ens), column = "SYMBOL",
              keytype = "ENSEMBL", multiVals = "first")  # names = ENSG, values = symbol

collapse_rows <- function(m, ids) {                      # sum duplicate ids, drop NA/empty
  keep <- !is.na(ids) & ids != ""
  rowsum(m[keep, , drop = FALSE], ids[keep])
}
mat_ens <- collapse_rows(sample_mat, ens)
mat_sym <- collapse_rows(sample_mat, unname(sym[ens]))

# ---- core selection: up to n_core per group, spread across studies ------------
pick_core <- function(meta, n_core = n_per_tissue, balance_col = NULL) {
  set.seed(seed)
  d <- meta |> filter(is.na(Perturbation), !is.na(.data[[tissue_col]]))
  if (!is.null(balance_col)) d <- d |> filter(!is.na(.data[[balance_col]]))
  grp <- c(tissue_col, balance_col)
  d |>
    group_by(across(all_of(c(grp, study_col)))) |> mutate(w = 1 / n()) |> ungroup() |>
    group_by(across(all_of(grp))) |>
    group_modify(~ slice_sample(.x, n = min(nrow(.x), n_core), weight_by = w)) |>
    ungroup() |>
    pull(sample_accession)
}

# ---- one builder for every reference -------------------------------------------
build_reference <- function(mat, 
                            core_ids, 
                            description, 
                            label_col = tissue_col,
                            num_PCs = 50, 
                            force_genes = NULL, 
                            ntop = 1000) {
  small <- length(core_ids) <= 100
  if (length(force_genes))   # zero-variance genes make run_pca(clip_max=) stop
    force_genes <- force_genes[apply(mat[force_genes, core_ids, drop = FALSE], 1, var) > 0]
  ref <- run_pca(mat[, core_ids], meta_df[core_ids, ],
                 method = if (small) "prcomp" else "irlba",
                 irlba_n = min(50, length(core_ids) - 1),
                 ntop = ntop,
                 clip_max = clip_max,
                 hvg_force = force_genes,
                 remove_regex = "")                      # exclusions already applied above
  ref$info$description <- description
  
  other <- setdiff(colnames(mat), core_ids)
  proj  <- metamoRph(mat[, other, drop = FALSE], ref)
  stopifnot(identical(colnames(proj), colnames(ref$PCA$x)))
  
  list(ref   = ref,
       core  = core_ids,
       pca   = rbind(ref$PCA$x, as.matrix(proj))[gene_count_meta$sample_accession, ],
       model = model_build(ref$PCA$x, ref$meta[[label_col]],
                           num_PCs = num_PCs, verbose = FALSE))
}


# ---- the references ---------------------------------------------------------------
refs <- list(
  eiad_ensembl     = build_reference(mat_ens, pick_core(gene_count_meta),
                            "eiad all tissues (no perturbation), 2026-12"),
  eiad_symbol     = build_reference(mat_sym, pick_core(gene_count_meta),
                                    "eiad all tissues (no perturbation), 2026-12"),
  eiad_eye_ensembl     = build_reference(mat_ens, pick_core(filter(gene_count_meta, Cohort == "Eye")),
                            "eiad eye cohort only (no perturbation), 2026-12"),
  eiad_eye_symbol     = build_reference(mat_sym, pick_core(filter(gene_count_meta, Cohort == "Eye")),
                                         "eiad eye cohort only (no perturbation), 2026-12"))



# ---- plot ---------------------------------------------------------------------------
pal <- c(pals::okabe(), pals::trubetskoy(), pals::alphabet()) |> unname()

pca_tbl <- function(x) {
  gene_count_meta |>
    mutate(in_core = sample_accession %in% x$core) |>
    left_join(as_tibble(x$pca, rownames = "sample_accession"), by = "sample_accession")
}

plot_pca <- function(d, title, x = "PC1", y = "PC2", color_col = tissue_col) {
  ggplot(d, aes(.data[[x]], .data[[y]], color = .data[[color_col]])) +
    geom_point(alpha = 0.7) +
    ggrepel::geom_text_repel(
      data = d |> group_by(.data[[color_col]]) |>
        summarise(!!x := median(.data[[x]]), !!y := median(.data[[y]]), .groups = "drop"),
      aes(label = .data[[color_col]]), bg.colour = "white") +
    scale_color_manual(values = pal) +
    cowplot::theme_minimal_grid() +
    theme(legend.position = "none") + ggtitle(title)
}

plot_pca(pca_tbl(refs$eiad_symbol), "All tissues")
plot_pca(pca_tbl(refs$eiad_eye_symbol) |> filter(Cohort == "Eye"), "Eye only")


# ---- save -------------------------------------------------------
iwalk(refs, \(x, nm) {
  save_reference(x$ref, file.path(out_dir, paste0(nm, "_", version, "_reference.rds")))  # slim
  saveRDS(x$model, file.path(out_dir, paste0(nm, "_", version, "_model.rds")))
  writeLines(x$core, file.path(out_dir, paste0(nm, "_", version, "_core_samples.txt")))
})
