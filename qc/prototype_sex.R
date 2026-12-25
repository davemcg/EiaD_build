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

meta <- data.table::fread("data/2026_11_27_EiaD.meta.tsv.gz")
gene_count_meta <- tibble(sample_accession = colnames(sample_mat)) |>
  left_join(meta |> as_tibble() |>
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

# ---- sex-call parameters ---------------------------------------------------------
x_genes <- "XIST"
y_genes <- c("USP9Y", "EIF1AY", "KDM5D", "UTY", "RPS4Y1", "DDX3Y", "ZFY")

valley <- 2; spread <- 2   # delta band: female if delta >= 4, male if delta <= 0
y_min     <- 1             # min Y score to support a male call
x_floor   <- 1             # XIST must exceed this for any female call, and below it (with low Y) = no signal
y_lo      <- 0.3           # "virtually no chrY"
min_depth <- 0             # raise to keep shallow libraries out of the Y-absent call

missing <- setdiff(c(x_genes, y_genes), rownames(mat_sym))
if (length(missing)) stop("not in mat_sym: ", paste(missing, collapse = ", "))

lc_all <- normalize_data(mat_sym)   # log1p CPM
lc <- tibble(sample_accession = colnames(lc_all),
             Xscore   = colMeans(lc_all[x_genes, , drop = FALSE]),
             Yscore   = colMeans(lc_all[y_genes, , drop = FALSE]),
             lib_size = colSums(mat_sym)) |>
  mutate(XYdelta = Xscore - Yscore)

call_levels <- c("female", "female (Y-absent)", "male", "ambiguous", "low signal")

chk <- gene_count_meta |>
  left_join(lc, by = "sample_accession") |>
  mutate(study = meta_df[sample_accession, study_col],
         label = tolower(Sex),
         call_class = case_when(
           Yscore < y_lo & Xscore > x_floor & lib_size >= min_depth ~ "female (Y-absent)",
           Xscore <= x_floor & Yscore < y_min                       ~ "low signal",
           XYdelta >= valley + spread                               ~ "female",
           XYdelta <= valley - spread & Yscore >= y_min             ~ "male",
           TRUE                                                     ~ "ambiguous"),
         call_class = factor(call_class, levels = call_levels),
         sex_call = case_when(call_class %in% c("female", "female (Y-absent)") ~ "female",
                              call_class == "male"                             ~ "male"),
         agreement = case_when(is.na(sex_call)    ~ "no call",
                               is.na(label)       ~ "unlabeled",
                               sex_call == label  ~ "label ok",
                               TRUE               ~ "label conflicts"))

count(chk, label, call_class, agreement)
chk |> filter(agreement == "label conflicts") |> count(study, label, sex_call, sort = TRUE)

# ---- plots --------------------------------------------------------------------------
ggplot(chk, aes(XYdelta, fill = label)) +
  geom_histogram(bins = 60, alpha = .6, position = "identity") +
  geom_vline(xintercept = c(valley - spread, valley + spread), linetype = 2) +
  cowplot::theme_cowplot()

lim <- range(c(chk$Xscore, chk$Yscore), na.rm = TRUE)

ggplot(chk, aes(Yscore, Xscore)) +
  # Y-absent female zone (light orange) and no-signal corner (grey)
  annotate("rect", xmin = -Inf, xmax = y_lo, ymin = x_floor, ymax = Inf,
           fill = "#d95f02", alpha = .08) +
  annotate("rect", xmin = -Inf, xmax = y_min, ymin = -Inf, ymax = x_floor,
           fill = "grey80", alpha = .6) +
  geom_abline(slope = 1, intercept = c(valley - spread, valley + spread),
              linetype = 2, color = "grey30") +
  geom_point(aes(color = call_class), alpha = .5, size = 1.5) +
  geom_point(data = filter(chk, agreement == "label conflicts"),
             shape = 21, size = 3.5, stroke = 1, color = "black") +
  ggrepel::geom_text_repel(data = filter(chk, agreement == "label conflicts"),
                           aes(label = sample_accession), size = 2.5,
                           max.overlaps = 30, bg.colour = "white") +
  scale_color_manual(values = c(female = "#d95f02", "female (Y-absent)" = "#fdae6b",
                                male = "#1b9e77", ambiguous = "#7570b3",
                                "low signal" = "grey50"),
                     drop = FALSE, name = "call") +
  coord_equal(xlim = lim, ylim = lim) +
  facet_wrap(~ label, labeller = label_both) +
  cowplot::theme_cowplot() +
  labs(x = paste0("mean log1p CPM: ", paste(y_genes, collapse = "/")),
       y = paste0("mean log1p CPM: ", paste(x_genes, collapse = "/")))




ggplot(chk, aes(Yscore, Xscore)) +
  # Y-absent female zone (light orange) and no-signal corner (grey)
  annotate("rect", xmin = -Inf, xmax = y_lo, ymin = x_floor, ymax = Inf,
           fill = "#d95f02", alpha = .08) +
  annotate("rect", xmin = -Inf, xmax = y_min, ymin = -Inf, ymax = x_floor,
           fill = "grey80", alpha = .6) +
  geom_abline(slope = 1, intercept = c(valley - spread, valley + spread),
              linetype = 2, color = "grey30") +
  geom_point(aes(color = call_class), alpha = .5, size = 1.5) +
  geom_point(data = filter(chk, agreement == "label conflicts"),
             shape = 21, size = 3.5, stroke = 1, color = "black") +
  ggrepel::geom_text_repel(data = filter(chk, agreement == "label conflicts"),
                           aes(label = sample_accession), size = 2.5,
                           max.overlaps = 30, bg.colour = "white") +
  scale_color_manual(values = c(female = "#d95f02", "female (Y-absent)" = "#fdae6b",
                                male = "#1b9e77", ambiguous = "#7570b3",
                                "low signal" = "grey50"),
                     drop = FALSE, name = "call") +
  coord_equal(xlim = lim, ylim = lim) +
  cowplot::theme_cowplot() +
  labs(x = paste0("mean log1p CPM: ", paste(y_genes, collapse = "/")),
       y = paste0("mean log1p CPM: ", paste(x_genes, collapse = "/")))


new_cols <- c("sex_predict", "Xscore", "Yscore")

gene_count_meta <- gene_count_meta |>
  dplyr::select(-any_of(new_cols)) |>
  left_join(chk |> transmute(sample_accession,
                             # confident expression call wins; otherwise keep a valid existing label
                             sex_predict = coalesce(sex_call,
                                                    if_else(label %in% c("female", "male"),
                                                            label, NA_character_)),
                             Xscore, Yscore),
            by = "sample_accession")

stopifnot(nrow(gene_count_meta) == ncol(sample_mat),
          !anyDuplicated(gene_count_meta$sample_accession))

count(gene_count_meta, Sex, sex_predict)


#gene_count_meta |> write_tsv("../data/")
