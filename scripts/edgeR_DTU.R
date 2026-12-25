# ============================================================================
# Differential Transcript Usage: fetal vs adult, controlling for study
# Salmon (with bootstraps) -> edgeR catchSalmon -> diffSpliceDGE
# ============================================================================
#
# Requires per-sample Salmon output produced with bootstraps, e.g.
#   salmon quant ... --numBootstraps 100 ...
# (Gibbs sampling --numGibbsSamples also works.)
#
# Inputs expected:
#   - samples.csv:  sample_accession, Age ("fetal"/"adult"), study, salmon_dir
#   - tx2gene.csv:  TXNAME, GENEID
# ============================================================================

suppressPackageStartupMessages({
  library(edgeR)          # >= 4.0 for catchSalmon + diffSpliceDGE
  library(data.table)
})


# ---- 0. Samples --------------------------------------------------------------
salmon_base <- "/Volumes/data/projects/nei/mcgaughey/EiaD_2026/salmon_quant/"
salmon_dirs <- list.dirs(salmon_base, recursive = FALSE)

# ---- 1. Metadata -------------------------------------------------------------
meta <- fread('data/2026_05_28_EiaD.meta.tsv.gz')
# filter to:
# exists in salmon_dirs
# Retina (not AMD)
meta <- meta %>% 
  filter(sample_accession %in% basename(salmon_dirs)) %>% 
  filter(Organism == 'Homo sapiens', Tissue == 'Retina') %>% 
  filter(is.na(Perturbation) | Perturbation == 'MGS 1') %>% 
  filter(is.na(Sub_Tissue) | Sub_Tissue == 'Macula' | Sub_Tissue == 'Peripheral') # remove endothelial / RGC

# set organoid and ESC as fetal
meta <- meta %>% mutate(Age = case_when(Source %in% c("Organoid", "ESC") ~ 'Fetal',
                                        TRUE ~ Age))

meta$Age <- factor(meta$Age, levels = c("Adult","Fetal"))
meta$study_accession <- factor(meta$study_accession)

setkey(meta, sample_accession)

stopifnot(all(file.exists(file.path(salmon_dirs, "quant.sf"))))

# Load Anno. Use a single quant.sf file.
anno <- data.table::fread(paste0(salmon_base, meta$sample_accession[1], "/quant.sf")) 
anno$Gene <- sapply(anno$Name,function(x) strsplit(x,'\\|')[[1]][6])
tx2gene <- anno %>% select(TXNAME = Name, GENEID = Gene)

# ---- 2.  Salmon import with bootstrap-based overdispersion -----------
# catchSalmon reads quant.sf + bootstraps and returns:
#   $counts      : tx x sample count matrix (point estimates)
#   $annotation  : per-transcript info incl. $Overdispersion (tech CV^2 from boots)
catch <- edgeR::catchSalmon(paths = paste0(salmon_base, meta$sample_accession), verbose = TRUE)

tx_ids   <- rownames(catch$counts)
counts <- catch$counts
colnames(counts) <- basename(colnames(counts))
counts   <- counts[, meta$sample_accession]              # enforce metadata order
overdisp <- catch$annotation$Overdispersion
annotation <- catch$annotation
# rm(catch); gc()

# ---- 3. Build DGEList; divide counts by per-tx overdispersion ----------------
# This is the recommended edgeR adjustment for Salmon bootstraps: it inflates
# variance for transcripts whose abundance is uncertain due to multi-mapping.
stopifnot(all(tx_ids == tx2gene$TXNAME)) # ensure tx lining up
y <- DGEList(
  counts  = counts / overdisp,
  samples = meta,
  genes   = data.frame(
    TXNAME        = tx2gene$TXNAME,
    GENEID        = tx2gene$GENEID,
    Length        = annotation$Length,
    EffectiveLength = annotation$EffectiveLength,
    Overdispersion  = overdisp,
    row.names     = tx_ids,
    stringsAsFactors = FALSE
  )
)
stopifnot(!anyNA(y$genes$GENEID))   # all transcripts must map to a gene

# ---- 4. Filter ---------------------------------------------------------------
# For DTU, also drop genes with only one expressed transcript (nothing to test).
keep_expr <- filterByExpr(y, group = meta$Age)
y <- y[keep_expr, , keep.lib.sizes = FALSE]

tx_per_gene <- table(y$genes$GENEID)
multi_tx_genes <- names(tx_per_gene)[tx_per_gene >= 2]
y <- y[y$genes$GENEID %in% multi_tx_genes, , keep.lib.sizes = FALSE]
message("Retained ", nrow(y), " transcripts across ",
        length(unique(y$genes$GENEID)), " multi-isoform genes")

# ---- 5. Normalize ------------------------------------------------------------
y <- normLibSizes(y)

# ---- 6. Design: control for study, test Age ----------------------------
# Using ~ study_accession + Age puts Age last; its coefficient is the contrast
# of interest (fetal vs adult), already adjusted for study.
design <- model.matrix(~ study_accession + Age, data = meta)
colnames(design) <- make.names(colnames(design))
coef_of_interest <- grep("^Age", colnames(design), value = TRUE)
stopifnot(length(coef_of_interest) == 1L)
message("Testing coefficient: ", coef_of_interest)

# Quick sanity check: design is full rank and study isn't confounded with age.
qr_d <- qr(design)
stopifnot(qr_d$rank == ncol(design))

# ---- 7. Dispersion + QL fit --------------------------------------------------
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design, robust = TRUE)

# ---- 8. DTU test -------------------------------------------------------------
# diffSpliceDGE treats transcripts of a gene like exons of a gene: it tests
# whether the fetal/adult log-FC of a transcript differs from its gene's
# average log-FC, i.e. a change in *usage* rather than overall expression.
sp <- diffSpliceDGE(
  fit,
  coef    = coef_of_interest,
  geneid  = "GENEID",
  exonid  = "TXNAME"
)

# Gene-level DTU calls (Simes is the standard, robust choice).
gene_dtu <- topSpliceDGE(sp, test = "Simes",  number = Inf)
gene_F   <- topSpliceDGE(sp, test = "gene",   number = Inf)   # gene-level F
tx_dtu   <- topSpliceDGE(sp, test = "exon",   number = Inf)   # per-transcript

# ---- 9. Save -----------------------------------------------------------------
dir.create("results", showWarnings = FALSE)
saveRDS(y,       "results/dgelist.rds")
saveRDS(fit,     "results/glmqlfit.rds")
saveRDS(sp,      "results/diffspliceDGE.rds")
fwrite(gene_dtu, "results/dtu_gene_simes.tsv", sep = "\t")
fwrite(gene_F,   "results/dtu_gene_F.tsv",     sep = "\t")
fwrite(tx_dtu,   "results/dtu_transcript.tsv", sep = "\t")

message("Done. Significant DTU genes (Simes FDR<0.05): ",
        sum(gene_dtu$FDR < 0.05, na.rm = TRUE))


# ---- 10. Per-transcript expression per condition -----------------------------
# Use the original counts 
suppressPackageStartupMessages(library(limma))

y_expr  <- DGEList(counts = counts[rownames(y), ], samples = meta)
y_expr  <- normLibSizes(y_expr)
logcpm  <- edgeR::cpm(y_expr, log = TRUE)

is_fetal <- meta$Age == "Fetal"
tx_expr  <- data.frame(
  TXNAME           = rownames(logcpm),
  GENEID           = y$genes$GENEID,
  # raw means -- intuitive, but reflect study composition
  logCPM_adult_raw = rowMeans(logcpm[,     !is_fetal, drop = FALSE]),
  logCPM_youth_raw = rowMeans(logcpm[,      is_fetal, drop = FALSE]),
  row.names = NULL
)
