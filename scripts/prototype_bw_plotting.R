library(plyranges)
library(tidyverse)
library(GenomicRanges)
library(cowplot)
library(data.table)
library(rtracklayer)
library(ggforce)

# ---------------------------------------------------------
# 1. SETUP TARGET REGION FROM ANNOTATION
# ---------------------------------------------------------

# Read the full annotation GTF
anno_gr <- read_gff("~/Downloads/gencode.v48.primary_assembly.annotation.gtf.gz")

# metadata
eiad_meta <- data.table::fread("data/eyeIntegration23_meta_2023_09_01.built.csv.gz") %>% 
  select(sample_accession, study_accession, Tissue, Age, Sub_Tissue, Source, study_title, study_abstract, Origin, Perturbation, Sex) %>% unique()
  

target_gene <- "ABCA4"

tictoc::tic()

# A. Find the boundaries of the target gene
gene_gr <- anno_gr[anno_gr$type == "gene" & anno_gr$gene_name == target_gene]

# B. Extract the exact coordinates
target_chr <- as.character(seqnames(gene_gr))[1]
target_start <- min(start(gene_gr))
target_end <- max(end(gene_gr))

# C. Create a window for this exact chr:start-stop
target_window <- GRanges(
  seqnames = target_chr, 
  ranges = IRanges(start = target_start, end = target_end)
)

# D. Subset ALL annotations (any gene/transcript) that overlap this window
region_anno_gr <- subsetByOverlaps(anno_gr, target_window)

# ---------------------------------------------------------
# 2. FORMAT ANNOTATION DATA FOR PLOTTING
# ---------------------------------------------------------
anno_dt <- as.data.table(region_anno_gr)
anno_dt <- anno_dt[type %in% c("transcript", "exon")]

# Create descriptive labels like "ABCA4 - ENST0000..." to easily identify overlapping genes
anno_dt[, tx_label := paste0(gene_name, " - ", transcript_id)]
anno_dt[, tx_idx := as.numeric(as.factor(tx_label))]

# A. For the bottom Transcript Plot
tx_base <- anno_dt[type == "transcript"]
tx_exons <- anno_dt[type == "exon"]

# B. For the top Wiggle Plot (Collapse all exons from ANY gene in this region for highlights)
exon_gr <- region_anno_gr[region_anno_gr$type == "exon"]
exon_highlights <- as.data.table(GenomicRanges::reduce(exon_gr))

# ---------------------------------------------------------
# 3. LOAD, FILTER, & BIN COVERAGE DATA
# ---------------------------------------------------------

gene_dir <- '/Volumes/data/projects/nei/mcgaughey/EiaD_2026/gene_wig_matrices/'
dt_sparse <- readRDS(file.path(gene_dir, paste0(target_gene, ".rds"))) %>% 
  mutate(sample = gsub("\\.bw","",sample))

# Filter to the target window immediately to speed up threshold checking
dt_sparse <- dt_sparse[name >= target_start & name <= target_end]

# --- NEW: Filter out samples with near-zero expression ---
min_expression_threshold <- 10 # Set your desired minimum max-coverage value here

# Calculate the maximum coverage value per sample in this window
sample_max <- dt_sparse[, .(max_val = max(value, na.rm = TRUE)), by = sample]

# Identify samples that meet the threshold
valid_samples <- sample_max[max_val >= min_expression_threshold]$sample

# Filter the sparse data to keep only valid samples
dt_sparse <- dt_sparse[sample %in% valid_samples]

# Grab remaining samples
all_samples <- unique(dt_sparse$sample)

if (length(all_samples) == 0) {
  stop("No samples passed the expression threshold. Wiggle plot will be empty.")
}

bp_wide <- target_end - target_start
bin_size <- as.integer(max(1, bp_wide / 10000))

# Bin the data (snaps to multiples of bin_size)
dt_binned <- dt_sparse[, binned_pos := (name %/% bin_size) * bin_size][
  , .(value = max(value)), by = .(sample, binned_pos)
]

# FIX: Snap the grid start/end to the exact same bin_size multiples
grid_start <- (target_start %/% bin_size) * bin_size
grid_end <- (target_end %/% bin_size) * bin_size

all_bins <- seq(grid_start, grid_end, by = bin_size) 

# Merge
master_grid <- CJ(sample = all_samples, binned_pos = all_bins)
dt_full <- dt_binned[master_grid, on = .(sample, binned_pos)]

# Fill NAs
dt_full[, value := as.numeric(value)]
dt_full[is.na(value), value := 0]

# ---------------------------------------------------------
# 4. BUILD THE WIGGLE PLOT (TOP)
# ---------------------------------------------------------

# --- NEW: Deduplicate metadata to force a strict 1:1 mapping ---
tissue_map <- unique(eiad_meta[, .(sample_accession, Tissue)])
# If a sample accidentally has multiple Tissues, keep only the first one to prevent duplication
tissue_map <- tissue_map[!duplicated(sample_accession)]

# Join the strictly 1:1 metadata
dt_full <- merge(
  dt_full, 
  tissue_map, 
  by.x = "sample", 
  by.y = "sample_accession", 
  all.x = TRUE
)

# Order by Tissue, then by sample string so indices are contiguous per facet
setorder(dt_full, Tissue, sample, binned_pos)

# Extract levels in this strict order to preserve grouping
unique_samples <- unique(dt_full[, .(sample, Tissue)])
sample_levels <- unique_samples$sample
sample_ct <- length(sample_levels) # Track count for saving

overlap_factor <- 1.2

# Calculate offsets using the tightly ordered factor
plot_data <- dt_full[, log_val := log2(value + 1)
][, sample_fct := factor(sample, levels = sample_levels)
][, sample_idx := as.numeric(sample_fct)
][, offset_y := (log_val / max(log_val)) * overlap_factor + sample_idx]

plot_main <- plot_data %>% 
  ggplot() + 
  geom_rect(
    data = exon_highlights,
    aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf),
    inherit.aes = FALSE,
    fill = "grey85",
    alpha = 0.5
  ) +
  geom_step(aes(x = binned_pos, y = offset_y, group = sample), linewidth = 0.3) + 
  scale_y_continuous(breaks = 1:length(sample_levels), labels = sample_levels) +
  # Force strict plotting boundaries to the gene's exact start-stop
  coord_cartesian(xlim = c(target_start, target_end)) + 
  cowplot::theme_minimal_vgrid() + 
  theme(
    legend.position = 'none', 
    panel.grid = element_blank(),
    axis.title.x = element_blank(), 
    axis.text.x = element_blank(),  
    axis.ticks.x = element_blank()
  ) +
  labs(y = "Sample") +
  ggforce::facet_col(~Tissue, scales = "free_y", space = "free", shrink = TRUE)

# ---------------------------------------------------------
# 5. BUILD THE TRANSCRIPT PLOT (BOTTOM)
# ---------------------------------------------------------
plot_tx <- ggplot() +
  geom_segment(data = tx_base, aes(x = start, xend = end, y = tx_idx, yend = tx_idx), color = "black") +
  geom_rect(data = tx_exons, aes(xmin = start, xmax = end, ymin = tx_idx - 0.25, ymax = tx_idx + 0.25), fill = "black") +
  # Use our new descriptive labels for the y-axis
  scale_y_continuous(breaks = unique(anno_dt$tx_idx), labels = unique(anno_dt$tx_label)) +
  # Force strict plotting boundaries to visually slice overlapping genes that extend outward
  coord_cartesian(xlim = c(target_start, target_end)) + 
  cowplot::theme_minimal_vgrid() +
  theme(
    panel.grid = element_blank()
  ) +
  labs(x = "Genomic Position", y = "Transcript")

# ---------------------------------------------------------
# 6. COMBINE & SAVE
# ---------------------------------------------------------
final_plot <- cowplot::plot_grid(
  plot_main, plot_tx, 
  ncol = 1, 
  align = "v", 
  axis = "lr", 
  rel_heights = c(4, 0.5)
)

ggsave(
  filename = 'test.svg', 
  plot = final_plot, 
  width = bp_wide / 1000, 
  height = (sample_ct / 3) + 3, 
  limitsize = FALSE
)

tictoc::toc()