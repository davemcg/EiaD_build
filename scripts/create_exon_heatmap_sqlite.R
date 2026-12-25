
# Load in necessary packages
library(tidyverse)
library(data.table)
library(RSQLite)
tictoc::tic()
# base dir <- manually set
base_dir <- '~/git/EiaD_build/'

# Read in annotation for gene and exon data
# https://data.idies.jhu.edu/recount3/data/human/new_annotations/gene_sums/
gene <-
  rtracklayer::import(paste0(base_dir, "data/human.gene_sums.G029.gtf.gz")) %>%
  as.data.frame()
# https://data.idies.jhu.edu/recount3/data/human/new_annotations/exon_sums/
exon <-
  rtracklayer::import(paste0(base_dir, "data/human.exon_sums.G029.gtf.gz")) %>%
  as.data.frame()

# Read in data for recount3 samples
recount3 <- data.table::fread(paste0(base_dir, "data/recount3_exon_count.csv.gz"))
# Read in local data
local <- data.table::fread(paste0(base_dir, "data/local_exon_count.csv.gz"))
# Read in metadata
meta <- data.table::fread(paste0(base_dir, "data/eyeIntegration23_meta_2023_08_28.csv.gz"))

full_exon_counts <- cbind(recount3, local[,-1])

exon_gene_names <- full_exon_counts %>%
  left_join(exon %>% select(gene_name, recount_exon_id, width), by = c("exon_id" = "recount_exon_id")) %>% 
  unique()

# Mutate all numeric columns to CPM
exon_gene_names_cpm <- exon_gene_names %>%
  mutate(across(where(is.numeric) & !matches("width"), ~ . / (sum(.) / 1e6)))

# Scale exon level by width of exon
exon_gene_names_cpm_scale <- exon_gene_names_cpm %>%
  mutate(across(-c(exon_id, gene_name, width), ~ . / width))

# aggregate samples (columns) by tissue combo
grouped_runs <- meta %>% 
  filter(run_accession %in% colnames(exon_gene_names_cpm_scale)) %>% 
  group_by(Tissue, Source, Sub_Tissue, Age, Perturbation) %>% 
  summarise(samples = list(run_accession)) %>% 
  mutate(id = paste(Tissue, Source, Sub_Tissue, Age, Perturbation, sep = '___'))

exon_gene_names_cpm_scale__set <- list()
for (i in unique(grouped_runs$id)){
  runs <- grouped_runs %>% filter(id == i) %>% pull(samples) %>% unlist()
  temp_mat <- exon_gene_names_cpm_scale[,..runs] 
  temp_mat[[i]] <- rowMeans(temp_mat)
  exon_gene_names_cpm_scale__set[[i]] <- temp_mat[,..i]
}

exon_gene_names_cpm_scale_column_aggregated <- bind_cols(
  exon_gene_names_cpm_scale[,c("gene_name","exon_id")],
  exon_gene_names_cpm_scale__set %>% bind_cols())


exon_gene_names_cpm_scale_column_aggregated
# Convert to long format
exon_heatmap_data_long <- pivot_longer(exon_gene_names_cpm_scale,
                                       cols = -c(exon_id, gene_name, width),
                                       names_to = "run_accession",
                                       values_to = "scaled_cpm")

exon_heatmap_aggregated <- exon_gene_names_cpm_scale_column_aggregated %>% 
  pivot_longer(cols = -c(gene_name, exon_id), names_to = 'id', values_to = 'scaled_cpm')


# Create a connection to an SQLite database (file will be created if it doesn't exist)
conn <- dbConnect(SQLite(), dbname = "exon_heatmap_mcg.sqlite")

# Write the data frame to a table in the database
dbWriteTable(conn, "exon_aggregated", exon_heatmap_aggregated, overwrite = TRUE)

# make gene level index
dbExecute(conn, 'CREATE INDEX gene_name ON exon_aggregated(gene_name)')

# Disconnect from the database
dbDisconnect(conn)

tictoc::toc()