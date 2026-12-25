library(plyranges)
library(tidyverse)
library(GenomicRanges)
library(foreach)
library(doParallel)

num_cores <- 16 #parallel::detectCores() - 2
registerDoParallel(cores = num_cores)

# 1. Setup Data and Output Directory
genes_gr <- read_gff("/data/mcgaugheyd/genomes/GRCh38/gencode.v48.primary_assembly.annotation.gtf.gz") %>% 
  filter(type == "gene", gene_type == 'protein_coding')

bw_files <- list.files("bigwig/", pattern = "\\.bw$", full.names = TRUE)
sample_names <- basename(bw_files)

out_dir <- "gene_wig_matrices"
dir.create(out_dir, showWarnings = FALSE)

cat("Running in parallel on", num_cores, "cores...\n")

# 2. Parallel processing
# We use %dopar% to trigger parallel execution.
invisible(
  foreach(i = seq_along(genes_gr), 
          .packages = c("data.table", "plyranges", "GenomicRanges", "IRanges"),
          .export = c("genes_gr", "bw_files", "sample_names", "out_dir"),
          .errorhandling = "pass") %dopar% {
            
            # Everything inside here runs independently on a separate CPU core
            single_gene <- genes_gr[i]
            gene_name <- single_gene$gene_name
            chr_name <- as.character(seqnames(single_gene))
            
            # Expand coordinates by 5000bp on both sides
            # max() ensures we don't request a coordinate less than 1
            extended_start <- max(1, start(single_gene) - 5000)
            extended_end <- end(single_gene) + 5000
            extended_length <- extended_end - extended_start + 1
            
            # Create the expanded GRanges object to pull BigWig data
            search_range <- single_gene
            start(search_range) <- extended_start
            end(search_range) <- extended_end
            
            total_rows <- length(bw_files) * extended_length
            
            dt_long <- data.table(
              sample = rep(sample_names, each = extended_length),
              name   = rep(extended_start:extended_end, times = length(bw_files)),
              value  = numeric(total_rows) 
            )
            
            for (s in seq_along(bw_files)) {
              bw <- bw_files[s]
              
              # Extract signal for the newly expanded +/- 5000 window
              bw_data <- read_bigwig(bw, overlap_ranges = search_range)
              
              if (length(bw_data) > 0) {
                cov_rle <- coverage(bw_data, weight = "score")[[chr_name]]
                
                if (!is.null(cov_rle)) {
                  # If the chromosome coverage Rle falls short of our extended end, pad it with zeroes
                  if (length(cov_rle) < extended_end) {
                    cov_rle <- c(cov_rle, Rle(0, extended_end - length(cov_rle)))
                  }
                  
                  row_indices <- ((s - 1) * extended_length + 1):(s * extended_length)
                  set(dt_long, i = row_indices, j = "value", value = as.numeric(cov_rle[extended_start:extended_end]))
                }
              }
            }
            
            # Drop the zeros to make it sparse
            dt_long <- dt_long[value > 0]
            
            # Save to disk
            file_path <- file.path(out_dir, paste0(gene_name, ".rds"))
            saveRDS(dt_long, file_path)
            
            # Return NULL to keep memory clean
            NULL 
          }
)

# 3. Clean up the parallel cluster when finished
stopImplicitCluster()
cat("Done!\n")