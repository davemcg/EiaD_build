library(plyranges)
library(tidyverse)
library(GenomicRanges)
library(foreach)
library(doParallel)
library(data.table)

num_cores <- 16 # parallel::detectCores() - 2
registerDoParallel(cores = num_cores)

# 1. Setup Data and Output Directory
genes_gr <- read_gff("/data/mcgaugheyd/genomes/GRCh38/gencode.v48.primary_assembly.annotation.gtf.gz") %>% 
  filter(type == "gene", gene_type == 'protein_coding')

# Pre-calculate expanded coordinates (+/- 5000bp) for all genes at once
search_ranges <- genes_gr
start(search_ranges) <- pmax(1, start(search_ranges) - 5000)
end(search_ranges) <- end(search_ranges) + 5000

bw_files <- list.files("bigwig/", pattern = "\\.bw$", full.names = TRUE)

out_dir <- "gene_wig_matrices2"
dir.create(out_dir, showWarnings = FALSE)

# Pre-create all gene subfolders sequentially to avoid race conditions in parallel
cat("Creating gene subdirectories...\n")
invisible(lapply(unique(genes_gr$gene_name), function(g) {
  dir.create(file.path(out_dir, g), showWarnings = FALSE)
}))

cat("Running in parallel on", num_cores, "cores...\n")

# 2. Parallel processing over SAMPLES
invisible(
  foreach(bw = bw_files, 
          .packages = c("data.table", "plyranges", "GenomicRanges", "IRanges"),
          .export = c("genes_gr", "search_ranges", "out_dir"),
          .errorhandling = "pass") %dopar% {
            
            # Extract sample name (removes the directory and .bw extension)
            sample_name <- tools::file_path_sans_ext(basename(bw))
            
            # Read the BigWig data for ALL requested gene ranges at once
            bw_data <- read_bigwig(bw, overlap_ranges = search_ranges)
            
            # Create a coverage RleList for the entire genome
            cov_rle_list <- coverage(bw_data, weight = "score")
            
            # Loop through genes to write individual TSV files
            for (i in seq_along(genes_gr)) {
              
              gene_name <- genes_gr$gene_name[i]
              chr_name <- as.character(seqnames(genes_gr[i]))
              
              extended_start <- start(search_ranges[i])
              extended_end <- end(search_ranges[i])
              
              # Initialize data.table for this gene
              dt_long <- data.table(
                coordinate_1based = extended_start:extended_end,
                count = 0
              )
              
              # Check if we have coverage data for this chromosome
              if (chr_name %in% names(cov_rle_list)) {
                cov_rle <- cov_rle_list[[chr_name]]
                
                # Pad with zeros if chromosome falls short of extended end
                if (length(cov_rle) < extended_end) {
                  cov_rle <- c(cov_rle, Rle(0, extended_end - length(cov_rle)))
                }
                
                # Slice the exact 1-based coordinate vector
                dt_long$count <- as.numeric(cov_rle[extended_start:extended_end])
              }
              
              # Drop the zeros to make it sparse
              dt_long <- dt_long[count > 0]
              
              # Only write to disk if there is signal
              if (nrow(dt_long) > 0) {
                # Format: out_dir/genename/samplename.tsv
                gene_dir <- file.path(out_dir, gene_name)
                file_path <- file.path(gene_dir, paste0(sample_name, ".tsv.gz"))
                
                # Write sparse TSV to the specific gene's folder
                fwrite(dt_long, file_path, sep = "\t")
              }
            }
            
            # Return NULL to keep memory clean
            NULL 
          }
)

# 3. Clean up the parallel cluster when finished
stopImplicitCluster()
cat("Done!\n")