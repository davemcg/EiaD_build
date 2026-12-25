#' @title run_wig_viewer
#' @description Run shiny app to dynamically view wiggle coverage plots
#'
#' @import shiny
#' @import bslib
#' @import data.table
#' @import fst
#' @import ggplot2
#' @import cowplot
#' @import ggforce
#' @import GenomicRanges
#' @import dplyr
#' 
#' @param anno_fst Path to the pre-compiled .fst annotation file
#' @param meta_csv Path to the metadata csv
#' @param wig_dir Directory containing the .rds wig matrices
#' @export
superwig <- function(anno_fst, meta_csv, wig_dir) {
  
  # Load global data once on startup
  cat("Loading annotation and metadata...\n")
  anno_dt <- fst::read_fst(anno_fst, as.data.table = TRUE)
  eiad_meta <- data.table::fread(meta_csv) %>% 
    select(sample_accession, study_accession, Tissue, Age, Sub_Tissue, Source, study_title, study_abstract, Origin, Perturbation, Sex) %>% 
    unique()
  
  ui <- page_navbar(
    title = "superwig",
    theme = bs_theme(version = 5, primary = "#3A5836"),
    
    sidebar = sidebar(
      width = 350,
      h4("Target & Parameters"),
      textInput("target_gene", "Target Gene:", value = "ABCA4"),
      
      selectizeInput("facet_group", "Facet / Group By:", 
                     choices = colnames(eiad_meta), selected = "Tissue", 
                     multiple = TRUE),
      
      accordion(
        open = "Plot Settings",
        accordion_panel("Data Filters",
                        selectizeInput("groupings", "Metadata to Filter By:", 
                                       choices = colnames(eiad_meta), multiple = TRUE),
                        uiOutput("dynamic_group_filters_ui")
        ),
        accordion_panel("Plot Settings",
                        numericInput("min_expr", "Expression Cutoff:", value = 10, min = 0),
                        numericInput("bin_size", "Bin Size (base pairs) [0 = Auto]:", value = 0, min = 0),
                        numericInput("overlap_factor", "Overlap Factor:", value = 1.2, step = 0.1),
                        numericInput("plot_height", "Plot Height (pixels) [0 = Auto]:", value = 0, min = 0)
        )
      ),
      actionButton("plot_btn", "Generate Plot", class = "btn-primary w-100")
    ),
    
    nav_panel("Plot Viewer",
              card(
                full_screen = TRUE,
                plotOutput("bw_plot", height = "auto")
              )
    )
  )
  
  server <- function(input, output, session) {
    

    # DYNAMIC FILTERS ------
    output$dynamic_group_filters_ui <- renderUI({
      req(length(input$groupings) > 0)
      filter_inputs <- lapply(input$groupings, function(group_col) {
        
        values <- eiad_meta[[group_col]]
        char_values <- as.character(values)
        char_values[is.na(values)] <- "NA"
        choices <- unique(char_values) %>% sort()
        
        selectizeInput(inputId = paste0("dynamic_filter_", group_col), 
                       label = paste("Filter by", group_col, ":"), 
                       choices = choices, 
                       multiple = TRUE)
      })
      tagList(filter_inputs)
    })
    
    # Reactive metadata filtered by Geyser-style UI inputs
    filtered_meta <- reactive({
      meta_subset <- copy(eiad_meta)
      
      for (g in input$groupings) {
        selected_values <- input[[paste0("dynamic_filter_", g)]]
        if (!is.null(selected_values) && length(selected_values) > 0) {
          if ("NA" %in% selected_values) {
            other_values <- selected_values[selected_values != "NA"]
            meta_subset <- meta_subset[is.na(get(g)) | get(g) %in% other_values]
          } else {
            meta_subset <- meta_subset[get(g) %in% selected_values]
          }
        }
      }
      return(meta_subset)
    })
    
   
    # PLOT GENERATION ---------
    plot_reactive <- eventReactive(input$plot_btn, {
      req(input$target_gene)
      
      target <- input$target_gene
      meta_cur <- filtered_meta()
      
      # 1. SETUP TARGET REGION (FAST data.table filter)
      gene_rows <- anno_dt[type == "gene" & gene_name == target]
      if (nrow(gene_rows) == 0) stop("Gene not found in annotation.")
      
      t_chr <- as.character(gene_rows$seqnames)[1]
      t_start <- min(gene_rows$start)
      t_end <- max(gene_rows$end)
      
      # Subset only the overlapping region to convert to GRanges
      region_anno_dt <- anno_dt[seqnames == t_chr & start <= t_end & end >= t_start & type %in% c("transcript", "exon")]
      if(nrow(region_anno_dt) == 0) stop("No transcripts/exons found in this window.")
      
      region_anno_dt[, tx_label := paste0(gene_name, " - ", transcript_id)]
      region_anno_dt[, tx_idx := as.numeric(as.factor(tx_label))]
      
      tx_base <- region_anno_dt[type == "transcript"]
      tx_exons <- region_anno_dt[type == "exon"]
      
      # Convert ONLY the exons to GRanges to reduce overlaps for the highlight rects
      exon_gr <- GenomicRanges::makeGRangesFromDataFrame(tx_exons)
      exon_highlights <- as.data.table(GenomicRanges::reduce(exon_gr))
      
      # 2. LOAD & FILTER COVERAGE DATA
      wig_file <- file.path(wig_dir, paste0(target, ".rds"))
      if (!file.exists(wig_file)) stop(paste("Coverage data not found:", wig_file))
      
      dt_sparse <- readRDS(wig_file)
      if (!is.data.table(dt_sparse)) setDT(dt_sparse)
      
      dt_sparse[, sample := gsub("\\.bw", "", sample)]
      
      # Filter to window and to valid metadata samples dynamically
      dt_sparse <- dt_sparse[name >= t_start & name <= t_end]
      dt_sparse <- dt_sparse[sample %in% meta_cur$sample_accession]
      
      # Filter out samples with near-zero expression
      ## david - evaluate
      ## this is filtering on the MAX???? value. 
      sample_max <- dt_sparse[, .(max_val = max(value, na.rm = TRUE)), by = sample]
      valid_samples <- sample_max[max_val >= input$min_expr]$sample
      dt_sparse <- dt_sparse[sample %in% valid_samples]
      
      all_samples <- unique(dt_sparse$sample)
      if (length(all_samples) == 0) stop("No samples passed the expression/metadata filters.")
      
      # 3. BIN DATA
      bp_wide <- t_end - t_start
      b_size <- if(input$bin_size > 0) input$bin_size else as.integer(max(1, bp_wide / 10000))
      
      dt_binned <- dt_sparse[, binned_pos := (name %/% b_size) * b_size][
        , .(value = max(value)), by = .(sample, binned_pos)
      ]
      
      grid_start <- (t_start %/% b_size) * b_size
      grid_end <- (t_end %/% b_size) * b_size
      all_bins <- seq(grid_start, grid_end, by = b_size) 
      
      master_grid <- CJ(sample = all_samples, binned_pos = all_bins)
      dt_full <- dt_binned[master_grid, on = .(sample, binned_pos)]
      dt_full[is.na(value), value := 0]
      dt_full[, value := as.numeric(value)]
      

      # 4. PREPARE PLOTTING DATA
      facet_cols <- input$facet_group
      
      # Fallback: if user unselects everything, group all into one dummy facet
      if (is.null(facet_cols) || length(facet_cols) == 0) {
        meta_cur$dummy_facet <- "All Samples"
        facet_cols <- "dummy_facet"
      }
      
      # Extract the relevant metadata columns strictly 1:1
      tissue_map <- unique(meta_cur[, c("sample_accession", facet_cols), with = FALSE])
      tissue_map <- tissue_map[!duplicated(sample_accession)]
      
      # Collapse multiple selected columns into a single string for grouping
      tissue_map[, combined_facet := do.call(paste, c(.SD, sep = " - ")), .SDcols = facet_cols]
      
      dt_full <- merge(dt_full, tissue_map, by.x = "sample", by.y = "sample_accession", all.x = TRUE)
      
      # Get unique samples to assign Y-axis positions based on the new combined facet
      unique_samples <- unique(dt_full[, c("sample", "combined_facet"), with = FALSE])
      setorderv(unique_samples, c("combined_facet", "sample"))
      
      # Create a massive mathematical gap between facets
      jump_size <- ceiling(input$overlap_factor) + 5
      unique_samples[, group_id := .GRP, by = combined_facet]
      unique_samples[, global_idx := .I] 
      unique_samples[, global_idx := global_idx + (group_id - 1) * jump_size]
      
      # Merge the gap-adjusted indices back into the data
      plot_data <- merge(dt_full, unique_samples, by = c("sample", "combined_facet"))
      
      # Safely calculate the offset
      plot_data[, log_val := log2(value + 1)]
      max_log <- max(plot_data$log_val, na.rm = TRUE)
      if (max_log == 0 || is.na(max_log)) max_log <- 1
      
      plot_data[, offset_y := (log_val / max_log) * input$overlap_factor + global_idx]
      
      # Re-sort after merge so geom_step draws continuously left-to-right
      setorderv(plot_data, c("combined_facet", "global_idx", "binned_pos"))
      

      # 5. BUILD WIGGLE PLOT ----------------
      plot_main <- ggplot(plot_data) + 
        geom_rect(
          data = exon_highlights,
          aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf),
          inherit.aes = FALSE, fill = "grey85", alpha = 0.5
        ) +
        geom_step(aes(x = binned_pos, y = offset_y, group = sample), linewidth = 0.3) + 
        scale_y_continuous(
          breaks = unique_samples$global_idx, 
          labels = unique_samples$sample
        ) +
        coord_cartesian(xlim = c(t_start, t_end)) + 
        cowplot::theme_minimal_vgrid() + 
        theme(
          legend.position = 'none', 
          panel.grid = element_blank(),
          axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank()
        ) +
        labs(y = "Sample", title = paste("Gene:", target)) +
        ggforce::facet_col(vars(combined_facet), scales = "free_y", space = "free", shrink = TRUE)
      

      # 5b. BUILD TRANSCRIPT PLOT ------
      plot_tx <- ggplot() +
        geom_segment(data = tx_base, aes(x = start, xend = end, y = tx_idx, yend = tx_idx), color = "black") +
        geom_rect(data = tx_exons, aes(xmin = start, xmax = end, ymin = tx_idx - 0.25, ymax = tx_idx + 0.25), fill = "black") +
        scale_y_continuous(breaks = unique(region_anno_dt$tx_idx), labels = unique(region_anno_dt$tx_label)) +
        coord_cartesian(xlim = c(t_start, t_end)) + 
        cowplot::theme_minimal_vgrid() +
        theme(panel.grid = element_blank()) +
        labs(x = "Genomic Position", y = "Transcript")
      

      # 6. COMBINE & CALCULATE HEIGHTS ----------
      num_samples <- nrow(unique_samples)
      num_facets <- length(unique(unique_samples$combined_facet))
      num_tx <- length(unique(region_anno_dt$tx_idx))
      
      px_per_sample <- 18
      px_per_facet_header <- 25
      px_per_tx <- 18
      
      main_plot_px <- (num_samples * px_per_sample) + (num_facets * px_per_facet_header) + 100
      tx_plot_px <- (num_tx * px_per_tx) + 80
      
      total_auto_height <- main_plot_px + tx_plot_px
      
      final_plot <- cowplot::plot_grid(
        plot_main, plot_tx, 
        ncol = 1, align = "v", axis = "lr", 
        rel_heights = c(main_plot_px, tx_plot_px)
      )
      
      return(list(
        plot = final_plot,
        auto_height = total_auto_height
      ))
    }) # <-- End of plot_reactive()
    

    # 7. RENDER OUTPUT ------
    output$bw_plot <- renderPlot({
      req(plot_reactive())
      # Extract the actual plot from the list
      plot_reactive()$plot
    }, height = function() {
      req(plot_reactive())
      # If user sets 0 or clears the input, safely use the calculated auto-height
      if(is.na(input$plot_height) || input$plot_height == 0) {
        return(plot_reactive()$auto_height)
      }
      return(input$plot_height)
    })
  }
  
  shinyApp(ui, server)
}
