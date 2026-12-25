#' @title run_wig_viewer
#' @description Run shiny app to dynamically view wiggle coverage plots from TileDB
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
#' @import tiledb
#' @import jsonlite
#' @import ggiraph
#'
#' @param anno_fst Path to the pre-compiled .fst annotation file
#' @param meta_csv Path to the metadata csv
#' @param tiledb_uri Directory containing the TileDB group (chromosome arrays)
#' @export
superwig <- function(anno_fst, meta_csv, tiledb_uri) {
  
  library(shiny)
  library(bslib)
  library(data.table)
  library(fst)
  library(ggplot2)
  library(cowplot)
  library(ggforce)
  library(GenomicRanges)
  library(dplyr)
  library(tiledb)
  library(jsonlite)
  library(ggiraph)
  
  cat("Loading annotation, metadata, and TileDB sample map...\n")
  anno_dt <- fst::read_fst(anno_fst, as.data.table = TRUE)
  
  eiad_meta <- data.table::fread(meta_csv) %>%
    select(sample_accession, study_accession, Tissue, Age, Sub_Tissue, Source,
           study_title, study_abstract, Origin, Perturbation, Sex) %>%
    unique()
  setDT(eiad_meta)
  
  cat("Extracting gene names for autocomplete...\n")
  unique_genes <- sort(unique(anno_dt[type == "gene"]$gene_name))
  
  chr_arrays <- list.dirs(tiledb_uri, recursive = FALSE)
  chr_arrays <- chr_arrays[!basename(chr_arrays) %in% c(".flags")]
  
  if (length(chr_arrays) == 0) stop("No chromosome arrays found in TileDB URI")
  
  init_arr <- tiledb::tiledb_array(chr_arrays[1])
  init_arr <- tiledb::tiledb_array_open(init_arr, "READ")
  sample_map_json <- tiledb::tiledb_get_metadata(init_arr, "sample_map")
  tiledb::tiledb_array_close(init_arr)
  
  sample_map  <- jsonlite::fromJSON(sample_map_json)
  reverse_map <- setNames(names(sample_map), sample_map)
  
  PANEL_MARGIN <- margin(t = 5, r = 8, b = 5, l = 8)
  
  theme_panel_only <- function() {
    cowplot::theme_minimal_vgrid() +
      theme(
        panel.grid   = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        plot.margin  = PANEL_MARGIN
      )
  }
  
  # Categorical palette. Prefers pals::polychrome (perceptually tuned for
  # up to ~36 categories) when available, then Polychrome for arbitrary n,
  # finally falling back to scales::hue_pal so the function never errors
  # if neither optional package is installed.
  cat_palette <- function(levels) {
    n <- length(levels)
    if (n == 0) return(character(0))
    pal <- c(pals::cols25(), pals::polychrome(), pals::glasbey(), pals::okabe())[seq(1,n)]
    setNames(unname(pal), levels)
  }
  
  ui <- page_navbar(
    title = "superwig",
    theme = bs_theme(version = 5, primary = "#3A5836"),
    
    sidebar = sidebar(
      width = 350,
      h4("Target & Parameters"),
      selectizeInput("target_gene", "Search by Gene:", choices = NULL, multiple = FALSE),
      hr(),
      h6("Genomic Window"),
      textInput("target_chr", "Chromosome:", value = "chr1"),
      numericInput("target_start", "Start:", value = 93992834, min = 1),
      numericInput("target_end",   "End:",   value = 94121148, min = 1),
      hr(),
      selectizeInput("facet_group", "Facet / Group By:",
                     choices = colnames(eiad_meta), selected = c("Tissue", "Sub_Tissue", "Source", "Origin", "Perturbation"),
                     multiple = TRUE),
      selectizeInput("color_by", "Color Wiggle Lines By (optional):",
                     choices = c("None" = "", colnames(eiad_meta)),
                     selected = "study_accession", multiple = FALSE),
      accordion(
        open = "Plot Settings",
        accordion_panel("Data Filters",
                        selectizeInput("groupings", "Metadata to Filter By:",
                                       choices = colnames(eiad_meta), multiple = TRUE),
                        uiOutput("dynamic_group_filters_ui"),
                        hr(),
                        numericInput("max_samples", "Max Samples per Study (0 = All):", value = 4, min = 0)
        ),
        accordion_panel("Plot Settings",
                        numericInput("min_expr",       "Expression Cutoff:",                  value = 10,  min = 0),
                        numericInput("bin_size",       "Bin Size (base pairs) [0 = Auto]:",   value = 0,   min = 0),
                        numericInput("overlap_factor", "Overlap Factor:",                      value = 1.2, step = 0.1),
                        numericInput("plot_height",    "Plot Height (pixels) [0 = Auto]:",    value = 0,   min = 0),
                        numericInput("minimap_height", "Minimap Height (pixels) [0 = Auto]:", value = 0,   min = 0)
        )
      ),
      actionButton("plot_btn", "Generate Plot", class = "btn-primary w-100")
    ),
    
    nav_panel("Plot Viewer",
              card(
                fill  = FALSE,                  # size to content, don't share space
                class = "p-0 mb-2",
                card_header(
                  class = "bg-light py-1 px-2 d-flex justify-content-between align-items-center",
                  span("Minimap (drag = zoom X-Axis  ·  hover transcripts for details)"),
                  actionButton(
                    "reset_btn", "Reset Zoom",
                    class = "btn-sm btn-outline-secondary",
                    style = "padding: 0.1rem 0.5rem; font-size: 0.8rem;"
                  )
                ),
                card_body(
                  fill    = FALSE,              # don't let the body flex-shrink
                  padding = 0,
                  uiOutput("minimap_container")
                )
              ),
              card(
                full_screen = TRUE,
                class = "p-0",
                card_body(
                  fill    = TRUE,               # main plot keeps filling remaining space
                  padding = 0,
                  girafeOutput("bw_plot", width = "100%", height = "100%")
                )
              )
    )
  )
  
  server <- function(input, output, session) {
    
    updateSelectizeInput(session, "target_gene", choices = unique_genes,
                         server = TRUE, selected = "ABCA4")
    
    rv <- reactiveValues(
      chr = NULL, start = NULL, end = NULL, trigger = 0,
      home_chr = NULL, home_start = NULL, home_end = NULL
    )
    
    observeEvent(input$target_gene, {
      req(input$target_gene)
      gene_rows <- anno_dt[type == "gene" & gene_name == input$target_gene]
      
      if (nrow(gene_rows) > 0) {
        t_chr   <- as.character(gene_rows$seqnames)[1]
        t_start <- min(gene_rows$start)
        t_end   <- max(gene_rows$end)
        
        updateTextInput(session,    "target_chr",   value = t_chr)
        updateNumericInput(session, "target_start", value = t_start)
        updateNumericInput(session, "target_end",   value = t_end)
        
        rv$home_chr   <- t_chr
        rv$home_start <- t_start
        rv$home_end   <- t_end
      }
    })
    
    observeEvent(input$plot_btn, {
      rv$chr     <- input$target_chr
      rv$start   <- as.integer(input$target_start)
      rv$end     <- as.integer(input$target_end)
      rv$trigger <- rv$trigger + 1
    })
    
    observeEvent(input$reset_btn, {
      req(rv$home_chr, rv$home_start, rv$home_end)
      rv$chr   <- rv$home_chr
      rv$start <- rv$home_start
      rv$end   <- rv$home_end
      updateTextInput(session,    "target_chr",   value = rv$chr)
      updateNumericInput(session, "target_start", value = rv$start)
      updateNumericInput(session, "target_end",   value = rv$end)
      rv$trigger <- rv$trigger + 1
    })
    
    observeEvent(input$region_brush, {
      brush <- input$region_brush
      rv$start <- as.integer(brush$xmin)
      rv$end   <- as.integer(brush$xmax)
      updateNumericInput(session, "target_start", value = rv$start)
      updateNumericInput(session, "target_end",   value = rv$end)
      session$resetBrush("region_brush")
      rv$trigger <- rv$trigger + 1
    })
    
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
    plot_reactive <- eventReactive(rv$trigger, {
      
      req(rv$trigger > 0, rv$chr, rv$start, rv$end)
      t_chr   <- rv$chr
      t_start <- rv$start
      t_end   <- rv$end
      
      if (t_start >= t_end) stop("Start position must be less than End position.")
      
      meta_cur <- filtered_meta()
      
      if (input$max_samples > 0) {
        # Downsample within each (study × facet-group) combination so that
        # a study contributing to multiple groups (e.g. retina AND RPE)
        # gets up to max_samples in EACH group, not max_samples total.
        # When no facets are selected, falls back to per-study behavior.
        ds_by <- c("study_accession", input$facet_group)
        ds_by <- intersect(ds_by, colnames(meta_cur))
        meta_cur <- meta_cur[order(sample_accession)]
        meta_cur <- meta_cur[, head(.SD, input$max_samples), by = ds_by]
      }
      
      char_cols <- names(meta_cur)[sapply(meta_cur, is.character)]
      for (col in char_cols) {
        safe_str <- iconv(meta_cur[[col]], to = "UTF-8", sub = "")
        safe_str <- gsub("'",  "&#39;",  safe_str)
        safe_str <- gsub("\"", "&quot;", safe_str)
        set(meta_cur, j = col, value = safe_str)
      }
      
      # ANNOTATION
      region_anno_dt <- anno_dt[seqnames == t_chr &
                                  start <= t_end &
                                  end   >= t_start &
                                  type %in% c("transcript", "exon")]
      
      has_transcripts <- nrow(region_anno_dt) > 0
      
      if (has_transcripts) {
        region_anno_dt[, tx_label := paste0(gene_name, " - ", transcript_id)]
        region_anno_dt[, tx_idx   := as.numeric(as.factor(tx_label))]
        tx_base  <- region_anno_dt[type == "transcript"]
        tx_exons <- region_anno_dt[type == "exon"]
        exon_gr         <- GenomicRanges::makeGRangesFromDataFrame(tx_exons)
        exon_highlights <- as.data.table(GenomicRanges::reduce(exon_gr))
      } else {
        exon_highlights <- data.table(start = numeric(0), end = numeric(0))
        tx_base  <- data.table()
        tx_exons <- data.table()
      }
      
      # TILEDB LOAD
      arr_uri <- file.path(tiledb_uri, t_chr)
      if (!dir.exists(arr_uri)) stop(paste("No data for chromosome:", t_chr))
      
      arr <- tiledb::tiledb_array(arr_uri, return_as = "data.frame")
      
      target_sample_ids <- unlist(sample_map[meta_cur$sample_accession])
      target_sample_ids <- target_sample_ids[!is.na(target_sample_ids)]
      target_sample_ids <- as.integer(unname(target_sample_ids))
      if (length(target_sample_ids) == 0) stop("No valid samples to query.")
      
      MAX_COORD <- 2147483646L
      
      tiledb::selected_ranges(arr) <- list(
        start  = cbind(1L, t_end),
        end    = cbind(t_start, MAX_COORD),
        sample = cbind(target_sample_ids, target_sample_ids)
      )
      
      dt_sparse <- setDT(arr[])
      if (nrow(dt_sparse) == 0) stop("No coverage data found in this region.")
      
      dt_sparse[, value  := score / 1000.0]
      dt_sparse[, sample := reverse_map[as.character(sample)]]
      
      sample_max     <- dt_sparse[, .(max_val = max(value, na.rm = TRUE)), by = sample]
      valid_samples  <- sample_max[max_val >= input$min_expr]$sample
      dt_sparse      <- dt_sparse[sample %in% valid_samples]
      
      all_samples <- unique(dt_sparse$sample)
      if (length(all_samples) == 0) stop("No samples passed the expression/metadata filters.")
      
      dt_sparse[, start := pmax(start, t_start)]
      dt_sparse[, end   := pmin(end,   t_end)]
      dt_sparse <- dt_sparse[start <= end]
      
      dt_sparse <- dt_sparse[, .(name = seq(start, end)), by = .(sample, value, start, end)]
      dt_sparse[, c("start", "end") := NULL]
      
      bp_wide <- t_end - t_start
      b_size  <- if (input$bin_size > 0) input$bin_size else as.integer(max(1, bp_wide / 2000))
      
      dt_binned <- dt_sparse[, binned_pos := (name %/% b_size) * b_size][
        , .(value = max(value)), by = .(sample, binned_pos)
      ]
      
      grid_start <- (t_start %/% b_size) * b_size
      grid_end   <- (t_end   %/% b_size) * b_size
      all_bins   <- seq(grid_start - b_size, grid_end + b_size, by = b_size)
      
      master_grid <- CJ(sample = all_samples, binned_pos = all_bins)
      dt_full <- dt_binned[master_grid, on = .(sample, binned_pos)]
      dt_full[is.na(value), value := 0]
      dt_full[, value := as.numeric(value)]
      
      facet_cols <- input$facet_group
      if (is.null(facet_cols) || length(facet_cols) == 0) {
        meta_cur$dummy_facet <- "All Samples"
        facet_cols <- "dummy_facet"
      }
      
      tissue_map <- unique(meta_cur)
      tissue_map <- tissue_map[!duplicated(sample_accession)]
      # Two-line facet label: column names on top, values underneath.
      facet_header <- paste(facet_cols, collapse = " - ")
      tissue_map[, combined_facet := paste0(
        facet_header, "\n",
        do.call(paste, c(.SD, sep = " - "))
      ), .SDcols = facet_cols]
      
      meta_cols <- setdiff(colnames(meta_cur),
                           c("sample_accession", "dummy_facet", "combined_facet"))
      
      tissue_map[, static_tooltip := paste0("<b>Sample:</b> ", sample_accession)]
      for (col in meta_cols) {
        tissue_map[, static_tooltip := paste0(static_tooltip,
                                              "<br><b>", col, ":</b> ", get(col))]
      }
      
      dt_full <- merge(dt_full, tissue_map,
                       by.x = "sample", by.y = "sample_accession", all.x = TRUE)
      
      unique_samples <- unique(dt_full[, c("sample", "combined_facet"), with = FALSE])
      setorderv(unique_samples, c("combined_facet", "sample"))
      unique_samples[, local_idx := seq_len(.N), by = combined_facet]
      
      plot_data <- merge(dt_full, unique_samples, by = c("sample", "combined_facet"))
      
      plot_data[, log_val := log2(value + 1)]
      max_log <- max(plot_data$log_val, na.rm = TRUE)
      if (max_log == 0 || is.na(max_log)) max_log <- 1
      
      plot_data[, offset_y := (log_val / max_log) * input$overlap_factor + local_idx]
      plot_data[, plot_x   := binned_pos + (b_size / 2) - 0.5]
      
      setorderv(plot_data, c("combined_facet", "local_idx", "plot_x"))
      
      plot_data[, tooltip_text := paste0(static_tooltip, "<br><b>CPM:</b> ",
                                         round(value, 2))]
      
      # =========================================================
      # COLOR ASSIGNMENTS
      # Wiggle lines: optional, colored by input$color_by.
      # Facet backgrounds: left untinted.
      # =========================================================
      
      color_var <- if (isTRUE(nzchar(input$color_by))) input$color_by else NULL
      if (!is.null(color_var) && color_var %in% colnames(plot_data)) {
        vals <- as.character(plot_data[[color_var]])
        vals[is.na(vals)] <- "NA"
        plot_data[, line_color := vals]
        line_levels <- sort(unique(plot_data$line_color))
        line_colors <- cat_palette(line_levels)
      } else {
        plot_data[, line_color := "_default"]
        line_colors <- c("_default" = "grey15")
      }
      
      
      # =========================================================
      # WIGGLE PLOT
      # =========================================================
      plot_main <- ggplot(plot_data) +
        geom_rect(
          data = exon_highlights,
          aes(xmin = start - 0.5, xmax = end + 0.5, ymin = -Inf, ymax = Inf),
          inherit.aes = FALSE, fill = "grey85", alpha = 0.5
        ) +
        geom_step_interactive(
          aes(x = plot_x, y = offset_y, group = sample,
              tooltip = tooltip_text, data_id = sample,
              color = line_color),
          direction = "mid",
          linewidth = 0.4
        ) +
        scale_y_continuous(
          breaks = NULL,
          expand = expansion(add = c(0.1, input$overlap_factor - 1))
        ) +
        scale_x_continuous(
          labels = function(x) format(x, big.mark = ",", scientific = FALSE)
        ) +
        coord_cartesian(xlim = c(t_start, t_end)) +
        theme_panel_only() +
        labs(title = paste0("Region: ", t_chr, ":",
                            format(t_start, big.mark = ","), "-",
                            format(t_end,   big.mark = ",")),
             x = "Genomic Position") +
        ggforce::facet_col(vars(combined_facet),
                           scales = "free_y", space = "free", shrink = TRUE)
      
      # Attach line color scale + legend conditionally
      if (!is.null(color_var)) {
        plot_main <- plot_main +
          scale_color_manual(values = line_colors, name = color_var) +
          theme(legend.position = "bottom",
                legend.title    = element_text(size = 9),
                legend.text     = element_text(size = 8),
                legend.key.size = unit(0.4, "cm"))
      } else {
        plot_main <- plot_main +
          scale_color_manual(values = line_colors, guide = "none") +
          theme(legend.position = "none")
      }
      
      
      # MINIMAP
      if (has_transcripts) {
        tx_base[, draw_start := ifelse(strand == "-", end + 0.5, start - 0.5)]
        tx_base[, draw_end   := ifelse(strand == "-", start - 0.5, end + 0.5)]
        tx_base[, label_x    := pmax(t_start, pmin(start, end))]
        
        plot_minimap <- ggplot() +
          geom_segment(
            data = tx_base,
            aes(x = draw_start, xend = draw_end, y = tx_idx, yend = tx_idx),
            color = "black",
            arrow = arrow(length = unit(0.08, "inches"), type = "closed")
          ) +
          geom_rect(
            data = tx_exons,
            aes(xmin = start - 0.5, xmax = end + 0.5,
                ymin = tx_idx - 0.25, ymax = tx_idx + 0.25),
            fill = "black"
          ) +
          geom_text(
            data = tx_base,
            aes(x = label_x, y = tx_idx + 0.4, label = tx_label),
            hjust = 0, vjust = 0, size = 2.8, color = "grey25"
          ) +
          scale_y_continuous(
            breaks = NULL,
            expand = expansion(add = c(0.4, 0.9))
          ) +
          scale_x_continuous(
            labels = function(x) format(x, big.mark = ",", scientific = FALSE)
          ) +
          coord_cartesian(xlim = c(t_start, t_end), clip = "off") +
          theme_panel_only() +
          theme(axis.title.x = element_blank(),
                axis.text.x  = element_blank(),
                axis.ticks.x = element_blank()) +
          labs(x = NULL, y = NULL)
        
        num_tx        <- length(unique(region_anno_dt$tx_idx))
        tx_hover_info <- tx_base[, .(tx_label, seqnames, start, end, strand, tx_idx)]
        
      } else {
        plot_minimap <- ggplot() +
          annotate("text", x = (t_start + t_end) / 2, y = 1,
                   label = "No transcripts/exons in region") +
          coord_cartesian(xlim = c(t_start, t_end)) +
          theme_panel_only() +
          theme(axis.title.x = element_blank(),
                axis.text.x  = element_blank(),
                axis.ticks.x = element_blank()) +
          labs(x = NULL, y = NULL)
        
        num_tx        <- 1
        tx_hover_info <- data.table()
      }
      
      num_samples <- nrow(unique_samples)
      num_facets  <- length(unique(unique_samples$combined_facet))
      
      px_per_sample       <- 15
      px_per_facet_header <- 35
      px_per_tx           <- 18
      
      # Add legend space if line coloring is on
      legend_px <- if (!is.null(color_var)) 60 else 0
      
      main_plot_px <- (num_samples * px_per_sample) +
        (num_facets  * px_per_facet_header) +
        100 + legend_px
      
      # Minimap height: manual override wins (uncapped); otherwise scale
      # with the main plot, respecting transcript-content floor and a
      # higher auto ceiling now that the card actually grows.
      minimap_px <- if (!is.na(input$minimap_height) && input$minimap_height > 0) {
        as.integer(input$minimap_height)
      } else {
        tx_content_px <- (num_tx * px_per_tx) + 50
        cat(tx_content_px)
        min(300L, tx_content_px)
      }
      
      return(list(
        plot            = plot_main,
        auto_height     = main_plot_px,
        plot_minimap    = plot_minimap,
        minimap_px      = minimap_px,
        tx_hover_info   = tx_hover_info,
        has_transcripts = has_transcripts
      ))
    })
    
    
    output$minimap_container <- renderUI({
      req(plot_reactive())
      h <- plot_reactive()$minimap_px
      div(
        style = "position: relative;",
        plotOutput(
          "minimap",
          height = paste0(h, "px"),
          width  = "100%",
          brush  = brushOpts(id = "region_brush", direction = "x", resetOnNew = TRUE),
          hover  = hoverOpts(id = "minimap_hover",
                             delay = 100, delayType = "debounce", nullOutside = TRUE)
        ),
        uiOutput("hover_info")
      )
    })
    
    output$minimap <- renderPlot(
      {
        req(plot_reactive())
        plot_reactive()$plot_minimap
      },
      width = function() {
        w <- session$clientData$output_bw_plot_width
        if (is.null(w) || w == 0) return(NULL)
        w
      },
      height = function() {
        h <- plot_reactive()$minimap_px
        if (is.null(h)) 150 else h
      },
      res = 72
    )
    
    output$hover_info <- renderUI({
      hover <- input$minimap_hover
      if (is.null(hover)) return(NULL)
      
      req(plot_reactive())
      info <- plot_reactive()$tx_hover_info
      if (is.null(info) || nrow(info) == 0) return(NULL)
      
      hits <- info[
        abs(tx_idx - hover$y) < 0.35 &
          pmin(start, end) <= hover$x &
          pmax(start, end) >= hover$x
      ]
      if (nrow(hits) == 0) return(NULL)
      hits <- hits[order(abs(tx_idx - hover$y))][1]
      
      left_px <- hover$coords_css$x + 12
      top_px  <- hover$coords_css$y + 12
      
      style <- sprintf(
        paste0(
          "position: absolute; left: %.0fpx; top: %.0fpx; ",
          "background: rgba(255,255,255,0.97); color: #222; ",
          "padding: 8px 10px; border-radius: 5px; ",
          "box-shadow: 2px 2px 5px rgba(0,0,0,0.2); ",
          "font-family: Arial, sans-serif; font-size: 0.82rem; ",
          "pointer-events: none; z-index: 100; max-width: 320px;"
        ),
        left_px, top_px
      )
      
      div(
        style = style,
        HTML(paste0(
          "<b>Transcript:</b> ", hits$tx_label,        "<br>",
          "<b>Coordinates:</b> ", hits$seqnames, ":",
          format(hits$start, big.mark = ","), "-",
          format(hits$end,   big.mark = ","), "<br>",
          "<b>Strand:</b> ", hits$strand
        ))
      )
    })
    
    output$bw_plot <- renderGirafe({
      req(plot_reactive())
      res <- plot_reactive()
      
      target_px     <- if (!is.na(input$plot_height) && input$plot_height > 0) {
        input$plot_height
      } else {
        res$auto_height
      }
      target_inches <- target_px / 72
      
      girafe(
        ggobj      = res$plot,
        width_svg  = 16,
        height_svg = target_inches,
        options = list(
          opts_sizing(rescale = TRUE, width = 1),
          opts_toolbar(saveaspng = FALSE,
                       hidden = c("lasso_select", "lasso_deselect")),
          opts_selection(type = "none"),
          opts_tooltip(
            css = "background-color: rgba(255, 255, 255, 0.95); color: black; padding: 10px; border-radius: 5px; box-shadow: 2px 2px 5px rgba(0,0,0,0.2); font-family: Arial, sans-serif;",
            use_fill = FALSE
          ),
          opts_hover(css = "stroke-width: 2px; stroke: #3A5836;")
        )
      )
    })
  }
  
  shinyApp(ui, server)
}