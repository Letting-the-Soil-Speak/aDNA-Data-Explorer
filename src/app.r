# app.R
library(shiny)
library(dplyr)
library(readr)
library(DT)
library(stringr)
library(ggplot2)
library(patchwork)  # for side-by-side plot composition

options(shiny.maxRequestSize = 500 * 1024^2)  # 500 MB

ui <- fluidPage(
  titlePanel("CSV Taxa Comparison Tool"),
  
  sidebarLayout(
    
    sidebarPanel(
      fileInput("target", "Upload Target CSV", accept = ".csv"),
      tags$small("This CSV should be a large master spreadsheet of the data.", style = "color:#555; display:block; margin-top:-8px; margin-bottom:10px;"),
      
      # Optional Search CSV
      fileInput(
        "search_csv",
        "Upload Search CSV (optional: names and/or taxid_at_target_level)",
        accept = ".csv", multiple = FALSE
      ),
      # <-- MOVED: Search CSV instructions directly under the Search CSV input -->
      tags$div(
        style = "color:#555; margin-top:-8px; margin-bottom:10px;",
        "If provided, the Search CSV may contain Latin names (any of Domain→Species) ",
        "and/or numeric tax IDs (matched to taxid_at_target_level). Detection is automatic. ",
        "If no Search CSV is uploaded, no search is applied (all rows are kept)."
      ),
      
      radioButtons(
        "mode", "Choose Mode:",
        choices = c("Search by CSV" = "search",
                    "Threshold filter" = "threshold")
      ),
      
      # Search instructions + invert toggle (kept, but removed the old helpText from here)
      conditionalPanel(
        condition = "input.mode == 'search'",
        checkboxInput(
          "invertMatches",
          "Invert matches (keep non-matching rows)",
          value = FALSE
        ),
        tags$details(
          tags$summary("Search CSV format (click to expand)"),
          tags$div(
            HTML(paste0(
              "&lt;ul&gt;",
              "&lt;li&gt;&lt;b&gt;Recommended headers&lt;/b&gt;: &lt;code&gt;Domain&lt;/code&gt;, &lt;code&gt;Kingdom&lt;/code&gt;, &lt;code&gt;Phylum&lt;/code&gt;, &lt;code&gt;Class&lt;/code&gt;, ",
              "&lt;code&gt;Order&lt;/code&gt;, &lt;code&gt;Family&lt;/code&gt;, &lt;code&gt;Genus&lt;/code&gt;, &lt;code&gt;Species&lt;/code&gt;, ",
              "and/or &lt;code&gt;taxid_at_target_level&lt;/code&gt;.&lt;/li&gt;",
              "&lt;li&gt;&lt;b&gt;Matching&lt;/b&gt;: exact, case-insensitive for names; tax IDs must be all digits.&lt;/li&gt;",
              "&lt;li&gt;&lt;b&gt;Multiple columns/rows supported&lt;/b&gt;: all non-empty cells in the file are collected as search tokens.&lt;/li&gt;",
              "&lt;li&gt;&lt;b&gt;Examples&lt;/b&gt;:&lt;/li&gt;",
              "&lt;/ul&gt;"
            )),
            tags$pre(
              "taxid_at_target_level\n",
              "562\n",
              "573\n",
              "1280\n"
            ),
            tags$pre(
              "Genus,Species\n",
              "Escherichia,coli\n",
              "Staphylococcus,aureus\n"
            ),
            tags$pre(
              "Domain,Kingdom,CustomColumn\n",
              "Bacteria,,some note\n",
              ",Animalia,\n"
            ),
            tags$p(
              "Note: If the file has other column names, it's still fine—",
              "all cells are scanned. For reproducibility, prefer the recommended headers."
            )
          )
        )
      ),
      
      
      conditionalPanel(
        condition = "input.mode == 'threshold'",
        selectInput("column", "Column to filter:",
                    choices = c("read_count", "read_percent")),
        numericInput("threshold", "Threshold:", value = 1000)
      ),
      
      hr(),
      h4("Pre-filters (apply to all files)"),
      numericInput("minDamage", "Remove rows with a damage score < X", value = 0),
      
      hr(),
      textInput("prefix", "Output prefix", value = "results"),
      downloadButton("downloadTargets", "Download Target(s) CSV"),
      downloadButton("downloadNonTargets", "Download Non-target(s) CSV")
    ),
    
    
    mainPanel(
      h3("Summary"),
      tableOutput("summaryTable"),
      hr(),
      h3("Damage Score Heatmap (per target token)"),
      helpText("Rows = damage metrics (ds_avg and DS bins), Columns = sample_id. ds_avg shows mean per sample; DS_* bins show sums per sample."),
      conditionalPanel(
        condition = "input.mode == 'search'",
        checkboxInput("hide_ds1minus", "Hide DS_1minus from heatmap", FALSE),
        checkboxInput("hide_dsavg",   "Hide ds_avg from heatmap",   FALSE),
        # High-quality PNG download
        downloadButton("downloadHeatmap", "Download heatmap (PNG, 300 dpi)")
      ),
      plotOutput("heatmap", height = "800px")
    )
  )
)

server <- function(input, output, session) {
  
  TAX_COLS_CANON <- c("Domain","Kingdom","Phylum","Class","Order","Family","Genus","Species")
  TAXID_COL <- "taxid_at_target_level"
  METRIC_COLS <- c("ds_avg","DS_1minus","DS_1to2","DS_2to3","DS_3to4","DS_4to5",
                   "DS_5to6","DS_6to7","DS_7to8","DS_8to9","DS_9to10","DS_10plus")
  
  # --- Helpers ---
  recalc_percent <- function(df) {
    if (is.null(df) || nrow(df) == 0 || !"read_count" %in% names(df)) return(df)
    total <- suppressWarnings(sum(as.numeric(df$read_count), na.rm = TRUE))
    if (is.na(total) || total == 0) {
      df$read_percent <- 0
      return(df)
    }
    df %>%
      mutate(
        read_count = suppressWarnings(as.numeric(read_count)),
        read_percent = round(100 * read_count / total, 4)
      )
  }
  
  norm_str <- function(x) tolower(trimws(as.character(x)))
  
  extract_search_sets <- function(df) {
    if (is.null(df) || nrow(df) == 0) {
      return(list(ids = character(0), names = character(0), all_tokens = character(0)))
    }
    flat <- df %>%
      mutate(across(everything(), as.character)) %>%
      unlist(use.names = FALSE)
    flat <- flat[!is.na(flat)]
    flat <- trimws(flat)
    flat <- flat[flat != ""]
    ids <- unique(flat[stringr::str_detect(flat, "^[0-9]+$")])
    names <- unique(flat[!stringr::str_detect(flat, "^[0-9]+$")])
    list(ids = ids, names = names, all_tokens = unique(flat))
  }
  
  # Pre-filter now uses ds_avg
  apply_prefilters <- function(df, minDamage) {
    if (is.null(df) || nrow(df) == 0) return(df)
    if ("ds_avg" %in% names(df)) {
      df$ds_avg <- suppressWarnings(as.numeric(df$ds_avg))
      if (!is.null(minDamage) && is.finite(minDamage) && minDamage > 0) {
        df <- df %>% dplyr::filter(ds_avg >= minDamage)
      }
    }
    df
  }
  
  match_token <- function(target, token, tax_cols) {
    n <- nrow(target)
    if (n == 0) return(list(mask = logical(0), read_count = 0, rows = 0, sample_ids = character(0)))
    if (stringr::str_detect(token, "^[0-9]+$") && TAXID_COL %in% names(target)) {
      mask <- as.character(target[[TAXID_COL]]) %in% token
      mask[is.na(mask)] <- FALSE
    } else {
      if (length(tax_cols) == 0) {
        mask <- rep(FALSE, n)
      } else {
        lower_target <- target
        for (col in tax_cols) lower_target[[col]] <- norm_str(lower_target[[col]])
        token_norm <- norm_str(token)
        by_col <- lapply(tax_cols, function(col) lower_target[[col]] == token_norm)
        mask <- Reduce(`|`, by_col)
        mask[is.na(mask)] <- FALSE
      }
    }
    rc <- 0
    if ("read_count" %in% names(target) && length(mask) > 0) {
      rc <- suppressWarnings(sum(as.numeric(target$read_count[mask]), na.rm = TRUE))
    }
    sample_ids <- character(0)
    if ("sample_id" %in% names(target) && length(mask) > 0) {
      sample_ids <- unique(as.character(target$sample_id[mask]))
      sample_ids <- sample_ids[!is.na(sample_ids) & sample_ids != ""]
    }
    list(mask = mask, read_count = rc, rows = sum(mask, na.rm = TRUE), sample_ids = sample_ids)
  }
  
  results <- reactive({
    req(input$target)
    
    target <- read_csv(input$target$datapath, show_col_types = FALSE)
    
    # Optional hardening: if file uses 'read_counts', rename to 'read_count'
    if ("read_counts" %in% names(target) && !"read_count" %in% names(target)) {
      names(target)[names(target) == "read_counts"] <- "read_count"
    }
    
    # Ensure sample_id exists; if not, create a placeholder
    if (!"sample_id" %in% names(target)) {
      target$sample_id <- "Unknown"
    }
    
    if (TAXID_COL %in% names(target)) {
      target[[TAXID_COL]] <- as.character(target[[TAXID_COL]])
    }
    
    target <- apply_prefilters(target, input$minDamage)
    
    empty_like_target <- target[0, , drop = FALSE]
    
    # Defaults in case there is no search CSV
    token_rows <- list()
    token_heatmap_df <- data.frame()
    token_list <- character(0)
    method_note <- NULL
    matches <- rep(FALSE, nrow(target))
    
    if (input$mode == "search") {
      if (!is.null(input$search_csv) && nzchar(input$search_csv$datapath)) {
        search_df <- read_csv(input$search_csv$datapath, col_types = cols(.default = col_character()), show_col_types = FALSE)
        sets <- extract_search_sets(search_df)
        token_list <- sets$all_tokens
        
        tax_cols <- intersect(TAX_COLS_CANON, names(target))
        
        match_by_id <- rep(FALSE, nrow(target))
        if (length(sets$ids) > 0 && TAXID_COL %in% names(target)) {
          match_by_id <- as.character(target[[TAXID_COL]]) %in% sets$ids
          match_by_id[is.na(match_by_id)] <- FALSE
        }
        
        match_by_name <- rep(FALSE, nrow(target))
        if (length(sets$names) > 0 && length(tax_cols) > 0) {
          lower_target <- target
          for (col in tax_cols) lower_target[[col]] <- norm_str(lower_target[[col]])
          name_set <- norm_str(sets$names)
          by_col <- lapply(tax_cols, function(col) lower_target[[col]] %in% name_set)
          match_by_name <- Reduce(`|`, by_col)
          match_by_name[is.na(match_by_name)] <- FALSE
        }
        
        matches <- match_by_id | match_by_name
        
        if (isTRUE(input$invertMatches)) {
          targets     <- target[!matches, , drop = FALSE]
          non_targets <- target[matches,  , drop = FALSE]
          method_note <- "Search by CSV (inverted: kept non-matches)"
        } else {
          targets     <- target[matches,  , drop = FALSE]
          non_targets <- target[!matches, , drop = FALSE]
          method_note <- "Search by CSV (kept matches)"
        }
        
        # Per-token rows (read counts/rows and sample IDs per token)
        if (length(token_list) > 0) {
          for (tok in token_list) {
            mt <- match_token(target, tok, tax_cols)
            token_rows[[length(token_rows) + 1]] <- data.frame(
              Category    = paste0("Target token: ", tok),
              Rows        = mt$rows,
              Percent     = NA_real_,
              Read_Counts = mt$read_count,
              Sample_IDs  = paste(sort(mt$sample_ids), collapse = ", "),
              stringsAsFactors = FALSE
            )
          }
        }
        
        # Build heatmap df (always reflects matches to tokens, not the inverted set)
        present_metrics <- intersect(METRIC_COLS, names(target))
        if (length(token_list) > 0 && length(present_metrics) > 0) {
          heatmap_list <- list()
          for (tok in token_list) {
            mt <- match_token(target, tok, tax_cols)
            if (sum(mt$mask, na.rm = TRUE) == 0) next
            df_tok <- target[mt$mask, , drop = FALSE]
            # Coerce metrics to numeric
            for (mc in present_metrics) {
              df_tok[[mc]] <- suppressWarnings(as.numeric(df_tok[[mc]]))
            }
            if ("ds_avg" %in% present_metrics) {
              summarised <- df_tok %>%
                group_by(sample_id) %>%
                summarise(
                  ds_avg = mean(ds_avg, na.rm = TRUE),
                  across(all_of(setdiff(present_metrics, "ds_avg")), ~ sum(.x, na.rm = TRUE)),
                  .groups = "drop"
                )
            } else {
              summarised <- df_tok %>%
                group_by(sample_id) %>%
                summarise(
                  across(all_of(present_metrics), ~ sum(.x, na.rm = TRUE)),
                  .groups = "drop"
                )
            }
            summarised$token <- tok
            heatmap_list[[length(heatmap_list) + 1]] <- summarised %>%
              tidyr::pivot_longer(cols = all_of(present_metrics),
                                  names_to = "metric", values_to = "value")
          }
          if (length(heatmap_list) > 0) {
            token_heatmap_df <- bind_rows(heatmap_list)
            # order metrics in a nice left-to-right order
            token_heatmap_df$metric <- factor(
              token_heatmap_df$metric,
              levels = intersect(METRIC_COLS, unique(token_heatmap_df$metric))
            )
          }
        }
        
      } else {
        # No search CSV uploaded
        targets     <- target
        non_targets <- empty_like_target
        method_note <- "Search by CSV (no search CSV uploaded)"
      }
      
    } else {
      # Threshold mode
      req(input$column, input$threshold)
      if (!input$column %in% colnames(target)) {
        validate(need(FALSE, "Selected column not found in CSV"))
      }
      col_data <- suppressWarnings(as.numeric(target[[input$column]]))
      col_data[is.na(col_data)] <- -Inf
      non_targets <- target[col_data > input$threshold, , drop = FALSE]
      targets     <- target[col_data <= input$threshold, , drop = FALSE]
      method_note <- paste0("Threshold (", input$column, " > ", input$threshold, ")")
    }
    
    # Recompute read_percent if present
    targets     <- recalc_percent(targets)
    non_targets <- recalc_percent(non_targets)
    
    source_reads      <- suppressWarnings(sum(as.numeric(target$read_count), na.rm = TRUE))
    targets_reads     <- suppressWarnings(sum(as.numeric(targets$read_count), na.rm = TRUE))
    non_targets_reads <- suppressWarnings(sum(as.numeric(non_targets$read_count), na.rm = TRUE))
    
    # Sample_IDs rollups
    fmt_ids <- function(x) {
      if (is.null(x) || length(x) == 0) return(NA_character_)
      v <- unique(as.character(x))
      v <- v[!is.na(v) & v != ""]
      if (length(v) == 0) return(NA_character_)
      paste(sort(v), collapse = ", ")
    }
    
    counts <- data.frame(
      Category    = c("Source", "Target(s)", "Non-target(s)"),
      Rows        = c(nrow(target), nrow(targets), nrow(non_targets)),
      Percent     = round(100 * c(nrow(target), nrow(targets), nrow(non_targets)) / max(1, nrow(target)), 1),
      Read_Counts = c(source_reads, targets_reads, non_targets_reads),
      Sample_IDs  = c(
        fmt_ids(target$sample_id),
        fmt_ids(targets$sample_id),
        fmt_ids(non_targets$sample_id)
      ),
      stringsAsFactors = FALSE
    )
    
    # Append token rows (if any)
    if (length(token_rows) > 0) {
      token_df <- bind_rows(token_rows)
      counts <- bind_rows(counts, token_df)
    }
    
    list(
      targets = targets,
      non_targets = non_targets,
      counts = counts,
      note = method_note,
      heatmap_df = token_heatmap_df,
      tokens = token_list
    )
  })
  
  output$summaryTable <- renderTable({
    req(results())
    results()$counts
  }, digits = 4)
  
  # Reusable plot object so we can render and also export
  heatmap_plot <- reactive({
    req(results())
    df <- results()$heatmap_df
    
    validate(
      need(input$mode == "search", "Heatmap is available in 'Search by CSV' mode."),
      need(!is.null(df) && nrow(df) > 0, "Upload a Search CSV with tokens that match rows to see the heatmap.")
    )
    
    # Discrete sample_id (avoid numeric gaps)
    df$sample_id <- as.character(df$sample_id)
    sample_levels <- sort(unique(df$sample_id))
    df$sample_id <- factor(df$sample_id, levels = sample_levels)
    
    # Metric ordering / filtering (honor toggles)
    METRIC_COLS <- c(
      "ds_avg",
      "DS_1minus","DS_1to2","DS_2to3","DS_3to4","DS_4to5",
      "DS_5to6","DS_6to7","DS_7to8","DS_8to9","DS_9to10","DS_10plus"
    )
    
    metrics_to_drop <- character(0)
    if (isTRUE(input$hide_ds1minus)) metrics_to_drop <- c(metrics_to_drop, "DS_1minus")
    if (isTRUE(input$hide_dsavg))    metrics_to_drop <- c(metrics_to_drop, "ds_avg")
    
    df <- dplyr::filter(df, !metric %in% metrics_to_drop)
    
    validate(
      need(nrow(df) > 0, "All heatmap metrics have been hidden by the selected options.")
    )
    
    # Keep metric order bottom->top: ds_avg (if present), then DS_1minus ... DS_10plus
    ordered_metrics <- c(
      setdiff("ds_avg", metrics_to_drop),
      intersect(c("DS_1minus","DS_1to2","DS_2to3","DS_3to4","DS_4to5",
                  "DS_5to6","DS_6to7","DS_7to8","DS_8to9","DS_9to10","DS_10plus"),
                unique(df$metric))
    )
    ordered_metrics <- intersect(ordered_metrics, unique(df$metric))
    df$metric <- factor(df$metric, levels = ordered_metrics)
    
    # Labels inside DS_* tiles
    df <- df %>%
      dplyr::mutate(
        is_ds_bin = grepl("^DS_", metric),
        label = dplyr::if_else(
          is_ds_bin & is.finite(value),
          format(round(value), big.mark = ",", trim = TRUE, scientific = FALSE),
          NA_character_
        )
      )
    
    n_samples <- length(unique(df$sample_id))
    txt_size <- if (n_samples <= 15) 4.8 else if (n_samples <= 30) 4.0 else if (n_samples <= 60) 3.2 else 2.6
    
    # LEFT: per-facet arrow plot
    arrow_df <- df |>
      dplyr::distinct(token) |>
      dplyr::mutate(x = 1, ymin = 1, ymax = length(levels(df$metric)),
                    y_low = 1, y_high = length(levels(df$metric)))
    
    p_arrow <- ggplot2::ggplot() +
      ggplot2::geom_segment(
        data = arrow_df,
        ggplot2::aes(x = 1, xend = 1, y = ymin, yend = ymax),
        inherit.aes = FALSE,
        color = "grey20",
        linewidth = 0.8,
        arrow = grid::arrow(length = grid::unit(7, "pt"), type = "closed")
      ) +
      ggplot2::geom_text(
        data = arrow_df,
        ggplot2::aes(x = 1, y = y_low, label = "low damage"),
        inherit.aes = FALSE,
        hjust = 0.5, vjust = 1.2,
        color = "grey20", size = 3.5, fontface = "bold"
      ) +
      ggplot2::geom_text(
        data = arrow_df,
        ggplot2::aes(x = 1, y = y_high, label = "high damage"),
        inherit.aes = FALSE,
        hjust = 0.5, vjust = -0.2,
        color = "grey20", size = 3.5, fontface = "bold"
      ) +
      ggplot2::scale_y_continuous(
        limits = c(1, length(levels(df$metric))),
        expand = expansion(mult = c(0.05, 0.05))
      ) +
      ggplot2::facet_wrap(~ token, ncol = 1) +
      ggplot2::coord_cartesian(clip = "off") +
      ggplot2::theme_void(base_size = 12) +
      ggplot2::theme(plot.margin = ggplot2::margin(t = 5, r = 5, b = 5, l = 5))
    
    # RIGHT: main heatmap
    p_heat <- ggplot2::ggplot(df, ggplot2::aes(x = sample_id, y = metric, fill = value)) +
      ggplot2::geom_tile(color = "grey80") +
      ggplot2::geom_text(
        data = dplyr::filter(df, !is.na(label) & label != ""),
        ggplot2::aes(label = label),
        color = "white", size = txt_size, fontface = "bold"
      ) +
      ggplot2::scale_fill_viridis_c(option = "C", na.value = "white") +
      ggplot2::labs(x = "sample_id", y = NULL, fill = "Value") +
      ggplot2::facet_wrap(~ token, ncol = 1, scales = "free_x") +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
        panel.grid = ggplot2::element_blank(),
        strip.text = ggplot2::element_text(face = "bold"),
        plot.margin = ggplot2::margin(t = 5, r = 10, b = 5, l = 0)
      )
    
    # Compose side-by-side with patchwork
    (p_arrow | p_heat) + patchwork::plot_layout(widths = c(0.10, 0.90))
  })
  
  output$heatmap <- renderPlot({
    heatmap_plot()
  }, height = 800)
  output$downloadHeatmap <- downloadHandler(
    filename = function() paste0(input$prefix, "_heatmap.png"),
    content = function(file) {
      p <- heatmap_plot()
      ggplot2::ggsave(
        filename = file,
        plot = p,
        width = 11, height = 14, units = "in", dpi = 300, bg = "white"
      )
    }
  )
}

shinyApp(ui, server)