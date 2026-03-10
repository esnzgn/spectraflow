library(shiny)
library(bslib)
library(plotly)
library(DT)
library(data.table)
library(ggplot2)
library(shinycssloaders)
library(shinyWidgets)
library(future)
library(progressr)

source("SpectraFlow.R")
source(file.path("R", "helpers.R"))

plan(sequential)
handlers(global = TRUE)

app_theme <- bs_theme(
  version = 5,
  bootswatch = "flatly",
  primary = "#3b5b92",
  secondary = "#6c757d",
  success = "#2a9d8f",
  info = "#457b9d",
  base_font = font_google("Inter"),
  heading_font = font_google("Inter")
)

metric_card <- function(title, value, subtitle = NULL) {
  card(
    class = "shadow-sm h-100",
    card_header(strong(title)),
    card_body(
      h3(value, class = "mb-1"),
      if (!is.null(subtitle)) div(class = "text-muted small", subtitle)
    )
  )
}

ui <- page_navbar(
  title = div(style = "font-weight:700;", "SpectraFlow Live"),
  theme = app_theme,
  fillable = TRUE,
  header = tags$head(
    tags$style(HTML("\n      .sf-hero {padding: 1rem 0 0.2rem 0;}\n      .sf-sub {color: #5c6773; margin-bottom: 0.6rem;}\n      .small-code textarea {font-family: ui-monospace, SFMono-Regular, Menlo, monospace !important; font-size: 12px;}\n      .plotly.html-widget {min-height: 360px;}\n    "))
  ),

  nav_panel(
    "Overview",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        div(class = "sf-hero",
            h3("MGF input and live inspection"),
            p(class = "sf-sub", "Upload one or more MGF files, inspect spectra in real time, then build a reproducible SpectraFlow processing workflow.")),
        fileInput("mgf_files", "Upload MGF files", multiple = TRUE, accept = c(".mgf")),
        numericInput("max_preview_entries", "Preview entries per file", value = 500, min = 10, max = 100000, step = 10),
        actionButton("load_preview", "Load preview", class = "btn-primary"),
        tags$hr(),
        uiOutput("file_selector_ui"),
        uiOutput("entry_selector_ui"),
        checkboxInput("show_top_n_fragments", "Limit selected spectrum plot to top N peaks", TRUE),
        numericInput("top_n_fragments", "Top N peaks", value = 100, min = 10, max = 5000, step = 10),
        tags$hr(),
        h5("Diagnostic ions for quick screening"),
        textInput("preview_diag_mz", "m/z values (comma-separated)", value = "126.1277, 175.1190, 204.0867"),
        numericInput("preview_diag_tol", "Tolerance", value = 0.5, min = 0, step = 0.01),
        radioButtons("preview_diag_tol_units", "Tolerance units", choices = c("Da", "ppm"), inline = TRUE)
      ),
      mainPanel(
        width = 8,
        layout_columns(
          col_widths = c(4, 4, 4),
          uiOutput("metric_entries"),
          uiOutput("metric_fragments"),
          uiOutput("metric_charge")
        ),
        layout_columns(
          col_widths = c(6, 6),
          card(card_header("Retention time vs precursor m/z"), card_body(plotlyOutput("rt_mz_plot") %>% withSpinner())),
          card(card_header("Charge distribution"), card_body(plotlyOutput("charge_plot") %>% withSpinner()))
        ),
        layout_columns(
          col_widths = c(6, 6),
          card(card_header("Fragments per spectrum"), card_body(plotlyOutput("frag_count_plot") %>% withSpinner())),
          card(card_header("Diagnostic ion hits per entry"), card_body(plotlyOutput("diag_hits_plot") %>% withSpinner()))
        ),
        card(
          card_header("Selected MS/MS spectrum"),
          card_body(plotlyOutput("selected_spectrum_plot") %>% withSpinner())
        ),
        card(
          card_header("Preview table"),
          card_body(DTOutput("summary_table") %>% withSpinner())
        )
      )
    )
  ),

  nav_panel(
    "Workflow Builder",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        h4("Configure SpectraFlow actions"),
        p("These controls generate the same named action list structure expected by the original SpectraFlow engine."),
        accordion(
          accordion_panel(
            "Header filters",
            prettySwitch("enable_filter_rt", "Filter retention time", value = FALSE),
            fluidRow(
              column(6, numericInput("rt_min", "RT min (s)", 0)),
              column(6, numericInput("rt_max", "RT max (s)", 5000))
            ),
            prettySwitch("enable_filter_prec_mz", "Filter precursor m/z", value = FALSE),
            numericInput("prec_mz_target", "Target precursor m/z", value = 500),
            numericInput("prec_mz_tol", "Tolerance", value = 10),
            radioButtons("prec_mz_tol_units", "Units", choices = c("Da", "ppm"), inline = TRUE),
            prettySwitch("enable_filter_charge", "Filter precursor charge", value = FALSE),
            pickerInput("charge_values", "Allowed charges", choices = 1:10, selected = c(2,3), multiple = TRUE)
          ),
          accordion_panel(
            "Fragment pruning and filters",
            prettySwitch("enable_filter_frag_n", "Filter by number of fragments", value = FALSE),
            fluidRow(
              column(6, numericInput("frag_n_min", "Min fragments", 1)),
              column(6, numericInput("frag_n_max", "Max fragments", 10000))
            ),
            prettySwitch("enable_prune_frag_mz", "Keep only fragment peaks near selected m/z values", value = FALSE),
            textInput("prune_frag_mz_values", "Fragment m/z values", value = "100,200,300"),
            numericInput("prune_frag_mz_tol", "Tolerance", 0.5),
            radioButtons("prune_frag_mz_tol_units", "Units", choices = c("Da", "ppm"), inline = TRUE),
            prettySwitch("enable_prune_frag_int", "Prune by fragment intensity metric", value = FALSE),
            selectInput("prune_frag_int_mode", "Metric", choices = c("int.abs", "int.rel", "int.fract", "rank", "rank.fract")),
            fluidRow(
              column(6, numericInput("prune_frag_int_min", "Metric min", 0)),
              column(6, numericInput("prune_frag_int_max", "Metric max", 1))
            )
          ),
          accordion_panel(
            "Diagnostic ions",
            prettySwitch("enable_prune_diagn_mz", "Define diagnostic ions", value = FALSE),
            textInput("diagn_mz_values", "Diagnostic m/z values", value = "126.1277, 175.1190, 204.0867"),
            numericInput("diagn_mz_tol", "Tolerance", 0.5),
            radioButtons("diagn_mz_tol_units", "Units", choices = c("Da", "ppm"), inline = TRUE),
            prettySwitch("enable_filter_diagn_n", "Filter by number of diagnostic hits", value = FALSE),
            fluidRow(
              column(6, numericInput("diagn_n_min", "Min diagnostic hits", 0)),
              column(6, numericInput("diagn_n_max", "Max diagnostic hits", 50))
            )
          ),
          accordion_panel(
            "Custom R expressions",
            prettySwitch("enable_filter_entry_custom", "Custom entry filter", value = FALSE),
            div(class = "small-code", textAreaInput("filter_entry_custom_code", "Must return TRUE/FALSE", value = ".prec.charge >= 2 && .fragm.n >= 5", rows = 3)),
            prettySwitch("enable_prune_frag_custom", "Custom fragment pruning", value = FALSE),
            div(class = "small-code", textAreaInput("prune_frag_custom_code", "Must return a filtered .spectrum matrix", value = ".spectrum[.spectrum[, 'int'] > median(.spectrum[, 'int']), , drop = FALSE]", rows = 4)),
            prettySwitch("enable_prune_diagn_custom", "Custom diagnostic pruning", value = FALSE),
            div(class = "small-code", textAreaInput("prune_diagn_custom_code", "Must return a filtered .diagn.spectrum matrix", value = ".diagn.spectrum[.diagn.spectrum[, 'int'] > median(.diagn.spectrum[, 'int']), , drop = FALSE]", rows = 4))
          ),
          accordion_panel(
            "Statistics outputs",
            prettySwitch("stat1_enable", "Statistic 1", value = TRUE),
            textInput("stat1_id", "ID", value = "mean_fragment_intensity"),
            div(class = "small-code", textAreaInput("stat1_code", "R code", value = "if (length(.fragm.int.abs) > 0) mean(.fragm.int.abs) else NA_real_", rows = 3)),
            prettySwitch("stat2_enable", "Statistic 2", value = TRUE),
            textInput("stat2_id", "ID", value = "basepeak_mz"),
            div(class = "small-code", textAreaInput("stat2_code", "R code", value = "if (nrow(.spectrum) > 0) .spectrum[which.max(.spectrum[, 'int']), 'mz'] else NA_real_", rows = 3)),
            prettySwitch("stat3_enable", "Statistic 3", value = FALSE),
            textInput("stat3_id", "ID", value = "diag_count"),
            div(class = "small-code", textAreaInput("stat3_code", "R code", value = "if (exists('.diagn.n')) .diagn.n else NA_integer_", rows = 3))
          )
        ),
        actionButton("build_actions", "Build workflow", class = "btn-primary")
      ),
      mainPanel(
        width = 8,
        card(
          card_header("Generated action plan"),
          card_body(DTOutput("actions_table"))
        ),
        card(
          card_header("Action list as executable R"),
          card_body(tags$pre(style = "white-space: pre-wrap;", textOutput("actions_r_code")))
        ),
        card(
          card_header("How this maps to SpectraFlow"),
          card_body(
            tags$ol(
              tags$li("Upload MGF files in the Overview tab and inspect their structure."),
              tags$li("Enable the filters, pruning steps, diagnostic-ion rules, and stats you need."),
              tags$li("Click Build workflow to generate the ordered actions list."),
              tags$li("Run the workflow in the Processing tab. The app calls SpectraFlow(files, actions, preferences) behind the scenes."),
              tags$li("Download the processed MGF and stats files, or export the action list to reuse in scripts or batch runs.")
            )
          )
        )
      )
    )
  ),

  nav_panel(
    "Processing",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        h4("Run SpectraFlow"),
        p("This launches the original backend on the uploaded files and writes processed outputs to a temporary run directory."),
        numericInput("fread_threads", "fread threads", value = 1, min = 1, max = 32, step = 1),
        textInput("run_label", "Run label", value = paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S"))),
        actionButton("run_processing", "Run processing", class = "btn-success"),
        tags$hr(),
        downloadButton("download_actions_r", "Download actions.R"),
        downloadButton("download_run_zip", "Download outputs (.zip)")
      ),
      mainPanel(
        width = 8,
        card(
          card_header("Run log"),
          card_body(tags$pre(style = "white-space: pre-wrap; min-height: 200px;", textOutput("run_log")))
        ),
        card(
          card_header("Generated files"),
          card_body(DTOutput("run_files_table"))
        )
      )
    )
  ),

  nav_panel(
    "Deploy",
    layout_columns(
      col_widths = c(6, 6),
      card(
        card_header("Recommended app structure"),
        card_body(
          tags$pre("spectraflow_shiny/\n├── app.R\n├── spectraflow.R\n├── R/\n│   └── helpers.R\n└── renv.lock   # optional for reproducibility")
        )
      ),
      card(
        card_header("Deployment steps"),
        card_body(
          tags$ol(
            tags$li("Install packages: shiny, bslib, plotly, DT, data.table, ggplot2, shinycssloaders, shinyWidgets, future, progressr."),
            tags$li("Place your original spectraflow.R next to app.R."),
            tags$li("Run locally with shiny::runApp()."),
            tags$li("Deploy to shinyapps.io using rsconnect::deployApp() or to Posit Connect / a Shiny Server."),
            tags$li("For large MGF files, raise upload size via options(shiny.maxRequestSize = 1024^3) and consider background workers.")
          )
        )
      )
    )
  ),
  
  nav_panel(
    "Pipline",
    layout_columns(
      col_widths = c(6, 6),
      card(
        card_header("Recommended app structure"),
        card_body(
          tags$pre("SpectraFlow3()
                      ├── initialize run
                      ├── interpret actions
                      ├── decide what data pieces are needed
                      ├── loop over files
                      │     ├── read MGF file
                      │     ├── split file into entries
                      │     ├── loop over entries
                      │     │     ├── parse header
                      │     │     ├── parse spectrum
                      │     │     ├── derive variables
                      │     │     ├── apply actions one by one
                      │     │     ├── create output object
                      │     ├── combine entry outputs
                      │     ├── write processed MGF
                      │     ├── write stats
                      └── finish and print summary"
          )
        )
      )
    )
  )
)

server <- function(input, output, session) {
  options(shiny.maxRequestSize = 1024^3)

  rv <- reactiveValues(
    preview = list(),
    actions = list(),
    run_dir = NULL,
    run_files = data.table(file = character(), size_kb = numeric(), path = character()),
    run_log = "No run has been executed yet."
  )

  observeEvent(input$load_preview, {
    req(input$mgf_files)
    previews <- lapply(seq_len(nrow(input$mgf_files)), function(i) {
      path <- input$mgf_files$datapath[i]
      entries <- parse_mgf_file(path, max_entries = input$max_preview_entries)
      list(
        name = input$mgf_files$name[i],
        path = path,
        entries = entries,
        summary = entries_to_summary(entries)
      )
    })
    names(previews) <- input$mgf_files$name
    rv$preview <- previews
  })

  output$file_selector_ui <- renderUI({
    req(length(rv$preview) > 0)
    selectInput("selected_file", "Preview file", choices = names(rv$preview))
  })

  current_summary <- reactive({
    req(input$selected_file, rv$preview[[input$selected_file]])
    rv$preview[[input$selected_file]]$summary
  })

  output$entry_selector_ui <- renderUI({
    req(nrow(current_summary()) > 0)
    selectInput("selected_entry", "Selected entry", choices = current_summary()$entry_index)
  })

  output$metric_entries <- renderUI({
    req(current_summary())
    metric_card("Previewed entries", nrow(current_summary()), input$selected_file)
  })

  output$metric_fragments <- renderUI({
    req(current_summary())
    metric_card("Median fragment count", round(median(current_summary()$n_fragments, na.rm = TRUE), 1), "per entry")
  })

  output$metric_charge <- renderUI({
    req(current_summary())
    metric_card("Distinct precursor charges", length(unique(na.omit(current_summary()$charge))), "in preview")
  })

  output$rt_mz_plot <- renderPlotly({
    dt <- current_summary()
    req(nrow(dt) > 0)
    p <- ggplot(dt, aes(x = rt_seconds, y = precursor_mz, text = paste0("Entry: ", entry_index, "<br>Title: ", title, "<br>Fragments: ", n_fragments))) +
      geom_point(alpha = 0.75, size = 2.2) +
      labs(x = "RT (seconds)", y = "Precursor m/z") +
      theme_minimal(base_size = 13)
    ggplotly(p, tooltip = "text")
  })

  output$charge_plot <- renderPlotly({
    dt <- current_summary()[!is.na(charge)]
    req(nrow(dt) > 0)
    p <- ggplot(dt, aes(x = factor(charge))) +
      geom_bar() +
      labs(x = "Charge", y = "Count") +
      theme_minimal(base_size = 13)
    ggplotly(p)
  })

  output$frag_count_plot <- renderPlotly({
    dt <- current_summary()
    req(nrow(dt) > 0)
    p <- ggplot(dt, aes(x = n_fragments)) +
      geom_histogram(bins = min(30, max(10, nrow(dt))), alpha = 0.9) +
      labs(x = "Number of fragments", y = "Entries") +
      theme_minimal(base_size = 13)
    ggplotly(p)
  })

  diag_targets <- reactive({
    vals <- as.numeric(strsplit(gsub("\\s+", "", input$preview_diag_mz), ",")[[1]])
    vals[!is.na(vals)]
  })

  output$diag_hits_plot <- renderPlotly({
    entries <- rv$preview[[input$selected_file]]$entries
    req(length(entries) > 0)
    hits <- count_diagnostic_hits(entries, diag_targets(), tol = input$preview_diag_tol, tol_units = input$preview_diag_tol_units)
    p <- ggplot(hits, aes(x = entry_index, y = diagnostic_hits, text = paste0("Entry: ", entry_index, "<br>Hits: ", diagnostic_hits))) +
      geom_col() +
      labs(x = "Entry", y = "Diagnostic hits") +
      theme_minimal(base_size = 13)
    ggplotly(p, tooltip = "text")
  })

  output$selected_spectrum_plot <- renderPlotly({
    req(input$selected_file, input$selected_entry)
    entries <- rv$preview[[input$selected_file]]$entries
    ent <- entries[[as.integer(input$selected_entry)]]
    spec <- copy(ent$spectrum)
    req(nrow(spec) > 0)

    if (isTRUE(input$show_top_n_fragments) && nrow(spec) > input$top_n_fragments) {
      spec <- spec[order(-intensity)][1:input$top_n_fragments][order(mz)]
    }

    p <- plot_ly(
      data = spec,
      x = ~mz,
      y = ~intensity,
      type = "scatter",
      mode = "lines",
      line = list(shape = "hv"),
      hovertemplate = paste(
        "m/z: %{x:.4f}<br>",
        "Intensity: %{y:.2f}<br>",
        "Relative: %{customdata:.3f}<extra></extra>"
      ),
      customdata = ~rel_intensity
    ) %>% layout(
      xaxis = list(title = "Fragment m/z"),
      yaxis = list(title = "Intensity"),
      title = paste0("Entry ", ent$index, " | ", ent$title %||% "Untitled")
    )
    p
  })

  output$summary_table <- renderDT({
    datatable(current_summary(), extensions = c("Buttons"), options = list(scrollX = TRUE, pageLength = 10, dom = "Bfrtip", buttons = c("copy", "csv", "excel")))
  })

  observeEvent(input$build_actions, {
    rv$actions <- build_actions_from_inputs(input)
  })

  output$actions_table <- renderDT({
    datatable(format_actions_for_display(rv$actions), options = list(scrollX = TRUE, pageLength = 10))
  })

  actions_to_r_code <- reactive({
    if (length(rv$actions) == 0) return("actions <- list()")
    lines <- c("actions <- list(")
    for (i in seq_along(rv$actions)) {
      nm <- names(rv$actions)[i]
      txt <- paste(capture.output(dput(rv$actions[[i]])), collapse = "")
      suffix <- if (i < length(rv$actions)) "," else ""
      lines <- c(lines, paste0("  `", nm, "` = ", txt, suffix))
    }
    lines <- c(lines, ")")
    paste(lines, collapse = "\n")
  })

  output$actions_r_code <- renderText(actions_to_r_code())

  observeEvent(input$run_processing, {
    req(input$mgf_files)
    run_dir <- file.path(tempdir(), input$run_label)
    dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)

    file.copy(from = "/mnt/data/spectraflow.R", to = file.path(run_dir, "spectraflow.R"), overwrite = TRUE)
    oldwd <- getwd()
    on.exit(setwd(oldwd), add = TRUE)
    setwd(run_dir)

    input_paths <- normalizePath(input$mgf_files$datapath)
    run_paths <- file.path(run_dir, input$mgf_files$name)
    file.copy(input_paths, run_paths, overwrite = TRUE)

    preferences <- list(fread.threads = input$fread_threads)
    actions <- rv$actions

    log_text <- paste0(
      "Run directory: ", run_dir, "\n",
      "Files: ", paste(input$mgf_files$name, collapse = ", "), "\n",
      "Actions: ", if (length(actions)) paste(names(actions), collapse = " -> ") else "none", "\n\n"
    )

    res <- tryCatch({
      out <- capture.output(with_progress({
        SpectraFlow(files = run_paths, actions = actions, preferences = preferences)
      }), type = "output")
      list(ok = TRUE, log = paste(c(log_text, out), collapse = "\n"))
    }, error = function(e) {
      list(ok = FALSE, log = paste0(log_text, "ERROR: ", conditionMessage(e)))
    })

    rv$run_log <- res$log
    rv$run_dir <- run_dir
    files_now <- list.files(run_dir, full.names = TRUE)
    rv$run_files <- if (length(files_now) > 0) {
      data.table(
        file = basename(files_now),
        size_kb = round(file.info(files_now)$size / 1024, 2),
        path = files_now
      )
    } else data.table(file = character(), size_kb = numeric(), path = character())
  })

  output$run_log <- renderText(rv$run_log)

  output$run_files_table <- renderDT({
    datatable(rv$run_files[, .(file, size_kb)], options = list(pageLength = 10, scrollX = TRUE))
  })

  output$download_actions_r <- downloadHandler(
    filename = function() paste0("spectraflow_actions_", format(Sys.Date(), "%Y%m%d"), ".R"),
    content = function(file) writeLines(actions_to_r_code(), con = file)
  )

  output$download_run_zip <- downloadHandler(
    filename = function() paste0(input$run_label, "_outputs.zip"),
    content = function(file) {
      req(rv$run_dir)
      oldwd <- getwd()
      on.exit(setwd(oldwd), add = TRUE)
      setwd(rv$run_dir)
      zip::zipr(zipfile = file, files = list.files(rv$run_dir))
    }
  )
}

shinyApp(ui, server)
0