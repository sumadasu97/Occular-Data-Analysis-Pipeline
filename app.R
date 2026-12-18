library(shiny)
library(readr)
library(readxl)
library(writexl)
library(pheatmap)

read_input_file <- function(path, name) {
  extension <- tolower(tools::file_ext(name))
  if (extension == "csv") {
    readr::read_csv(path, show_col_types = FALSE, name_repair = "minimal")
  } else {
    readxl::read_excel(path, .name_repair = "minimal")
  }
}

ui <- fluidPage(
  tags$head(tags$style(HTML("
    body { background: #f5f7fb; color: #172033; }
    .container-fluid { max-width: 1440px; padding: 28px 34px; }
    .app-header { background: #14243b; color: white; padding: 26px 30px;
      border-radius: 12px; margin-bottom: 22px; }
    .app-header h1 { margin: 0 0 6px; font-size: 27px; }
    .app-header p { margin: 0; color: #c8d5e6; }
    .well { background: white; border: 1px solid #e4e9f1; border-radius: 10px;
      box-shadow: 0 2px 8px rgba(20,36,59,.04); }
    .sidebar { padding: 20px; }
    .main-panel { padding: 20px 24px; }
    .nav-tabs > li > a { color: #43536b; }
    .btn-primary { background: #176b87; border-color: #176b87; }
    .summary { color: #526179; margin: 8px 0 16px; }
  "))),
  div(class = "app-header",
      h1("Occular Data Analysis"),
      p("Filter differential expression results, find shared genes, and explore expression patterns.")),
  sidebarLayout(
    sidebarPanel(
      class = "sidebar",
      fileInput("files", "Upload CSV or Excel result files",
                multiple = TRUE, accept = c(".csv", ".xlsx", ".xls")),
      uiOutput("column_mappings"),
      numericInput("log2fc_cutoff", "Absolute log2FC cutoff", value = 1, min = 0, step = 0.1),
      numericInput("pvalue_cutoff", "Maximum p-value", value = 0.05, min = 0, max = 1, step = 0.01),
      uiOutput("occurrence_control"),
      textInput("day_pattern", "Day pattern in filename (regex)",
                value = "(?i)D([0-9]+)"),
      helpText("Each file must use the same selected gene, log2FC, and p-value columns.")
    ),
    mainPanel(
      class = "main-panel",
      uiOutput("summary"),
      tabsetPanel(
        tabPanel("Filtered results", tableOutput("filtered_table")),
        tabPanel("Gene occurrences", tableOutput("counts_table")),
        tabPanel("Shared genes", tableOutput("shared_table")),
        tabPanel("Expression heatmap", plotOutput("heatmap", height = "650px"))
      ),
      br(),
      downloadButton("download_filtered", "Download filtered results"),
      downloadButton("download_counts", "Download gene counts"),
      downloadButton("download_shared", "Download shared-gene expressions"),
      downloadButton("download_heatmap", "Download heatmap")
    )
  )
)

server <- function(input, output, session) {
  uploaded <- reactive({
    req(input$files)
    lapply(seq_len(nrow(input$files)), function(i) {
      read_input_file(input$files$datapath[[i]], input$files$name[[i]])
    })
  })

  output$column_mappings <- renderUI({
    req(input$files)
    first <- read_input_file(input$files$datapath[[1]], input$files$name[[1]])
    columns <- names(first)
    tagList(
      selectInput("gene_column", "Gene column", choices = columns,
                  selected = if ("Genes" %in% columns) "Genes" else columns[[1]]),
      selectInput("log2fc_column", "log2FC column", choices = columns,
                  selected = if ("log2FC" %in% columns) "log2FC" else columns[[1]]),
      selectInput("pvalue_column", "P-value column", choices = columns,
                  selected = if ("pvalue" %in% columns) "pvalue" else columns[[1]])
    )
  })

  output$occurrence_control <- renderUI({
    req(input$files)
    sliderInput("min_occurrences", "Minimum files containing each gene",
                min = 1, max = nrow(input$files), value = nrow(input$files), step = 1)
  })

  results <- reactive({
    files <- uploaded()
    req(input$gene_column, input$log2fc_column, input$pvalue_column)
    required <- c(input$gene_column, input$log2fc_column, input$pvalue_column)

    processed <- lapply(seq_along(files), function(i) {
      data <- as.data.frame(files[[i]], check.names = FALSE)
      missing <- setdiff(required, names(data))
      validate(need(length(missing) == 0,
                    sprintf("%s is missing selected column(s): %s",
                            input$files$name[[i]], paste(missing, collapse = ", "))))

      log2fc <- suppressWarnings(as.numeric(data[[input$log2fc_column]]))
      pvalue <- suppressWarnings(as.numeric(data[[input$pvalue_column]]))
      genes <- as.character(data[[input$gene_column]])
      keep <- !is.na(log2fc) & !is.na(pvalue) & !is.na(genes) &
        abs(log2fc) >= input$log2fc_cutoff & pvalue <= input$pvalue_cutoff

      data <- data[keep, , drop = FALSE]
      data$Genes <- genes[keep]
      data$log2FC <- log2fc[keep]
      data$pvalue <- pvalue[keep]
      data$source_file <- input$files$name[[i]]
      data
    })

    merged <- if (length(processed)) do.call(rbind, processed) else data.frame()
    rownames(merged) <- NULL
    counts <- if (nrow(merged)) {
      by_file <- unique(merged[c("Genes", "source_file")])
      occurrence <- as.data.frame(table(by_file$Genes), stringsAsFactors = FALSE)
      names(occurrence) <- c("Genes", "Occurrences")
      occurrence$Occurrences <- as.integer(occurrence$Occurrences)
      occurrence[order(-occurrence$Occurrences, occurrence$Genes), , drop = FALSE]
    } else {
      data.frame(Genes = character(), Occurrences = integer())
    }

    shared_genes <- counts$Genes[counts$Occurrences >= input$min_occurrences]
    shared <- merged[merged$Genes %in% shared_genes, , drop = FALSE]
    list(filtered = merged, counts = counts, shared = shared)
  })

  output$summary <- renderUI({
    data <- results()
    div(class = "summary",
        strong(sprintf("%d files", length(input$files$name))),
        " · ",
        sprintf("%d filtered rows", nrow(data$filtered)),
        " · ",
        sprintf("%d genes meet the occurrence threshold", length(unique(data$shared$Genes))))
  })

  output$filtered_table <- renderTable({ head(results()$filtered, 100) }, striped = TRUE, hover = TRUE)
  output$counts_table <- renderTable({ results()$counts }, striped = TRUE, hover = TRUE)
  output$shared_table <- renderTable({ head(results()$shared, 100) }, striped = TRUE, hover = TRUE)

  heatmap_matrix <- reactive({
    data <- results()$shared
    validate(need(nrow(data) > 0, "No shared genes match the current settings."))
    days <- regmatches(data$source_file, regexec(input$day_pattern, data$source_file, perl = TRUE))
    day_values <- vapply(days, function(match) {
      if (length(match) >= 2) suppressWarnings(as.numeric(match[[2]])) else NA_real_
    }, numeric(1))
    validate(need(any(!is.na(day_values)),
                  "No day values were found. Adjust the filename day pattern."))
    data$Day <- day_values
    data <- data[!is.na(data$Day), , drop = FALSE]
    averages <- aggregate(log2FC ~ Genes + Day, data, mean)
    genes <- unique(averages$Genes)
    day_columns <- paste0("D", sort(unique(averages$Day)))
    matrix_data <- matrix(NA_real_, nrow = length(genes), ncol = length(day_columns),
                          dimnames = list(genes, day_columns))
    for (i in seq_len(nrow(averages))) {
      matrix_data[averages$Genes[[i]], paste0("D", averages$Day[[i]])] <-
        averages$log2FC[[i]]
    }
    validate(need(ncol(matrix_data) > 1,
                  "The heatmap needs at least two detected days."))
    matrix_data <- matrix_data[stats::complete.cases(matrix_data), , drop = FALSE]
    row_sd <- apply(matrix_data, 1, stats::sd)
    matrix_data <- matrix_data[is.finite(row_sd) & row_sd > 0, , drop = FALSE]
    validate(need(nrow(matrix_data) > 1,
                  "The heatmap needs at least two complete, varying gene profiles."))
    matrix_data
  })

  draw_heatmap <- function(matrix_data) {
    pheatmap::pheatmap(
      matrix_data, scale = "row", cluster_rows = TRUE, cluster_cols = FALSE,
      color = grDevices::colorRampPalette(c("navy", "white", "firebrick3"))(50),
      main = "Shared genes by day", silent = TRUE
    )
  }

  output$heatmap <- renderPlot({
    grid::grid.newpage()
    grid::grid.draw(draw_heatmap(heatmap_matrix())$gtable)
  })

  output$download_filtered <- downloadHandler(
    filename = function() "merged_filtered_results.xlsx",
    content = function(file) writexl::write_xlsx(results()$filtered, file)
  )
  output$download_counts <- downloadHandler(
    filename = function() "gene_occurrences.xlsx",
    content = function(file) writexl::write_xlsx(results()$counts, file)
  )
  output$download_shared <- downloadHandler(
    filename = function() "shared_genes_with_expressions.xlsx",
    content = function(file) writexl::write_xlsx(results()$shared, file)
  )
  output$download_heatmap <- downloadHandler(
    filename = function() "shared_genes_heatmap.png",
    content = function(file) {
      grDevices::png(file, width = 1400, height = 1000, res = 150)
      on.exit(grDevices::dev.off())
      grid::grid.newpage()
      grid::grid.draw(draw_heatmap(heatmap_matrix())$gtable)
    }
  )
}

shinyApp(ui, server)
