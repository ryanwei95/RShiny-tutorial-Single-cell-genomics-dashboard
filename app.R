source("global.R")

ui <- shinydashboard::dashboardPage(
  skin = "blue",
  shinydashboard::dashboardHeader(title = "scRNA-seq Explorer"),
  shinydashboard::dashboardSidebar(
    shinyjs::useShinyjs(),
    shinydashboard::sidebarMenu(
      id = "sidebar_tab",
      shinydashboard::menuItem("Load Data", tabName = "load", icon = shiny::icon("upload")),
      shinydashboard::menuItem("Overview", tabName = "overview", icon = shiny::icon("dashboard")),
      shinydashboard::menuItem("Quality Control", tabName = "qc", icon = shiny::icon("heartbeat")),
      shinydashboard::menuItem("Embedding", tabName = "embedding", icon = shiny::icon("braille")),
      shinydashboard::menuItem("Gene Expression", tabName = "genes", icon = shiny::icon("line-chart")),
      shinydashboard::menuItem("Metadata", tabName = "metadata", icon = shiny::icon("table"))
    ),
    shiny::hr(),
    shiny::div(
      class = "sidebar-controls",
      shiny::fileInput("file", "Upload Seurat RDS", multiple = FALSE, accept = ".rds"),
      shiny::actionButton("run", "Load dataset", icon = shiny::icon("play"), class = "btn-success"),
      shiny::actionButton("reset", "Reset", icon = shiny::icon("undo"), class = "btn-danger"),
      shiny::helpText("Maximum upload size: 500 MiB")
    )
  ),
  shinydashboard::dashboardBody(
    shiny::tags$head(
      shiny::tags$style(shiny::HTML("
        .content-wrapper, .right-side { background-color: #f4f7f9; }
        .sidebar-controls { padding: 0 12px; }
        .sidebar-controls .btn { width: 100%; margin-bottom: 8px; }
        .box { border-radius: 4px; }
        .plot-note { color: #667; margin-bottom: 12px; }
      "))
    ),
    shinybusy::add_busy_spinner(spin = "fading-circle"),
    shinydashboard::tabItems(
      shinydashboard::tabItem(
        tabName = "load",
        shiny::fluidRow(
          shinydashboard::box(
            width = 12, title = "Load a processed Seurat object", status = "primary", solidHeader = TRUE,
            shiny::h4("Interactive single-cell exploration without rerunning preprocessing"),
            shiny::p("Upload an RDS file containing a Seurat object with at least one two-dimensional reduction."),
            shiny::p("After loading, use the sidebar pages to inspect dataset composition, QC metrics, metadata, and gene expression."),
            shiny::tags$ul(
              shiny::tags$li("Continuous metadata such as nCount_RNA, nFeature_RNA, percent.mt, and age use continuous color scales."),
              shiny::tags$li("Categorical metadata such as cell type, sample, or treatment use discrete color scales."),
              shiny::tags$li("Plots and metadata can be downloaded for figures and downstream analysis.")
            )
          )
        )
      ),
      shinydashboard::tabItem(
        tabName = "overview",
        shiny::fluidRow(
          shinydashboard::valueBoxOutput("cell_count_box", width = 4),
          shinydashboard::valueBoxOutput("feature_count_box", width = 4),
          shinydashboard::valueBoxOutput("metadata_count_box", width = 4)
        ),
        shiny::fluidRow(
          shinydashboard::box(
            width = 5, title = "Dataset summary", status = "primary", solidHeader = TRUE,
            shiny::tableOutput("dataset_summary")
          ),
          shinydashboard::box(
            width = 7, title = "Cell composition", status = "primary", solidHeader = TRUE,
            shiny::selectInput("composition_group", "Group cells by", choices = NULL),
            shiny::plotOutput("composition_plot", height = 360),
            shiny::downloadButton("download_composition", "Download composition plot")
          )
        )
      ),
      shinydashboard::tabItem(
        tabName = "qc",
        shiny::fluidRow(
          shinydashboard::box(
            width = 3, title = "QC controls", status = "primary", solidHeader = TRUE,
            shiny::selectInput("qc_metric", "Numeric QC metric", choices = NULL),
            shiny::selectInput("qc_group", "Group violin plot by", choices = NULL),
            shiny::downloadButton("download_qc", "Download QC plot")
          ),
          shinydashboard::box(
            width = 9, title = "QC distribution", status = "primary", solidHeader = TRUE,
            shiny::p(class = "plot-note", "Select no grouping for a histogram, or a metadata field for grouped violin plots."),
            shiny::plotOutput("qc_plot", height = 520)
          )
        )
      ),
      shinydashboard::tabItem(
        tabName = "embedding",
        shiny::fluidRow(
          shinydashboard::box(
            width = 3, title = "Embedding controls", status = "primary", solidHeader = TRUE,
            shiny::selectInput("reduction", "Dimensional reduction", choices = NULL),
            shiny::selectizeInput("metadata_col", "Color cells by", choices = NULL),
            shiny::sliderInput("embedding_point_size", "Point size", min = 0.1, max = 2, value = 0.6, step = 0.1),
            shiny::sliderInput("embedding_alpha", "Point opacity", min = 0.1, max = 1, value = 0.8, step = 0.1),
            shiny::downloadButton("download_embedding", "Download embedding plot")
          ),
          shinydashboard::box(
            width = 9, title = "Metadata embedding", status = "primary", solidHeader = TRUE,
            shiny::plotOutput("embedding_plot", height = 620)
          )
        )
      ),
      shinydashboard::tabItem(
        tabName = "genes",
        shiny::fluidRow(
          shinydashboard::box(
            width = 3, title = "Gene controls", status = "primary", solidHeader = TRUE,
            shiny::selectInput("assay", "Assay", choices = NULL),
            shiny::selectInput("gene_reduction", "Dimensional reduction", choices = NULL),
            shiny::selectizeInput("gene", "Gene", choices = NULL, options = list(placeholder = "Search for a gene")),
            shiny::selectInput("gene_group", "Compare expression by", choices = NULL),
            shiny::sliderInput("gene_point_size", "Point size", min = 0.1, max = 2, value = 0.6, step = 0.1),
            shiny::sliderInput("gene_alpha", "Point opacity", min = 0.1, max = 1, value = 0.8, step = 0.1),
            shiny::downloadButton("download_feature_plot", "Download feature plot"),
            shiny::downloadButton("download_gene_violin", "Download comparison plot")
          ),
          shinydashboard::box(
            width = 9, title = "Gene expression", status = "primary", solidHeader = TRUE,
            shiny::tabsetPanel(
              shiny::tabPanel("Expression embedding", shiny::plotOutput("feature_plot", height = 620)),
              shiny::tabPanel("Group comparison", shiny::plotOutput("gene_violin_plot", height = 620))
            )
          )
        )
      ),
      shinydashboard::tabItem(
        tabName = "metadata",
        shiny::fluidRow(
          shinydashboard::box(
            width = 12, title = "Cell metadata", status = "primary", solidHeader = TRUE,
            shiny::downloadButton("download_metadata", "Download metadata CSV"),
            shiny::br(), shiny::br(),
            DT::DTOutput("metadata_table")
          )
        )
      )
    )
  )
)

server <- function(input, output, session) {
  options(shiny.maxRequestSize = 500 * 1024^2)

  seurat_obj <- shiny::reactiveVal(NULL)
  shinyjs::disable("run")

  shiny::observe({
    if (is.null(input$file)) shinyjs::disable("run") else shinyjs::enable("run")
  })

  shiny::observeEvent(input$run, {
    shiny::req(input$file)
    shinyjs::disable("run")
    shinybusy::show_modal_spinner(text = "Loading and validating Seurat object...")

    result <- tryCatch(
      load_seurat_obj(input$file$datapath),
      error = function(e) e
    )

    shinybusy::remove_modal_spinner()
    shinyjs::enable("run")

    if (inherits(result, "error")) {
      shiny::showModal(shiny::modalDialog(
        title = "Unable to load dataset",
        conditionMessage(result),
        easyClose = TRUE
      ))
      return()
    }

    seurat_obj(result)
    metadata <- result[[]]
    numeric_columns <- names(metadata)[vapply(metadata, is.numeric, logical(1))]
    categorical_columns <- get_categorical_metadata(result)
    default_metadata <- if ("celltype" %in% names(metadata)) "celltype" else names(metadata)[1]
    default_qc <- if ("nCount_RNA" %in% numeric_columns) "nCount_RNA" else numeric_columns[1]
    default_reduction <- get_default_reduction(result)
    default_assay <- Seurat::DefaultAssay(result)

    shiny::updateSelectizeInput(
      session, "metadata_col",
      choices = get_metadata_choices(result),
      selected = default_metadata,
      server = TRUE
    )
    shiny::updateSelectInput(
      session, "reduction",
      choices = get_compatible_reductions(result),
      selected = default_reduction
    )
    shiny::updateSelectInput(
      session, "gene_reduction",
      choices = get_compatible_reductions(result),
      selected = default_reduction
    )
    shiny::updateSelectInput(
      session, "assay",
      choices = names(result@assays),
      selected = default_assay
    )
    shiny::updateSelectizeInput(
      session, "gene",
      choices = get_assay_features(result, default_assay),
      selected = get_assay_features(result, default_assay)[1],
      server = TRUE
    )
    shiny::updateSelectInput(session, "qc_metric", choices = numeric_columns, selected = default_qc)
    shiny::updateSelectInput(
      session, "qc_group",
      choices = c("No grouping" = "", categorical_columns),
      selected = if ("celltype" %in% categorical_columns) "celltype" else ""
    )
    shiny::updateSelectInput(
      session, "composition_group",
      choices = categorical_columns,
      selected = if ("celltype" %in% categorical_columns) "celltype" else categorical_columns[1]
    )
    shiny::updateSelectInput(
      session, "gene_group",
      choices = categorical_columns,
      selected = if ("celltype" %in% categorical_columns) "celltype" else categorical_columns[1]
    )
    shinydashboard::updateTabItems(session, "sidebar_tab", "overview")
    shiny::showNotification("Dataset loaded successfully.", type = "message")
  })

  shiny::observeEvent(input$assay, {
    obj <- shiny::req(seurat_obj())
    assay <- shiny::req(input$assay)
    features <- get_assay_features(obj, assay)
    shiny::updateSelectizeInput(
      session, "gene",
      choices = features,
      selected = features[1],
      server = TRUE
    )
  }, ignoreInit = TRUE)

  shiny::observeEvent(input$reset, {
    seurat_obj(NULL)
    shinyjs::reset("file")
    shinyjs::disable("run")
    shinydashboard::updateTabItems(session, "sidebar_tab", "load")
  })

  output$cell_count_box <- shinydashboard::renderValueBox({
    obj <- shiny::req(seurat_obj())
    shinydashboard::valueBox(scales::comma(ncol(obj)), "Cells", icon = shiny::icon("circle"), color = "aqua")
  })

  output$feature_count_box <- shinydashboard::renderValueBox({
    obj <- shiny::req(seurat_obj())
    shinydashboard::valueBox(scales::comma(nrow(obj)), "Features", icon = shiny::icon("list"), color = "green")
  })

  output$metadata_count_box <- shinydashboard::renderValueBox({
    obj <- shiny::req(seurat_obj())
    shinydashboard::valueBox(ncol(obj[[]]), "Metadata columns", icon = shiny::icon("table"), color = "yellow")
  })

  output$dataset_summary <- shiny::renderTable({
    dataset_summary(shiny::req(seurat_obj()))
  }, striped = TRUE, bordered = TRUE, spacing = "s")

  composition_plot <- shiny::reactive({
    obj <- shiny::req(seurat_obj())
    group <- shiny::req(input$composition_group)
    metadata <- get_metadata(obj)
    counts <- as.data.frame(table(metadata[[group]]), stringsAsFactors = FALSE)
    names(counts) <- c("group", "cells")

    ggplot2::ggplot(counts, ggplot2::aes(x = stats::reorder(group, cells), y = cells, fill = group)) +
      ggplot2::geom_col(show.legend = FALSE) +
      ggplot2::coord_flip() +
      ggplot2::scale_y_continuous(labels = scales::comma) +
      ggplot2::labs(title = paste("Cell composition by", group), x = group, y = "Cells") +
      ggplot2::theme_minimal(base_size = 13) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
  })

  output$composition_plot <- shiny::renderPlot(composition_plot())

  qc_plot <- shiny::reactive({
    create_qc_plot(
      shiny::req(seurat_obj()),
      shiny::req(input$qc_metric),
      input$qc_group
    )
  })

  output$qc_plot <- shiny::renderPlot(qc_plot())

  embedding_plot <- shiny::reactive({
    create_metadata_reduction_plot(
      shiny::req(seurat_obj()),
      shiny::req(input$metadata_col),
      shiny::req(input$reduction),
      input$embedding_point_size,
      input$embedding_alpha
    )
  })

  output$embedding_plot <- shiny::renderPlot(embedding_plot())

  feature_plot <- shiny::reactive({
    create_feature_plot(
      shiny::req(seurat_obj()),
      shiny::req(input$gene),
      shiny::req(input$assay),
      shiny::req(input$gene_reduction),
      input$gene_point_size,
      input$gene_alpha
    )
  })

  output$feature_plot <- shiny::renderPlot(feature_plot())

  gene_violin_plot <- shiny::reactive({
    create_gene_violin(
      shiny::req(seurat_obj()),
      shiny::req(input$gene),
      shiny::req(input$assay),
      shiny::req(input$gene_group)
    )
  })

  output$gene_violin_plot <- shiny::renderPlot(gene_violin_plot())

  output$metadata_table <- DT::renderDT({
    DT::datatable(
      get_metadata(shiny::req(seurat_obj())),
      rownames = FALSE,
      filter = "top",
      options = list(pageLength = 15, scrollX = TRUE)
    )
  })

  save_plot_download <- function(plot_reactive, filename_prefix) {
    shiny::downloadHandler(
      filename = function() paste0(filename_prefix(), "_", Sys.Date(), ".png"),
      content = function(file) {
        ggplot2::ggsave(file, plot = plot_reactive(), width = 10, height = 7, dpi = 300)
      }
    )
  }

  output$download_embedding <- save_plot_download(embedding_plot, function() paste0(input$metadata_col, "_", input$reduction))
  output$download_feature_plot <- save_plot_download(feature_plot, function() paste0(input$gene, "_feature_plot"))
  output$download_gene_violin <- save_plot_download(gene_violin_plot, function() paste0(input$gene, "_by_", input$gene_group))
  output$download_qc <- save_plot_download(qc_plot, function() paste0(input$qc_metric, "_QC"))
  output$download_composition <- save_plot_download(composition_plot, function() paste0(input$composition_group, "_composition"))

  output$download_metadata <- shiny::downloadHandler(
    filename = function() paste0("cell_metadata_", Sys.Date(), ".csv"),
    content = function(file) write.csv(get_metadata(shiny::req(seurat_obj())), file, row.names = FALSE)
  )
}

shiny::shinyApp(ui, server)
