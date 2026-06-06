required_packages <- c(
  "shiny", "shinydashboard", "shinyjs", "shinybusy",
  "Seurat", "ggplot2", "DT", "scales"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    "Install the following packages before running the app: ",
    paste(missing_packages, collapse = ", ")
  )
}

load_seurat_obj <- function(path) {
  obj <- tryCatch(
    readRDS(path),
    error = function(e) {
      stop("The uploaded file could not be read as an RDS file: ", conditionMessage(e))
    }
  )

  if (!inherits(obj, "Seurat")) {
    stop("The uploaded RDS file does not contain a Seurat object.")
  }

  if (length(get_compatible_reductions(obj)) == 0) {
    stop("The Seurat object does not contain a reduction with at least two dimensions.")
  }

  obj
}

get_metadata <- function(obj) {
  metadata <- obj[[]]
  metadata$cell <- rownames(metadata)
  metadata
}

get_compatible_reductions <- function(obj) {
  reductions <- names(obj@reductions)
  reductions[vapply(
    reductions,
    function(reduction) ncol(Seurat::Embeddings(obj, reduction = reduction)) >= 2,
    logical(1)
  )]
}

get_default_reduction <- function(obj) {
  reductions <- get_compatible_reductions(obj)
  preferred <- c("umap", "tsne", "pca")
  match <- preferred[preferred %in% reductions]
  if (length(match) > 0) match[1] else reductions[1]
}

get_reduction_data <- function(obj, reduction) {
  if (!reduction %in% get_compatible_reductions(obj)) {
    stop("Reduction does not exist or has fewer than two dimensions: ", reduction)
  }

  embeddings <- Seurat::Embeddings(obj, reduction = reduction)
  axis_prefix <- toupper(reduction)
  data.frame(
    cell = rownames(embeddings),
    dimension_1 = embeddings[, 1],
    dimension_2 = embeddings[, 2],
    axis_1 = paste(axis_prefix, "1"),
    axis_2 = paste(axis_prefix, "2"),
    row.names = NULL,
    check.names = FALSE
  )
}

get_assay_features <- function(obj, assay) {
  if (!assay %in% names(obj@assays)) {
    stop("Assay does not exist: ", assay)
  }
  rownames(obj[[assay]])
}

fetch_gene_expression <- function(obj, gene, assay) {
  if (!gene %in% get_assay_features(obj, assay)) {
    stop("Gene does not exist in assay ", assay, ": ", gene)
  }

  Seurat::DefaultAssay(obj) <- assay
  Seurat::FetchData(obj, vars = gene)
}

get_metadata_choices <- function(obj) {
  metadata <- obj[[]]
  numeric_columns <- names(metadata)[vapply(metadata, is.numeric, logical(1))]
  categorical_columns <- setdiff(names(metadata), numeric_columns)

  list(
    "Categorical metadata" = categorical_columns,
    "Continuous / QC metadata" = numeric_columns
  )
}

get_categorical_metadata <- function(obj) {
  metadata <- obj[[]]
  names(metadata)[
    vapply(metadata, function(x) !is.numeric(x) && length(unique(x)) <= 50, logical(1))
  ]
}

create_metadata_reduction_plot <- function(obj, column, reduction, point_size = 0.6, alpha = 0.8) {
  metadata <- get_metadata(obj)
  plot_data <- merge(get_reduction_data(obj, reduction), metadata, by = "cell", sort = FALSE)

  if (!column %in% names(plot_data)) {
    stop("Metadata column does not exist: ", column)
  }

  p <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = dimension_1, y = dimension_2, color = .data[[column]])
  ) +
    ggplot2::geom_point(size = point_size, alpha = alpha) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = paste(toupper(reduction), "colored by", column),
      x = unique(plot_data$axis_1),
      y = unique(plot_data$axis_2),
      color = column
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold")
    )

  if (is.numeric(plot_data[[column]])) {
    p <- p + ggplot2::scale_color_viridis_c(option = "C", na.value = "grey85")
  } else {
    p <- p + ggplot2::guides(
      color = ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1))
    )
  }

  p
}

create_feature_plot <- function(obj, gene, assay, reduction, point_size = 0.6, alpha = 0.8) {
  plot_data <- get_reduction_data(obj, reduction)
  expression <- fetch_gene_expression(obj, gene, assay)
  plot_data$expression <- expression[plot_data$cell, 1]

  ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = dimension_1, y = dimension_2, color = expression)
  ) +
    ggplot2::geom_point(size = point_size, alpha = alpha) +
    ggplot2::scale_color_viridis_c(option = "C", na.value = "grey85") +
    ggplot2::coord_equal() +
    ggplot2::labs(
      title = paste(gene, "expression in", assay),
      x = unique(plot_data$axis_1),
      y = unique(plot_data$axis_2),
      color = gene
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold")
    )
}

create_gene_violin <- function(obj, gene, assay, group_by) {
  metadata <- get_metadata(obj)
  if (!group_by %in% names(metadata)) {
    stop("Grouping column does not exist: ", group_by)
  }

  expression <- fetch_gene_expression(obj, gene, assay)
  metadata$expression <- expression[metadata$cell, 1]

  ggplot2::ggplot(
    metadata,
    ggplot2::aes(x = .data[[group_by]], y = expression, fill = .data[[group_by]])
  ) +
    ggplot2::geom_violin(scale = "width", trim = FALSE, alpha = 0.75) +
    ggplot2::geom_boxplot(width = 0.12, outlier.size = 0.2, fill = "white") +
    ggplot2::labs(
      title = paste(gene, "expression by", group_by, "in", assay),
      x = group_by,
      y = paste(gene, "expression")
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
      legend.position = "none",
      plot.title = ggplot2::element_text(face = "bold")
    )
}

create_qc_plot <- function(obj, metric, group_by = NULL) {
  metadata <- get_metadata(obj)

  if (!metric %in% names(metadata) || !is.numeric(metadata[[metric]])) {
    stop("QC metric must be a numeric metadata column.")
  }

  if (!is.null(group_by) && nzchar(group_by) && group_by %in% names(metadata)) {
    ggplot2::ggplot(
      metadata,
      ggplot2::aes(x = .data[[group_by]], y = .data[[metric]], fill = .data[[group_by]])
    ) +
      ggplot2::geom_violin(scale = "width", trim = FALSE, alpha = 0.75) +
      ggplot2::geom_boxplot(width = 0.12, outlier.size = 0.25, fill = "white") +
      ggplot2::labs(title = paste(metric, "by", group_by), x = group_by, y = metric) +
      ggplot2::theme_minimal(base_size = 13) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
        legend.position = "none",
        plot.title = ggplot2::element_text(face = "bold")
      )
  } else {
    ggplot2::ggplot(metadata, ggplot2::aes(x = .data[[metric]])) +
      ggplot2::geom_histogram(bins = 40, fill = "#2c7fb8", color = "white") +
      ggplot2::labs(title = paste(metric, "distribution"), x = metric, y = "Cells") +
      ggplot2::theme_minimal(base_size = 13) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
  }
}

dataset_summary <- function(obj) {
  metadata <- obj[[]]
  data.frame(
    Metric = c(
      "Cells", "Features", "Assays", "Reductions",
      "Metadata columns", "Default assay"
    ),
    Value = c(
      scales::comma(ncol(obj)),
      scales::comma(nrow(obj)),
      paste(names(obj@assays), collapse = ", "),
      paste(names(obj@reductions), collapse = ", "),
      ncol(metadata),
      Seurat::DefaultAssay(obj)
    ),
    check.names = FALSE
  )
}
