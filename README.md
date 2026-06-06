# scRNA-seq Explorer

An interactive R Shiny dashboard for exploring processed single-cell RNA-seq
datasets stored as Seurat objects.

## Features

- Dataset overview and cell-composition plots
- QC histograms and grouped violin plots
- Embedding plots using any available two-dimensional reduction
- Assay-aware gene-expression plots and grouped expression comparisons
- Searchable, filterable cell-metadata table
- Publication-resolution PNG and metadata CSV downloads

## Run

Install the required packages:

```r
install.packages(c(
  "shiny", "shinydashboard", "shinyjs", "shinybusy",
  "Seurat", "ggplot2", "DT", "scales"
))
```

Start the app from the project directory:

```r
shiny::runApp(".")
```

Upload an RDS file containing a Seurat object with at least one reduction that
has two or more dimensions. Select the assay and reduction inside the app. The
included `seurat.R` script shows how the example `pbmc.rds` object was created.
