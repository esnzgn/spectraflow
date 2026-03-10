# SpectraFlow Live Shiny App

This Shiny app wraps the original `SpectraFlow3()` backend and adds:

- drag-and-drop MGF upload
- live preview of entries and spectra
- retention time, precursor, fragment, and diagnostic-ion visualizations
- a workflow builder that creates the `actions` list expected by SpectraFlow
- one-click processing and downloadable output files

## Run locally

```r
install.packages(c(
  "shiny", "bslib", "plotly", "DT", "data.table", "ggplot2",
  "shinycssloaders", "shinyWidgets", "future", "progressr", "stringr", "zip"
))

setwd("spectraflow_shiny")
shiny::runApp()
```

## Deploy

### shinyapps.io

```r
install.packages("rsconnect")
rsconnect::setAccountInfo(name = "YOUR_ACCOUNT", token = "YOUR_TOKEN", secret = "YOUR_SECRET")
rsconnect::deployApp("spectraflow_shiny")
```

### Posit Connect / Shiny Server

Copy the whole folder to the server and deploy as a standard single-app directory.

## Notes

- The preview parser is used for visualization.
- The actual processing step uses the original `SpectraFlow3()` engine.
- For very large MGF files, consider adding background jobs or chunk-wise processing.
