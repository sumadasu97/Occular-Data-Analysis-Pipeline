# Occular-Data-Analysis-Pipeline

## Interactive Shiny app

Run the app from this repository in R:

```r
install.packages(c("shiny", "readr", "readxl", "writexl", "pheatmap"))
shiny::runApp()
```

Upload one or more CSV, XLSX, or XLS result files. Choose the gene, log2FC,
and p-value columns, set the filtering thresholds and minimum number of files
in which a gene must occur, then inspect or download filtered results, gene
occurrences, shared-gene expression rows, and a day-based heatmap. The app
expects each input file to have the same selected column names. Day values in
the filenames are detected with the configurable regular expression (default:
`D` followed by a number).
