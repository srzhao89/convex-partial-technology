# Rebuild the two tables from the original replication records.
local({
  folder <- "Monte-Carlo-Fixed-m-Revision"
  paths <- c(".", folder, file.path(folder, folder))
  root <- paths[file.exists(file.path(paths, "mc_reports.R"))][1L]
  source(file.path(root, "mc_reports.R"), local = TRUE)
  design <- read.csv(file.path(root, "design.csv"))
  reference <- file.path(root, "reference")
  results <- read.csv(file.path(reference, "replications.csv.gz"))
  tables <- make_tables(design, results, R = 1000L)
  write_tables(tables, reference, R = 1000L, B = 1000L)
})
