local({
  folder <- "Monte-Carlo-Fixed-m-Revision"
  if (dir.exists(file.path(folder, folder))) folder <- file.path(folder, folder)
  source(file.path(folder, "rebuild_tables.R"), local = TRUE)
})
