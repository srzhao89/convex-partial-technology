# Monte Carlo study, Section 4.1
local({
  folder <- "Monte-Carlo-Fixed-m-Revision"
  paths <- c(".", folder, file.path(folder, folder))
  root <- paths[file.exists(file.path(paths, "mc_reports.R"))][1L]
  source(file.path(root, "mc_functions.R"), local = TRUE)
  source(file.path(root, "mc_reports.R"), local = TRUE)

  R <- 1000L
  B <- 1000L
  master_seed <- 20261103L
  design <- read.csv(file.path(root, "design.csv"))
  output <- file.path(root, "MC_fixed_m25")
  cache <- file.path(output, "checkpoints")

  if (!requireNamespace("np", quietly = TRUE) || packageVersion("np") != "0.80.1") {
    stop("The simulation uses np 0.80-1. See README.md for installation.")
  }
  previous <- options(np.messages = FALSE)
  on.exit(options(previous), add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  stopifnot(all(design$contamination %in% c("none", "efficient", "inefficient")),
            all(xor(is.na(design$m), is.na(design$alpha))))
  main_m <- unique(design$m[design$table == "main"])
  stopifnot(identical(main_m, 25L))
  moments <- minimum_moments(main_m)
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)

  files <- file.path(root, c("mc_functions.R", "run_monte_carlo.R"))
  code_version <- unname(tools::md5sum(files))

  # A separate checkpoint for each row allows an interrupted run to resume.
  run_case <- function(row) {
    path <- file.path(cache, sprintf("case_%02d.rds", row$id))
    settings <- list(row, R, B, master_seed, R.version.string, packageVersion("np"), code_version)
    results <- data.frame()
    if (file.exists(path)) {
      saved <- readRDS(path)
      if (!identical(settings, saved$settings)) {
        stop("The settings have changed. Move the checkpoints folder before restarting.")
      }
      results <- saved$results
      stopifnot(all(results$id == row$id), nrow(results) <= R,
                all(results$replication == seq_len(nrow(results))))
    }
    message(sprintf("tab:mc-%s  |  case %02d  |  %d/%d", row$table, row$id, nrow(results), R))
    while (nrow(results) < R) {
      batch <- seq.int(nrow(results) + 1L, min(nrow(results) + 25L, R))
      rows <- lapply(batch, function(r) simulate_one(row, r, master_seed, B, moments))
      block <- as.data.frame(do.call(rbind, rows))
      if (all(is.na(block$p))) stop("All tests in this batch failed. Check warnings().")
      results <- rbind(results, block)
      tmp <- paste0(path, ".tmp")
      saveRDS(list(settings = settings, results = results), tmp)
      if (!file.rename(tmp, path)) stop("Unable to save ", path)
      message(sprintf("  %d/%d", nrow(results), R))
    }
    results
  }

  records <- lapply(seq_len(nrow(design)), function(i) run_case(design[i, ]))
  results <- do.call(rbind, records)
  if (anyNA(results$p)) warning("Failed tests: ", sum(is.na(results$p)))
  tables <- make_tables(design, results, R)
  write_tables(tables, output, R, B)

  # Compare the printed results after the simulation has finished.
  if (R == 1000L && B == 1000L) {
    for (name in names(tables)) {
      file <- paste0("table_", name, ".csv")
      ref <- file.path(root, "reference", file)
      if (file.exists(ref)) {
        same <- identical(readLines(file.path(output, file)), readLines(ref))
        message(file, if (same) " matches the reference." else " differs from the reference.")
      }
    }
  }
})
