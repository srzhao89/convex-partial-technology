# ============================================================================
# Fresh evaluation of a fixed-m partial-frontier comparison
# ============================================================================
# Put the three R files and prior_evidence folder in one working directory.
# In RStudio, set that working directory and source this file.
# Dependencies: np 0.80.1 and lpSolve. This script installs nothing.
#
# Fixed m=25 was chosen AFTER the preliminary diagnostics. It is a candidate,
# not a proven correction. All 24 comparisons below are retained, including
# the order-alpha comparators. 
#
# Fixed m=25 was selected after examining the preliminary diagnostics.
# ============================================================================


rm(list = ls())
gc()

#----------------------------------
# Install packages
#----------------------------------

# install.packages(c("np", "lpSolve"))
library(np)
library(lpSolve)

#----------------------------------
# Set working directory
#----------------------------------

setwd("C:/Users/s.nasini/Dropbox/krz-partial-vs-full/Codes/Monte-Carlo-Fixed-m-Revision/Monte-Carlo-Fixed-m-Revision")


#----------------------------------
# Set working directory
#----------------------------------

R <- 1000L                         # New independent datasets per comparison.
B <- 1000L                         # np bootstrap draws per dataset.
master_seed <- 20261103L            # New seeds, separate from prior diagnostics.

output_dir <- file.path(getwd(), "MC_fixed_m25")

# Change settings only BEFORE a run. For different settings/code, use a NEW
# output folder. Interrupting and rerunning unchanged settings resumes work.
code_files <- c("run_monte_carlo.R", "mc_functions.R", "mc_reports.R")
evidence_files <- file.path("prior_evidence", c("diagnostic_summary.csv", "diagnostic_note.tex"))
if (!all(file.exists(c(code_files, evidence_files)))) {
  stop("Set the working directory to the extracted package folder; retain prior_evidence.")
}
source("mc_functions.R")
source("mc_reports.R")
if (!requireNamespace("np", quietly = TRUE) ||
    as.character(utils::packageVersion("np")) != "0.80.1") {
  stop("This study requires the audited np 0.80.1 implementation. Do not mix versions.")
}
if (!requireNamespace("lpSolve", quietly = TRUE)) stop("Install lpSolve before running the study.")
if (length(R) != 1L || !is.finite(R) || R < 1 || R > 100000 || R != floor(R) ||
    length(B) != 1L || !is.finite(B) || B < 9 || B > 100000 || B != floor(B)) {
  stop("R must be an integer in 1:100000; B must be an integer in 9:100000.")
}
if (length(master_seed) != 1L || !is.finite(master_seed) || master_seed < 0 ||
    master_seed != floor(master_seed)) stop("master_seed must be a nonnegative integer.")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

# 1. Fix the complete design before generating the new datasets.
plan <- data.frame()
add_cell <- function(block, n = 82L, delta = 0, specification = "m", m = 25L,
                     alpha = 0.95, contamination = "none", epsilon = 0,
                     dgp = "controlled", tau = NA_real_, label = "") {
  interpretation <- if (dgp != "controlled" || contamination != "none") {
    "diagnostic"
  } else if (delta <= 0) "null" else "alternative"
  plan <<- rbind(plan, data.frame(cell_id = nrow(plan) + 1L, block = block,
    dgp = dgp, n = n, delta = delta, tau = tau, specification = specification,
    alpha = alpha, m = m, contamination = contamination, epsilon = epsilon,
    label = label, interpretation = interpretation, stringsAsFactors = FALSE))
}
for (n in c(82L, 200L)) for (delta in c(-0.5, 0, 0.25, 0.75)) {
  add_cell("core", n = n, delta = delta, label = paste0("m=25; delta=", delta))
}
for (delta in c(0, 0.75)) for (m in c(15L, 35L)) {
  add_cell("m_sensitivity", delta = delta, m = m,
           label = paste0("m=", m, "; delta=", delta))
}
for (delta in c(0, 0.75)) for (alpha in c(0.90, 0.95, 0.975)) {
  add_cell("alpha_comparator", delta = delta, specification = "alpha", alpha = alpha,
           label = paste0("alpha=", alpha, "; delta=", delta))
}
for (delta in c(0, 0.75)) for (type in c("efficient", "inefficient")) {
  add_cell("contamination", delta = delta, contamination = type, epsilon = 0.05,
           label = paste0(type, " contamination; delta=", delta))
}
for (tau in c(1, 1.3)) {
  add_cell("three_input", delta = NA_real_, dgp = "three_input", tau = tau,
           label = paste0("Three inputs; tau=", tau))
}
stopifnot(nrow(plan) == 24L)
# Settings and contamination variants share latent observations at each n,delta.
key <- paste(plan$dgp, plan$n, plan$delta, plan$tau, sep = "_")
plan$data_group <- match(key, unique(key))
maximum_seed <- master_seed + 100000000 + 100000 * nrow(plan) + R
if (maximum_seed > .Machine$integer.max) stop("master_seed is too large for this seed schedule.")

settings <- list(R = R, B = B, master_seed = master_seed,
  np_version = as.character(utils::packageVersion("np")),
  lpSolve_version = as.character(utils::packageVersion("lpSolve")),
  R_version = R.version.string)
for (folder in c("", "details", "checkpoints", "implementation_details", "overleaf")) {
  dir.create(file.path(output_dir, folder), recursive = TRUE, showWarnings = FALSE)
}
signature <- list(settings = settings, plan = plan, rng = RNGkind(),
                  source_md5 = tools::md5sum(c(code_files, evidence_files)))
manifest <- file.path(output_dir, "checkpoints", "manifest.rds")
if (!file.exists(manifest) && file.exists(paste0(manifest, ".bak"))) {
  if (!file.copy(paste0(manifest, ".bak"), manifest)) stop("Manifest recovery failed.")
}
if (file.exists(manifest)) {
  if (!identical(readRDS(manifest), signature)) {
    stop("Different code/settings already use this output folder. Choose a NEW output_dir.")
  }
} else write_checkpoint(signature, manifest)
write.csv(plan, file.path(output_dir, "details", "scenario_plan.csv"), row.names = FALSE)
capture.output(str(settings), file = file.path(output_dir, "details", "settings.txt"))
file.copy(evidence_files[1], file.path(output_dir, "details", "prior_diagnostics.csv"), overwrite = TRUE)
file.copy(evidence_files[2], file.path(output_dir, "overleaf", "diagnostic_note.tex"), overwrite = TRUE)
audit_dir <- file.path(output_dir, "implementation_details")
if (!file.exists(file.path(audit_dir, "np_installed_source.R"))) {
  capture_implementation(audit_dir)
  for (file in code_files) file.copy(file, file.path(audit_dir, file), overwrite = FALSE)
}
check_frontier_functions()
saveRDS(check_li_execution(), file.path(audit_dir, "startup_check.rds"))

# 2. Estimate every frontier afresh in each OUTER Monte Carlo replication.
#    The INNER np bootstrap still acts on fixed score vectors. It is unchanged.
all_results <- vector("list", nrow(plan))
for (i in seq_len(nrow(plan))) {
  cell <- plan[i, ]
  checkpoint <- file.path(output_dir, "checkpoints", sprintf("cell_%02d.rds", cell$cell_id))
  if (!file.exists(checkpoint) && file.exists(paste0(checkpoint, ".bak"))) {
    if (!file.copy(paste0(checkpoint, ".bak"), checkpoint)) stop("Checkpoint recovery failed.")
  }
  results <- if (file.exists(checkpoint)) readRDS(checkpoint) else data.frame()
  completed <- nrow(results)
  if (completed > R || (completed > 0L && (any(results$cell_id != cell$cell_id) ||
      !identical(as.integer(results$replication), seq_len(completed))))) {
    stop("A checkpoint contains missing, duplicated or unexpected replications.")
  }
  message(sprintf("Cell %d/24: n=%d; %s; completed %d/%d", i, cell$n, cell$label, completed, R))
  clean_controlled <- cell$dgp == "controlled" && cell$contamination == "none"
  if (clean_controlled) {
    # b_r(y)=A+y-C*exp(-y); constants depend on the method and tuning only.
    q0 <- controlled_population_boundary(0, cell$delta, cell$specification, cell$alpha, cell$m)
    q1 <- controlled_population_boundary(1, cell$delta, cell$specification, cell$alpha, cell$m)
    C <- (q1 - q0 - 1) / (1 - exp(-1))
    A <- q0 + C
  }
  if (completed < R) for (replication in seq.int(completed + 1L, R)) {
    data_seed <- master_seed + 1000000 * cell$data_group + replication
    test_seed <- master_seed + 100000000 + 100000 * cell$cell_id + replication
    set.seed(as.integer(data_seed))
    data <- if (cell$dgp == "controlled") generate_controlled_sample(cell$n, cell$delta) else {
      generate_three_input_sample(cell$n, cell$tau)
    }
    X <- data$X
    Y <- data$Y
    if (cell$epsilon > 0) {
      contaminated <- runif(cell$n) < cell$epsilon
      if (cell$contamination == "efficient") {
        X[contaminated, ] <- X[contaminated, , drop = FALSE] / 2
        Y[contaminated] <- 2 * Y[contaminated]
      } else X[contaminated, ] <- 2 * X[contaminated, , drop = FALSE]
    }
    row <- data.frame(cell_id = cell$cell_id, replication = replication,
      T = NA_real_, p = NA_real_, status = "score_error", error = "", warning = "", elapsed = NA_real_,
      mean_direct = NA_real_, mean_fdh = NA_real_, mean_convex = NA_real_,
      gap_disposal = NA_real_, gap_convex = NA_real_, ones_direct = NA_real_, ones_convex = NA_real_,
      bias_direct = NA_real_, mse_direct = NA_real_, bias_convex = NA_real_, mse_convex = NA_real_,
      data_seed = data_seed, test_seed = test_seed, stringsAsFactors = FALSE)
    scores <- tryCatch(get_scores(X, Y, cell$specification, cell$alpha, cell$m), error = function(e) e)
    if (inherits(scores, "error")) row$error <- conditionMessage(scores) else {
      s <- scores$direct
      f <- scores$fdh
      c_score <- scores$convex
      row$mean_direct <- mean(s)
      row$mean_fdh <- mean(f)
      row$mean_convex <- mean(c_score)
      row$gap_disposal <- mean(s - f)
      row$gap_convex <- mean(f - c_score)
      row$ones_direct <- mean(abs(s - 1) <= 1e-10)
      row$ones_convex <- mean(abs(c_score - 1) <= 1e-10)
      if (clean_controlled) {
        b_direct <- A + Y - C * exp(-Y)
        b_convex <- if (cell$delta > 0) q0 + Y else b_direct
        target_direct <- b_direct / X[, 1]
        target_convex <- b_convex / X[, 1]
        row$bias_direct <- mean(s - target_direct)
        row$mse_direct <- mean((s - target_direct)^2)
        row$bias_convex <- mean(c_score - target_convex)
        row$mse_convex <- mean((c_score - target_convex)^2)
      }
      test <- li_test(s, c_score, B, test_seed, keep_object = replication == 1L)
      row$T <- test$T
      row$p <- test$p
      row$status <- test$status
      row$error <- test$error
      row$warning <- test$warning
      row$elapsed <- test$elapsed
      if (replication == 1L) saveRDS(list(cell = cell, X = X, Y = Y, scores = scores, test = test),
                                    file.path(audit_dir, sprintf("representative_%02d.rds", cell$cell_id)))
    }
    results <- rbind(results, row)
    if (replication %% 10L == 0L || replication == R) {
      write_checkpoint(results, checkpoint)
      message(sprintf("  replication %d/%d", replication, R))
    }
  }
  all_results[[i]] <- results
  raw <- do.call(rbind, all_results[seq_len(i)])
  report_results(raw, plan, settings, output_dir)
}
valid <- sum(is.finite(raw$T) & is.finite(raw$p))
message(sprintf("Finished: %d/%d valid tests; %d failures.", valid, nrow(raw), nrow(raw) - valid))
if (valid == 0L) stop("No test succeeded. Inspect details/replications.csv.")
if (valid < nrow(raw)) warning("Some tests failed. Inspect failures and reported rejection bounds.")
message(paste("Overleaf files:", file.path(output_dir, "overleaf")))
message("Interpret null rejection rates before drawing power or robustness conclusions.")
