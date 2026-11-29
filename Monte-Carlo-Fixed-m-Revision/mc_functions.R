# ============================================================================
# Frontier calculations for the Monte Carlo experiment
# ============================================================================
# Notation follows the manuscript:
#   n = number of observations; N = number of inputs; M = number of outputs (= 1).
#   m = number of conditional peers in the order-m definition.
# Each ROW of X is one observation. Y is a vector of n output quantities.
# This differs from FEAR's matrix layout (observations in columns), but every
# calculation below uses the manuscript's input-contraction convention.
#
# The one-input calculations require only base R. For N > 1, the DEA calculation
# additionally requires the package lpSolve. The direct order-m calculation is
# an exact finite sum: it has no inner Monte Carlo approximation.

# The input requirement defining the controlled technology.
g_delta <- function(t, delta, a = 2, b = 1, c = 1) {
  if (a <= 0 || b <= 0 || c <= 0 || b <= abs(delta) * c) {
    stop("Require a > 0, b > 0, c > 0, and b > abs(delta) * c.")
  }
  if (any(!is.finite(t)) || any(t < 0)) stop("t must be finite and nonnegative.")
  a + b * t - delta * expm1(-c * t)
}

# Convex technology if delta <= 0; nonconvex technology if delta > 0.
# Under this controlled family, population partial-benchmark equality holds
# when delta <= 0. It is not assumed for arbitrary convex technologies.
generate_controlled_sample <- function(n, delta, a = 2, b = 1, c = 1) {
  if (length(n) != 1L || n < 3 || n != as.integer(n)) stop("n must be an integer >= 3.")
  Y <- rexp(n, rate = 1)
  U <- rexp(n, rate = 1)
  X <- matrix(g_delta(Y + U, delta, a, b, c), ncol = 1)
  list(X = X, Y = Y)
}

# Three-input technology for an application-like diagnostic.
# The technology is convex for 0 < tau <= 1 and nonconvex for tau > 1.
# This alone does not establish the null/alternative of partial-score equality.
generate_three_input_sample <- function(n, tau, weights = rep(1 / 3, 3),
                                        log_sd = 0.5, correlation = 0.3,
                                        inefficiency_mean = 0.2) {
  N <- 3L
  if (tau <= 0 || log_sd <= 0 || inefficiency_mean <= 0 ||
      correlation <= -0.5 || correlation >= 1 || length(weights) != N ||
      any(weights <= 0) || abs(sum(weights) - 1) > 1e-12) {
    stop("Invalid three-input DGP parameters.")
  }
  Sigma <- matrix(correlation, N, N)
  diag(Sigma) <- 1
  log_X <- matrix(rnorm(n * N), nrow = n, ncol = N) %*% chol(Sigma)
  X <- exp(log_sd * log_X)
  U <- rexp(n, rate = 1 / inefficiency_mean)
  Y <- exp(tau * as.vector(log(X) %*% weights) - U)
  list(X = X, Y = Y)
}

# Check the dimensions and strict positivity needed by radial ratios.
check_frontier_data <- function(X, Y) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  Y <- as.numeric(Y)
  if (nrow(X) != length(Y) || nrow(X) < 1L || ncol(X) < 1L ||
      any(!is.finite(X)) || any(!is.finite(Y)) || any(X <= 0) || any(Y < 0)) {
    stop("X must be positive and finite; Y must be finite and nonnegative, with one value per row of X.")
  }
  list(X = X, Y = Y)
}

# Weak empirical quantile: inf{e : F_hat(e x | y) >= 1-alpha}.
# Rounding only when a computed probability is at an integer to floating-point
# precision prevents a value such as 3.000000000000003 from selecting rank 4.
weak_quantile_rank <- function(q, alpha) {
  p <- q * (1 - alpha)
  nearest_integer <- round(p)
  if (abs(p - nearest_integer) <= 32 * .Machine$double.eps * max(1, abs(p))) {
    p <- nearest_integer
  }
  max(1L, min(q, as.integer(ceiling(p))))
}

# Direct conditional score for the requested specification.
direct_partial_score <- function(X, Y, specification, alpha, m) {
  n <- nrow(X)
  N <- ncol(X)
  if (!specification %in% c("alpha", "m")) stop("Unknown score specification.")
  if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) stop("Require 0 < alpha < 1.")
  if (!is.finite(m) || m < 1 || m != floor(m)) stop("m must be a positive integer.")
  score <- numeric(n)
  for (i in seq_len(n)) {
    peers <- which(Y >= Y[i])
    ratios <- sweep(X[peers, , drop = FALSE], 2, X[i, ], "/")
    d <- sort(if (N == 1L) ratios[, 1] else apply(ratios, 1, max))
    q <- length(d)
    if (specification == "alpha") {
      score[i] <- d[weak_quantile_rank(q, alpha)]
    } else {
      # Exact expected minimum of m draws WITH replacement; no inner simulation.
      j <- seq_len(q)
      weights <- ((q - j + 1) / q)^m - ((q - j) / q)^m
      score[i] <- sum(d * weights)
    }
  }
  score
}

# FDH envelope of any supplied reference inputs Z and their output values Y.
# The original X,Y remain the evaluation observations.
fdh_envelope_scores <- function(X, Y, Z) {
  n <- nrow(X)
  N <- ncol(X)
  score <- numeric(n)
  for (i in seq_len(n)) {
    peers <- which(Y >= Y[i])
    if (N == 1L) {
      score[i] <- min(Z[peers, 1]) / X[i, 1]
    } else {
      ratios <- sweep(Z[peers, , drop = FALSE], 2, X[i, ], "/")
      score[i] <- min(apply(ratios, 1, max))
    }
  }
  score
}

# Exact one-input VRS DEA envelope. It is the lower convex envelope of the
# projected (output,input) points, with output and input free disposal.
# Step 1 removes dominated reference points; Step 2 forms the lower convex hull;
# Step 3 interpolates its segments. No numerical optimization package is needed.
one_input_convex_boundary <- function(Y_reference, Z_reference, Y_evaluate) {
  ordering <- order(Y_reference, Z_reference)
  y <- Y_reference[ordering]
  z <- Z_reference[ordering]

  # At a duplicated output value, only the smallest reference input matters.
  keep <- !duplicated(y)
  y <- y[keep]
  z <- z[keep]

  # Scan from the greatest output downwards. A point is dominated when a point
  # to its right requires no more input. Equal-input ties keep the greater output.
  keep <- logical(length(y))
  best_input <- Inf
  for (i in rev(seq_along(y))) {
    if (z[i] < best_input) {
      keep[i] <- TRUE
      best_input <- z[i]
    }
  }
  y <- y[keep]
  z <- z[keep]

  hull <- integer(length(y))
  number_on_hull <- 0L
  for (i in seq_along(y)) {
    while (number_on_hull >= 2L) {
      left <- hull[number_on_hull - 1L]
      middle <- hull[number_on_hull]
      # Slopes must increase along the lower convex hull.
      left_cross <- (z[middle] - z[left]) * (y[i] - y[middle])
      right_cross <- (z[i] - z[middle]) * (y[middle] - y[left])
      if (left_cross < right_cross) break
      number_on_hull <- number_on_hull - 1L
    }
    number_on_hull <- number_on_hull + 1L
    hull[number_on_hull] <- i
  }
  hull <- hull[seq_len(number_on_hull)]
  y <- y[hull]
  z <- z[hull]
  if (any(Y_evaluate > max(y))) stop("An output exceeds the reference maximum; the VRS envelope is infeasible.")
  if (length(y) == 1L) return(rep(z[1], length(Y_evaluate)))
  # rule=2 supplies the constant left extension required by output free disposal.
  # Values above the reference maximum were rejected immediately above.
  as.numeric(approx(y, z, xout = Y_evaluate, method = "linear", rule = 2)$y)
}

# Generic VRS DEA LP, used only when there is more than one input.
# Scaling by each evaluation input and output improves numerical conditioning.
dea_envelope_scores_lp <- function(X, Y, Z) {
  if (!requireNamespace("lpSolve", quietly = TRUE)) {
    stop("Install lpSolve to run the multi-input experiment: install.packages('lpSolve').")
  }
  n <- nrow(X)
  N <- ncol(X)
  score <- numeric(n)
  for (i in seq_len(n)) {
    input_constraints <- cbind(t(sweep(Z, 2, X[i, ], "/")), -1)
    output_scale <- max(Y[i], max(Y), 1)
    output_constraint <- c(Y / output_scale, 0)
    simplex_constraint <- c(rep(1, n), 0)
    constraints <- rbind(input_constraints, output_constraint, simplex_constraint)
    fit <- lpSolve::lp(direction = "min", objective.in = c(rep(0, n), 1),
                       const.mat = constraints,
                       const.dir = c(rep("<=", N), ">=", "="),
                       const.rhs = c(rep(0, N), Y[i] / output_scale, 1))
    if (fit$status != 0L) stop("The VRS DEA linear program did not solve successfully.")
    score[i] <- fit$objval
  }
  score
}

dea_envelope_scores <- function(X, Y, Z) {
  if (ncol(X) == 1L) {
    one_input_convex_boundary(Y, Z[, 1], Y) / X[, 1]
  } else {
    dea_envelope_scores_lp(X, Y, Z)
  }
}

# Direct scores and the two envelopes of their projected observations.
# The Li comparison uses direct versus convex; FDH is a gap diagnostic only.
get_scores <- function(X, Y, specification = "m", alpha = 0.95, m = 25L) {
  data <- check_frontier_data(X, Y)
  X <- data$X
  Y <- data$Y
  s <- direct_partial_score(X, Y, specification, alpha, m)
  Z <- sweep(X, 1, s, "*")
  f <- fdh_envelope_scores(X, Y, Z)
  c_score <- dea_envelope_scores(X, Y, Z)
  tolerance <- 1e-7 * max(1, s, f, c_score)
  if (any(c_score > f + tolerance) || any(f > s + tolerance)) {
    stop("The theoretical ordering convex <= FDH <= direct failed numerically.")
  }
  list(direct = s, fdh = f, convex = c_score)
}

# Population partial boundaries in the controlled DGP. These are optional
# validation/estimation targets, not replacements for empirical estimates.
controlled_population_boundary <- function(y, delta, specification = c("alpha", "m"),
                                            alpha = 0.95, m = 77,
                                            a = 2, b = 1, c = 1) {
  specification <- match.arg(specification)
  if (specification == "alpha") {
    return(g_delta(y + qgamma(1 - alpha, shape = 2, rate = 1), delta, a, b, c))
  }
  if (m < 1 || m != floor(m)) stop("m must be a positive integer.")
  # W has Gamma(2,1) survival exp(-t)*(1+t).
  # Integrating the minimum's survival gives its mean; a Laplace-transform
  # identity gives E[exp(-c W_min)]. These are stable one-dimensional integrals.
  survival_min <- function(t) exp(m * (log1p(t) - t))
  mean_min <- integrate(survival_min, 0, Inf, rel.tol = 1e-10)$value
  laplace_min <- 1 - c * integrate(function(t) exp(-c * t) * survival_min(t),
                                  0, Inf, rel.tol = 1e-10)$value
  a + b * y + b * mean_min + delta * (1 - exp(-c * y) * laplace_min)
}

# Short deterministic score checks; these are not an additional pilot study.
check_frontier_functions <- function() {
  X <- matrix(c(3, 4, 1), ncol = 1)
  Y <- c(1, 1, 2)
  a <- get_scores(X, Y, "alpha", alpha = 0.5, m = 2L)
  b <- get_scores(X, Y, "m", alpha = 0.5, m = 2L)
  stopifnot(max(abs(a$direct - c(1, 3 / 4, 1))) < 1e-12,
            max(abs(b$direct - c(2 / 3, 1 / 2, 1))) < 1e-12,
            max(abs(a$convex - c(1 / 3, 1 / 4, 1))) < 1e-12,
            max(abs(b$convex - c(1 / 3, 1 / 4, 1))) < 1e-12,
            weak_quantile_rank(40, 0.925) == 3L)
  Y <- c(0.5, 1, 1, 2, 3, 4, 5)
  X <- matrix(c(2, 4, 3, 2, 5, 3, 6), ncol = 1)
  Z <- matrix(c(1.8, 2.7, 1.5, 1.6, 4, 2.8, 4.2), ncol = 1)
  stopifnot(max(abs(dea_envelope_scores(X, Y, Z) -
                      dea_envelope_scores_lp(X, Y, Z))) < 1e-7)
  invisible(TRUE)
}

# Li comparison using precisely the audited np 0.80.1 interface and defaults.
# Frontiers have already been estimated. np bootstraps the pooled scores;
# it neither preserves their original pairs nor re-estimates any frontier.
li_test <- function(s, c_score, B, seed, keep_object = FALSE) {
  if (length(s) != length(c_score) || length(s) < 2L ||
      any(!is.finite(s)) || any(!is.finite(c_score))) stop("Invalid score vectors.")
  if (B < 9 || B != floor(B)) stop("B must be an integer >= 9.")
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) saved_seed <- get(".Random.seed", envir = .GlobalEnv)
  previous_options <- options(np.messages = FALSE)
  on.exit({
    options(previous_options)
    if (had_seed) assign(".Random.seed", saved_seed, envir = .GlobalEnv) else {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }
  }, add = TRUE)
  # This outer seed also controls any randomness in bandwidth selection.
  set.seed(as.integer(seed))
  warnings_seen <- character()
  started <- proc.time()[["elapsed"]]
  fit <- tryCatch(withCallingHandlers({
    invisible(capture.output(
      result <- np::npdeneqtest(data.frame(x = as.numeric(s)),
                               data.frame(x = as.numeric(c_score)),
                               B = as.integer(B), random.seed = as.integer(seed))))
    result
  }, warning = function(w) {
    warnings_seen <<- c(warnings_seen, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) e)
  elapsed <- proc.time()[["elapsed"]] - started
  answer <- list(T = NA_real_, p = NA_real_, status = "error", error = "",
                 warning = paste(unique(warnings_seen), collapse = " | "),
                 elapsed = unname(elapsed), object = NULL)
  if (inherits(fit, "error")) {
    answer$error <- conditionMessage(fit)
    return(answer)
  }
  if (!is.list(fit)) {
    answer$error <- "np returned an unexpected result type."
    return(answer)
  }
  T <- suppressWarnings(as.numeric(fit$Tn))
  p <- suppressWarnings(as.numeric(fit$Tn.P))
  if (length(T) != 1L || length(p) != 1L || !is.finite(T) || !is.finite(p) ||
      p < 0 || p > 1 || !isTRUE(fit$boot.num == B) ||
      length(fit$Tn.bootstrap) != B || any(!is.finite(fit$Tn.bootstrap))) {
    answer$error <- "np returned an invalid statistic, p-value or bootstrap count."
    return(answer)
  }
  if (abs(p - mean(fit$Tn.bootstrap >= T)) > 1e-12) {
    answer$error <- "np's p-value disagrees with its saved bootstrap exceedance count."
    return(answer)
  }
  answer$T <- T
  answer$p <- p
  answer$status <- if (length(warnings_seen)) "warning" else "ok"
  answer$metadata <- list(np_version = "0.80.1", B = B, seed = seed,
                          identical_scores = identical(as.numeric(s), as.numeric(c_score)))
  if (keep_object) answer$object <- fit
  answer
}

check_li_execution <- function() {
  i <- seq_len(40L)
  s <- exp(qnorm((i - 0.5) / 40) / 5)
  answer <- li_test(s, s * (0.90 + 0.03 * sin(i)^2), B = 9L,
                    seed = 314159L, keep_object = TRUE)
  if (!is.finite(answer$p)) stop(paste("Li startup check failed:", answer$error))
  message("Li startup check passed (np 0.80.1).")
  answer
}

# Save settings and the installed implementation once, for reproducibility.
# np's returned test object does not store its selected bandwidth.
capture_implementation <- function(folder) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  capture.output(sessionInfo(), file = file.path(folder, "R_session.txt"))
  names_to_save <- c("npdeneqtest", ".npdeneq_common_bandwidth",
    ".npdeneq_select_bandwidth", ".npdeneq_reference_bandwidth",
    ".np_bootstrap_upper_tail_pvalue", ".npksum_power12", "npksum.default")
  source <- c("# Installed np version: 0.80.1")
  namespace <- asNamespace("np")
  for (name in names_to_save) {
    if (!exists(name, envir = namespace, inherits = FALSE)) {
      stop(paste("The audited np helper is missing:", name))
    }
    source <- c(source, "", paste("# Function:", name),
                deparse(get(name, envir = namespace), width.cutoff = 100L))
  }
  writeLines(source, file.path(folder, "np_installed_source.R"))
}

# Atomic checkpoint replacement, with a recoverable backup on Windows.
write_checkpoint <- function(object, path) {
  temporary <- paste0(path, ".tmp")
  backup <- paste0(path, ".bak")
  saveRDS(object, temporary)
  if (file.exists(path)) {
    if (file.exists(backup)) unlink(backup)
    if (!file.rename(path, backup)) stop("Could not back up a checkpoint.")
  }
  if (!file.rename(temporary, path)) stop("Checkpoint replacement failed; backup retained.")
  if (file.exists(backup)) unlink(backup)
}
