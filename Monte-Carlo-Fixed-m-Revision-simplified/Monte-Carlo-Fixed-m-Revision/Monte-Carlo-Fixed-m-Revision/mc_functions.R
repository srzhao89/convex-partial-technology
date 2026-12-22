# One input and one output, as in Section 4.1.
draw_sample <- function(n, delta, contamination) {
  Y <- rexp(n)
  U <- rexp(n)
  t <- Y + U
  X <- 2 + t - delta * expm1(-t)

  if (contamination != "none") {
    selected <- runif(n) < 0.05
    if (contamination == "efficient") {
      X[selected] <- X[selected] / 2
      Y[selected] <- 2 * Y[selected]
    } else {
      X[selected] <- 2 * X[selected]
    }
  }
  list(X = X, Y = Y)
}

# The conditional reference set includes the unit being evaluated.
direct_scores <- function(X, Y, m, alpha) {
  vapply(seq_along(X), function(i) {
    d <- sort(X[Y >= Y[i]] / X[i])
    q <- length(d)
    if (!is.na(alpha)) {
      # Weak quantile. Avoid rounding an integer rank up by one.
      r <- q * (1 - alpha)
      if (abs(r - round(r)) <= 32 * .Machine$double.eps * max(1, r)) r <- round(r)
      return(d[max(1, ceiling(r))])
    }
    # Probability that the minimum of m sampled ranks is j.
    j <- seq_len(q)
    weights <- ((q - j + 1) / q)^m - ((q - j) / q)^m
    sum(d * weights)
  }, numeric(1))
}

# Lower convex envelope of (Y, Z) with free disposal, evaluated at Y.
convex_boundary <- function(Y, Z) {
  index <- order(Y, Z)
  index <- index[!duplicated(Y[index])]
  y <- Y[index]
  z <- Z[index]

  # Discard a plan if a higher output requires no more input.
  min_input <- rev(cummin(rev(z)))
  keep <- z < c(min_input[-1], Inf)
  y <- y[keep]
  z <- z[keep]

  # Successive slopes along the lower hull must increase.
  hull <- integer(length(y))
  k <- 0L
  for (i in seq_along(y)) {
    while (k >= 2L) {
      a <- hull[k - 1L]
      b <- hull[k]
      if ((z[b] - z[a]) * (y[i] - y[b]) < (z[i] - z[b]) * (y[b] - y[a])) break
      k <- k - 1L
    }
    k <- k + 1L
    hull[k] <- i
  }
  if (k == 1L) return(rep(z[hull[1]], length(Y)))
  h <- hull[seq_len(k)]
  approx(y[h], z[h], xout = Y, rule = 2)$y
}

# Population moments of the minimum of m independent Gamma(2, 1) draws.
minimum_moments <- function(m) {
  survival <- function(t) exp(m * (log1p(t) - t))
  mu <- integrate(survival, 0, Inf, rel.tol = 1e-10)$value
  eta <- 1 - integrate(function(t) exp(-t) * survival(t), 0, Inf, rel.tol = 1e-10)$value
  list(mu = mu, eta = eta)
}

# Only the main table reports estimation errors.
score_errors <- function(X, Y, s, c_score, delta, moments) {
  b <- function(y) 2 + y + moments$mu + delta * (1 - moments$eta * exp(-y))
  b_nc <- b(Y)
  b_c <- if (delta > 0) b(0) + Y else b_nc
  c(mse_nc = mean((s - b_nc / X)^2), mse_c = mean((c_score - b_c / X)^2))
}

li_test <- function(s, c_score, B, seed) {
  set.seed(seed)
  fit <- np::npdeneqtest(data.frame(x = s), data.frame(x = c_score),
                         B = B, random.seed = seed)
  stopifnot(is.finite(fit$Tn), length(fit$Tn.bootstrap) == B,
            all(is.finite(fit$Tn.bootstrap)), is.finite(fit$Tn.P),
            abs(fit$Tn.P - mean(fit$Tn.bootstrap >= fit$Tn)) < 1e-12)
  c(statistic = fit$Tn, p = fit$Tn.P)
}

simulate_one <- function(row, r, master_seed, B, moments) {
  # The sensitivity cases share the sample of the affine case with n = 82.
  set.seed(as.integer(master_seed + 1000000 * row$sample_id + r))
  data <- draw_sample(row$n, row$delta, row$contamination)
  X <- data$X
  Y <- data$Y
  s <- direct_scores(X, Y, row$m, row$alpha)
  c_score <- convex_boundary(Y, s * X) / X
  stopifnot(all(is.finite(c_score)), all(c_score <= s + 1e-7))

  errors <- c(mse_nc = NA_real_, mse_c = NA_real_)
  if (row$table == "main") {
    errors <- score_errors(X, Y, s, c_score, row$delta, moments)
  }
  seed <- as.integer(master_seed + 100000000 + 100000 * row$id + r)
  test <- tryCatch(li_test(s, c_score, B, seed), error = function(e) {
    warning(sprintf("Case %d, replication %d: %s", row$id, r, conditionMessage(e)))
    c(statistic = NA_real_, p = NA_real_)
  })
  c(id = row$id, replication = r, test, errors)
}
