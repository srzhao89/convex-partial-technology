# Compact reporting: two LaTeX tables, one PDF, and detailed CSV records.
# This module never recomputes tests or selects scenarios by their outcomes.

report_results <- function(raw, plan, settings, output_dir) {
  details <- file.path(output_dir, "details")
  overleaf <- file.path(output_dir, "overleaf")
  dir.create(details, recursive = TRUE, showWarnings = FALSE)
  dir.create(overleaf, recursive = TRUE, showWarnings = FALSE)
  required <- c("cell_id", "replication", "T", "p", "warning", "mean_direct",
                "mean_fdh", "mean_convex", "gap_disposal", "gap_convex",
                "ones_direct", "ones_convex", "bias_direct", "bias_convex",
                "mse_direct", "mse_convex", "elapsed")
  if (!all(required %in% names(raw)) || anyDuplicated(plan$cell_id) ||
      anyDuplicated(raw[c("cell_id", "replication")]) ||
      any(!raw$cell_id %in% plan$cell_id)) {
    stop("Missing reporting columns, unknown cells, or duplicate results.")
  }

  finite_mean <- function(x) {
    if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
  }
  latex_escape <- function(x) {
    replacements <- c("\\" = "\\textbackslash{}", "{" = "\\{", "}" = "\\}",
                      "$" = "\\$", "&" = "\\&", "#" = "\\#", "%" = "\\%",
                      "_" = "\\_", "~" = "\\textasciitilde{}",
                      "^" = "\\textasciicircum{}")
    vapply(strsplit(as.character(x), "", fixed = TRUE), function(characters) {
      position <- match(characters, names(replacements))
      change <- !is.na(position)
      characters[change] <- replacements[position[change]]
      paste(characters, collapse = "")
    }, character(1), USE.NAMES = FALSE)
  }
  wilson <- function(k, v) {
    if (v == 0L) return(c(NA_real_, NA_real_))
    z <- qnorm(0.975)
    rate <- k / v
    centre <- (rate + z^2 / (2 * v)) / (1 + z^2 / v)
    radius <- z * sqrt(rate * (1 - rate) / v + z^2 / (4 * v^2)) /
      (1 + z^2 / v)
    c(max(0, centre - radius), min(1, centre + radius))
  }

  # Estimation diagnostics retain available scores even if the test failed.
  rows <- list()
  for (i in seq_len(nrow(plan))) {
    d <- raw[raw$cell_id == plan$cell_id[i], , drop = FALSE]
    if (nrow(d) > settings$R) stop("A scenario has more than R replications.")
    good <- is.finite(d$T) & is.finite(d$p) & d$p >= 0 & d$p <= 1
    v <- sum(good)
    failed <- nrow(d) - v
    missing <- settings$R - nrow(d)
    for (level in c(0.01, 0.05, 0.10)) {
      k <- sum(d$p[good] <= level)
      interval <- wilson(k, v)
      row <- cbind(plan[i, , drop = FALSE], data.frame(
        significance = level, planned = settings$R, attempted = nrow(d),
        valid = v, failed = failed, missing = missing,
        warnings = sum(!is.na(d$warning) & nzchar(d$warning)),
        score_evaluations = sum(is.finite(d$mean_direct) & is.finite(d$mean_convex)),
        rejections = k, rejection_rate = if (v) k / v else NA_real_,
        mc_standard_error = if (v) sqrt((k / v) * (1 - k / v) / v) else NA_real_,
        ci_lower = interval[1], ci_upper = interval[2],
        # Bounds retain the planned denominator, including failed/unrun tests.
        full_R_lower = k / settings$R,
        full_R_upper = (k + failed + missing) / settings$R))
      for (column in c("mean_direct", "mean_fdh", "mean_convex", "gap_disposal",
                       "gap_convex", "ones_direct", "ones_convex", "bias_direct",
                       "bias_convex", "elapsed")) {
        row[[column]] <- finite_mean(d[[column]])
      }
      row$rmse_direct <- sqrt(finite_mean(d$mse_direct))
      row$rmse_convex <- sqrt(finite_mean(d$mse_convex))
      rows[[length(rows) + 1L]] <- row
    }
  }
  summary <- do.call(rbind, rows)
  rownames(summary) <- NULL
  write.csv(raw, file.path(details, "replications.csv"), row.names = FALSE)
  write.csv(summary, file.path(details, "summary.csv"), row.names = FALSE)

  # All planned rows appear. Unrun cells remain NA, never zero rejection rates.
  tab <- summary[summary$significance == 0.05, , drop = FALSE]
  incomplete <- any(tab$missing > 0L)
  short_run <- settings$R < 1000L || settings$B < 1000L
  prefix <- if (incomplete) "INCOMPLETE RUN --- " else if (short_run) "SHORT RUN --- " else ""
  rate_text <- function(row) {
    if (!row$valid) return("NA")
    sprintf("%.1f [%.1f, %.1f]", 100 * row$rejection_rate,
            100 * row$ci_lower, 100 * row$ci_upper)
  }
  number_text <- function(x) if (is.finite(x)) sprintf("%.4f", x) else "NA"
  common_note <- paste0(
    "Rejection percentages at the nominal 5\\% level; brackets give 95\\% Wilson ",
    "Monte Carlo intervals among valid tests. $F$ counts attempted tests without ",
    "a valid statistic and p-value. $R=", settings$R, "$ datasets and $B=", settings$B,
    "$ bootstrap draws per comparison; \\texttt{np} ", latex_escape(settings$np_version),
    ". NA denotes unavailable results. Failure bounds, bias, and results at ",
    "1\\% and 10\\% are retained in the detailed CSV.",
    if (incomplete) paste0(" This run is incomplete: ", sum(tab$missing),
                          " planned comparisons remain unrun.") else "")
  table_end <- function(note) c("\\hline", "\\end{tabular}", "\\par\\smallskip",
    "\\begin{minipage}{0.98\\linewidth}\\footnotesize", note,
    "\\end{minipage}", "\\end{table}")

  core <- tab[tab$block == "core", , drop = FALSE]
  core <- core[order(core$n, core$delta), , drop = FALSE]
  main_lines <- c("\\begin{table}[htbp]", "\\centering", "\\small",
    "\\setlength{\\tabcolsep}{4pt}",
    paste0("\\caption{", prefix,
      "Fresh Monte Carlo assessment of fixed $m=25$: rejection frequencies and estimation error.}"),
    "\\label{tab:mc-main}", "\\begin{tabular}{rrcrrr}", "\\hline",
    "$n$ & $\\delta$ & Rejection \\% [CI] & $F$ & RMSE$_{nc}$ & RMSE$_c$ \\\\",
    "\\hline")
  for (i in seq_len(nrow(core))) {
    row <- core[i, , drop = FALSE]
    main_lines <- c(main_lines, paste0(row$n, " & ", row$delta, " & ", rate_text(row),
      " & ", row$failed, " & ", number_text(row$rmse_direct), " & ",
      number_text(row$rmse_convex), " \\\\"))
  }
  main_lines <- c(main_lines, table_end(paste0(common_note,
    " Fixed $m=25$ was selected after the preliminary diagnostics and is evaluated ",
    "here with fresh simulations. In this controlled family, $\\delta\\leq0$ ",
    "gives benchmark-equality nulls and $\\delta>0$ gives alternatives. RMSE is ",
    "relative to the corresponding population partial-score target. Alternative ",
    "rejection rates must be assessed together with null calibration.")))
  writeLines(main_lines, file.path(overleaf, "table_main.tex"))

  checks <- tab[tab$block != "core", , drop = FALSE]
  check_lines <- c("\\begin{table}[htbp]", "\\centering", "\\small",
    "\\setlength{\\tabcolsep}{4pt}",
    paste0("\\caption{", prefix, "Tuning comparisons and robustness diagnostics.}"),
    "\\label{tab:mc-checks}", "\\begin{tabular}{lrcr}", "\\hline",
    "Scenario & $n$ & Rejection \\% [CI] & $F$ \\\\", "\\hline")
  group_titles <- c(m_sensitivity = "Order-$m$ sensitivity",
                    alpha_comparator = "Order-$\\alpha$ comparators",
                    contamination = "Contamination: fixed $m=25$",
                    three_input = "Three inputs: fixed $m=25$")
  last_block <- ""
  for (i in seq_len(nrow(checks))) {
    row <- checks[i, , drop = FALSE]
    if (row$block != last_block) {
      check_lines <- c(check_lines, paste0("\\multicolumn{4}{l}{\\textit{",
        group_titles[[row$block]], "}} \\\\"))
      last_block <- row$block
    }
    label <- switch(row$block,
      m_sensitivity = sprintf("$m=%d$, $\\delta=%g$", row$m, row$delta),
      alpha_comparator = sprintf("$\\alpha=%.3g$, $\\delta=%g$", row$alpha, row$delta),
      contamination = paste0(if (row$contamination == "efficient") "Efficient" else "Inefficient",
        " outliers (5\\%), $\\delta=", row$delta, "$"),
      three_input = sprintf("$N=3$, $\\tau=%g$", row$tau),
      latex_escape(row$label))
    check_lines <- c(check_lines, paste0(label, " & ", row$n, " & ", rate_text(row),
                                        " & ", row$failed, " \\\\"))
  }
  check_lines <- c(check_lines, table_end(paste0(common_note,
    " The order-$\\alpha$ rows assess the original comparison and do not assume ",
    "that its calibration is valid. Clean controlled rows with $\\delta=0$ ",
    "are benchmark-equality nulls. Contamination and three-input rows are ",
    "rejection-rate diagnostics, not automatically size or power experiments.")))
  writeLines(check_lines, file.path(overleaf, "table_checks.tex"))

  writeLines(c("% Generated settings: do not replace missing results by hand.",
    paste0("\\def\\MCReplications{", settings$R, "}"),
    paste0("\\def\\MCBootstrap{", settings$B, "}"),
    paste0("\\def\\MCNPVersion{", latex_escape(settings$np_version), "}"),
    paste0("\\def\\MCComplete{", if (incomplete) "no" else "yes", "}")),
    file.path(overleaf, "run_metadata.tex"))

  # All core cells are plotted, including both true nulls and both alternatives.
  # NA breaks the line when a cell is unrun; it is never plotted as zero.
  pdf(file.path(overleaf, "rejection_plot.pdf"), width = 9, height = 4.4,
      useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  n_values <- sort(unique(core$n))
  par(mfrow = c(1, length(n_values)), mar = c(4.4, 4.6, 2.6, 1),
      oma = c(1.1, 0, 1.2, 0))
  for (n in n_values) {
    d <- core[core$n == n, , drop = FALSE]
    plot(NA, xlim = range(core$delta), ylim = c(0, 100), xaxt = "n", yaxs = "i",
         xlab = expression(delta), ylab = "Rejection frequency (%)",
         main = paste0("n = ", n, ", m = 25"))
    axis(1, at = sort(unique(core$delta)))
    abline(h = c(25, 50, 75, 100), col = "#E6E6E6")
    abline(h = 5, col = "#666666", lty = 2)
    good <- is.finite(d$rejection_rate)
    if (any(good)) {
      lines(d$delta, 100 * d$rejection_rate, type = "b", pch = 16,
            col = "#21618C", lwd = 1.5)
      arrows(d$delta[good], 100 * d$ci_lower[good],
             d$delta[good], 100 * d$ci_upper[good],
             angle = 90, code = 3, length = 0.04, col = "#21618C")
    }
    if (any(d$failed > 0)) mtext("Valid tests only; see failure counts.", side = 3, line = 0.2, cex = 0.7)
  }
  mtext(paste0(prefix, "R = ", settings$R, "; B = ", settings$B,
               "; 95% Wilson Monte Carlo intervals"), outer = TRUE, side = 3, cex = 0.8)
  mtext("Dashed line: nominal 5% level", outer = TRUE, side = 1, cex = 0.8)
  invisible(summary)
}
