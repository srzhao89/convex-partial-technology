# Rejection percentages and 95% Wilson intervals at the nominal 5% level.
summarise_case <- function(x, R) {
  stopifnot(nrow(x) == R, all(sort(x$replication) == seq_len(R)))
  valid <- is.finite(x$statistic) & is.finite(x$p) & x$p >= 0 & x$p <= 1
  n <- sum(valid)
  if (n == 0L) stop("No valid tests in case ", x$id[1])
  rate <- mean(x$p[valid] <= 0.05)
  z <- qnorm(0.975)
  centre <- (n * rate + z^2 / 2) / (n + z^2)
  radius <- z * sqrt(n * rate * (1 - rate) + z^2 / 4) / (n + z^2)
  c(rejection_pct = 100 * rate, lower_95 = 100 * max(0, centre - radius),
    upper_95 = 100 * min(1, centre + radius), F = R - n,
    RMSE_nc = sqrt(mean(x$mse_nc)), RMSE_c = sqrt(mean(x$mse_c)))
}

# The rows of design.csv follow the order of the two tables.
make_tables <- function(design, results, R) {
  stopifnot(!anyDuplicated(design$id), setequal(results$id, design$id))
  by_case <- split(results, results$id)
  stats <- lapply(design$id, function(i) summarise_case(by_case[[as.character(i)]], R))
  x <- cbind(design, do.call(rbind, stats))
  main <- x[x$table == "main", ]
  checks <- x[x$table == "checks", ]
  checks$scenario <- with(checks, ifelse(contamination != "none",
    paste0(tools::toTitleCase(contamination), " outliers (5%)"),
    ifelse(is.na(alpha), paste0("m=", m), sprintf("alpha=%g", alpha))))
  intervals <- c("rejection_pct", "lower_95", "upper_95")
  list(main = main[c("n", "delta", intervals, "F", "RMSE_nc", "RMSE_c")],
       checks = checks[c("scenario", "n", intervals)])
}

# CSV columns retain the precision displayed in Section 4.1.
format_table <- function(x) {
  for (name in c("rejection_pct", "lower_95", "upper_95")) {
    x[[name]] <- sprintf("%.1f", x[[name]])
  }
  for (name in intersect(c("RMSE_nc", "RMSE_c"), names(x))) {
    x[[name]] <- sprintf("%.4f", x[[name]])
  }
  x
}

tex_table <- function(x, name, R, B) {
  ci <- with(x, sprintf("%s [%s, %s]", rejection_pct, lower_95, upper_95))
  if (name == "main") {
    title <- "Rejection frequencies and estimation error for fixed $m=25$."
    columns <- "rrcrrr"
    header <- " $n$ & $\\delta$ & Rejection \\% [CI] & $F$ & RMSE$_{nc}$ & RMSE$_c$"
    rows <- with(x, paste(n, paste0("$", delta, "$"), ci, F, RMSE_nc, RMSE_c, sep = " & "))
    note <- paste("$F$ counts failed tests. Each RMSE is relative to the",
                  "corresponding population partial score.")
  } else {
    title <- "Selected sensitivity comparisons at $n=82$, starting from the affine model with $\\delta=0$."
    columns <- "lrc"
    header <- "Scenario & $n$ & Rejection \\% [CI]"
    labels <- sub("alpha", "\\alpha", x$scenario, fixed = TRUE)
    labels <- ifelse(grepl("=", labels), paste0("$", labels, "$"),
                     sub("%", "\\%", labels, fixed = TRUE))
    rows <- paste(labels, x$n, ci, sep = " & ")
    groups <- c("Order-$m$ sensitivity", "Order-$\\alpha$ comparisons",
                "Contamination with fixed $m=25$")
    first <- c(1, 3, 5)
    rows[first] <- paste0("\\hline\n\\multicolumn{3}{l}{\\textit{", groups,
                          "}} \\\\\n\\hline\n", rows[first])
    note <- paste("The uncontaminated cases satisfy population score equality.",
                  "The contamination cases assess sensitivity to outliers.")
  }
  c("\\begin{table}[htbp]", "\\centering", "\\small",
    paste0("\\caption{", title, "}"), paste0("\\label{tab:mc-", name, "}"),
    paste0("\\begin{tabular}{", columns, "}"), "\\hline", paste0(header, " \\\\"),
    if (name == "main") "\\hline", paste0(rows, " \\\\"), "\\hline",
    "\\end{tabular}", "\\par\\smallskip", "\\begin{minipage}{0.96\\linewidth}\\footnotesize",
    "\\textit{Notes.} Rejection frequencies are percentages at the nominal $5\\%$ level.",
    "Brackets give $95\\%$ Wilson Monte Carlo intervals.",
    sprintf("Each comparison uses $R=%d$ data sets and $B=%d$ bootstrap draws.", R, B),
    note, "\\end{minipage}", "\\end{table}")
}

write_tables <- function(tables, directory, R, B) {
  previous <- options(OutDec = ".")
  on.exit(options(previous))
  tex <- file.path(directory, "overleaf")
  dir.create(tex, recursive = TRUE, showWarnings = FALSE)
  for (name in names(tables)) {
    x <- format_table(tables[[name]])
    stem <- paste0("table_", name)
    write.csv(x, file.path(directory, paste0(stem, ".csv")), row.names = FALSE)
    writeLines(tex_table(x, name, R, B), file.path(tex, paste0(stem, ".tex")))
    cat("\nTable tab:mc-", name, "\n", sep = "")
    print(x, row.names = FALSE)
  }
  message("Tables saved in ", directory)
}
