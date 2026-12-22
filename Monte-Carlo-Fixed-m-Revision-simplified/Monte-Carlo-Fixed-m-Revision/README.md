# Partial-frontier comparisons

This folder reproduces the two Monte Carlo tables in Section 4.1
(`sec:simulation`). Each row of [design.csv](Monte-Carlo-Fixed-m-Revision/design.csv)
corresponds to one row of a table, in manuscript order.

| Manuscript label | Design | CSV | LaTeX |
| --- | --- | --- | --- |
| `tab:mc-main` | Eight cases with fixed m = 25 | [table_main.csv](Monte-Carlo-Fixed-m-Revision/reference/table_main.csv) | [table_main.tex](Monte-Carlo-Fixed-m-Revision/reference/overleaf/table_main.tex) |
| `tab:mc-checks` | Six sensitivity comparisons at n = 82 | [table_checks.csv](Monte-Carlo-Fixed-m-Revision/reference/table_checks.csv) | [table_checks.tex](Monte-Carlo-Fixed-m-Revision/reference/overleaf/table_checks.tex) |

## Run in R

Both commands work in this folder and in the nested folder of the same name.
The scripts leave the working directory unchanged. Paths below are relative
to the nested folder.

**Rebuild the published tables** with base R.

```r
source("rebuild_tables.R")
```

This reads the 14,000 original replication records in
`reference/replications.csv.gz` and regenerates the linked CSV and LaTeX
files in `reference/`. It takes a few seconds.

**Run the simulations** with R and the `np` package.

```r
source("run_monte_carlo.R")
```

This generates the samples, estimates the scores and runs the Li test.
The two CSV files are written to `MC_fixed_m25/` and the LaTeX tables to
`MC_fixed_m25/overleaf/`. The script compares the completed tables with
the reference CSV files at manuscript precision. It takes several hours
to run all 14,000 tests.

Progress is saved every 25 replications in `MC_fixed_m25/checkpoints/`.
Run the same command to resume. To start over, move `MC_fixed_m25/`
to a different location before running the script.

From a terminal, use `Rscript --vanilla rebuild_tables.R` or
`Rscript --vanilla run_monte_carlo.R`.

## Software

The reference run used R 4.6.0 on Windows 11 with `np` 0.80-1
(reported as `0.80.1` by `packageVersion("np")`). If needed, install
this version in a fresh R session.

```r
install.packages("remotes", repos = "https://cloud.r-project.org")
remotes::install_version("np", version = "0.80-1",
                         repos = "https://cloud.r-project.org", upgrade = "never")
```

Building from source requires a compiler toolchain, such as Rtools on
Windows. Individual bootstrap p-values can vary across platforms.

## Design and calculations

- The main experiment combines n = 82 and 200 with four values of
  delta (−0.5, 0, 0.25 and 0.75). The sensitivity comparisons use
  the affine model at n = 82. They vary m (15 or 35), use order-alpha
  scores (0.90 or 0.95), or introduce efficient or inefficient outliers
  with probability 0.05 at m = 25.
- Each case uses 1,000 replications and 1,000 bootstrap draws per test.
  The master seed is 20261103. In `design.csv`, `sample_id` identifies
  the underlying sample and `id` determines the bootstrap seed. The
  nonconsecutive IDs retain the original random draws. All sensitivity
  cases share the underlying samples of the affine case at n = 82.
- [mc_functions.R](Monte-Carlo-Fixed-m-Revision/mc_functions.R) computes
  the direct scores and the convex, freely disposable envelope of the
  projected plans. Both frontiers are estimated for each new sample.
  The bootstrap in `np::npdeneqtest` resamples the pooled scores with the
  frontier estimates held fixed.
- [mc_reports.R](Monte-Carlo-Fixed-m-Revision/mc_reports.R) reports the
  percentage of valid tests with p ≤ 0.05 and the 95% Wilson interval.
  F counts failed tests. For the main cases, each RMSE is the square
  root of the mean of the replication-level mean squared errors relative
  to the corresponding population score. The subscripts nc and c refer
  to the direct and convex-envelope scores, respectively.
