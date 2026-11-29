FIXED-m MONTE CARLO REVISION
===========================

Purpose and what changed
------------------------
This package runs a fresh, compact assessment centred on fixed m=25.
The preliminary diagnostics motivated this focus; it is not a proved
calibration correction. The earlier order-alpha and proportional-m size
failures are retained in prior_evidence and in a short generated appendix
note. No completed result is removed because it is unfavorable.

The new plan is fixed before the fresh simulations. It contains 24 comparisons
instead of the previous 38. A single execution produces two tables and one
figure for Overleaf, plus detailed CSV records. There is no additional pilot
mode or separate inspection program to run. Short startup checks remain to
catch package/interface or frontier-calculation problems before a long run.

Files to read
-------------
run_monte_carlo.R       Settings and the complete design; run this file.
mc_functions.R         Score estimation, population targets and Li comparison.
mc_reports.R           Tables, figure and detailed numerical summaries.
appendix_monte_carlo.tex Replacement for the paper's existing MC section.
prior_evidence/        Observed preliminary diagnostics and a disclosure note.
VALIDATION.txt         Checks completed and the remaining execution limitation.

Run locally
-----------
1. Extract this ZIP into a NEW folder, separate from the previous simulation
   folder. Keep the three R files and prior_evidence subfolder together.
   Do not copy the new driver over the previous run_monte_carlo.R.
2. Open R/RStudio and set the working directory to the extracted folder.
3. Your existing np 0.80.1 and lpSolve installations are sufficient.
   The script deliberately refuses another np version and installs nothing.
4. Run:

   source("run_monte_carlo.R")

   Alternatively, from a terminal in that folder:

   Rscript run_monte_carlo.R

The first four settings in the driver are R=1000, B=1000, a fresh master seed,
and output_dir="MC_fixed_m25" within the working directory. Keep this plan
unchanged during the study. There are 24,000 test calls and 24 million bootstrap
draws, so a complete run may take several hours. Checkpoints are saved every
ten datasets. Interrupting and rerunning the same script resumes computation.

Results cannot be combined after changing code, package/R versions, R, B,
seeds or scenarios. Such a change requires a NEW output_dir. Saved failures
remain failures; they are not repeatedly retried until they yield significance
or success. If a startup check stops, inspect the reported error before running
further. If the run completes with failures, inspect their messages and the
reported bounds before interpreting rejection frequencies.

Fixed design
------------
Block                         Settings                              Comparisons
Core fixed-m25                n=82,200; delta=-.5,0,.25,.75                  8
Nearby fixed m                n=82; m=15,35; delta=0,.75                    4
Order-alpha comparators       n=82; alpha=.90,.95,.975; delta=0,.75        6
Contamination (fixed m25)      n=82; two 5% perturbations; delta=0,.75      4
Three-input diagnostics       n=82; fixed m25; tau=1,1.3                   2
                                                                      -----
                                                                         24

The core includes a strictly convex null, an affine null, and two alternatives.
Only clean controlled cases have analytically established score-equality nulls
or alternatives. Contamination and three-input cases are rejection diagnostics;
they are not automatically size/power experiments.

Methods at the same controlled n,delta share their underlying datasets. The
contamination mask is drawn after the clean sample is generated. The fixed-m
core does not use alpha to choose m; alpha is relevant only to the alpha rows.

Inspect the output
------------------
MC_fixed_m25/details/scenario_plan.csv  Every prespecified comparison.
MC_fixed_m25/details/replications.csv   Every completed result, including errors.
MC_fixed_m25/details/summary.csv        Rates at 1%,5%,10%; Wilson intervals;
                                      valid/failed/missing counts; bias/RMSE;
                                      gaps, unit-score fractions and bounds.
MC_fixed_m25/details/prior_diagnostics.csv
                                      The complete 12-cell preliminary summary.
MC_fixed_m25/implementation_details/    Source, versions, startup and first
                                      dataset/test object from each new cell.
MC_fixed_m25/checkpoints/              Resume files.

Bias/RMSE use the appropriate population partial-score targets and are available
for all clean controlled cases. They are intentionally NA in contaminated and
three-input diagnostics, where the script does not claim an analytic target.
Unit-score fractions count scores within 1e-10 of one; they do not establish a
positive limiting point mass. Failure bounds retain the full planned denominator.

The np procedure is unchanged: it compares direct scores with the convex,
freely disposable envelope scores. The statistic and bandwidth/bootstrap details
are given explicitly in appendix_monte_carlo.tex. Frontiers are re-estimated
for each NEW outer dataset, but not inside the package's pooled-score bootstrap.
The returned np objects do not store the selected bandwidth; no output field
is represented as an actual recorded bandwidth. Its selection RULE is fixed
and documented. This package does not claim a dependence-corrected bootstrap.

Transfer to Overleaf
-------------------
After the COMPLETE run, copy the CONTENTS of MC_fixed_m25/overleaf into a folder
named MC_outputs in Overleaf:

  table_main.tex       Eight fixed-m25 core cases, including RMSE.
  table_checks.tex     Sixteen tuning/contamination/three-input comparisons.
  rejection_plot.pdf   Two panels of core rejection frequencies and intervals.
  run_metadata.tex     Actual R, B, np version and completion metadata.
  diagnostic_note.tex  Short disclosure of previously observed size failures.

Replace the OLD Monte Carlo section of the newly supplied manuscript with
appendix_monte_carlo.tex. Keep only one label sec:append-B and one copy of each
table/figure label. The old section is enclosed in a REW{...} wrapper: replace
the CONTENTS of that wrapper, or remove both matching braces together. The new
file does not open a new appendix or add a REW wrapper. The manuscript already
loads graphicx, amsmath and amssymb. You may instead upload the file and use
\REW{\input{appendix_monte_carlo}} in place of the old section.

The generated tables identify incomplete or deliberately shortened runs. Do not
present those as the completed main study. No numerical main-run result is
included in this package: it will be generated on your machine. The only
pre-existing numerical evidence is clearly marked as preliminary diagnostics.

Interpretation and manuscript consistency
----------------------------------------
The main study evaluates a candidate. It is legitimate to focus new research
on that candidate, but its selection after diagnostics must be stated. Correct
null rejection in two earlier cells does not imply adequate power, robustness,
or general validity. Read null performance and alternative rejection rates
together. Keep every new row even if a result is unfavorable; do not select a
new m or bandwidth after inspecting these outcomes and call the same data
an independent validation.

The new m25 study does not validate the original alpha or m=floor(.95*n)
inferential claims. The supplied new manuscript still contains historical np
calls/tables in addition to its old MC appendix. The replacement appendix fixes
the documented call to B with an explicit random.seed, states the actual np
0.80.1 statistic, and removes the earlier unresolved-source placeholders.
Other empirical tables/text must consistently identify the implementation used.

If fixed m=25 becomes the empirical specification, its direct scores, projections
and convex scores must be recomputed at m=25. Previously saved m77/76 scores
and their updated np p-values are not substitutes. Moreover, the score comparison
concerns partial benchmarks and does not alone establish nonconvexity of the
full production technology. The three-input diagnostic cases do not supply
population-null validation of the empirical application.

The package does not predetermine the paper's conclusions. It preserves the
mathematical benchmark construction while providing a compact, transparent
assessment of its statistical comparison.
