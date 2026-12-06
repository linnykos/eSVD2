# Red set — tests for porting `donor_wls@esvd_nofloor` into `R/` (2026-12-05)

Phase 3 of the unit-testing workflow on
`additional_context/test-plan_2026-12-04_donor-wls.md`. The tests of every
ID of the plan are written; nothing in `R/`, `DESCRIPTION`, `NAMESPACE` or
any existing test file was changed. This file is the deliverable of the
phase: what was written, what fails and why, and what the tests found that
needs an answer before Phase 4.

R 4.5.1, testthat 3.3.2, `NOT_CRAN=true`, `devtools::test()` from the clone.

## What was written

| File (all new, all `_claude`) | Tests | Covers |
|---|---|---|
| `tests/testthat/helper-log-fold-change_claude.R` | (fixtures) | the cohort generator, the rule-file loader, F-WIDE (60 genes, 8 individuals) |
| `tests/testthat/test_log_fold_change_helpers_claude.R` | 49 | §2 to §7: L2 to L7, S1 to S7, P9, P10, G1 to G5, G7, W1 to W8, P7, M1 to M8, C1 to C4, P11 |
| `tests/testthat/test_compute_log_fold_change_claude.R` | 28 | §0, §7, §8, §10 on the worker: P1 to P3, P5 to P8, G6c, C2, C3, C5, C6, R1 to R3, R5 to R9, I1 to I7 |
| `tests/testthat/test_log_fold_change_wiring_claude.R` | 22 | §9 and the object: X1 to X12, L1, C2, C3a, G6a to G6e, I8, I9 |
| `tests/testthat/test_initialization_claude.R` | 1 | D1a |

100 tests. Every test of the port begins with `.skip_without_port()`, which
skips until both `compute_log_fold_change()` and `.compute_log_fold_change()`
exist, so the function is built to them.

Not tests, and so not written: the decisions A1 to A11, L1, R4 and D2 to D5
(documentation and interface; L1 is exercised by L2 and R2, R4 by R5), and
P0, P12 and P13 (covered by X6, W5 and W6, G4). The regime rows of Phase 5
are not part of this phase.

## The interface the tests fix

The plan named the helpers; the tests had to call them, so they fix the
signatures below. **This is the one thing in this phase that was decided in
code, and it is yours to change**: say so and the tests are edited before
anything is built.

| Function | Arguments | Returns |
|---|---|---|
| `compute_log_fold_change()` (exported, one method for `eSVD`) | `input_obj`, `seurat_obj = NULL`, `verbose = 0` | the object with `log2fc_vec`, `log2fc_se_vec` and the four `param` entries |
| `.compute_log_fold_change()` (the worker) | `dat`, `covariates`, `z_mat`, `individual_vec`, `case_individuals`, `control_individuals`, `case_control_variable`, then `bool_covariates_as_library = TRUE`, `bool_library_includes_interept = TRUE`, `block_size`, `library_size_variable = "Log_UMI"`, `min_cells_per_individual = 3`, `verbose = 0` | a list: `design_dropped`, `design_kept`, `log2fc_se_vec`, `log2fc_uncentered_vec`, `log2fc_vec`, `null_method`, `offset_vec`, `prior_df`, `residual_df`, `shift`, `variance_coef` |
| `.compute_unfloored_library()` | `covariates`, `z_mat`, `individual_vec`, `donor_vec`, `case_control_variable`, the two booleans, `block_size`, `library_size_variable` | donors x genes matrix, rows in the order of `donor_vec` |
| `.summarize_donors()` | `dat`, then the arguments of the library helper | `count_sum`, `library_sum`, `log_mat` |
| `.donor_design()` | `covariates`, `individual_vec`, `donor_vec`, `arm_vec`, `case_control_variable`, `bool_warn = TRUE` | `design_dropped`, `design_kept`, `design_mat` (constant, arm, kept covariates) |
| `.donor_wls()` | `log_mat`, `library_sum`, `design_mat` | `arm_coef_vec` (nats), `arm_var_vec`, `fit_mat`, `offset_vec`, `residual_df`, `residual_var_vec`, `variance_coef` (`tau2`, `phi`), `variance_coef_raw`, `weight_mat` |
| `.trigamma_inverse()` | `x_val` | one number |
| `.moderate_variance()` | `var_vec`, `df`, `covariate_vec` | `prior_df` (`Inf` on the trend-only branch), `var_vec` |
| `.center_log_fold_change()` | `lfc_vec`, `se_vec` (log2) | `log2fc_vec`, `null_method`, `shift` |

The worker orders donors as cases, then controls. The tests match error
and warning messages by loose patterns only (a donor's or gene's name, a
count, "degrees of freedom", "uncentred", "not adjusted", "negative",
`compute_test_statistic`, `seurat_obj`).

## The red set, on the working tree

Whole suite: 31 files, 378 tests, 0 warnings. 278 existing tests pass as
before (1672 expectations, the baseline of the plan). Of the 100 new tests:

| Outcome | Count | Which |
|---|---|---|
| fail | 1 | **D1a** |
| pass as written | 1 | X4, second half (an object without the pair gives `NA` and no warning) |
| skip, port not written | 98 | everything else |

- **D1a fails for the intended reason.** `initialize_esvd()` with a
  negative count stops today, but inside `glmnet`, with "negative responses
  encountered; not permitted for Poisson family". The test asks for an
  error that gives the number of negative entries; 4 of its 8 expectations
  fail (the count, at 1 and 3 negative entries, dense and sparse). The
  other 4 only ask for the word "negative" and pass today on `glmnet`'s
  message: they are there for the reader, and the count is what gives the
  test its teeth.
- **No skip is a pass.** The 98 skips are the port's absence. From a clone
  with `limma` installed (this machine) no other skip is taken.

## The same tests against a trial port

So that 98 tests were not reported unrun, a trial port was written in a
**scratch copy** of the package (never in the working tree) and the suite
run against it. The trial port is kept for Phase 4 as
`additional_context/2026-12-05_donor-wls-trial-port/` (the new file and a
diff of the five files it touches). It is unreviewed and is evidence that
the tests can pass, not the implementation.

Whole suite against it: 378 tests, **375 pass**, 0 skipped.

| Fails under the trial port | Why | Goes to |
|---|---|---|
| **I4** (arm swap negates the pair to 1e-8) | the SE differs by up to 1e-5 relative, the shift by 3e-7 | F1 |
| **R2**, one cell of 16 (6 donors, 2 cases, with age) | SE differs from the rule file's by 1.4e-8 on 17 of 60 genes | F1 |
| **T-COH-11b** (existing test) | `eSVD()` now refuses its cohort up front | F2 |

and 31 warnings in 19 existing tests, every one the port's "fewer than the
50 needed to centre" (F3).

## Findings that need an answer before Phase 4

- **F1. [DECISION]** The standard error is reproducible only to about 1e-5
  relative, so the plan's 1e-8 cannot hold for anything downstream of the
  variance trend. `[verified]` `stats::smooth.spline()` chooses its
  smoothing parameter by minimizing the GCV criterion numerically; on a
  200-gene cohort, adding noise of 1e-15 relative to the variances moves the
  fitted trend by 2e-5 to 6e-5, and tightening `control.spar` (`tol` down to
  1e-12) does not change that. `multtest()` is not the source: the null mean
  of `-z` is minus that of `z` to 4e-16. So I4's failure is not an asymmetry
  of the estimator; the arm coefficient, its variance factor and the
  residual variance are symmetric to 1e-14 (a second I4 test asserts that at
  1e-10 and passes). The plan measured 2e-11 on the probe's fixture, which
  happened not to sit on a flat criterion; I1, I2, R9, R1, P3 and G4a pass
  at 1e-8 today for the same reason and could fail on another fixture.
  Options: (a) keep 1e-8 (or tighter) on everything upstream of the trend,
  and compare the SE, the shift and the centred fold change at 1e-4 relative
  wherever the two sides reach the spline with inputs that differ in
  rounding (I1, I2, I4, R1, R2, R9, P3, G4a, G4e); (b) replace the GCV
  choice by a fixed smoothness, which makes the SE reproducible and is a
  change to the rule that was studied; (c) leave I4 and R2 red. Recommend
  (a). You wrote under I4 that a fixture showing more than 1e-6 "becomes a
  finding, not a relaxed test": this is that finding, and the tests are
  left at 1e-8 until you answer.
- **F2. [DECISION]** The existing test T-COH-11b asserts that `eSVD()` runs
  on 4 donors with `Sex` and `Age` ("does not error merely for being
  underpowered"). That design has 4 columns for 4 donors, so decision Q11
  (X12b) makes `eSVD()` refuse it before the fit. The two cannot both hold.
  Options: (a) T-COH-11b's cohort is given a fifth donor or loses a
  covariate, keeping its intent; (b) `eSVD()` fits such a cohort and
  returns `NA` for the pair with a warning, which is the alternative Q11
  rejected. Recommend (a). The test file is yours; I have not touched it.
- **F3. [DECISION]** Every `eSVD()` run on fewer than 50 genes now warns
  that the fold changes are uncentred (decision C3). The suite's stock
  fixture has 20 genes, so 31 warnings appear in 19 existing tests
  (`test_gene_status.R` 16, `test_nuisance_cap.R` 7, `test_recompute_pvalue.R`
  4, `test_plot_diagnostics.R` 3, `test_validation.R` 1; none fails).
  Options: (a) the existing helpers `.esvd_run()` and `.helper_run()`
  muffle this warning as they already muffle the `locfdr` fallback, and the
  new tests assert it where it matters (C3a does); (b) the stock fixture
  grows to 50 genes. Recommend (a). Either is an edit to
  `helper-fixtures.R`, an existing file.
- **F4. Plan error in X6's oracle, corrected in the test.** The plan's
  oracle for a rerun on a changed cohort is "an object built on the changed
  cohort from the start". Such an object is refitted, so its coefficients
  and library differ and the pairs cannot be equal. The test compares with
  the worker called on the object's own matrices with the new arms, and
  asserts that the four `param` entries are overwritten. Confirm.
- **F5. The design's covariate columns must be centred and scaled.** G4e
  (adding 1e6 to a covariate changes nothing) stopped the first trial port
  with "system is computationally singular": the rule file solves the
  normal equations on raw columns. The trial port stores each kept
  covariate centred and scaled to unit norm, which changes neither the span
  nor the fit, and G1 asserts the columns up to an affine map for that
  reason. No decision needed unless you want the raw values in `D`.
- **F6. M3 holds on average, not gene by gene.** Against
  `limma::squeezeVar()` on a flat trend the prior degrees of freedom agree
  (5.45 against 5.40) and the moderated variances agree to 5% on average
  and for 95% of genes; the largest single difference is 10.5%, at the ends
  of the spline. The test asserts the first two. Confirm that this is the
  reading of "agreement to 5%" you want.
- **F7. [DECISION]** W6 stops only when both variance constants are
  *exactly* zero. Log donor means that are constant up to rounding give
  residuals of 1e-16 and a `tau^2` of 1e-32, which is not zero: the weights
  are 1e32 and the function returns numbers. Options: (a) leave it, since
  no real cohort has this; (b) stop when `tau^2 + phi * median(1 / mu)` is
  below a relative tolerance of the variance of the log donor means.
  Recommend (a) with a sentence in the roxygen. The test covers the exact
  case only.
- **F8.** Two guards the plan did not list are in the trial port and have
  tests only where noted: a tested donor with no cell in `individual_vec`
  is an error (no test; say if you want one), and fewer than four distinct
  gene levels still stops inside `smooth.spline()` at 10 or more genes (not
  guarded, not tested; unreachable with real counts).
- **F9. For Phase 4, not decisions.** `limma` must go in `Suggests:` (A11)
  before `R CMD check` sees `limma::` in two tests. R1, R2 and W1 read the
  rule file through `test_path("..", "..", ...)` and skip under
  `R CMD check` (Q9); under `devtools::test()` they need `eSVD2::multtest`
  to resolve, which `load_all()` provides. `recompute_pvalue()` has no
  argument that changes the two library booleans (X5 asserts it), so the
  cost noted under X5 does not arise.

## Teeth

A test that passes against a wrong port is vacuous, so the trial port was
broken on purpose, one fault at a time, and the four new files rerun. 35
faults; every one is caught. I4 and R2 fail in every run (F1) and are left
out of the last column.

| Fault put into the trial port | Caught by |
|---|---|
| library floored at 0.1 | L3, L4, S1, P10, I5, W1 |
| `z_mat` matched to `covariates` by position | L6 |
| arm column found with `grep()` | L7 |
| residual variance divided by `n`, not `n - q` | W2, W3/W7, W5, W8, W1, R1 |
| squared residuals not rescaled by `n / (n - q)` | W1b, W1 |
| median offset skipped | W4a, W1b, W2, W3, W5, G5, W1, R1 |
| weight matrix filled by row | R3, R9, W1, R1 |
| whole count in place of the half count | S3, S1, W2, W1, R1 |
| all-zero genes analysed | P1, P2, P6, C3c, R8 |
| donor-level decided by exact comparison | P3, G1/G2, and 10 others |
| dependence tolerance 1e-7 | G4 (the tolerance test) |
| median SE over every gene | C4a |
| mean of `z` as the null mean | C6, C1, C3b, R1 |
| `multtest()` wrapped in `suppressWarnings()` | P11 |
| centring from 40 genes | C3a, C3b, C3c |
| no minimum gene count | P6, X12 |
| control over case | C2, C5, C6, R5, I8 (both), R1 |
| natural log reported | C2, C5, C6, R5, I8, R1 |
| report joined by position | X4 |
| pair not padded by `eSVD_helper()` | X3 |
| pair not stripped by `recompute_pvalue()` | X5 |
| `eSVD()` without the up-front gene count | X12 |
| `eSVD()` without the up-front residual df | X12 |
| no check of the recorded arms | G6 |
| `verbose` never read | X9 |
| sign error in the prior variance | M3, M5, M6, R1 |
| sign error on the trend-only branch | M2c, M4 |
| `.trigamma_inverse()` without its domain check | M2b |
| no cohort check | P8 |
| method ignores the recorded library settings | L1 (object test) |
| `param` entries not overwritten on a second call | X6 |
| `seurat_obj` used although the counts are present | X2 |
| zero variance turned into `NA` | M6 |
| last block of cells dropped from the library | L3 |
| one cell dropped from the donor sums | L2, L3, L4, L7, S1, S3, I1, W1, R1 |

Two things the sweep changed. The fault "method ignores the recorded
library settings" was caught by nothing at first, because every fitted
fixture used the default settings; the object-level test L1 was added for
it. And G4a as planned (a copy of the arm with noise of 1e-9) cannot tell a
tolerance of 1e-2 from `qr()`'s 1e-7, so a test at noise 1e-3 and 0.1 was
added beside it.

Under `R CMD check` R1, R2 and W1 are skips (Q9). Of the faults above,
every one is still caught by a test that does not read the rule file.

## What is not verified

- `R CMD check --as-cran` was not run: nothing in the package changed, and
  the new tests skip until the port exists. It is due in Phase 4, with
  `limma` in `Suggests:`.
- The trial port was written by the author of the tests. It shows the tests
  are satisfiable and have teeth; it is not a second opinion on them.
- No test body was reviewed by anyone else, and `/code-review` was not run
  on the test files.
