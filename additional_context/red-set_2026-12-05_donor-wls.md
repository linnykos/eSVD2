# Red set — tests for porting `donor_wls@esvd_nofloor` into `R/` (2026-12-05)

Phase 3 of the unit-testing workflow on
`additional_context/test-plan_2026-12-04_donor-wls.md`. The tests of every
ID of the plan are written; nothing in `R/`, `DESCRIPTION` or `NAMESPACE`
was changed. This file is the deliverable of the phase: what was written,
what fails and why, and what the tests found, each finding with Kevin's
answer. **The phase is closed (review pass 2 below); no finding is open.**

R 4.5.1, testthat 3.3.2, `NOT_CRAN=true`, `devtools::test()` from the clone.

**Review pass 1, 2026-12-05.** Kevin's answers to the findings are in
`additional_context/2026-12-05_test-plan-donor-wls_decisions_round3.txt`
and are folded into § Findings below, each quoted verbatim as
`[[kevin: ...]]` beside a `✅ RESOLVED` line. F1, F2, F3 and F7 take the
recommendation. F8 asks for two guards and their tests; neither can
sit at the top of `eSVD()`, where the answer puts them, for reasons said
there, and that placement waited for a yes. F4, F5 and F6
asked for an explanation: those three bullets were rewritten in full, and
F4 and F6 waited for a yes or no. Nothing in `tests/` or `R/` was
changed in that pass.

**Review pass 2, 2026-12-05: the phase is closed.** Kevin answered F4
(yes), F5 (understood, nothing to change) and F6 (option (c)) in
conversation, and accepted the placement of F8's two guards when asked.
Each answer is quoted beside its bullet below. No finding is open. Every
edit of § Edits owed to the tests is made, and the suite was rerun on the
working tree and against the trial port (numbers below are of that rerun).
Two existing test files were edited, both on Kevin's answers:
`test_cohort_filter.R` (F2) and `helper-fixtures.R` (F3). Nothing in `R/`,
`DESCRIPTION` or `NAMESPACE` changed. Three things were added beyond the
table of owed edits and are Kevin's to strike: M9 also covers the two other
ways the spline stops on tied levels (F8), test R10 (§ Teeth), and the
trial port kept in `additional_context/` gained F8's two guards.

## What was written

| File (all new, all `_claude`) | Tests | Covers |
|---|---|---|
| `tests/testthat/helper-log-fold-change_claude.R` | (fixtures) | the cohort generator, the rule-file loader, F-WIDE (60 genes, 8 individuals) |
| `tests/testthat/test_log_fold_change_helpers_claude.R` | 50 | §2 to §7: L2 to L7, S1 to S7, P9, P10, G1 to G5, G7, W1 to W8, P7, M1 to M9, C1 to C4, P11 |
| `tests/testthat/test_compute_log_fold_change_claude.R` | 29 | §0, §7, §8, §10 on the worker: P1 to P3, P5 to P8, G6c, C2, C3, C5, C6, R1 to R3, R5 to R10, I1 to I7 |
| `tests/testthat/test_log_fold_change_wiring_claude.R` | 24 | §9 and the object: X1 to X12, L1, C2, C3a, G6a to G6f, I8, I9 |
| `tests/testthat/test_initialization_claude.R` | 1 | D1a |

104 tests: the 100 of pass 1, and M9, G6f (two tests) and R10 added in
pass 2. Every test of the port begins with `.skip_without_port()`, which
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

Rerun after the edits of pass 2. Whole suite: 31 files, 382 tests, 0
warnings. The 278 existing tests pass, T-COH-11b with its one covariate
included. Of the 104 new tests:

| Outcome | Count | Which |
|---|---|---|
| fail | 1 | **D1a** |
| pass as written | 1 | X4, second half (an object without the pair gives `NA` and no warning) |
| skip, port not written | 102 | everything else |

- **D1a fails for the intended reason.** `initialize_esvd()` with a
  negative count stops today, but inside `glmnet`, with "negative responses
  encountered; not permitted for Poisson family". The test asks for an
  error that gives the number of negative entries; 4 of its 8 expectations
  fail (the count, at 1 and 3 negative entries, dense and sparse). The
  other 4 only ask for the word "negative" and pass today on `glmnet`'s
  message: they are there for the reader, and the count is what gives the
  test its teeth.
- **No skip is a pass.** The 102 skips are the port's absence. From a clone
  with `limma` installed (this machine) no other skip is taken.

## The same tests against a trial port

So that 98 tests were not reported unrun, a trial port was written in a
**scratch copy** of the package (never in the working tree) and the suite
run against it. The trial port is kept for Phase 4 as
`additional_context/2026-12-05_donor-wls-trial-port/` (the new file and a
diff of the five files it touches). It is unreviewed and is evidence that
the tests can pass, not the implementation.

Rerun after the edits of pass 2, with F8's two guards added to the trial
port: whole suite against it, 382 tests, **382 pass**, 0 failed, 0
skipped, 1 warning.

- The warning is in the existing test T-ESVD-12 (`test_validation.R`),
  which calls `eSVD()` on the 20-gene fixture directly and not through
  `.esvd_run()`, so F3's muffling does not reach it: the port's "fewer
  than the 50 needed to centre". It is a warning and not a failure. For
  Phase 4: wrap that one call in `.muffle_uncentred_fold_change()`, or
  leave it.

In pass 1, before the edits, 375 of 378 passed:

| Failed under the trial port in pass 1 | Why | Settled by |
|---|---|---|
| **I4** (arm swap negates the pair to 1e-8) | the SE differs by up to 1e-5 relative, the shift by 3e-7 | F1 |
| **R2**, one cell of 16 (6 donors, 2 cases, with age) | SE differs from the rule file's by 1.4e-8 on 17 of 60 genes | F1 |
| **T-COH-11b** (existing test) | `eSVD()` now refuses its cohort up front | F2 |

and 31 warnings in 19 existing tests, every one the port's "fewer than the
50 needed to centre" (F3); 30 of them are now muffled.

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
  - `[[kevin: Let's go with your recommendation: "(a) keep 1e-8 (or
    tighter) on everything upstream of the trend, and compare the SE, the
    shift and the centred fold change at 1e-4 relative wherever the two
    sides reach the spline with inputs that differ in rounding (I1, I2,
    I4, R1, R2, R9, P3, G4a, G4e)"]]`
  - ✅ RESOLVED (F1): in those nine tests the SE, the shift and the
    centred fold change are compared at 1e-4 relative; the uncentred fold
    change, the arm coefficient, its variance factor, the residual
    variance and everything before them stay at 1e-8 or tighter. Cost: a
    fault that moves the SE by less than 1e-4 relative and leaves the
    residual variance alone is not caught by these nine; it can only sit
    in `.moderate_variance()`, which M1 to M8 test on fixed inputs at
    1e-8.
- **F2. [DECISION]** The existing test T-COH-11b asserts that `eSVD()` runs
  on 4 donors with `Sex` and `Age` ("does not error merely for being
  underpowered"). That design has 4 columns for 4 donors, so decision Q11
  (X12b) makes `eSVD()` refuse it before the fit. The two cannot both hold.
  Options: (a) T-COH-11b's cohort is given a fifth donor or loses a
  covariate, keeping its intent; (b) `eSVD()` fits such a cohort and
  returns `NA` for the pair with a warning, which is the alternative Q11
  rejected. Recommend (a). The test file is yours; I have not touched it.
  - `[[kevin: Let's go with your recommendation: "(a) T-COH-11b's cohort
    is given a fifth donor or loses a covariate, keeping its intent"]]`
  - ✅ RESOLVED (F2): T-COH-11b is edited. The answer leaves open which
    of the two; Claude's choice, yours to change: the cohort **loses a
    covariate** and keeps its 4 donors, because the test's own comment
    says "15 cells, 4 donors must stay possible". The design is then
    intercept, arm and one covariate, with 1 residual degree of freedom.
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
  - `[[kevin: Let's go with your recommendation: "(a) the existing
    helpers .esvd_run() and .helper_run() muffle this warning as they
    already muffle the locfdr fallback, and the new tests assert it where
    it matters (C3a does)"]]`
  - ✅ RESOLVED (F3): the two helpers muffle the "uncentred" warning by
    its message and no other warning. Cost: an existing test can no
    longer notice this warning; C3a, C3b and C3c are the tests that do.
- **F4. Plan error in X6's oracle, corrected in the test.**
  - `[[kevin, pass 2: Yes, this looks good.]]`
  - ✅ RESOLVED (F4): X6's reference is the worker on the object's own
    matrices with the new arms, not a refit. The test stands as written
    and X6's oracle sentence in the plan is corrected. Cost: no test says
    how far a post-hoc change of arms is from a refit.
  - `[[kevin: Can you make it clear what the new test does? What am I
    confirming?]]`
  - **What X6 is for.** A user fits the model once and later changes who
    is a case, by editing `case_control` in the object and calling
    `compute_test_statistic()` again. No refit happens. X6 asks whether
    `compute_log_fold_change()`, called after that, reports the fold
    change of the *new* arms and leaves nothing of the old run behind.
  - **What the test does, step by step.**
    1. It takes the small fitted object (6 donors: `indiv_1` to `indiv_3`
       controls, `indiv_4` to `indiv_6` cases) and runs the port on it.
    2. In a copy it moves `indiv_3` to the case arm by editing the cells'
       `case_control` entries, and plants two wrong values in `param`:
       `log2fc_design_dropped <- "stale"` and `log2fc_shift <- 99`.
    3. It reruns `compute_test_statistic()` and asserts that the recorded
       arms are now 4 cases and 2 controls.
    4. It runs the port again and asserts four things: the pair
       (`log2fc_vec`, `log2fc_se_vec`) equals the reference of the next
       bullet to 1e-10; the two planted values are gone, replaced by the
       reference's; and the new fold changes differ from those of step 1
       by more than 1e-3, so the test cannot pass on a port that ignored
       the change.
  - **The reference, and why it is not the plan's.** The plan wrote: the
    pair equals that of "an object built on the changed cohort from the
    start". Building such an object means running `eSVD()` again with
    `indiv_3` as a case. The case-control column is a covariate of the
    fit, so the refit gives other gene coefficients, hence another fitted
    library, hence another fold change. The two pairs differ for a reason
    that has nothing to do with the port, and a correct port fails the
    plan's test. The test instead calls the worker
    `.compute_log_fold_change()` directly on what is inside the edited
    object (its counts, its covariates, its fitted coefficients) with the
    new arms written out by hand, and asks the method to give the same
    numbers.
  - **What the test therefore proves, and what it does not.** It proves
    the wiring: the method reads the arms as they are recorded *now* and
    overwrites its `param` entries on a second call. It does not prove
    that the worker's numbers are right, because both sides call the
    worker; that is the business of R1, W1 and the tests of §2 to §7.
  - **What you are confirming.** That X6's reference is "the worker on
    the object's own matrices with the new arms" and not "a refit". The
    one thing given up: no test says how far a post-hoc change of arms is
    from a refit. I think none should, since the two are different
    analyses and the package documents the first. Yes keeps the test as
    written and corrects the sentence in the plan.
- **F5. The design's covariate columns must be centred and scaled. No
  decision needed.**
  - `[[kevin, pass 2: I now understand -- everything here looks good.]]`
  - ✅ RESOLVED (F5): the port's design holds centred, scaled covariate
    columns; G1 and G4e stand.
  - `[[kevin: To make sure I understand, can you explain what the new
    tests for this are doing?]]`
  - **The object in question.** The donor-level design `D` has one row
    per tested donor and the columns: constant, arm, then each kept
    covariate (say `Age`). Every gene's log donor means are regressed on
    `D`, and the reported fold change is the coefficient of the arm
    column.
  - **What went wrong.** The rule file, and the first trial port, put
    the covariate into `D` as it comes, and solve the regression through
    $(D^\top D)^{-1}$. When a covariate's values are huge next to their
    spread (ages recorded as 1,000,060, 1,000,071, ...), the `Age` column
    is almost a multiple of the constant column, $D^\top D$ cannot be
    inverted in floating point, and R stops with "system is
    computationally singular". The regression itself is perfectly well
    posed; only the arithmetic fails.
  - **The fix in the trial port.** Each kept covariate column is stored
    as (value minus its mean over the tested donors), divided by the
    column's norm. The new column is a combination of the old one and the
    constant column, so the columns of `D` span the same space: fitted
    values, residuals, the arm coefficient and its standard error are
    unchanged. Only the coefficients of the constant and of the covariate
    itself change, and neither is reported. `D` is not stored in the
    object (only the names of the kept and dropped covariates are), so
    nothing a user sees differs.
  - **Test G4e, which found it.** A cohort of 16 donors and 60 genes
    with `Age` is run through the worker; that is the reference. Then
    twice more: once with `Age` multiplied by 1e6, once with 1e6 added to
    `Age`. In both, the fitted gene coefficients are adjusted by hand so
    that the fitted library is the same as before (the `Age` coefficient
    divided by 1e6; the intercept lowered by 1e6 times the `Age`
    coefficient). Only the unit or the origin of `Age` has changed, so
    the test asserts that the same covariates are kept and dropped and
    that the pair equals the reference (at 1e-6 today, 1e-4 after F1).
    It is the plan's G4e, unchanged; it is "new" only as every test of
    the port is.
  - **Test G1, which the fix touched.** G1 builds a 6-donor design from
    `Age`, `Sex`, a copy of a donor-level covariate with noise of 1e-12
    inside donors, a covariate varying 1% inside donors and a cell-level
    covariate, and asserts that the first three are kept, that `D` is
    6 x 5, that column 1 is all ones and column 2 the arm. For each kept
    covariate it asserts that the column is the donor's value *up to a
    shift and a rescaling* (the column regressed on a constant and the
    donor's value leaves residuals below 1e-8) and is not constant. Had
    it asserted "the column equals the donor's value", the centred port
    would fail it; this clause is the only place where a test was written
    around the fix.
  - **What is asked of you.** Nothing, unless you want `D` to hold the
    raw values. That would need another way to solve the regression (a QR
    decomposition), since G4e fails with raw columns and the normal
    equations.
- **F6. M3 holds on average, not gene by gene.**
  - `[[kevin, pass 2: Let's go with your reommendation: "Recommend (c): it
    costs one line and catches a fault that wrecks a few genes while
    leaving the average alone."]]`
  - ✅ RESOLVED (F6): option (c). M3 keeps its three assertions and gains
    a fourth: every gene's moderated variance is within 15% of
    `limma`'s. `[verified]` a trial port that multiplies the moderated
    variance of 5 of the 2,000 genes by 1.3 passes the first three and
    fails the fourth.
  - `[[kevin: I didn't understand this. Can you explain what the new test
    is doing in a self-contained manner?]]`
  - **The step under test.** After the weighted regression every gene
    $g$ has a residual variance $s_g^2$ on `df` degrees of freedom. With
    few donors $s_g^2$ is noisy, so `.moderate_variance()` pulls it
    toward a prior value $s_{0,g}^2$:
    $\tilde s_g^2 = (d_0\, s_{0,g}^2 + \mathrm{df}\, s_g^2) / (d_0 + \mathrm{df})$.
    The prior value is read off a smooth curve (a spline) of
    $\log s_g^2$ against the gene's expression level, and the prior
    degrees of freedom $d_0$ say how hard to pull; both are estimated
    from all genes. The SE that is reported uses $\tilde s_g^2$.
  - **The outside reference.** `limma::squeezeVar(var, df)` does the same
    thing with one difference: called this way it uses a single prior
    value $s_0^2$ for every gene, no curve. So the two must agree in
    exactly one situation: when the variances do not depend on the
    expression level, where the right curve is a flat line. With a trend
    they differ by design and M3 does not compare them (your answer under
    M3 in the plan).
  - **What the test does.** It draws 2,000 variances from `limma`'s own
    model with known constants (`df` = 8, true $d_0$ = 6, true
    $s_0^2$ = 0.5) and gives each gene an expression level drawn at
    random, unrelated to its variance. It hands the variances and the
    levels to `.moderate_variance()`, and the variances alone to
    `limma::squeezeVar()`. It asserts three things:
    1. the two estimates of $d_0$ agree to 5% (the trial port gives 5.45,
       `limma` 5.40);
    2. the moderated variances agree to 5% averaged over the genes;
    3. more than 95% of the genes agree to 5% one by one.
  - **Why not every gene.** The plan described the flat case as "the
    spline forced to a constant". The function has no argument that
    forces anything: it fits its spline to the data it is given, as it
    will in use. On data with no trend the fitted curve is nearly flat
    but not exactly, and it wanders most at the lowest and highest
    expression levels, where few genes pin it down. A gene sitting there
    gets a prior value a few percent off `limma`'s, and the largest
    single disagreement is 10.5%. That is the estimator's ordinary noise
    in the curve, not a fault.
  - **What you are confirming.** Your answer under M3 was "agreement to
    5%" without saying over which genes. Options: (a) as written, 5% on
    average and for at least 95% of genes; (b) every gene, with the
    tolerance widened to about 15% so the ends of the curve pass, which
    is a weaker test of the bulk; (c) both, (a) plus a bound of 15% on
    every gene. Recommend (c): it costs one line and catches a fault that
    wrecks a few genes while leaving the average alone. The mutation
    sweep's two sign errors in the moderation are caught by (a) already.
- **F7. [DECISION]** W6 stops only when both variance constants are
  *exactly* zero. Log donor means that are constant up to rounding give
  residuals of 1e-16 and a `tau^2` of 1e-32, which is not zero: the weights
  are 1e32 and the function returns numbers. Options: (a) leave it, since
  no real cohort has this; (b) stop when `tau^2 + phi * median(1 / mu)` is
  below a relative tolerance of the variance of the log donor means.
  Recommend (a) with a sentence in the roxygen. The test covers the exact
  case only.
  - `[[kevin: Let's go with your recommendation: "(a) leave it, since no
    real cohort has this"]]`
  - ✅ RESOLVED (F7): W6 stays as written and the roxygen of the port
    says the stop is for exactly zero constants.
- **F8.** Two guards the plan did not list are in the trial port and have
  tests only where noted: a tested donor with no cell in `individual_vec`
  is an error (no test; say if you want one), and fewer than four distinct
  gene levels still stops inside `smooth.spline()` at 10 or more genes (not
  guarded, not tested; unreachable with real counts).
  - `[[kevin: Please add a guard to explicitly error in these secnarios:
    "a tested donor with no cell in individual_vec is an error", and
    "fewer than four distinct gene levels". Then, make sure there are
    tests that catch this. This can be done at the top-level of the eSVD
    function since I don't want to run eSVD in these scenarios.]]`
  - ✅ RESOLVED (F8), in part: both become explicit errors of the port
    with a message of their own, and each gets a test (below). **Neither
    can be raised at the top of `eSVD()`, for two different reasons,
    read from the source; this needs your yes.**
    - *A tested donor with no cell cannot occur inside `eSVD()`.* There
      the arms are computed from the cells themselves
      (`unique(individual_vec[...])`, `R/eSVD.R:242`), so every tested
      donor has a cell by construction, and the existing cohort check
      already refuses one with fewer than 3. The case arises only when
      `compute_log_fold_change()` is called on a finished object whose
      recorded arms name a donor that is no longer among its cells (cells
      removed after the test step). The guard therefore goes in the
      method, before any computation, beside the check of the recorded
      arms (G6); no fit is run or lost either way. Proposed test
      **G6f**: remove every cell of one recorded donor from a fitted
      object; the method stops with a message naming the donor. A second
      expectation calls the worker with a donor absent from
      `individual_vec`.
    - *The gene levels do not exist before the fit.* A gene's level is
      the mean over donors of its fitted log donor expression, which
      divides by the fitted library, and the library comes out of the
      fit. `eSVD()` cannot count distinct levels in its first second.
      The guard therefore goes in `.moderate_variance()`, ahead of
      `smooth.spline()`, with a message giving the number of distinct
      levels found; a cohort that trips it has been fitted. Since the
      case needs 10 or more genes of which all but three share one level
      to the last bit, which real counts do not produce, I recommend
      accepting that. Proposed test **M9**: `.moderate_variance()` on 12
      genes with 3 distinct levels stops with the message; on 4 distinct
      levels it returns.
    - If you do want an up-front refusal for the second, the only
      candidate is a proxy on the counts (fewer than four distinct count
      columns among the non-zero genes), which is neither necessary nor
      sufficient for the real condition. Recommend against.
  - `[[kevin, pass 2, asked whether he accepts this placement with tests
    G6f and M9: "Accept placement (Recommended)"]]`
  - ✅ RESOLVED (F8): the donor guard sits in the method beside the
    check of the recorded arms and in the worker; the gene-level guard
    sits in `.moderate_variance()` ahead of the spline; no proxy on the
    counts. G6f and M9 are written.
  - **What M9 covers beyond the proposal, yours to strike.** `[verified]`
    `stats::smooth.spline()` stops on tied levels in three ways, not
    one, and each gave a message naming nothing of ours:
    1. fewer than four distinct levels ("need at least four unique 'x'
       values");
    2. four levels distinct to the last bit of which two are closer than
       1e-6 of the levels' interquartile range, which the spline counts
       as one (same message). A guard written with `unique()` passes
       this cohort on to the spline's own error;
    3. four or more distinct levels with an interquartile range of zero,
       as when 13 of 16 genes share one level ("'tol' must be strictly
       positive and finite").
    M9 asserts the port's own error (the word "distinct"; the count 3 in
    case 1) in all three, in a fourth case where one of four levels is
    carried only by genes of zero variance (kept by M6, not in the
    trend), and that four levels proper return. All three were stops
    before; only the message changes, so I took this as inside your
    answer. None is reachable with real counts.
- **F9. For Phase 4, not decisions.** `limma` must go in `Suggests:` (A11)
  before `R CMD check` sees `limma::` in two tests. R1, R2 and W1 read the
  rule file through `test_path("..", "..", ...)` and skip under
  `R CMD check` (Q9); under `devtools::test()` they need `eSVD2::multtest`
  to resolve, which `load_all()` provides. `recompute_pvalue()` has no
  argument that changes the two library booleans (X5 asserts it), so the
  cost noted under X5 does not arise.

## Edits made to the tests (pass 2)

All made on 2026-12-05, after F4, F6 and the placement of F8 were
answered.

| From | Edit | File |
|---|---|---|
| F1 | SE, shift and centred fold change at 1e-4 relative in I1, I2, I4, R1, R2, R9, P3, G4a, G4e. Where both sides are the worker (seven of the nine) the uncentred fold change is now also compared, at 1e-8 (1e-6 in G4e, as before), through the new helper `.expect_same_lfc_result()`; R1 and R2 compare with the rule file, which returns only the centred fold change and the SE, so both are at 1e-4 there and the regression stage is held to the rule file by W1 | the helper and the two test files |
| F2 | T-COH-11b's cohort keeps `Sex` and loses `Age` (`numerical_vars = NULL`), with a comment saying why | `test_cohort_filter.R` (existing) |
| F3 | new `.muffle_uncentred_fold_change()`; `.esvd_run()` and `.helper_run()` call it around the `locfdr` muffler | `helper-fixtures.R` (existing) |
| F4 | none to the test; X6's oracle sentence corrected in the plan | the plan |
| F6 | one expectation added to M3: every gene within 15% | `test_log_fold_change_helpers_claude.R` |
| F7 | none to the tests; a roxygen sentence in Phase 4 | |
| F8 | M9 (one test, six expectations on the error, two on the return); G6f (two tests: the method on an object whose cells of `indiv_1` were removed, with and without the unused factor level; the worker handed a donor `d99` that has no cell) | the helpers and wiring files |
| pass 2 | R10, see § Teeth | `test_compute_log_fold_change_claude.R` |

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

**Pass 2.** After the edits, ten more faults, one at a time, against the
three fold-change test files:

| Fault put into the trial port | Caught by |
|---|---|
| both donor guards removed | G6f (both tests) |
| gene-level guard removed | M9 |
| gene-level guard counting with `unique()` only | M9 |
| gene-level guard counting the zero-variance genes | M9 |
| moderated variance of 5 genes multiplied by 1.3 | M3 (the new bound), M5, R9, R1, R2 |
| SE multiplied by 1.001 | R10, R1, R2 |
| SE built from the unmoderated variance | R10, I6, L1, R1, R2 |
| weight matrix filled by row | R3, R9, I4 (both), W1, R1, R2 |
| donor-level decided by exact comparison | P3, G1/G2, G4a and 11 others |
| donors sorted after the arms were assigned | I2, I3, I4, C2, C5, C6, R5, I8, G4a and 3 others |

The last three are faults of pass 1, rerun to check that F1's wider
tolerance did not cost the nine tests their teeth: it did not, since the
uncentred fold change is still held to 1e-8.

**R10, added in pass 2.** "SE multiplied by 1.001" was at first caught
only by R1 and R2, which read the rule file and skip under
`R CMD check`: nothing else looked at how the worker assembles the SE
from its helpers. R10 asserts that the worker's SE is
sqrt(arm variance factor x moderated variance) / log(2) and its uncentred
fold change the arm coefficient / log(2), computed from `.donor_wls()`
and `.moderate_variance()` on the same cohort, at 1e-10. It decides
nothing: the formula is the plan's.

## What is not verified

- `R CMD check --as-cran` was not run: nothing in the package changed, and
  the new tests skip until the port exists. It is due in Phase 4, with
  `limma` in `Suggests:`.
- The trial port was written by the author of the tests. It shows the tests
  are satisfiable and have teeth; it is not a second opinion on them.
- No test body was reviewed by anyone else, and `/code-review` was not run
  on the test files.
- The second sweep ran ten faults, not the 35 of pass 1 again.
- G6f cannot tell the method's guard from the worker's: with either one
  in place the method stops with the donor's name. Only removing both
  fails it.
