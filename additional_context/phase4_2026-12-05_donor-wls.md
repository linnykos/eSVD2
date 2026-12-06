# Phase 4 — the port of `donor_wls@esvd_nofloor` in `R/` (2026-12-05)

Phase 4 of the unit-testing workflow on
`additional_context/test-plan_2026-12-04_donor-wls.md`, built to the tests
of `additional_context/red-set_2026-12-05_donor-wls.md`. No approved test
was edited. Nothing is committed.

R 4.5.1, testthat 3.3.2, `NOT_CRAN=true`, `devtools::test()` from the clone.

## What was written

| File | Change |
|---|---|
| `R/compute_log_fold_change_claude.R` (new) | the exported generic and its `eSVD` method, the worker and its helpers, each with a roxygen contract block. The arithmetic is the trial port's, read against the plan's formulas step by step; the suffix is the repo's convention for a file not yet reviewed |
| `R/eSVD.R` | the two up-front refusals (Q11); the call at the end of both routes (A3); roxygen |
| `R/eSVD_helper.R` | the pair is padded for reinserted genes (X3) |
| `R/recompute_pvalue.R` | the pair is subset with the other per-gene vectors (X5) |
| `R/report_results.R` | `logFC`, `logFC_se` filled by name (X4); roxygen (D5) |
| `R/initialization.R` | negative counts stop with their number (D1) |
| `DESCRIPTION`, `NAMESPACE`, `man/` | version 1.3.0 (A10), `limma` in `Suggests:` (A11), `devtools::document()` |
| `NEWS.md` | the 1.3.0 section, with the mechanism and what can break |
| `vignettes/eSVD2.Rmd` | a new Step 7 for the fold change, in D5's wording; reporting is Step 8 |
| `tests/testthat/test_log_fold_change_review_claude.R` (new) | V1 and V2 below |

`devtools::document()` under roxygen2 8.1.1 again replaced
`RoxygenNote: 7.3.3` by `Config/roxygen2/version: 8.1.1` in `DESCRIPTION`;
the line was put back, as on 2026-12-04.

## Results

- **Suite**: 32 files, 384 tests, 2787 expectations, 0 failed, 0 skipped,
  1 warning (T-ESVD-12, "uncentred", as the red set foretold). The 382
  tests of the red set pass as written; the other 2 are V1 and V2.
- **`R CMD check --as-cran`** on `eSVD2_1.3.0.tar.gz`, built after the
  last edit: `Status: 3 NOTEs` (new submission; the top-level folder
  `figure`; HTML Tidy too old). The same three as the 1.2.0 baseline. The
  vignette's new step knits with no warning.
- **Revert checks**, each fix removed alone in a scratch copy and the
  `_claude` files rerun. Every one is caught:

| Fix removed | Caught by |
|---|---|
| `eSVD()`'s up-front gene count | X12 |
| `eSVD()`'s up-front residual df | X12 |
| `eSVD()`'s call of the port | X1, X2, X3, X4, X7, X10, X11, C2, L1, I8 |
| padding in `eSVD_helper()` | X3 |
| subsetting in `recompute_pvalue()` | X5 |
| `report_results()` joining by name | X4 |
| negative-count stop | D1a |
| both donor guards (F8) | G6f (both tests) |
| gene-level guard (F8) | M9, V2 |
| centred, scaled design columns (F5) | G4e |
| `n / (n - q)` on the squared residuals | W1, W1b |
| SE times 1.001 | R10, R1, R2 |
| library floored at 0.1 | L3, L4, S1, S7, P10, I5, W1, R2 |
| donor offsets skipped | W4a, W1b, W2, W3, W5, W7, W8, G5, W1, R1, R2 |
| check of the recorded arms | G6 |
| cohort check | P8 |
| all-zero genes analysed | P1, P2, P6, C3a, C3c, R8 |
| `z_mat` matched by position | L6 |
| method ignoring the recorded library settings | L1 |
| `param` entries not overwritten | X6, G6e |
| a wrong unweighted projection | I4 to I7, W1, W1b, W4b, R1, R2 |
| sign on the trend-only branch | M2c, M4, R2 |
| centring from 40 genes | C3a, C3b, C3c |
| V1's check | V1 |
| V2's guard | V2 |

## The code review, and what was done with it

`/code-review` (medium) on the diff gave nine findings.

**Fixed, each with a test that fails without it** (Claude's additions, not
approved by ID; yours to strike):

- **V1.** `eSVD()` on a covariate with an `NA` stopped with "missing value
  where TRUE/FALSE needed": the up-front design of Q11 ran before
  `initialize_esvd()`'s own check of the covariates. `eSVD()` now makes
  that check first, with the same message 1.2.0 gave. `[verified]`
- **V2.** `.moderate_variance()` with no gene of positive variance stopped
  the same way inside M9's guard (the interquartile range of an empty
  vector is `NA`). The guard now gives its own message. `[verified]`
- The warning of M6 said "not finite" for a negative variance and for a
  gene level that is not finite; it now names all three. No test (wording
  only; M6 still matches).

**Already decided, nothing done:** `report_results()` shows the old pair
of an object saved by 1.2.0 (Q1: accepted; `NEWS.md` says so). The ASD
article still calls the columns placeholders (D4, see below).

**Decisions for Kevin. Nothing below is in the code.**

- **V3. [DECISION]** A fold-change failure at the end of `eSVD()` loses
  the fit. The port is the last step and has stops the up-front checks
  cannot make before the fit: a summed library that is zero or not finite
  (P10), no positive part in the variance model (W6), too few distinct
  gene levels (F8), a singular weighted Gram matrix. After an hour-long
  fit any of them ends `eSVD()` with an error and no object, where 1.2.0
  returned p-values. Options: (a) as now; each stop was your decision for
  the function, and `intermediate_save` keeps the fit when it is given;
  (b) `eSVD()` alone catches an error of this last step, warns with the
  message and returns the object with an `NA` pair, while
  `compute_log_fold_change()` called directly still stops. Recommend (b).
  It needs a test that the object and its p-values survive.
  [[Kevin: Let's use your recommendation: "(b) eSVD() alone catches an error of this last step, warns with the message and returns the object with an NA pair"]]
  Resolved: ✅ (round 4) built; test V3 in `test_log_fold_change_round4_claude.R`.
  What it costs: `param` has no `log2fc_*` entry on that path, and under
  `options(warn = 2)` the warning is itself an error (E3 of the Phase 5
  plan).
- **V4. [DECISION]** `initialize_esvd()` allows
  `case_control_variable = NULL` with `metadata_case_control` given, and
  the p-value steps run on such an object. The port then stops with
  "length of 'dimnames' [2] not equal to array extent" (read from source
  by the reviewer; not reproduced here). Options: (a) the method stops
  first with a message that the fold change needs the case-control column
  to be named; (b) the port works without it, taking the arms from the
  recorded individuals and treating no column as the arm. Recommend (a).
  [[Kevin: Let's go with "(a) the method stops first with a message that the fold change needs the case-control column to be named". In general, eSVD must need a case-control column to be named.]]
  Resolved: ✅ (round 4) built; test V4. The dimnames error was reproduced
  before the fix. `eSVD()` already requires `case_control_var`;
  `initialize_esvd(case_control_variable = NULL)` was left allowed, since
  the answer chose (a) and the p-value steps use it (Claude's reading of
  the second sentence; say so if `initialize_esvd()` should refuse it too).
- **V5. [DECISION]** `.donor_wls()` stops with "missing value where
  TRUE/FALSE needed" when the fitted expected counts are all equal, so
  that the slope of the variance model is 0/0 (read from source; not
  reproduced; no real cohort). Options: (a) leave it, as F7; (b) stop
  with the function's own message when either raw constant is not finite.
  Recommend (b), one line and a test.
  [[Kevin: Let's use your recommendation: "(b) stop with the function's own message when either raw constant is not finite"]]
  Resolved: ✅ (round 4) built; test V5. The `if()` error was reproduced
  before the fix on two inputs (constant log expression; reciprocals that
  underflow). The same message now also meets an `NA` count handed to the
  worker (E6 of the Phase 5 plan).
- **V6. [DECISION]** `compute_log_fold_change()` has no `@examples`
  (`R CMD check` does not ask; a CRAN reviewer may), and the examples of
  `eSVD()` and `eSVD_helper()` use 40 genes and so now print the
  "uncentred" warning. Options: (a) an example on the new function and 60
  genes in the three examples; (b) leave. Recommend (a).
  [[Kevin: Let's go with your recommendation: "(a) an example on the new function and 60 genes in the three examples"]]
  Resolved: ✅ (round 4) the examples of `eSVD()`, `eSVD_helper()` and
  `compute_log_fold_change()` use 60 genes and run with no warning. The
  other 40-gene examples do not reach the fold change and were left.
- **V7. [DECISION]** Carried from the red set: T-ESVD-12 calls `eSVD()`
  directly on 20 genes and warns "uncentred". Wrap that call in
  `.muffle_uncentred_fold_change()` (an edit to an existing test file), or
  leave the warning. Recommend wrapping.
  [[Kevin: Let's go with your recommendation: "Wrap that call in .muffle_uncentred_fold_change() (an edit to an existing test file)"]]
  Resolved: ✅ (round 4) `test_validation.R`, T-ESVD-12; the suite has no
  warning left.
- **V8.** The file is `R/compute_log_fold_change_claude.R`. On review,
  rename it to `R/compute_log_fold_change.R`; the same for the test files.
  [[Kevin: Yes, "On review, rename it to R/compute_log_fold_change.R; the same for the test files."]]
  Resolved: ✅ (round 4) renamed with `git mv`: the `R/` file, the helper
  and four test files lose the suffix. `test_initialization_claude.R`
  became `test_initialization_negative_counts.R`, because
  `test_initialization.R` exists and was not edited.

## Not done

- **D4, the ASD article.** `vignettes/articles/asd.Rmd` still says the two
  columns are placeholders. Its rewrite needs the Velmeshev cohort refitted
  under 1.3.0 and is a session of its own. `README.md` does not mention
  the fold change and was left alone.
- The rendered `vignettes/eSVD2.html` in the repository was not rebuilt.
- The pkgdown site was not rebuilt; if `_pkgdown.yml` lists the reference
  pages by name, the new function needs a line there.
- Phase 5, the adversarial pass.
- The review ran at medium effort on the diff; nobody else has read the
  new file.

## Blast radius outside the package

Scripts in this repository that call `eSVD()` or read the stored pair (the
generators and scorers of `autoresearch_lfcse/` and `autoresearch_lfcse2/`,
and the studies under `additional_context/`) were written against 1.2.0
fits kept in the banks and are not rerun by anything. Rerun under 1.3.0:
the `stored` rule reads the new pair and no longer the delta-method one; a
generator that makes a cohort of fewer than 10 genes, or with as many
donor-level covariates as donors less two, is refused by `eSVD()`; one of
fewer than 50 genes warns.

## Round 4 (2026-12-05): V3 to V8 built

Kevin's answers are in
`additional_context/2026-12-05_test-plan-donor-wls_decisions_round4.txt`
and are quoted beside each item above.

- **Tests first.** `tests/testthat/test_log_fold_change_round4_claude.R`
  (V3, V4, V5; 44 expectations) was written before the fixes and failed
  on all three: V3 with the planted error, V4 with "length of 'dimnames'
  [2] not equal to array extent", V5 with "missing value where TRUE/FALSE
  needed". It is the one `_claude` file left in `tests/testthat/`.
- **Suite**: 33 files, 387 tests, 2830 expectations, 0 failed, 0 skipped,
  0 warnings (`NOT_CRAN=true`).
- **`R CMD check --as-cran`** on `eSVD2_1.3.0.tar.gz`, built after the last edit: `Status: 3 NOTEs` (new submission; top-level `figure`; HTML Tidy too old), the baseline, with `[ FAIL 0 | WARN 0 | SKIP 20 | PASS 2385 ]` inside the check.
- **Revert checks**, each fix removed alone in a scratch copy: V3's guard
  is caught by test V3 (error), V4's stop by test V4 (4 of 7 expectations),
  V5's stop by test V5 (2 of 3).
- **`/code-review`** (medium) on the working-tree diff: six findings. Two
  were fixed as documentation inside V3 and V6 (the new example printed
  only its last value; `?eSVD_helper` and `?compute_log_fold_change` now
  state the NA-on-failure path). Three are decisions E3, E5 and E9 of the
  Phase 5 plan. The sixth was the stale rows of `CLAUDE.md`, now updated.
- **Phase 5** is `additional_context/test-plan_2026-12-05_donor-wls-phase5.md`.
