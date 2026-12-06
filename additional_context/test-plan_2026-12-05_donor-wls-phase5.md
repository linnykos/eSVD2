# Unit-test gap assessment — the adversarial pass on `compute_log_fold_change()` (2026-12-05)

**Scope.** Phase 5 of the unit-testing workflow on the port of
`donor_wls@esvd_nofloor`: `compute_log_fold_change()` (the exported method
and its worker `.compute_log_fold_change()`), and what `eSVD()`,
`eSVD_helper()`, `recompute_pvalue()` and `report_results()` do with the
pair, after decisions V3 to V8 were built. Every regime axis of
`references/pitfalls.md` was run against them. Excluded: the p-value
pipeline, the rule's statistical merit, and the ASD article (D4).

**Governing principle.** These tests verify that the code faithfully
implements the estimator the maintainer intends. They never change the
estimator's statistical goal. A bullet that would require deciding new
behaviour is tagged [DECISION]; one whose intent cannot be read from this repo
or any repo that calls it is tagged [?].

**How to use this file.** Every bullet has an ID. Delete or edit freely, then
say which IDs to implement. Bullets tagged [verified: ...] were run on
2026-12-05 against the working tree (`devtools::load_all()`, eSVD2 1.3.0)
with `additional_context/test-plan_2026-12-05_donor-wls-phase5_probe_claude.R`;
the probe's label is given in parentheses. Everything else is read from
source. **Nothing in this file is in the code.**

**Baseline:** 33 test files, 387 tests (2830 expectations) passing, 0 failing, 0 skipped under `NOT_CRAN=true`; `R CMD check --as-cran` `Status: 3 NOTEs` (new submission; top-level `figure`; HTML Tidy too old), with `[ FAIL 0 | WARN 0 | SKIP 20 | PASS 2385 ]` inside the check; R 4.5.1.

Nine bullets ask for a decision (E1 to E9), one asks a question (E10),
three are tests of behaviour already decided (E11 to E13).

## §0 — Defects found

- **E1. [DECISION]** A count matrix with a duplicated gene name gives a
  wrong pair in the stage-by-stage pipeline, silently. `initialize_esvd()`
  accepts duplicated column names, every step up to `compute_pvalue()`
  works by position, and the method then stores the pair by name
  (`log2fc_vec[names(res)] <- res`): the first of the two genes receives
  the second one's fold change and the second is `NA`.
  Options: (a) `initialize_esvd()` refuses duplicated or missing gene
  names, the same place D1 put the negative-count check; (b) the method
  alone refuses; (c) leave. Recommend (a).
  Blast radius: `eSVD()` and `eSVD_helper()` cannot be reached with
  duplicates (Seurat makes feature names unique), and `report_results()`
  already fails on such an object (`rownames(df) <- genes`), so only a
  stage-by-stage user who never calls `report_results()` sees a change.
  - **[verified: fails]** on F-WIDE with column 2 renamed to column 1's
    name, the stage-by-stage pipeline ends with the pair
    `gene1 = 1.07, gene1 = NA` and no error or warning (OBJ-9b; the worker
    alone returns duplicated names, NAME-1).
  - Test if (a): `initialize_esvd()` stops naming the duplicated gene,
    dense and sparse. **Oracle:** `[invariant]` an error whose message
    holds the gene's name.

- **E2. [DECISION]** `block_size = 2.5` changes the numbers.
  `.compute_unfloored_library()` walks the cells with
  `seq(1, n, by = block_size)` and `seq(block_start, block_end)`; a
  fractional size skips some cells and counts others twice, and the result
  is finite. The argument is the worker's only (the method does not pass
  it), so no user of the exported function can reach it today.
  Options: (a) the worker asserts a whole number of at least 1; (b) leave.
  Recommend (a), one line.
  - **[verified: fails]** shift 0.078 against 0.056 and `tau2` 0.0370
    against 0.0375 on the base cohort (OPT-4); sizes 1, 7 and 1e6 agree to
    1e-15 (OPT-2), and 0 is refused (OPT-3).
  - Test if (a): `block_size = 2.5` is an error. **Oracle:** `[invariant]`.

- **E3. [DECISION]** Under `options(warn = 2)` the guard of V3 still loses
  the fit. The handler in `eSVD()` reports the failure with `warning()`,
  which that option turns into an error raised from inside the handler, so
  `eSVD()` returns no object. `/code-review` found the same. Moving the
  `warning()` after the `tryCatch()` does not help: it is still an error
  under that option. Also, `intermediate_save` does not hold the p-values:
  the last save is after the nuisance step on the diet route and after the
  posterior on the other, both before the test.
  Options: (a) leave and say so in `?eSVD`: `warn = 2` asks for a stop on
  any warning, and such a run already stops earlier at the `locfdr`
  fallback warning on a small gene set; (b) as (a), and `eSVD()` saves the
  object to `intermediate_save` once more after the p-values, so that the
  file holds everything but the pair; (c) report the failure with
  `message()` instead of `warning()`. Recommend (b).
  - **[verified: fails]** `eSVD()` on F-WIDE with the step mocked to stop
    and `options(warn = 2)`: "(converted from warning) ..." and no object
    (OBJ-1b).
  - Test if (b): with `intermediate_save` given and the step mocked to
    stop, the saved object has `pvalue_list`. **Oracle:** `[invariant]`
    the saved `teststat_vec` equals the returned one.

- **E4. [DECISION]** With `bool_covariates_as_library = FALSE`, a
  cell-level covariate is adjusted nowhere in the fold change. The library
  follows the posterior's recorded settings (pass 1 of the first plan), so
  under `FALSE` it is `Log_UMI` (and the intercept) alone; the donor-level
  design takes only covariates that are constant within a donor; a
  covariate that varies within donors is then in neither. When its mean
  differs between the arms the fold change carries the difference. The
  default is `TRUE`, where the covariate is in the library.
  Options: (a) document it in `?compute_log_fold_change`; (b) as (a), and
  the function warns, naming the covariates, when the setting is `FALSE`
  and at least one covariate is in neither the library nor the design;
  (c) put cell-level covariates in the fold change's library whatever the
  posterior's setting (this reverses part of the pass-1 decision).
  Recommend (b).
  - **[verified]** a cell-level covariate with mean 0.5 higher in cases
    and a coefficient near 1: the median uncentred fold change of the null
    genes is 0.63 log2 under `FALSE` against 0.04 under `TRUE` (OPT-7).
    The centring brought it back to 0.01 in this probe only because the
    coefficient was nearly the same for every gene; with fewer than 50
    genes there is no centring.
  - Test if (b): the warning names the covariate under `FALSE` and is
    absent under `TRUE`. **Oracle:** `[invariant]`.

- **E5. [DECISION]** `eSVD()` turns every error of the last step into the
  warning of V3, including an error that is a bug of ours (a broken
  helper, a renamed `param` entry). `/code-review` raised it. The tests X1
  and X2 would catch such a bug on the fixtures (they compare `eSVD()`'s
  pair with the function's own), so the exposure is a failure on real data
  only, where it would read as a property of the cohort.
  Options: (a) leave: the warning carries the message; (b) the function's
  intended stops carry a condition class and `eSVD()` catches only that
  class; (c) as (a), and the failure is recorded on the object, as
  `param$log2fc_error` (the message), cleared by the next successful call,
  so that an object with an all-`NA` pair says why after the warning is
  gone. Recommend (c).
  - Test if (c): after a mocked failure `param$log2fc_error` holds the
    message; after `compute_log_fold_change()` succeeds on the same object
    the entry is gone. **Oracle:** `[invariant]`.

- **E6. [DECISION]** Three stops of the worker blame the wrong input. None
  is reachable from an object the package built (`initialize_esvd()`
  refuses `NA` covariates and zeroes `NA` counts); each needs an object
  edited by hand or a direct call of the worker.
  (i) An `NA` or `Inf` count ends in V5's new message, "the fitted
  expected counts are all equal" (MISS-1, MISS-5). (ii) An `NA` in a
  covariate ends in "the fitted coefficients of that gene are out of
  range", for all 200 genes (MISS-2, MISS-3). (iii) `report_results()` on
  a pair without names stops with `!is.null(names(vec)) is not TRUE`
  (OBJ-15).
  Options: (a) leave; (b) `.summarize_donors()` stops by name on a count
  sum that is not finite, the library message says "the covariates or the
  fitted coefficients", and `report_results()` gives its own message.
  Recommend (b); all three are wording.
  - **[verified]** the three messages, as quoted.

- **E7. [DECISION]** A named `individual_vec` whose names disagree with
  the row names of `dat` is used by position, silently (ALIGN-3). The
  worker checks `covariates` against `dat` by row name (I9) and does not
  check the individuals. In the method the vector is `input_obj$individual`,
  which `initialize_esvd()` stores as given.
  Options: (a) leave: the vector is positional by contract; (b) when it
  has names, the worker compares them with the row names of `dat`, as it
  does for `covariates`. Recommend (b).
  - **[verified]** a permuted, named vector runs and returns numbers
    (`tau2` 0, every gene's fold change changed).

- **E8. [DECISION]** The method swallows a misspelled argument through
  `...`: `compute_log_fold_change(obj, seurat_object = s)` on a diet
  object says `seurat_obj` is needed (clear enough), and on a full object
  runs as if nothing was passed (harmless) (OBJ-12).
  Options: (a) leave, as every other S3 method of the package; (b) the
  method stops on a non-empty `...`. Recommend (a).

- **E9. [DECISION]** Carried from `/code-review`, wording only: the
  example of `eSVD_helper()` calls `table(esvd_obj$gene_status)` inside an
  `if(){}` block, where R prints only the last value, so the table never
  shows (it predates the port). Options: (a) wrap it in `print()`;
  (b) leave. Recommend (a). The new example of
  `compute_log_fold_change()` had the same fault and was fixed with V6.

- **E10. [?]** A non-integer count runs without a word (MISS-6: one entry
  set to 2.5). Nothing in `R/` asserts integer counts, and the Poisson
  likelihood assumes them. Is non-integer input meant to be allowed (for
  example ambient-corrected counts)? If not, the check belongs in
  `initialize_esvd()` beside D1's. Out of the port's scope; asked here
  because the probe met it.

## §1 — Tests of behaviour already decided

- **E11.** V3 through `eSVD_helper()`: with all-zero genes removed and the
  fold change mocked to stop, the returned pair has one `NA` entry per
  gene of the padded object, named as `teststat_vec`, and
  `recompute_pvalue()` and a later `compute_log_fold_change()` run on it.
  **Oracle:** `[invariant]` `names(log2fc_vec)` identical to
  `names(teststat_vec)`; the later call fills every analysed gene.
  - **[verified: holds]** OBJ-2, OBJ-3, OBJ-4 (60 of 60 names; 2 `NA`
    after the later call, the two removed genes).

- **E12.** A diet object with the Seurat object's cells and genes in
  another order gives the stored pair exactly.
  **Oracle:** `[invariant]` equality with the pair `eSVD()` stored.
  - **[verified: holds]** difference 0 (OBJ-5). X2 covers the diet route
    with the Seurat object as fitted, not reordered.

- **E13.** The pair does not move when the library is rescaled or the
  fitted coefficients are perturbed: `Log_UMI` shifted by `log(1e6)`
  leaves the centred fold change and the SE unchanged, and a 1e-9 change
  of `z_mat` moves them by no more than the tolerances of F1.
  **Oracle:** `[invariant]` the rule's scale invariance; tolerances 1e-8
  upstream of the trend and 1e-4 relative downstream
  (`.expect_same_lfc_result()`).
  - **[verified: holds]** 4e-11 and 4e-8 for the scale (SCALE-1); 1e-10,
    4e-7 and 5e-10 for the perturbation (PERT-1). The first plan's I-tests
    cover the scale at one factor; the perturbation has no test.

## § Invariances

Run and holding, with no new test proposed beyond E12 and E13: cells
permuted together (ALIGN-1, 1e-15); donors named `donor (1)` and `NA`
(NAME-2, 0); integer individuals (NAME-3, 0); covariates `Age` and `Age2`
both kept (NAME-4); a covariate in units 1e8 times smaller (SCALE-2,
1e-15); an integer count matrix (STORE-1); save and reload (OBJ-7,
identical).

## § Pitfalls coverage

The 99 bullet rows of `references/pitfalls.md` are in the first plan's
section of this name (`test-plan_2026-12-04_donor-wls.md`) and are not
repeated; the rows this pass adds to are: *Positional matching with no
check* (E7), *An argument accepted and never read* (E8), *A fallback chain
that swallows its own trigger* and *`tryCatch()`* (E3, E5), *An
unvalidated response* (E1, E6, E10), *A dependency's default slot* (E10),
*One predicate per definition* (E1). The 17 regime rows, each run in this
pass:

| Axis | What was run | Result |
|---|---|---|
| Dimension | 5,000 genes by 40 donors; 300 donors (DIM-1, DIM-2) | runs in 0.3 s; nothing collapses |
| Dependency range | 30 null cohorts at 50, 100, 500 and 2,000 genes; 20 cohorts with 20% of genes shifted one way (RANGE, RANGE-2) | holds: the shift has SD 0.20, 0.09, 0.07 and 0.03 median SEs, as Q3 expected (1.1 over the root of the gene count); `locfdr` falls back in 15 of 30 runs at 50 genes, 7 at 100, 0 from 500. With 20% one-sided effects the null genes are moved by -0.18 median SEs at 60 genes and -0.02 at 200 |
| Imbalance | one donor with 100 times the cells; 2 cases against 18 controls; one donor 20 times deeper on every gene (IMB-1 to IMB-3) | runs; the deep donor's offset absorbs 2.3 of its 3.0 nats and the centring the rest (shift -0.65 log2), as the plan's W4 derives. Under 50 genes that rest would stay in |
| Alignment | cells permuted together; the individuals permuted alone, unnamed and named; `z_mat` rows reversed (ALIGN-1 to ALIGN-4) | E7; the reversed `z_mat` is refused by name |
| Missingness | `NA` or `Inf` in a count, a covariate, `Log_UMI`, a coefficient (MISS-1 to MISS-5) | every one stops; three messages blame the wrong input (E6) |
| Naming | duplicated gene name; donors `donor (1)` and `NA`; integer individuals; `Age` and `Age2` (NAME-1 to NAME-4, OBJ-9b) | E1; the rest hold |
| Storage | integer matrix, `dgTMatrix`, data frames (STORE-1 to STORE-4) | the integer matrix runs; the others are refused, as in `initialize_esvd()`, by bare `stopifnot()` messages |
| Options | the four library settings; `block_size` 0, 1, 2.5, 7, 1e6; `verbose` 0 to 2 on worker and method; a library variable absent from the covariates (OPT-1 to OPT-7, OBJ-13) | E2, E4; silent at 0, prints above; the rest hold |
| Defaults | the worker's defaults against what the method reads from `param` | the method passes every library setting from `param` (L1 of the first plan); the worker's `block_size` is the one default the method cannot change |
| Saturation | donor SD 0, 0.05, 0.2, 1; very deep and very sparse genes (SAT-1 to SAT-3) | each clamp is reached and runs: `tau2 = 0` at donor SD 0 and 0.05, `phi = 0` on very sparse genes, `prior_df = Inf` in four of six |
| Scale | library times 1e6; a covariate times 1e8; one gene's `Log_UMI` coefficient at 800 and -3000; 1 or 10 genes of 200 with the coefficient at 0, 3 or 5 (SCALE-1 to SCALE-5) | invariant where it should be (E13). A coefficient of -3000 is refused by name; one of 800 runs and wrecks the pooled variance model (`tau2` 25.8), which no real fit approaches. At 0 to 5 the other genes' SE moves by under 4% and their fold change by under 0.006 |
| Perturbation | `z_mat` moved by 1e-9 (PERT-1) | holds within F1's tolerances (E13) |
| Degenerate sizes | 2 + 2 donors with df 2 and df 1; one cell per donor; exactly 10 genes; every gene a copy; a gene with no count in any case; 10 analysed genes of 200 (DEG-1 to DEG-7) | all run or stop by name (the copies stop at M9's message). The gene with no case count gets -6.5 log2 with an SE 1.7 times the median |
| Serialization | `saveRDS()` and `readRDS()`, then the fold change (OBJ-7) | identical pair |
| The documented input | the three examples at 60 genes; the vignette's Step 7 | run with no warning; the vignette knits inside `R CMD build` |
| The long-form docs | `vignettes/eSVD2.Rmd` as built by `R CMD check` | builds; the ASD article still calls the columns placeholders (D4, open) |
| A second machine | the suite inside `R CMD check` (no source tree above `tests/`) | `[ FAIL 0 | WARN 0 | SKIP 20 | PASS 2385 ]`; the skips are `skip_on_cran()` and the rule-file comparisons of Q9, which no CRAN machine will ever run |

## Out of declared scope

The p-value pipeline; `filter_cohort()`; the plotting functions; the ASD
article (D4); a Windows or Linux check; the estimator's behaviour with
outlying donors (measured in the Green study, not ported, by decision).

## Suggested sequencing

E1 and E2 first (silent wrong numbers, one line each). Then E3 and E5
together, since both edit the guard of V3 in `eSVD()`. Then E4. E6 to E9
are wording. E10 waits for the answer. E11 to E13 can be written at any
point; they pass today.
