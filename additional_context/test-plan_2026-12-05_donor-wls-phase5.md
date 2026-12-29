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
source. **As filed, nothing in this file was in the code. Kevin answered
E1 to E10 the same day
(`2026-12-05_test-plan-donor-wls_decisions_round5.txt`, kept beside this
file); each answer is folded in below as `[[Kevin: ...]]` with what was
built, and § Implementation status at the end gives the results. No
question is open.**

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
  - [[Kevin: Let's go with your recommendation: "(a) initialize_esvd()
    refuses duplicated or missing gene names, the same place D1 put the
    negative-count check"]]
  - **Built.** `initialize_esvd()` stops on no column names, on a missing
    or empty name (with their number) and on a duplicated name (listing up
    to five). Consequence: `.check_fit_is_named()` can no longer be
    reached for the genes from an object `initialize_esvd()` built; it
    stays for objects edited afterwards and for the cell names, which are
    not required. No existing test passed an unnamed matrix.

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
  - [[Kevin: Let's go with your recommendation: " (a) the worker asserts
    a whole number of at least 1". Can you tell me which functions need
    `block_size`?]]
  - **Answer to the question.** Three functions have the argument, all
    unexported and all in `R/compute_log_fold_change.R`:
    `.compute_log_fold_change()` (the worker) and `.summarize_donors()`
    only pass it down; `.compute_unfloored_library()` is the one that
    reads it. No exported function has it, so the default of 2000 is what
    every user gets.
  - **Built.** The check is in `.compute_unfloored_library()`, where
    `block_size >= 1` already was: one finite whole number of at least 1.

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
  - [[Kevin: Let's go with your recommendation: "(b) as (a), and eSVD()
    saves the object to intermediate_save once more after the p-values, so
    that the file holds everything but the pair"]]
  - **Built.** One `save()` before the fold change, on both routes;
    `?eSVD` says what the file holds and what `warn = 2` does.
    Consequence: on the diet route that file still holds `dat` and
    `covariates` (the diet is applied after the fold change), as every
    earlier save did.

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
  - [[Kevin: Let's go with your recommendation: "(b) as (a), and the
    function warns, naming the covariates, when the setting is FALSE and
    at least one covariate is in neither the library nor the design"]]
  - **Built.** `.warn_unadjusted_covariates()`, called by the worker after
    the design is built. A covariate dropped from the design as dependent
    keeps that warning alone and is not named twice. Consequence: inside
    `eSVD()` the warning comes after the fit, since it needs the design;
    code that turns warnings into errors loses the pair (not the fit, by
    V3) on such a run.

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
  - [[Kevin: Let's go with your recommendation: "(c) as (a), and the
    failure is recorded on the object"]]
  - **Built.** The handler in `eSVD()` writes `param$log2fc_error`; the
    method removes it on success. Consequence: V3's "no `log2fc_*` entry
    in `param`" is now "no entry but `log2fc_error`" (`?eSVD` and NEWS
    changed to say so).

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
  - [[Kevin: Let's go with your recommendation: "(b) .summarize_donors()
    stops by name on a count sum that is not finite, the library message
    says "the covariates or the fitted coefficients", and report_results()
    gives its own message"]]
  - **Built**, all three.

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
  - [[Kevin: Let's go with your recommendation: "(b) when it has names,
    the worker compares them with the row names of dat, as it does for
    covariates"]]
  - **Finding while building it.** Built literally (any names must equal
    the row names), the check stopped the existing test I2, whose
    `factor(new_name_vec[as.character(individual_vec)])` leaves the old
    donor names on the vector: a lookup's leftovers, in the right cell
    order. A user's script with the same idiom would have been refused.
  - [[Kevin, asked in session: "Refuse only reordered cells"]]
  - **Built.** `.summarize_donors()` stops only when the names are the
    row names of `dat` in another order (same set, not identical). Any
    other names are ignored, as before. I2 is untouched.

- **E8. [DECISION]** The method swallows a misspelled argument through
  `...`: `compute_log_fold_change(obj, seurat_object = s)` on a diet
  object says `seurat_obj` is needed (clear enough), and on a full object
  runs as if nothing was passed (harmless) (OBJ-12).
  Options: (a) leave, as every other S3 method of the package; (b) the
  method stops on a non-empty `...`. Recommend (a).
  - [[Kevin: Let's go with your recommendation: "(a) leave, as every other
    S3 method of the package"]] Nothing changed.

- **E9. [DECISION]** Carried from `/code-review`, wording only: the
  example of `eSVD_helper()` calls `table(esvd_obj$gene_status)` inside an
  `if(){}` block, where R prints only the last value, so the table never
  shows (it predates the port). Options: (a) wrap it in `print()`;
  (b) leave. Recommend (a). The new example of
  `compute_log_fold_change()` had the same fault and was fixed with V6.
  - [[Kevin: Let's go with your receommendation: "(a) wrap it in print()"]]
    **Built.**

- **E10. [?]** A non-integer count runs without a word (MISS-6: one entry
  set to 2.5). Nothing in `R/` asserts integer counts, and the Poisson
  likelihood assumes them. Is non-integer input meant to be allowed (for
  example ambient-corrected counts)? If not, the check belongs in
  `initialize_esvd()` beside D1's. Out of the port's scope; asked here
  because the probe met it.
  - [[Kevin: Non-integer inputs are not allowed.]]
  - **Built.** `initialize_esvd()` stops with the number of entries that
    are not whole numbers, beside D1's check (dense and `dgCMatrix`; an
    infinite entry is counted too). Consequence: ambient-corrected or
    otherwise adjusted counts, which ran in 1.2.0, are an error; NEWS says
    so. No existing test or example passed such a matrix.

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
  - **Correction (round 5).** OBJ-5 was vacuous: it reordered with
    `seurat_obj[sample(...), sample(...)]`, and Seurat's `[` keeps the
    object's own order, so the probe compared the object with itself. The
    test builds the reordered object from reordered inputs, asserts that
    both orders differ, and holds (1e-12).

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

## Implementation status (round 5, 2026-12-05)

Tests: `tests/testthat/test_log_fold_change_round5.R`, 12 tests
(E1, E2, E3, E4, E5, E6 twice, E7, E10, E11, E12, E13), written before the
edits in `R/`. Against the unedited source E1 to E7 and E10 were red and
E13 green; E11 and E12 were red through faults of the tests themselves
(an integer compared with `expect_identical()`, and the reordering above),
fixed before the source was touched.

| ID | Where | Revert check (fix removed alone in a scratch copy) |
|---|---|---|
| E1 | `initialize_esvd()` | E1 red |
| E2 | `.compute_unfloored_library()` | E2 red |
| E3 | `eSVD()` | E3 red |
| E4 | `.warn_unadjusted_covariates()`, called by the worker | E4 red |
| E5 | `eSVD()` (record), `compute_log_fold_change.eSVD()` (clear) | E5 red, each half alone |
| E6 | `.summarize_donors()` (two messages), `report_results()` | E6 red, each of the three alone |
| E7 | `.summarize_donors()` | E7 red |
| E8 | none | no test |
| E9 | example of `eSVD_helper()` | no test |
| E10 | `initialize_esvd()` | E10 red |

### Code review of the round-5 diff (`/code-review`, 2026-12-05)

Five findings. One was fixed: the whole-number check of E10 held about
three copies of a dense `dat`; it now reads one column at a time (E10's
test still passes, and its revert check still fails). Four needed Kevin.
He answered on 2026-12-29
(`2026-12-29_test-plan-donor-wls_decisions_round6.txt`), and all four are
built (see § Implementation status, round 6):

- **R1. [DECISION]** E4's warning comes at the end of `eSVD()`, after the
  fit, although it depends on the input alone. Under `options(warn = 2)`
  it becomes an error of the last step and (by E3) the object is not
  returned. Options: (a) leave; (b) `eSVD()` also raises it before the fit,
  beside its two other pre-fit checks of the fold change, and the worker's
  own is muffled inside `eSVD()` so it is not given twice. Recommend (b).
  - [[Kevin: let's go with (b)]] **Built.** `eSVD()` calls
    `.warn_unadjusted_covariates()` with the design it already builds
    before the fit. The warning has the class
    `esvd_unadjusted_covariates`, by which the later one is muffled; a
    direct call of `compute_log_fold_change()` still warns.
- **R2. [DECISION]** E7's check is at the last step only.
  `initialize_esvd()` stores a `metadata_individual` named by the cells in
  another order without a word, and the test steps read it by position, so
  the p-values are computed with the wrong donors before the fold change
  refuses the vector (pre-existing). Options: (a) leave; (b)
  `initialize_esvd()` makes the same comparison (same set of names,
  another order: stop). Recommend (b).
  - [[Kevin: let's go with (b)]] **Built.** One helper,
    `.check_individual_order()` in `R/utils.R` (renamed
    `.check_cell_order()` in round 7), is called by both
    `initialize_esvd()` and the worker. See S1 for the two sibling inputs.
- **R3. [DECISION]** E10's check is exact: a count of `3 + 1e-12` (a
  matrix that went through `expm1(log1p())`) is refused. Options: (a) keep
  it exact, and have the message give the largest distance from a whole
  number and suggest `round()`; (b) accept entries within a tolerance and
  round them. Recommend (a): rounding silently is what "not allowed" rules
  out.
  - [[Kevin: let's go with (a)]] **Built.** An infinite entry is reported
    as such, and `round()` is suggested only when there is an entry it
    can repair.
- **R4. [DECISION]** E3's new `save()` is unguarded: if it fails (a full
  disk, a dropped network path) `eSVD()` stops with the p-values computed
  and not returned. The four earlier saves are unguarded too, but stop
  before the work is done. Options: (a) leave; (b) this last save turns its
  error into a warning. Recommend (b).
  - [[Kevin: let's go with (b)]] **Built.** The warning says that the file
    may be missing or incomplete. Under `options(warn = 2)` it is still an
    error, as every warning is.

## Implementation status (round 6, 2026-12-29)

Tests: `tests/testthat/test_log_fold_change_round6.R`, 5 tests (R1
twice, R2, R3, R4), written before the edits in `R/` and red against the
unedited source.

| ID | Where | Revert check (fix removed alone in a scratch copy) |
|---|---|---|
| R1 | `eSVD()` (the early warning; the muffling of the later one) | R1 red, each half alone |
| R2 | `initialize_esvd()`, `.check_individual_order()` | R2 red (E7 red when the worker's call is removed) |
| R3 | `initialize_esvd()`, `.summarize_fractional()` | R3 red |
| R4 | `eSVD()` | R4 red |

### Found in round 6, built in round 7

- **S1. [DECISION]** R2's check covers the individuals only.
  `initialize_esvd()` also takes `covariates` whose row names are the cells
  of `dat` in another order, and a `metadata_case_control` named that way,
  and uses both by position. For `covariates` the fold change refuses the
  object at the last step (I9), after the p-values were computed with the
  wrong covariates; a stage-by-stage user who stops at `compute_pvalue()`
  hears nothing. `eSVD()` and `eSVD_helper()` build both themselves and are
  not affected. Options: (a) leave; (b) the same comparison for both, in
  the same place. Recommend (b).
  - **[verified: fails]** both permuted inputs are accepted without a
    message (`generate_null()`, 120 cells).
  - [[Kevin: yes, I agree with your recommendation]] **Built.** The three
    inputs go through `.check_cell_order()`.
- **S2. [DECISION]** Rerunning the test step leaves the old fold change on
  the object. `compute_test_statistic()` and `compute_test_per_gene()`
  store new statistics and do not touch `log2fc_vec` and `log2fc_se_vec`,
  so after a change of the arms `report_results()` puts the old fold change
  beside the new p-value. Found by `/code-review`. `eSVD()` and
  `eSVD_helper()` are not affected, since the fold change follows the test
  there. Options: (a) leave, and say so in the documentation; (b) the two
  functions remove the pair and its `param` entries when they store their
  result, so that the report is `NA` until `compute_log_fold_change()` is
  rerun; `recompute_pvalue()`, which must keep the pair, puts it back.
  Recommend (b).
  - **[verified: fails]** with the arms swapped and the test rerun, the
    statistics have correlation -1 with the old ones and the pair is
    identical.
  - [[Kevin: yes, let's do this to avoid confusions]] **Built.** Both
    functions call `.clear_log_fold_change()`, which removes the two
    vectors and the five `param` entries. `recompute_pvalue()` copies them
    back from its input with `.restore_log_fold_change()`. Consequence: a
    stage-by-stage script that reruns the test has to rerun
    `compute_log_fold_change()` as well.

## Implementation status (round 7, 2026-12-29)

Kevin's answers are in
`2026-12-29_test-plan-donor-wls_decisions_round7.txt`. The four tests (S1,
S2 three times) are in `tests/testthat/test_log_fold_change_round7.R`. S1
and the first S2 test were red against the unedited source. The second S2
test (`recompute_pvalue()` keeps the pair) passed before, and it is red
when the restoring is removed. Each check of S1 and each call of S2,
removed alone in a scratch copy, turns a test red.

`/code-review` of the round-7 diff gave two findings. One is fixed, with the
third S2 test, red before the fix: `recompute_pvalue()` put the pair back
even when the arms of the object had changed, and now removes it with a
warning. The other is covered by Q1 of the first plan and was left: an
object saved by 1.2.0 keeps its delta-method pair through
`recompute_pvalue()` until `compute_log_fold_change()` is run on it. No
question is open.
