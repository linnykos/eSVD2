# Unit-test gap assessment — porting `donor_wls@esvd_nofloor` into `R/` (2026-12-04)

**Scope.** The reported log2 fold change and its standard error, as the rule
`donor_wls` of the first autoresearch loop
(`autoresearch_lfcse/notes/RULE_nov11_claude.R`, called "the rule file"
below) run on the fitted library without the posterior's floor (the variant
`esvd_nofloor`, built in
`additional_context/2026-11-16_green/03_apply-rules_claude.R`,
`.make_library()`). Covered: the function to be written, its helpers, and its
wiring into `eSVD()`, `eSVD_helper()`, `recompute_pvalue()` and
`report_results()`. Excluded: the p-value pipeline (unchanged; its tests
stand), the rules that were not chosen (`raw`, `state_adjusted`,
`embed_prior`, `gap_trend`), and the rule's statistical merit, which the
autoresearch reports settle and no unit test re-opens.

**The function does not exist in `R/` yet.** This plan is therefore written
ahead of the code: each section states the *proposed contract* and then the
tests against it. Every `[verified]` tag below is a run against the rule
file, sourced unedited into its own environment, on 2026-12-04; the script is
`additional_context/test-plan_2026-12-04_donor-wls_probe_claude.R`. Names of
functions to be written are proposals (A1); they are spelled as proposed so
the bullets can be read.

**Governing principle.** These tests verify that the code faithfully
implements the estimator the maintainer intends. They never change the
estimator's statistical goal. A bullet that would require deciding new
behaviour is tagged [DECISION]; one whose intent cannot be read from this repo
or any repo that calls it is tagged [?].

**How to use this file.** Every bullet has an ID. Delete or edit freely, then
say which IDs to implement. Answer a [DECISION] or [?] in place as
`[[kevin: ...]]`. Bullets tagged [verified: ...] were run on 2026-12-04;
everything else is read from source.

**Baseline:** before the deletion of the old logFC/SE code (commit `8838937`):
28 test files, 298 tests / 2110 expectations passing, 0 failing, 0 skipped.
After the deletion (working tree of `kevin`, uncommitted): 27 test files,
278 tests / 1672 expectations passing, 0 failing, 0 skipped
(`NOT_CRAN=true`, `devtools::test()`). `R CMD check --as-cran` after the
deletion: 0 errors, 0 warnings, 3 NOTEs (new submission; the top-level
folder `figure` and `README.md` / `NEWS.md` not checkable without pandoc on
the path; HTML Tidy too old), none from the deletion. R 4.5.1.

---

## §0 — Blocking prerequisites and defects found

What the deletion left behind, then what the rule file does on inputs the
banks never gave it. None of the P items is a fault of the autoresearch
result; each is a place where research code met only friendly input.

### What was removed on 2026-12-04, and what it took with it

- **P0.** Removed: `compute_log_fold_change()`, `.compute_log2_fold_change()`,
  the stored `log2fc_vec`, `log2fc_se_vec`, `case_var`, `control_var`, and
  `tests/testthat/test_compute_log_fold_change.R` (T-LFC-01 to -19).
  `report_results()` keeps `logFC` and `logFC_se` as `NA` placeholders.
  Coverage that went with the file and was **not** about the fold change:
  - T-LFC-19, a rerun of the test step on a changed cohort refreshes
    `param$test_case_individuals` / `test_control_individuals`. Nothing else
    asserts it. Re-covered by X6.
  - T-LFC-13, both `eSVD()` paths and `eSVD_helper()` carry the same per-gene
    vectors. Re-covered for the new vectors by X1 to X3.
  - T-LFC-10, the matrix path and the per-gene path agree: still covered for
    `teststat_vec`, `case_mean`, `control_mean` by
    `test_compute_test_per_gene.R`.
  - **Blast radius.** `autoresearch_lfcse*/harness/generator_claude.R`
    (`.slim_cohort()`), the three `03_apply-rules_claude.R` scripts and the
    `stored` / `null_rescaled` / `deshrunk` candidate rules read
    `esvd_obj$log2fc_vec` and `log2fc_se_vec`. They are studies of 1.2.0 fits
    and still run on saved 1.2.0 objects; a bank rebuilt with the new package
    would give `NA` for the `stored` rule. `vignettes/articles/asd.Rmd` lost
    its standard-error section and two figures; its volcano chunks
    (`eval = FALSE`) read `result_df$logFC`, now `NA`.
    `vignettes/articles/asd.html` and `vignettes/eSVD2.html` are stale
    renders (both `.Rbuildignore`d).

### Defects of the rule file as package code

- **P1. [DECISION]** A gene with no count in any donor gets a finite fold
  change and the smallest standard error of the cohort. The half count makes
  every donor's `l = log(0.5 / L)`, the regression fits those, and the
  moderated variance is small. Current behaviour: no `NA`, no warning.
  Options: (a) `NA` in both columns for a gene with no count, and leave it
  out of the variance model, the moderation and the centring; (b) leave it.
  Recommend (a): `eSVD_helper()` already removes all-zero genes before the
  fit, but `eSVD()` and the stepwise pipeline do not.
  - **[verified: fails]** 12 donors, 200 genes, gene 3 set to zero: gene 3
    returns `log2fc = -0.072`, `se = 0.052` (the other genes' SE range from
    0.19 to 0.41).
- **P2. [DECISION]** One all-zero gene moves every other gene's answer,
  because the variance model `tau^2 + phi / mu` is fitted to all donors and
  genes together and the centring uses every gene's `z`. Current behaviour:
  silent. This is the pitfall *removing a degenerate feature changes the fit
  of the others*; it follows from P1(a) that the gene leaves the pooled
  steps, and the test is that the other genes' output does not depend on its
  presence.
  - **[verified: fails]** same input as P1: the other 199 genes' SE change by
    up to 13% and their `log2fc` by up to 0.069.
- **P3. [DECISION]** A numeric covariate that is constant within donors only
  up to rounding is dropped from the donor-level design without a word.
  `.donor_design()` keeps a column when `all(col == col[first cell of the
  donor])`, an exact comparison of doubles. Current behaviour: the column
  stays in the library and leaves the design. Options: (a) compare with a
  relative tolerance; (b) decide "donor-level" from the donor-level range
  being zero within `sqrt(.Machine$double.eps)` of the column's scale;
  (c) take the donor-level covariates as an argument. Recommend (a), and
  record which columns entered the design in `param`.
  - **[verified: fails]** adding `1e-12 * rnorm` to `Age` changes `log2fc` by
    up to 0.096.
- **P4. [DECISION]** The arm of a donor is read from the donor's first cell
  (`case_control_vec[match(donor, individual)]`). A donor whose cells
  disagree is assigned silently. Current behaviour: no check. The package
  already records `param$test_case_individuals` and
  `test_control_individuals`. Recommend: the port takes the arm from those
  (so the fold change and the test use one cohort) and stops if a tested
  donor's cells disagree with them.
  - **[verified: fails]** flipping the arm of one cell (the first of donor
    `d1`) moves the donor to the other arm; `log2fc` changes by up to 2.36,
    no warning.
- **P5. [DECISION]** Sparse counts are refused with `'x' must be numeric`
  (`rowsum()` has no method for a `dgCMatrix`). An `eSVD` object stores `dat`
  as a `dgCMatrix`, so the rule as written cannot be called on one; the
  studies called `as.matrix()` first. Options: (a) donor sums by a sparse
  indicator product (`Matrix::crossprod` with a donors x cells indicator),
  never densifying `dat`; (b) `as.matrix()`. Recommend (a): the counts are
  the one cells x genes object the diet path was written to avoid copying.
  The library matrix `exp(C Z')` is dense cells x genes in the rule file;
  the port should sum it donor by donor in blocks (see L3).
  - **[verified: fails]** `Matrix::Matrix(dat, sparse = TRUE)` gives the
    error above.
- **P6. [DECISION]** Fewer than four genes with distinct mean fitted values
  stops inside `stats::smooth.spline()` with "need at least four unique 'x'
  values". Options: (a) below a stated number of genes skip the trend and
  moderate toward a constant; (b) stop with a message that names the gene
  count. Recommend (b) at fewer than 10 genes, since `multtest()` is not
  usable there either (C3).
  - **[verified: fails]** 3 genes: the error above. 10 and 30 genes run.
- **P7. [DECISION]** No residual degrees of freedom (donors equal to the
  rank of the design) stops with "'tol' must be strictly positive and
  finite", raised from the spline on `NaN` variances. One degree of freedom
  runs and returns SEs up to 3.0. Recommend: stop before any fitting when
  `num_donors - rank(D) < 1`, naming both numbers; `[?]` whether a minimum
  above 1 is wanted (the test statistic asks for two donors per arm, which
  with covariates in `D` does not guarantee it).
  - **[verified: fails]** 4 donors with intercept, arm, age, sex: the error
    above.
- **P8. [DECISION]** One donor in an arm returns finite numbers with no
  warning, where `.check_cohort_is_testable()` stops the test statistic.
  Recommend: the port calls the same check, so the cohort that is refused a
  p-value is refused a fold change (pitfall *one predicate per definition*).
  - **[verified: fails]** one case donor against five controls: 200 finite
    rows, SE from 0.29 to 2.26.
- **P9. [DECISION]** Counts without column names stop in `data.frame()` with
  "arguments imply differing number of rows: 0, 200". An `eSVD` object
  always has gene names (`.check_fit_is_named()`), so this is reachable only
  through a matrix method. Recommend: no matrix method is exported (A2), and
  the internal function asserts named columns.
  - **[verified: fails]** `colnames(dat) <- NULL`: the error above.
- **P10. [DECISION]** A donor whose summed library is zero for a gene stops
  in the spline with the same "'tol'" message as P7. The unfloored library
  is `exp()` of a finite number and cannot be zero unless it underflows
  (linear predictor below about -745). Recommend: assert `all(library_sum >
  0)` and finite, with a message naming the gene and donor.
  - **[verified: fails]** library set to 0 for one donor and gene.
- **P11. [DECISION]** `suppressWarnings(eSVD2::multtest(...))` swallows every
  warning of the null fit, including the one that says `locfdr` failed and a
  cruder estimator was used. The logFC of every gene is shifted by that
  estimate. Recommend: no `suppressWarnings()`; record `multtest()`'s
  `method` beside the shift in the output (C2), and let the warning through
  once, as `compute_pvalue()` does.
- **P12.** The two variance constants are clamped at zero separately
  (`pmax(c(intercept, slope), 0)`). When the slope is clamped to zero the
  intercept is not refitted (it stays `mean(sq) - slope * mean(1 / mu)` with
  the negative slope), and when both are zero every weight is `1 / 0`. Read
  from source; neither occurred in the probe. Covered by W5 and W6.
- **P13.** `.donor_design()` relies on `qr()`'s pivoting to drop the
  intercept and arm columns of `covariates` and any other dependent column.
  LINPACK pivoting moves a column only when it is numerically dependent, so
  the kept columns depend on `qr()`'s default `tol = 1e-07`. A nearly
  collinear donor covariate is kept and gives a large `[(D'WD)^-1]_arm`.
  Read from source. Covered by G4.

---

## §1 — The interface (decisions before any test can be written)

- **A1. [DECISION]** The name. Options: (a) `compute_log_fold_change()`,
  the name just deleted, with new behaviour; (b) a new name such as
  `compute_logfc()` or `compute_donor_log_fold_change()`. Recommend (a): the
  package has not been released with the old one, and `NEWS.md` already
  explains the removal.
- **A2. [DECISION]** The method set. The rule needs counts, covariates,
  `z_mat`, the donor of each cell and the arm of each donor. Options:
  (a) one method on an `eSVD` object, with an unexported worker on matrices
  that the tests call directly; (b) an exported `.default` method on a
  matrix, as `compute_test_statistic()` has. Recommend (a).
- **A3. [DECISION]** Where it runs. Options: (a) inside `eSVD()` on both
  paths, after the final fit and **before** `bool_diet` drops `dat` and
  `covariates`, so every object carries the pair; (b) only when the user
  calls it. Recommend (a). It needs no posterior, so it costs one pass over
  the counts.
- **A4. [DECISION]** A diet object made earlier has no counts. Recommend the
  convention of `recompute_pvalue()`: `seurat_obj = NULL` as an argument,
  required when `input_obj$dat` is absent, with the rebuild checked by
  `.get_counts_and_covariates()`.
- **A5. [DECISION]** What is stored and under which names. Proposal:
  `log2fc_vec`, `log2fc_se_vec` (named, one per gene, in the order of
  `teststat_vec`), and a list `log2fc_list` with `df` (residual degrees of
  freedom), `prior_df`, `variance_coef` (`tau^2`, `phi`), `null_mean`,
  `null_method`, `shift` (what was subtracted from every logFC, in log2
  units) and `design_variables` (the columns that entered `D`).
  `report_results()` fills `logFC` and `logFC_se` from the two vectors.
  Reusing `log2fc_vec` means an object saved by 1.2.0 carries old numbers
  under the same name: see A9.
- **A6. [DECISION]** A p-value for the pair. The final recommendation of the
  2026-11-16 report takes the p-value "from the same pair". Options:
  (a) store only the fold change and the SE; the p-value stays the
  posterior-based one; (b) also store a Wald p-value (`z = log2fc / se`
  against the fitted empirical null, or a moderated t on `df + prior_df`)
  as a separate column of `report_results()`, e.g. `logFC_pvalue`;
  (c) replace `pvalue`. Recommend (b) in a later step and (a) for this
  port: the centred `log2fc` divided by the SE is not the statistic the
  null was fitted to, so the definition of the Wald p-value is itself a
  `[?]` (C4).
- **A7. [DECISION]** The fall-back on `raw@esvd_nofloor` when the share of
  outlying donors is at Green's level. The threshold of about 1.5% lies
  between two cohorts only. Options: (a) not ported; (b) the share is
  computed and stored as a diagnostic, with no switch; (c) the switch is
  ported. Recommend (b), and I need the definition of the share: `[?]`
  which script computes it (I read
  `additional_context/2026-11-16_green/05_diagnose-donor-wls_claude.R` as
  the source but have not traced the exact statistic).
- **A8. [DECISION]** Which donors enter. The test statistic uses
  `param$test_case_individuals` and `test_control_individuals` and stops on
  a donor under `min_cells_per_individual`. Recommend: the same two vectors
  and the same check (P4, P8), so cells of a donor outside both vectors are
  left out of the sums.
- **A9. [DECISION]** An object saved by 1.2.0 carries `log2fc_vec`,
  `log2fc_se_vec`, `case_var`, `control_var` from the deleted code.
  `report_results()` currently ignores them. After the port it would read
  `log2fc_vec` and report the old delta-method pair as if it were the new
  one. Options: (a) the port stamps `param$log2fc_method = "donor_wls"` and
  `report_results()` reports `NA` with a warning when the stamp is absent;
  (b) rename the stored vectors. Recommend (a).
- **A10. [DECISION]** The version. `DESCRIPTION` says 1.2.0, and the removal
  and the port both change `report_results()`'s numbers. Recommend 1.3.0
  when the port lands; the removal alone stays under 1.2.0's `NEWS.md`
  heading as it is now.
- **A11. [DECISION]** `limma` as a test oracle (`limma::squeezeVar()` for M3,
  `limma::lmFit()` with weights for W2). It would go in `Suggests:` and the
  tests would `skip_if_not_installed("limma")`. It is a Bioconductor
  package, which CRAN accepts in `Suggests`. Recommend yes; without it M3
  falls back on a closed-form check that I write, which is weaker.

---

## §2 — The unfloored library (`.compute_unfloored_library()`)

**Proposed contract.** For cells `i` and genes `j`,
`L_ij = exp(sum over c of covariates[i, c] * z_mat[j, c])`, the sum over
every column of `covariates` except the case-control one, the intercept
included; no floor; returned summed within donors (donors x genes) and never
as a cells x genes matrix.

- **L1. [DECISION]** Which columns form the library. The studies always used
  every column but the arm. `compute_posterior()` instead follows
  `bool_covariates_as_library` and `bool_library_includes_interept` (both
  `TRUE` by default in `eSVD()`, when the two coincide). Options: (a) always
  every column but the arm; (b) follow `param`'s recorded posterior
  settings. Recommend (a): it is the only library the evidence covers. With
  `bool_covariates_as_library = FALSE` the two differ, and the docs say so.
- **L2.** With the default booleans the library equals the posterior's
  denominator less the nuisance rate when the posterior is called with
  `library_min = NULL`.
  **Oracle:** `[oracle]` `compute_posterior.default(...,
  bool_return_components = TRUE, library_min = NULL)$denominator_mat` minus
  the rate, summed by donor with `rowsum()`.
- **L3.** The donor sums computed in blocks of cells equal the sums of the
  full matrix, for block sizes 1, 7 and `n`.
  **Oracle:** `[oracle]` `rowsum(exp(tcrossprod(C, Z)), group)`.
- **L4.** The floor is absent: on a fixture where some `L_ij < 0.1`
  (a strong negative depth coefficient), the donor sums differ from those of
  the floored library and equal the unfloored oracle of L3. Teeth: the test
  first asserts that at least one entry is below 0.1.
  **Oracle:** `[oracle]` as L3.
- **L5.** The case-control column is excluded by name, not by position:
  moving the column to the first or last position of `covariates` and
  `z_mat` leaves the sums unchanged.
  **Oracle:** `[invariant]` column order.
- **L6.** `covariates` and `z_mat` are matched by column name: permuting the
  columns of `z_mat` alone leaves the result unchanged, and a column present
  in one and not the other is an error naming it.
  **Oracle:** `[invariant]`; the error by `expect_error(regexp = )`.
- **L7. [DECISION]** A case-control name that is a substring of another
  column (`CC` and `CC_batch`) must exclude one column. The rule file uses
  `setdiff()` on names, which is exact; the test pins that the port does not
  introduce `grep()`.
  **Oracle:** `[invariant]` the result equals the one with the other column
  renamed.

## §3 — Donor summaries (`.summarize_donors()`)

**Proposed contract.** Returns donors x genes matrices `count_sum` and
`library_sum`, and `log_mat = log((count_sum + 0.5) / library_sum)`, with
rows named by donor in a documented order and columns by gene.

- **S1.** `count_sum` and `library_sum` equal an explicit loop over donors.
  **Oracle:** `[oracle]` `for` loop with `colSums()` on each donor's rows.
- **S2.** Dense and sparse `dat` give identical summaries (P5).
  **Oracle:** `[invariant]` storage.
- **S3.** The half count: a donor with no count for a gene has
  `log_mat = log(0.5 / L)`; a donor with one has `log(1.5 / L)`.
  **Oracle:** `[oracle]` closed form on a 2 x 2 hand-built input.
- **S4.** `individual_vec` as factor, as character, and as a factor with an
  unused level gives the same rows; no row is created for the unused level.
  **Oracle:** `[invariant]`. **[verified: holds]** in the rule file for a
  factor with an unused level and reversed levels.
- **S5.** Cells of a donor that is in neither arm vector are left out (A8),
  and the result equals that of the object subset to the tested donors.
  **Oracle:** `[invariant]` subsetting.
- **S6.** `NA` in `individual_vec` is an error, not a silently dropped cell
  (`rowsum()` makes an `NA` group).
  **Oracle:** `expect_error(regexp = )`.
- **S7.** A donor with one cell is summarized like any other (the rule
  weights by expected count, so there is no reason to refuse it; the cohort
  check of A8 decides whether it is allowed at all).
  **Oracle:** `[oracle]` as S1. **[verified: holds]** the rule file runs.

## §4 — The donor-level design (`.donor_design()`)

**Proposed contract.** A donors x q matrix: intercept, arm (1 for case),
then every covariate that is constant within each tested donor, with
dependent columns removed and the kept names recorded.

- **G1.** A covariate constant within donors enters; one that varies within
  a donor (a cell-level covariate such as `Log_UMI` or percent
  mitochondrial) does not.
  **Oracle:** `[oracle]` hand-built 6-donor input with one of each.
- **G2.** The tolerance of P3: a column constant up to `1e-12` relative
  noise enters; one that varies by 1% within a donor does not.
  **Oracle:** `[oracle]` hand-built.
- **G3.** The intercept and arm columns of `covariates` itself do not appear
  twice, whatever their position or name (`Intercept`, the case-control
  column), and whether or not `covariates` has an intercept
  (`bool_intercept = FALSE` fits exist).
  **Oracle:** `[invariant]` `qr(D)$rank == ncol(D)`, and the first two
  columns are the constant and the arm.
- **G4. [DECISION]** Dependent or nearly dependent donor covariates (P13):
  two one-hot columns of a factor that sum to the intercept, and a covariate
  equal to the arm plus `1e-9` noise. Current behaviour: exact dependence is
  dropped by pivoting; near dependence is kept and inflates the arm's
  variance factor. Options: (a) keep that; (b) stop when the arm is within
  `tol` of the span of the other columns, since then the fold change is not
  identified. Recommend (b), with the dropped names recorded for exact
  dependence.
  **Oracle:** `[oracle]` the fit on the full design equals the fit on the
  design with the redundant column removed by hand.
- **G5.** A factor covariate with a level carried by one donor only gives a
  column that fits that donor exactly; the donor then contributes nothing
  to the arm coefficient, and the residual df drop by one. The test asserts
  the df and that the arm coefficient equals the fit without that donor.
  **Oracle:** `[invariant]`.
- **G6.** The arm comes from the recorded individuals (P4): a cell whose
  arm disagrees with its donor's recorded arm is an error naming the donor.
  **Oracle:** `expect_error(regexp = )`.
- **G7.** The row order of `D` matches the row order of the donor summaries
  when donors are named so that sort order differs from appearance order
  (`d10` before `d2`).
  **Oracle:** `[invariant]` the fold change is unchanged under renaming the
  donors.

## §5 — The variance model and the weighted regression (`.donor_wls()`)

**Proposed contract.** Ordinary least squares of `log_mat` on `D`; each
donor's median residual over genes removed from its row; least squares
again; `(tau^2, phi)` by least squares of the rescaled squared residuals on
`1 / mu` over all donors and genes, each clamped at zero; weights
`1 / (tau^2 + phi / mu)`; per gene the weighted least squares arm
coefficient, `a_g = [(D' W_g D)^-1]_arm` and the weighted residual variance
on `n - q` degrees of freedom.

- **W1.** Stage by stage against the rule file's intermediate values: the
  port's worker returns the same `variance_coef`, weights, arm coefficients,
  `a_g` and residual variances as the rule file's body, re-run line by line
  in the test up to that stage.
  **Oracle:** `[oracle]` second implementation (the rule file).
- **W2.** Given the weights, the arm coefficient, its variance factor and
  the residual variance of each gene equal `stats::lm.wfit()`'s.
  **Oracle:** `[oracle]` `stats::lm.wfit(x = D, y = log_mat[, j], w = W[, j])`
  with `chol2inv(qr.R())` for the variance factor.
- **W3.** The degenerate case with an external oracle: two arms, no
  covariates, `phi` forced to zero (equal expected counts across donors), so
  the weights are constant. Then the arm coefficient is the difference of
  the arms' mean log donor means and `sqrt(a_g * S_g)` is the pooled
  two-sample standard error.
  **Oracle:** `[oracle]` `stats::t.test(var.equal = TRUE)$stderr` and
  `diff(tapply())`.
- **W4.** The median offset: adding a constant `c_d` to every gene of donor
  `d` in `log_mat` leaves the weights' inputs (the residuals after the
  median is removed) unchanged.
  **Oracle:** `[invariant]`. `[?]` Whether the *arm coefficient* is meant to
  be invariant too: the median is removed before the second least squares,
  so a donor-wide shift is taken out of the logFC as well, not only out of
  the variance. I read that as intended (the centring comment says the
  arm's share of such offsets "does not belong in the SE either"), but it
  means a global depth difference between arms that the library missed is
  removed twice, here and in the centring. Confirm.
- **W5.** The clamp (P12): on an input built so that the fitted slope is
  negative (squared residuals larger at high counts), `phi` is 0, the
  weights are constant and finite.
  **Oracle:** `[invariant]` weights constant; result equals unweighted
  least squares.
- **W6. [DECISION]** Both constants zero (every residual zero, as when
  donors equal the design's rank plus exact fit, or constant data): the
  weights are `Inf`. Recommend: stop with a message; it cannot be a real
  cohort.
  **Oracle:** `expect_error(regexp = )`.
- **W7.** The squared residuals are rescaled by `n / (n - q)` and the
  residual variance divides by `n - q`, not `n` (pitfall *population versus
  sample variance*): on W3's input `S_g` equals `stats::var()` pooled, to
  1e-10.
  **Oracle:** `[oracle]` as W3.
- **W8.** The weights are indexed donor by gene, not recycled: a test with
  a non-square donors x genes shape (7 x 5) where
  transposing the weight matrix would change the answer, against W2.
  **Oracle:** `[oracle]` `stats::lm.wfit()`.

## §6 — Variance moderation (`.trigamma_inverse()`, `.moderate_variance()`)

- **M1.** `.trigamma_inverse(x)` satisfies `trigamma(.) == x` to 1e-8
  relative for `x` in `10^(-6:4)`.
  **Oracle:** `[oracle]` `stats::uniroot()` on `trigamma(y) - x`.
- **M2.** `.trigamma_inverse()` at the ends: `x` of `1e-12` and `1e8`
  return finite positive values; `[?]` what it should do for `x <= 0`
  (unreachable from `.moderate_variance()`, which branches on `excess <= 0`
  first; assert, or leave undocumented).
  **Oracle:** `[oracle]` asymptotes `1 / x` and `1 / sqrt(x)`.
- **M3.** With a flat trend (every gene the same level, the spline forced to
  a constant), the moderated variances equal `limma::squeezeVar()`'s
  (`var.post`) and the prior degrees of freedom agree (A11).
  **Oracle:** `[oracle]` `limma::squeezeVar(var, df)`. `[?]` The two differ
  by design in how the trend is fitted (`limma` uses `fitFDist` on a spline
  of its own), so the comparison is exact only for the flat case; I plan to
  assert agreement to 5% there and not at all with a trend.
- **M4.** The branch `excess <= 0` (no spread beyond sampling noise): every
  gene gets the trend, the result does not depend on the gene's own
  variance. Built by handing in variances that are all equal.
  **Oracle:** `[invariant]` output constant when the input is constant.
  Pitfall *a branch that has never executed*.
- **M5.** Shrinkage is between the gene's variance and the prior: for every
  gene `min(s_g^2, s0_g^2) <= moderated <= max(...)`.
  **Oracle:** `[invariant]`.
- **M6. [DECISION]** A gene with a zero or non-finite residual variance is
  left out of the trend fit (`idx`) and then given
  `(d0 * s0^2 + df * var) / (d0 + df)` with its own `var`, so a non-finite
  `var` gives a non-finite SE and a zero `var` gives the prior scaled by
  `d0 / (d0 + df)`. Current behaviour: as described, no warning. Recommend:
  zero is kept as is (it is a legitimate, if unlikely, value); non-finite
  becomes `NA` in both outputs with a warning that counts the genes.
  **Oracle:** `[oracle]` closed form for the zero case.
- **M7.** `smooth.spline()`'s smoothing parameter is chosen by generalized
  cross-validation, which is deterministic but can sit on a flat criterion.
  The test measures amplification: `covariate_vec` perturbed by `1e-9`
  changes the moderated variances by less than `1e-6` relative on the
  fixture.
  **Oracle:** `[invariant]` continuity. Pitfall *the fixture sits on a
  numerical coin flip*. **[verified: holds]** in the rule file, permuting
  the cells changes `log2fc` by 2e-11 and the SE by 2e-10, which is the size
  this test would see.
- **M8.** Ties in `covariate_vec` (genes with identical mean fitted value,
  as two all-equal genes have): `smooth.spline()` collapses ties with
  weights; the output has one value per gene, in gene order.
  **Oracle:** `[invariant]` length and names; two identical genes get
  identical output.

## §7 — Centring

**Proposed contract.** `z_g = lfc_g / se_g`; `d0` is the mean of the
empirical null fitted by `multtest()` to the finite `z`; every gene's
reported logFC is `lfc_g - d0 * median(se)`; the SE is not changed.

- **C1.** The shift is one number, equal to `null_mean * median(se)` with
  the median over the genes that entered the null fit, and the SEs equal the
  uncentred ones.
  **Oracle:** `[oracle]` `multtest()` called in the test on the uncentred
  `z` returned by the worker.
- **C2.** The shift and `multtest()`'s `method` are stored (A5), so a user
  can undo the centring: `log2fc_vec + shift` equals the uncentred
  coefficient over `log(2)`.
  **Oracle:** `[invariant]`.
- **C3. [DECISION]** Fewer genes than `multtest()` can fit a null to (it
  falls back with a warning under about 40). Options: (a) centre with the
  fallback's estimate and let the warning through; (b) no centring below a
  stated gene count, `shift = 0`, with a warning. Recommend (b); `[?]`
  the gene count, which should be the one `multtest()`'s own fallback uses.
- **C4. [?]** The median of the SE over which genes: the rule file takes
  `stats::median(se_vec)` over all genes, the non-finite included (so one
  `NaN` SE makes the shift `NA` for every gene), while the null is fitted to
  the finite `z` only. With P1(a) there are `NA` genes by design, so the
  port must choose; I propose the median over the same finite set and will
  test that an `NA` gene does not turn the shift into `NA`.
- **C5.** A cohort where every gene is null and a constant `c` is added to
  the log donor means of the case donors (a depth error between arms): the
  centred logFC has median within `0.5 * median(se)` of zero while the
  uncentred one is near `c / log(2)`.
  **Oracle:** `[invariant]` of the model (a shift common to all genes is
  not a fold change). Seeds: five, all must pass.
- **C6.** With a planted effect on 10% of the genes, the centring does not
  remove it: the mean centred logFC of the planted genes is within 3 SE of
  the truth. Teeth: the same test fails if the shift is replaced by the
  mean of all `z`.
  **Oracle:** `[oracle]` the generating truth, on the log scale the rule
  estimates (R4). **[verified: holds]** 20 donors, 500 genes, 10 with an
  effect of 1 nat: mean reported `log2fc` 1.431 against 1.443.

## §8 — The whole rule

- **R1.** The port's worker on a fitted `eSVD` object equals the rule file,
  sourced unedited from `autoresearch_lfcse/notes/` into its own
  environment and called on a view built from the same object with the
  unfloored library, gene by gene, to 1e-8 relative, on every input the
  rule file accepts (dense counts, at least 10 genes, no all-zero gene).
  **Oracle:** `[oracle]` second implementation. Note the path: the rule
  file is outside the tarball (`.Rbuildignore`d), so under `R CMD check`
  this test cannot find it. `[DECISION]`: (a) copy the rule file to
  `tests/testthat/assets/`-style location inside `tests/` as a frozen
  reference (about 190 lines of R, no binary); (b) skip under
  `R CMD check` and run under `devtools::test()` only. Recommend (a); a
  skip that CRAN's machines always take is a test that is not run.
- **R2.** R1 over a grid, not at one setting: `k` in {2, 5}, with and
  without donor covariates, with a cell-level covariate, balanced and 3:9
  arms, 6 and 20 donors (pitfall *equivalence at the defaults only*).
  **Oracle:** as R1.
- **R3.** Null calibration: on five simulated null cohorts (20 donors, 300
  genes, donor-level log-normal variation), the SD of `log2fc / se` over
  genes lies in [0.85, 1.15].
  **Oracle:** `[oracle]` the generating model. **[verified: holds]** one
  cohort: 0.978. The interval is the estimator's, not a tight tolerance
  (pitfall *recovery tolerance that belongs to the estimator*); the five
  seeds are fixed and listed.
- **R4. [?]** The estimand. The rule regresses the *log* of donor means, so
  it estimates the difference between arms of the mean log donor
  expression, which equals the log ratio of arm means only when the arms
  have the same donor-to-donor variance on the log scale. The deleted
  function documented a ratio of arithmetic means. Which one does the
  documentation of the port promise? I recommend documenting it as the
  difference of mean log donor expression (as `dreamlet` and `limma-voom`
  report) and saying so in `report_results()`; R3, C6 and R5 generate their
  truth on that scale.
- **R5.** A fixture with unequal donor variance between arms, where the two
  estimands differ by a known amount (`(s1^2 - s0^2) / 2` nats): the port
  recovers the difference of mean logs and not the log ratio of means.
  **Oracle:** `[oracle]` closed form of the log-normal mean. Pitfall *the
  truth is on the wrong parameterization*.
- **R6.** More cells per donor does not shrink the SE at the cell rate:
  quadrupling the cells of every donor (same donor effects) lowers the
  median SE by less than a factor of 1.3, where `1 / sqrt(4)` would be 2.
  **Oracle:** `[invariant]` of the model (the donor term `tau^2` does not
  depend on depth). Replaces the intent of the deleted T-LFC-07.
- **R7.** The function draws no random numbers: `.Random.seed` is unchanged
  by a call and two calls are identical.
  **Oracle:** `[invariant]`. **[verified: holds]** in the rule file
  (`multtest()` and `locfdr` included).
- **R8.** The output never contains `NaN` or `Inf`: over the grid of R2 plus
  the degenerate inputs of §0 that are not errors, every entry is finite or
  `NA_real_`, and `log2fc` and `se` are `NA` for the same genes.
  **Oracle:** `[invariant]`.
- **R9.** Names and order: both vectors carry the gene names in the order of
  `colnames(dat)`, and equal the result on gene-permuted input permuted
  back.
  **Oracle:** `[invariant]`. Note: this is an invariance the *model does
  not exactly have* for the pooled steps only through floating point; the
  tolerance is 1e-8, not identity.

## §9 — Wiring

- **X1.** `eSVD(bool_diet = FALSE)` and `eSVD(bool_diet = TRUE)` return the
  same `log2fc_vec`, `log2fc_se_vec` and `log2fc_list` (A3).
  **Oracle:** `[invariant]` two paths, to 1e-8.
- **X2.** `eSVD()`'s stored pair equals the exported function called on the
  non-diet object afterwards, and equals it called on the diet object with
  `seurat_obj` (A4).
  **Oracle:** `[invariant]`.
- **X3.** `eSVD_helper()` with all-zero genes: the reinserted genes are
  `NA` in both vectors, the others equal the fit without padding, and the
  vectors have the original gene order. Requires `pad_vector()` and
  `.remove_reinserted_genes()` to list the new names (both lists were
  emptied of the old ones on 2026-12-04).
  **Oracle:** `[invariant]`.
- **X4.** `report_results()`: `logFC` and `logFC_se` equal the stored
  vectors, by name and not by position (the test permutes the stored
  vector and expects an error or a correct join, per the port's contract);
  an object without the method stamp gives `NA` and one warning (A9).
  **Oracle:** `[invariant]`; `expect_warning(regexp = )`.
- **X5. [DECISION]** `recompute_pvalue()` at another cap changes the
  nuisance rate and the posterior. The fold change of the port reads
  neither, so it does not change. Options: (a) `recompute_pvalue()` leaves
  the pair untouched; (b) recomputes it anyway. Recommend (a), and the test
  asserts the pair is identical before and after.
  **Oracle:** `[invariant]`.
- **X6.** A rerun of the test step on a changed cohort refreshes
  `param$test_case_individuals` and `test_control_individuals` (the part of
  the deleted T-LFC-19 that was not about the fold change), and the port
  called afterwards uses the new cohort.
  **Oracle:** `[invariant]`; the fold change equals that of an object built
  on the changed cohort from the start.
- **X7.** The stepwise pipeline of the vignette (`initialize_esvd()` to
  `compute_pvalue()`, then the port) gives the same pair as `eSVD()` on the
  same input and settings.
  **Oracle:** `[invariant]`.
- **X8.** The port called before `compute_test_statistic()` (no recorded
  arm individuals): `[DECISION]` stop with a message naming the step to
  run, or derive the arms from `case_control` and `individual`. Recommend
  stop.
  **Oracle:** `expect_error(regexp = )`.
- **X9.** Every level of `verbose` (0, 1, 2) runs and prints through
  `print()` only at levels above 0.
  **Oracle:** `expect_silent()` at 0; `expect_output()` at 1.
- **X10.** Save and reload: the pair survives `saveRDS()` / `readRDS()` and
  the port gives the same answer on the reloaded non-diet object.
  **Oracle:** `[invariant]`.

## §10 — Invariances

- **I1.** Permuting the cells (all of `dat`, `covariates`, `individual`,
  `case_control`, `x_mat` together) leaves the pair unchanged to 1e-8.
  **Oracle:** `[invariant]`. **[verified: holds]** rule file, 2e-11.
- **I2.** Renaming the donors, including names whose sort order reverses
  (`d1..d12` to `z12..z1`), leaves the pair unchanged.
  **Oracle:** `[invariant]`.
- **I3.** `individual` as factor, character, integer; a factor with an
  unused level.
  **Oracle:** `[invariant]`. **[verified: holds]** rule file, factor with an
  unused level and reversed levels: difference 0.
- **I4.** Swapping the arms negates `log2fc_vec` (the centring included,
  since the null of `-z` has mean `-d0`) and leaves the SE unchanged, to
  1e-8.
  **Oracle:** `[invariant]`. **[verified: holds]** rule file: 2e-11 and
  3e-10. `[?]` `locfdr` bins `z` on a grid, so exact symmetry is not
  guaranteed in general; if a fixture shows more than 1e-6 the tolerance
  becomes a finding, not a relaxed test.
- **I5.** Multiplying the library by a constant (equivalently, adding a
  constant to the intercept's coefficient of every gene) leaves the pair
  unchanged.
  **Oracle:** `[invariant]`. **[verified: holds]** rule file, factor 7.
- **I6.** Multiplying one gene's library by a constant (adding to that
  gene's intercept coefficient) leaves that gene's fold change unchanged;
  its SE may change through the trend (the gene's level moves), so only the
  fold change is asserted.
  **Oracle:** `[invariant]`.
- **I7.** Adding a constant to the log library of every cell of the *case*
  donors changes the uncentred coefficient by that constant for every gene
  and leaves the centred fold change unchanged up to the null fit (C5).
  **Oracle:** `[invariant]`.
- **I8.** Case-control coded as 0/1 numeric, as a two-level factor with
  either level first, and as character labels: the sign of `log2fc_vec`
  follows `case_control_levels` (case over control), as documented for
  `eSVD()`.
  **Oracle:** `[invariant]` plus one hand-built gene whose case donors have
  ten times the counts, asserting `log2fc > 0`.
- **I9.** Named versus unnamed `individual` and `case_control` vectors on
  the object; rownames of `covariates` in a different order from `dat`'s
  are an error, not a silent positional match.
  **Oracle:** `expect_error(regexp = )`.

---

## § Pitfalls coverage

One row per entry of `references/pitfalls.md`, in file order (99 bullets and
17 regime rows).

| Pitfall | Covered by, or why it cannot apply |
|---|---|
| The fixture may not generate from the model | R3, C6: the fixture is a new generator written for these tests (donor-level log-normal means, Poisson counts, known library), checked by R3 before any recovery test is trusted |
| The fixture generates from a neighbouring model | R4, R5: the truth is generated on the log-donor-mean scale the rule estimates |
| The truth is on the wrong parameterization | R4, R5 |
| Generation and estimation disagree on a fixed quantity | L1, L2: the library columns of generation and of the port are stated and compared |
| A stored fitted object is a test reading its own answer back | No stored object: fixtures are built in `helper-fixtures.R` and cached per run; R1's reference is code, not numbers |
| The fixture is aligned | I1, I2, G7, L5, L6 |
| The fixture is small in the wrong dimension | P6, C3, R2 (10 to 300 genes; 6 and 20 donors) |
| The fixture is below a dependency's working range | P6 (`smooth.spline()` needs 4 distinct x), C3 (`locfdr` under about 40 genes) |
| The fixture sits on a numerical coin flip | M7 |
| The fixture is benign | P1, P2, S3, S7, M6, R8 |
| A degenerate column by chance under the seed | L4 and M4 assert their precondition (an entry below 0.1; equal variances) before the test proper |
| A dependency rewrites names | X2: Seurat rewrites `gene_1` to `gene-1` (open item 11 of `CLAUDE_kevin.md`); the diet rebuild is compared by `.get_counts_and_covariates()` |
| Positional indexing of `levels()` | I8, S4 |
| Characterization numbers computed against a fixture later found wrong are wrong | No characterization numbers are planned; every expected value is recomputed in the test |
| Never calls the package | Phase 3 re-read of each body; W2, W3, M1 call the port's helper and an external function |
| The name promises what the body does not check | Phase 3 re-read |
| A branch that asserts nothing | S6, G6, W6, X8 assert the message with `regexp =` |
| A tautology | Phase 3 re-read; R1 compares two implementations, not one with itself |
| A local helper shadowing the package function | R1 sources the rule file into `new.env()`, never the test's global environment (the rule file defines `.donor_design()` and `.moderate_variance()` under the names the port may use) |
| Pinning the bug | No `[snapshot]` bullets in this plan; P1 to P11 are decided before a test is written |
| An impossible assertion | I4, I1, R9 use 1e-8, the measured size being 2e-11 |
| A skip counted as a pass | R1 (the rule file's location), A11 (`limma`); the suite is run with `NOT_CRAN=true` and the skip count reported |
| Signed cancellation | Every comparison is `expect_equal()` element-wise; C5 asserts the median and also the per-gene SE equality |
| An absolute tolerance on a small quantity | Relative tolerances throughout (SEs are 0.05 to 3) |
| Equivalence at the defaults only | R2, X1 over `bool_diet` and `k` |
| An invariance the model does not have | I6 (SE not invariant), R9 (pooled steps), I4 (`locfdr` grid): each stated at the bullet |
| A warning that escapes a test | P11, C3, X4: every intended warning asserted with `regexp =`; the suite's warning count stays 0 |
| A saturating heuristic | W5, W6 (the clamp at zero); M4 (the `excess <= 0` branch) |
| `all()` of an empty comparison | G1: the test asserts the number of kept columns, not only `all()` over them |
| Distinctness where width is the property | Does not apply: no restarts or grids in the rule |
| Per-fold agreement on benign data | Does not apply: no folds |
| `%in%` hides `NA` | S6 (`NA` donors), S5 |
| The seed that happens to pass | R3, C5: five listed seeds, all must pass |
| A fallback chain that swallows its own trigger | P11, C3: `multtest()`'s three-stage fallback under `suppressWarnings()` |
| `tryCatch()` on warnings | P11 |
| An argument accepted and never read | X9 (`verbose`), A4 (`seurat_obj` ignored when counts are present: asserted) |
| A wrapper default that overrides the disabling value | A3, X1: `eSVD()` passes nothing to the port that the port's own default would not |
| A user string used as a pattern | L7 |
| The design built from everything in the metadata | G1, G4, G5: the design takes every donor-constant column of `covariates`, including a one-hot batch column carried by one donor |
| A dependency's default slot | X2: the diet rebuild names the assay and layer through `.get_counts_and_covariates()` (existing tests) |
| A formula interface on a design matrix | Does not apply: no formula interface; W2 uses `lm.wfit()` on the matrix |
| Rank deficiency warned about and then used | G4, P13 |
| A type that depends on the data | R8, P9: the return is two named numeric vectors whatever the input; one gene, or all genes `NA`, included |
| A dependency's return object indexed by position | C1: `multtest()`'s list is read by name; M-series: `stats::predict(spline)$y` by name |
| A failed step that looks converged | M2: `.trigamma_inverse()` runs 50 Newton steps and returns its last value with no signal if it did not converge; the test asserts the residual |
| A warning raised from inside compiled code | Does not apply: the port is R only |
| Two implementations with different defaults | X1, X7 |
| A branch that has never executed | M4, W5, X9, the diet branch of A4 |
| A method assumed on the input | P5, S2 (`rowsum()` on a `dgCMatrix`) |
| Indexing a named vector by a factor | I3, S4: the donor's arm and library sums are looked up by `as.character()` |
| Positional matching with no check | I9, X4, G7 |
| Silent intersection | S5, L6, I9 |
| An unvalidated response | P1, P10; negative or non-integer counts: `[?]` see D1 below |
| `x[-integer(0)]` is `x[integer(0)]` | L5, G3: the excluded columns are selected by name (`setdiff()`), never by negative index; a design with no case-control column among `covariates` is tested |
| `pmin()` clamps out-of-range indices | Does not apply: no index arithmetic |
| Small mechanical traps of the language | Phase 3 grep of the new file for `1:`, missing `drop = FALSE` (one donor covariate, one gene), `T`/`F`, scalar `&`; R8 with a single donor-level covariate |
| Tail probabilities composed outside log space | Applies only if A6(b) is taken; then the Wald p-value goes through `.two_sided_log_pvalue()` |
| A reported quantity that underflows what was computed | L3, P10: `exp()` of the linear predictor underflowing to 0 or overflowing to `Inf` |
| An arbitrary-precision dependency on plain doubles | Does not apply |
| A bracket whose bound is a data quantity | M1 (the oracle's `uniroot()` bracket is fixed, wide, and asserted to contain the root) |
| A commented-out equivalence test is a finding | None found in the remaining test files for this scope |
| An optimizer free on a bounded parameter | W5: `tau^2`, `phi` clamped at zero |
| A fallback estimator with no measured bias | M4 (trend only), C3 (no centring): each fallback's output is compared with the main path on an input where both are valid |
| Population versus sample variance | W7 |
| Non-determinism from a dependency's RNG | R7 |
| Catastrophic cancellation in a one-pass variance | W1: `mean(sq) - slope * mean(1/mu)` on a fixture with large counts, against a two-pass least squares (`stats::lm.fit()`) |
| Recovery tolerance that belongs to the estimator | R3, C6 |
| A `NaN` gradient is invisible to BFGS | Does not apply: no `optim()` |
| A two-tiered objective guard is deliberate | Does not apply |
| A heuristic derived at one `p` and used at another | P6, C3, R2 across gene counts; the 3-SE and spline defaults were tuned on banks of 200 to 2000 genes |
| Ties and endpoints | M8 |
| Effective sample size | R6, W7: the unit is the donor |
| Two floors on the cohort | P7, P8, A8 |
| A guard that counts the wrong thing | P7: residual df count donors less the design's rank, not donors per arm |
| Power thresholds versus correctness thresholds | P6, P7, C3: each minimum is stated as the point below which the number is wrong or undefined |
| Filter order | S5, X3 |
| Removing a degenerate feature changes the fit of the others | P2 |
| Multiple testing on the analyzed set only | C4, X3: the null and the median SE are over analyzed genes; padded genes are `NA` |
| One predicate per definition | P8, A8 (`.check_cohort_is_testable()`), P1 (all-zero, `.which_all_zero()`) |
| The wrapper filters, the pipeline refuses | P1, X3, X7: `eSVD_helper()` removes all-zero genes, `eSVD()` and the port must agree on what happens without it |
| The degenerate case that makes an external oracle | W3, M3 |
| A fix that removes a cap exposes what the cap was hiding | L4: removing the floor at 0.1 exposes very small libraries; P10 and the sweep of Phase 4 look for the genes whose SE the floor was holding down |
| Aggregation by position | S1, G7 |
| Scales | R4, C2, A5: natural log inside, log2 reported, the shift stored in log2 |
| Seeding policy | R7: no seed argument is needed because nothing is drawn; asserted |
| the opposite convention | I8 (case over control) |
| a scope the code narrows | L1, G1: "adjusts for the covariates" where cell-level covariates enter the library only |
| a guard stated in one parameterization and coded in another | P3 (constant within donor), P7 |
| the wrong verb for a real property | R4: the roxygen must not say "ratio of means" |
| a default that cannot run | X9, A4: every default argument of the port is exercised by X1 |
| Every rename and every new guard has call sites elsewhere | P0 blast radius; A9 |
| `tryCatch(error = function(e) NULL)` in a caller turns a new guard into an empty result | The study scripts' `.run_rule()` wraps rules in `tryCatch()`; the package has no such caller of the port. Phase 4 greps for one |
| A new guard can kill an existing caller's escape hatch | P8: `min_cells_per_individual = 0` is the existing escape hatch of the cohort check and must keep working for the port |
| Documentation that recommends the broken input | P1: the vignette `eSVD2.Rmd` and `?eSVD` examples are run through the port in Phase 5 |
| An existing weak assertion is a finding | `test_report_results.R` l.26 and `test_nuisance_cap.R` l.687 assert the column names only; after the port X4 asserts the values |
| Two byte-identical copies of a helper | The rule file's `.trigamma_inverse()`, `.moderate_variance()`, `.donor_design()` exist in six rule files outside `R/`; one copy goes in `R/` |
| Dead helpers called only from tests | `.compute_mixture_gaussian_variance()` is still used by the statistic; nothing was orphaned by the deletion (grep on 2026-12-04) |
| Dead branches | M4, W5 |
| Zero coverage on a whole file | The new file is covered by §2 to §8 |
| Regime: Dimension | R2, P6 |
| Regime: Dependency range | P6, C3 |
| Regime: Imbalance | Phase 5: one donor carrying half the cells; one donor with a tenth of the depth (the Green outlying-donor case, A7) |
| Regime: Alignment | I1, I2, G7 |
| Regime: Missingness | S6, S5, P1 |
| Regime: Naming | I3, I9, L7 |
| Regime: Storage | P5, S2 |
| Regime: Options | X9, X1 |
| Regime: Defaults | X1, X7 |
| Regime: Saturation | W5, M4 |
| Regime: Scale | I5, L4, P10 |
| Regime: Perturbation | M7 |
| Regime: Degenerate sizes | P6, P7, P8, S7 |
| Regime: Serialization | X10 |
| Regime: The documented input | Phase 5 |
| Regime: The long-form docs | Phase 5: `eSVD2.Rmd` rebuilt and read; `asd.Rmd` needs its section rewritten |
| Regime: A second machine | Phase 5: R1's path to the rule file; Windows and Linux checks are open item 17 |

## Further decisions that belong to no one function

- **D1. [?]** Non-integer or negative counts. The rule adds half a count and
  takes a logarithm; a negative donor sum below -0.5 gives `NaN`. Does the
  port assert non-negative counts, as `initialize_esvd()` may already do
  upstream? I did not trace that check.
- **D2. [DECISION]** The half count attenuates genes with more than 95%
  zeros (slope against the truth measured in the 2026-11-12 report). Ported
  as measured, with a sentence in the roxygen; no change. Confirm.
- **D3. [DECISION]** The old tests' three slow statistical tests
  (T-LFC-15 to -17: bootstrap over donors, planted effect, refitted
  cohorts) are not rewritten. R3, C6 and R6 replace them on a direct
  generator with no eSVD fit, so they run in seconds. Confirm that no
  test of the port needs a refit across cohorts.
- **D4. [?]** `vignettes/articles/asd.Rmd`: rewrite the fold-change section
  for the new pair in Phase 4, which needs the 2024 ASD fit rerun, or leave
  the article without one?

## Out of declared scope

- The p-value pipeline, the posterior and the nuisance rate (unchanged).
- A Wald p-value from the pair (A6) and the outlying-donor switch (A7),
  unless decided in.
- The rules not chosen, and the autoresearch harnesses.
- Windows and Linux checks (open item 17 of `CLAUDE_kevin.md`).

## Suggested sequencing

1. Answer §1 (A1 to A11) and the P decisions; they fix the function's
   signature and what an error is.
2. Answer R4 (the estimand) and W4, C4, which fix what the recovery tests
   assert.
3. Phase 3, cheap first: §2 and §3 (oracles by loop), §6 (`uniroot`,
   `limma`), §5 (`lm.wfit`, `t.test`), then R1 and R2, then §10, then §9.
4. Phase 4 builds the function to the red set; Phase 5 runs the regime rows.

## § Open questions

Resolved before this file was written (asked on 2026-12-04):

- `report_results()` until the port lands: `[[kevin: Keep both columns as
  NA]]`. Done; cost: `asd.Rmd`'s volcano chunks draw nothing until the port.
- `case_var` / `control_var`: `[[kevin: If these are needed to compute the
  original eSVD's p-value, then keep them. However, if they don't impact the
  p-value calculation, then please remove them.]]` Removed: nothing read the
  stored vectors (`.compute_df()` and `compute_test_per_gene()` recompute the
  arm variances). Cost: open item 20 of `CLAUDE_kevin.md` (`.compute_df()`
  could read the stored variances) no longer applies.

Still open: every `[DECISION]` and `[?]` above.
