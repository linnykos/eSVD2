# Changelog

## eSVD2 1.3.0

### The log2 fold change and its standard error are computed again

- **New function
  [`compute_log_fold_change()`](https://linnykos.github.io/eSVD2/reference/compute_log_fold_change.md).**
  It adds `log2fc_vec` and `log2fc_se_vec` to an `eSVD` object: for
  every gene, a covariate-adjusted log2 fold change (case over control)
  and its standard error. Counts and fitted library sizes are summed
  within each tested individual; the log of (count sum plus one half)
  over the library sum is regressed, gene by gene, on a constant, the
  case indicator and every covariate that is constant within an
  individual, by weighted least squares with weights from a variance
  model `tau^2 + phi / mu` pooled over genes; the residual variance is
  moderated toward a trend in the gene’s level (Smyth, 2004); and the
  fold changes are centred on the empirical null that
  [`multtest()`](https://linnykos.github.io/eSVD2/reference/multtest.md)
  fits to their ratios to the standard errors. The library is the one
  the posterior used, except that it is not floored at `library_min`.
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) and
  [`eSVD_helper()`](https://linnykos.github.io/eSVD2/reference/eSVD_helper.md)
  call the function at the end of both of their routes; a stage-by-stage
  analysis calls it after
  [`compute_pvalue()`](https://linnykos.github.io/eSVD2/reference/compute_pvalue.md).
  `param` records `log2fc_shift`, `log2fc_null_method`,
  `log2fc_design_kept` and `log2fc_design_dropped`.
- **The pair and the p-value are two different estimators.** The p-value
  is still the posterior-based one (Gamma-Poisson posterior, Welch
  statistic on the individuals’ posterior means). The fold change and
  its standard error are Wald-like quantities from a regression of log
  expression. `logFC / logFC_se` is not the statistic behind `pvalue`,
  the two can disagree on a gene, and the package derives and stores no
  p-value from the pair. The fold change estimates the difference
  between the arms of the mean *log* expression of an individual, which
  is not the log ratio of the arms’ mean expression. The half count
  attenuates the fold change of a gene with more than about 95% zeros.
- [`report_results()`](https://linnykos.github.io/eSVD2/reference/report_results.md)
  fills `logFC` and `logFC_se` from the two vectors, matched to the
  genes by name. They were `NA` placeholders in 1.2.0.
  [`recompute_pvalue()`](https://linnykos.github.io/eSVD2/reference/recompute_pvalue.md)
  leaves the pair as it is: the pair does not depend on the nuisance
  rate or its cap.

### Changes that can affect existing code

- **[`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md)
  refuses two more inputs, before any fitting**, because
  [`compute_log_fold_change()`](https://linnykos.github.io/eSVD2/reference/compute_log_fold_change.md)
  could not give a fold change for them after the fit: fewer than 10
  genes, and a cohort with no more individuals than the columns of the
  individual-level design (a constant, the case indicator, and each
  covariate that is constant within an individual and not a combination
  of the others). Four individuals with two such covariates ran in 1.2.0
  and are an error now.
  [`eSVD_helper()`](https://linnykos.github.io/eSVD2/reference/eSVD_helper.md)
  passes the error on.
- **A missing value in a categorical variable is an error** in
  [`format_covariates()`](https://linnykos.github.io/eSVD2/reference/format_covariates.md),
  and so in
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) and
  [`eSVD_helper()`](https://linnykos.github.io/eSVD2/reference/eSVD_helper.md),
  before any fitting. Such a cell was given the indicators of the
  reference level and fitted as one of its cells, without a word; a
  missing numerical covariate already stopped. The message names each
  variable and its number of missing cells. Remove those cells, or give
  the missing category a level of its own. Results fitted earlier on
  such metadata should be rerun.
- **[`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) on
  fewer than 50 genes warns** that the fold changes are reported
  uncentred (`param$log2fc_shift` is 0 and `param$log2fc_null_method` is
  `"none"`). Code that turns warnings into errors stops on a toy data
  set that ran silently in 1.2.0.
- **A donor-level covariate that is nearly a combination of the
  intercept, the arm and the covariates before it is dropped from the
  fold change’s design with a warning** (it stays in the eSVD fit and in
  the library). The fold change is then not adjusted for it.
- **[`initialize_esvd()`](https://linnykos.github.io/eSVD2/reference/initialize_esvd.md)
  stops on a negative count**, with the number of negative entries. Such
  input already stopped, inside `glmnet`, with a message that did not
  say how many; code that matched the old message no longer matches.
- **[`initialize_esvd()`](https://linnykos.github.io/eSVD2/reference/initialize_esvd.md)
  stops on a count that is not a whole number**, with the number of such
  entries. Non-integer input (ambient-corrected or otherwise adjusted
  counts) ran silently in 1.2.0 and is an error now; the model is
  Poisson given the rate.
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) and
  [`eSVD_helper()`](https://linnykos.github.io/eSVD2/reference/eSVD_helper.md)
  reach the same stop. The check is exact: a count of `3 + 1e-12`, which
  `expm1(log1p(x))` can give, is refused too. The message gives the
  largest distance of an entry from a whole number, and
  [`round()`](https://rdrr.io/r/base/Round.html) repairs such a matrix.
- **[`initialize_esvd()`](https://linnykos.github.io/eSVD2/reference/initialize_esvd.md)
  stops when `covariates`, `metadata_individual` or
  `metadata_case_control` is named by the cells of `dat` in another
  order.** The three are read by position, so such input gave the cells
  the wrong covariates, individuals or arms in every later step,
  p-values included, without a word. Names that are not the cell names
  are ignored, as before.
- **[`compute_test_statistic()`](https://linnykos.github.io/eSVD2/reference/compute_test_statistic.md)
  and
  [`compute_test_per_gene()`](https://linnykos.github.io/eSVD2/reference/compute_test_per_gene.md)
  remove the log fold change from the object**, with its entries in
  `param`. It belongs to the earlier test, and after a change of the
  arms
  [`report_results()`](https://linnykos.github.io/eSVD2/reference/report_results.md)
  would put the old fold change beside the new p-value. The two columns
  are `NA` until
  [`compute_log_fold_change()`](https://linnykos.github.io/eSVD2/reference/compute_log_fold_change.md)
  is run again.
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) and
  [`eSVD_helper()`](https://linnykos.github.io/eSVD2/reference/eSVD_helper.md)
  run it themselves.
  [`recompute_pvalue()`](https://linnykos.github.io/eSVD2/reference/recompute_pvalue.md)
  keeps the pair, unless the arms were changed since the last test; it
  then removes the pair with a warning.
- **[`initialize_esvd()`](https://linnykos.github.io/eSVD2/reference/initialize_esvd.md)
  stops on a count matrix whose genes are not named uniquely**: no
  column names, a missing or empty name, or a name used by two columns
  (the message lists them). All three ran in 1.2.0. With a duplicated
  name every step up to
  [`compute_pvalue()`](https://linnykos.github.io/eSVD2/reference/compute_pvalue.md)
  worked by position and
  [`compute_log_fold_change()`](https://linnykos.github.io/eSVD2/reference/compute_log_fold_change.md)
  then stored its pair by name, so the first of the two genes received
  the second one’s fold change and the second was `NA`. A Seurat object
  cannot hold duplicated gene names, so only a stage-by-stage analysis
  is affected.
- [`compute_log_fold_change()`](https://linnykos.github.io/eSVD2/reference/compute_log_fold_change.md)
  stops when the arms recorded by the test step no longer agree with the
  object: a cell of a tested individual whose `case_control` entry was
  changed, or a tested individual with no cell left. Rerun
  [`compute_test_statistic()`](https://linnykos.github.io/eSVD2/reference/compute_test_statistic.md)
  after editing either.
- **[`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) does
  not lose a fit to the fold change.** The fold change is the last step
  and has stops that no check before the fit can make (a summed library
  size that is zero or not finite, a variance model with no positive
  part, too few distinct gene levels for the trend). When
  [`compute_log_fold_change()`](https://linnykos.github.io/eSVD2/reference/compute_log_fold_change.md)
  stops inside
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md),
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) warns
  with the step’s message and returns the fit and its p-values with
  `log2fc_vec` and `log2fc_se_vec` `NA` for every gene. The message is
  kept as `param$log2fc_error`, the only `log2fc_*` entry of `param` in
  that case, and a later successful
  [`compute_log_fold_change()`](https://linnykos.github.io/eSVD2/reference/compute_log_fold_change.md)
  on the object removes it. Code that reads `param$log2fc_shift` after
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) finds
  `NULL` in that case.
  [`compute_log_fold_change()`](https://linnykos.github.io/eSVD2/reference/compute_log_fold_change.md)
  called directly still stops. Under `options(warn = 2)` the warning is
  an error and
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) returns
  nothing; `intermediate_save` is now written once more after the
  p-values and before the fold change, so the file holds the fit and its
  p-values. If that last save itself fails,
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) warns
  and goes on; a failure of an earlier save is still an error.
- **[`compute_log_fold_change()`](https://linnykos.github.io/eSVD2/reference/compute_log_fold_change.md)
  warns when a covariate is adjusted for nowhere in the fold change.**
  With `bool_covariates_as_library = FALSE` the library is the
  sequencing depth alone, and the individual-level design takes only
  covariates that are constant within an individual, so a covariate that
  varies within individuals is in neither. The warning names such
  covariates. The default (`TRUE`) puts every covariate in the library
  and does not warn.
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) gives
  this warning once, before the fit.
- [`report_results()`](https://linnykos.github.io/eSVD2/reference/report_results.md)
  stops with a message that names the vector when `log2fc_vec` or
  `log2fc_se_vec` has no names or names other genes (it stopped before,
  with a bare [`stopifnot()`](https://rdrr.io/r/base/stopifnot.html)
  message).
- [`compute_log_fold_change()`](https://linnykos.github.io/eSVD2/reference/compute_log_fold_change.md)
  stops, with a message that says so, on an object with no named
  case-control column
  ([`initialize_esvd()`](https://linnykos.github.io/eSVD2/reference/initialize_esvd.md)
  called with `case_control_variable = NULL` and
  `metadata_case_control`). The p-value steps still run on such an
  object.
- An object saved by 1.2.0 or by a development version may carry
  `log2fc_vec` and `log2fc_se_vec` from the delta-method estimator that
  1.2.0 removed.
  [`report_results()`](https://linnykos.github.io/eSVD2/reference/report_results.md)
  now reads those names, so it reports the old numbers for such an
  object until
  [`compute_log_fold_change()`](https://linnykos.github.io/eSVD2/reference/compute_log_fold_change.md)
  is run on it (with `seurat_obj` for an object that has no counts). No
  code asks which version made an object.
- ‘limma’ is suggested: two tests compare the variance moderation with
  [`limma::squeezeVar()`](https://rdrr.io/pkg/limma/man/squeezeVar.html)
  and skip without it.

## eSVD2 1.2.0

The first version intended for CRAN. Everything below is relative to
1.0.1.07, the version on the `master` branch from April 2026 and the
last one installed from GitHub. The development versions 1.0.2 and 1.1.0
in between were never released; their changes are folded in here.

### Results differ from 1.0.1.07

Every analysis gives different statistics, p-values and fold changes,
for all genes. The reasons, from largest to smallest effect:

- **The nuisance rate is capped.**
  [`estimate_nuisance()`](https://linnykos.github.io/eSVD2/reference/estimate_nuisance.md)
  bounds each gene’s Gamma rate (the reciprocal of the over-dispersion)
  at `cap_multiplier` times the median of the gene’s library size, with
  `cap_multiplier = 10` by default, and floors it at `min_val` times the
  same median. A gene whose counts are no more variable than a Poisson
  has no finite maximum-likelihood rate; 1.0.1.07 gave such a gene the
  largest library size (see the next item), its posterior followed the
  fit, and its statistic was inflated. The cap is a calibration device,
  and the documentation says so. `cap_multiplier = Inf` removes it.
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) and
  [`eSVD_helper()`](https://linnykos.github.io/eSVD2/reference/eSVD_helper.md)
  take the new argument `cap_multiplier`.
- **The rate is now the maximum-likelihood estimate.** `gamma_rate()`
  truncated its search at the largest library size of the gene and
  returned that bound as if it were the estimate whenever the true
  maximizer lay above it. The bracket now grows until the maximizer is
  inside it.
- **A degraded empirical null is no longer silent.** Welch statistics
  are mapped to Gaussian statistics on the log scale, so one strongly
  up-regulated gene no longer produces an infinite statistic that pushed
  `locfdr` onto its crudest fallback for the whole data set.
  [`multtest()`](https://linnykos.github.io/eSVD2/reference/multtest.md)
  reports which estimator ran (`pvalue_list$method`) and warns whenever
  it is not `locfdr`. The truncated-Gaussian fallback is Efron’s
  estimator with the constraint `p0 <= 1` restored (without it, 200
  draws from `N(0, 1)` gave a null standard deviation of 2.6), and the
  moment estimator is corrected for truncation.
- **Two defaults changed.**
  [`compute_test_per_gene()`](https://linnykos.github.io/eSVD2/reference/compute_test_per_gene.md)
  floors the library size at `library_min = 0.1`, as
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) and
  [`compute_posterior()`](https://linnykos.github.io/eSVD2/reference/compute_posterior.md)
  always did, instead of `0.01`.
  [`estimate_nuisance()`](https://linnykos.github.io/eSVD2/reference/estimate_nuisance.md)
  on an `eSVD` object defaults to `bool_covariates_as_library = TRUE`,
  as
  [`compute_posterior()`](https://linnykos.github.io/eSVD2/reference/compute_posterior.md)
  does and as
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) has
  always passed it; a stage-by-stage analysis run with defaults used to
  estimate the rate on one library size and compute the posterior on
  another.
- **The fit is deterministic.** The iterative SVD solvers start from a
  fixed vector, so identical inputs give identical fits and the user’s
  random seed is not consumed. Two runs of 1.0.1.07 on the same data
  differed by up to 0.006 in the Welch statistic.

### New functions

- [`eSVD_helper()`](https://linnykos.github.io/eSVD2/reference/eSVD_helper.md)
  wraps [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md)
  with the cohort filters of the paper, and
  [`filter_cohort()`](https://linnykos.github.io/eSVD2/reference/filter_cohort.md)
  applies them alone: minimum cells per individual, per arm and overall,
  and minimum individuals per arm. All-zero genes are removed before the
  fit and reinserted afterwards with `NA` results; the outcome of every
  filter is recorded in `gene_status` and `param`.
- [`recompute_pvalue()`](https://linnykos.github.io/eSVD2/reference/recompute_pvalue.md)
  redoes the posterior, the statistic and the p-values at another
  `cap_multiplier` on a fitted object, without fitting again. An object
  built with `bool_diet = TRUE` has no counts; pass the Seurat object
  the analysis was run on, and the counts and covariates are rebuilt and
  checked against summaries recorded at the fit.
- [`plot_nuisance()`](https://linnykos.github.io/eSVD2/reference/plot_nuisance.md)
  draws each gene’s rate, in units of its library size, against its mean
  count, its -log10 p-value or its sparsity, with the cap drawn.
  [`plot_fitted_vs_observed()`](https://linnykos.github.io/eSVD2/reference/plot_fitted_vs_observed.md)
  draws the fitted against the observed count per cell and gene, marking
  the points more than `num_sd` model standard deviations from the fit.
  Both need ‘ggplot2’ (and ‘ggrepel’), which are suggested, not
  required.
- [`multtest()`](https://linnykos.github.io/eSVD2/reference/multtest.md)
  and
  [`reparameterization_esvd_covariates()`](https://linnykos.github.io/eSVD2/reference/reparameterization_esvd_covariates.md)
  are exported by name, with documentation and examples.

### Changes that can affect existing code

- [`report_results()`](https://linnykos.github.io/eSVD2/reference/report_results.md)
  returns seven columns where it returned four: `genes`, `logFC`,
  `logFC_se`, `log10pvalue`, `pvalue`, `pvalue_adj` and
  `nuisance_status`. Code that reads columns by position breaks. `logFC`
  and `logFC_se` are placeholders and are `NA` for every gene: the
  delta-method fold change and standard error of the development
  versions
  ([`compute_log_fold_change()`](https://linnykos.github.io/eSVD2/reference/compute_log_fold_change.md),
  `log2fc_vec`, `log2fc_se_vec`, `case_var`, `control_var`) were
  removed, the standard error being several times the replicate-cohort
  standard deviation, and `logFC` no longer reports
  `log2(case_mean / control_mean)`.
- Every gene has a `nuisance_status` (`estimated`, `capped`, `boundary`
  or `failed`), stored as a factor beside `nuisance_vec` in the fit,
  with the uncapped estimate in `nuisance_mle_vec`. The fit and `param`
  carry more entries (gene means and sparsity, the library medians, the
  counts of capped and boundary genes, the variable names
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) was
  called with, the posterior settings, and the individuals of each arm).
- [`compute_test_statistic()`](https://linnykos.github.io/eSVD2/reference/compute_test_statistic.md),
  [`compute_pvalue()`](https://linnykos.github.io/eSVD2/reference/compute_pvalue.md)
  and
  [`compute_test_per_gene()`](https://linnykos.github.io/eSVD2/reference/compute_test_per_gene.md)
  take `min_cells_per_individual` (default 3), which
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) passes
  through.
- [`opt_esvd()`](https://linnykos.github.io/eSVD2/reference/opt_esvd.md)
  on matrices takes `nuisance_vec = NULL` (meaning 1 for every gene)
  instead of a vector of `NA`; four of the seven families consumed the
  `NA` inside the objective and failed in the line search.
- [`estimate_nuisance()`](https://linnykos.github.io/eSVD2/reference/estimate_nuisance.md),
  [`compute_posterior()`](https://linnykos.github.io/eSVD2/reference/compute_posterior.md),
  [`compute_test_statistic()`](https://linnykos.github.io/eSVD2/reference/compute_test_statistic.md)
  and
  [`compute_test_per_gene()`](https://linnykos.github.io/eSVD2/reference/compute_test_per_gene.md)
  overwrite their entries of `param` when rerun, so a rerun on a changed
  cohort or setting is recorded.
- An object saved by 1.0.1.07 still works with
  [`report_results()`](https://linnykos.github.io/eSVD2/reference/report_results.md)
  (`nuisance_status` is `NA`, with a warning) and is refused by
  [`recompute_pvalue()`](https://linnykos.github.io/eSVD2/reference/recompute_pvalue.md)
  and the two plots, which need what 1.2.0 stores.
- [`compute_pvalue()`](https://linnykos.github.io/eSVD2/reference/compute_pvalue.md)
  on an object built with `eSVD(bool_diet = TRUE)` stops with a message
  saying the p-values were already computed by
  [`compute_test_per_gene()`](https://linnykos.github.io/eSVD2/reference/compute_test_per_gene.md);
  it used to fail inside `.compute_df()`.

### Correctness fixes

Each of these was a silent wrong answer in 1.0.1.07.

- [`initialize_esvd()`](https://linnykos.github.io/eSVD2/reference/initialize_esvd.md)
  zeroes `NA` counts in sparse matrices too (a single `NA` in a
  `dgCMatrix` errored inside ‘glmnet’), keeps the library-size offset in
  the single-covariate [`stats::glm`](https://rdrr.io/r/stats/glm.html)
  fallback (a design with only the case-control indicator was
  initialized without depth adjustment), and refuses all-zero genes
  instead of mis-fitting them.
- [`reparameterization_esvd_covariates()`](https://linnykos.github.io/eSVD2/reference/reparameterization_esvd_covariates.md)
  regresses on the design matrix directly instead of through
  `stats::lm(x ~ ., data = ...)`, which rewrote non-syntactic covariate
  names such as `"Diagnosis_ASD (severe)"` (a subscript error) and
  returned `NA` coefficients for aliased columns that propagated into
  `z_mat` and every posterior. The identification step floors an
  eigenvalue at or below `tol` instead of inverting it (an exact zero
  gave `Inf`, a rounding-error negative gave `NaN`).
- [`opt_esvd()`](https://linnykos.github.io/eSVD2/reference/opt_esvd.md)
  counts failed Newton line searches in C++ and raises one R warning at
  the end, instead of `Rcpp::warning()` from inside a C++ frame (which
  can skip destructors under `options(warn = 2)`), and stops with a
  message when the objective becomes non-finite. Its verbose output
  printed nothing useful.
- `gamma_rate()` and `log_gamma_rate()` check that `x`, `mu` and `s`
  have the same length (a shorter input was an out-of-bounds read).
- The C++ data loader rejects an unsupported matrix type on entry
  instead of returning a null pointer that failed later as “external
  pointer is not valid”.
- `bool_stabilize_underdispersion` keeps `nuisance_vec` a named numeric
  vector on both branches.
- Column standard deviations of a sparse matrix are computed from the
  stored non-zeros without cancellation; the two-pass formula returned
  `NaN` for a column with a large mean and a small variance.
- [`compute_pvalue()`](https://linnykos.github.io/eSVD2/reference/compute_pvalue.md)
  stops when an arm has one individual (the Welch degrees of freedom
  were zero and every p-value `NaN`), and
  [`multtest()`](https://linnykos.github.io/eSVD2/reference/multtest.md)
  stops when no estimator can fit a null and warns when the null has no
  spread.
- `fisher_test(verbose = TRUE)` prints its summary; the string was built
  and discarded.

### Input validation

New errors that name the cause, in place of failures far downstream:

- A rank-deficient design is refused by
  [`initialize_esvd()`](https://linnykos.github.io/eSVD2/reference/initialize_esvd.md)
  and by the reparameterization, naming the aliased columns. Including
  an indicator for every individual, or for every level of a factor,
  causes this. The 2024 ASD design of the articles is rank deficient
  (`Seqbatch` and `region` are determined by `Capbatch`); 1.0.1.07 fit
  it anyway.
- [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) refuses
  a `batch_var_prefix` matching no variable, variables missing from the
  Seurat object, a `case_control_var` whose values are not the two
  `case_control_levels`, `k` above the number of genes, all-zero genes,
  individuals in both arms, an arm with fewer than two individuals, and
  individuals with fewer than `min_cells_per_individual` cells.
- The posterior’s settings are validated once, for
  [`compute_posterior()`](https://linnykos.github.io/eSVD2/reference/compute_posterior.md),
  [`compute_test_per_gene()`](https://linnykos.github.io/eSVD2/reference/compute_test_per_gene.md)
  and [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md)
  alike: a boolean that is not one `TRUE` or `FALSE`,
  `bool_adjust_covariates = TRUE` together with
  `bool_covariates_as_library = TRUE`, and a non-positive `alpha_max`,
  `library_min` or `pseudocount`. `nuisance_lower_quantile = NULL` means
  no floor on both paths; it used to empty the vector of rates.
- [`initialize_esvd()`](https://linnykos.github.io/eSVD2/reference/initialize_esvd.md)
  refuses `NA` or non-finite covariates and a `k` that is not a positive
  integer;
  [`opt_esvd()`](https://linnykos.github.io/eSVD2/reference/opt_esvd.md)
  refuses `NA` in any input;
  [`format_covariates()`](https://linnykos.github.io/eSVD2/reference/format_covariates.md)
  names a factor with one level; the family constructor names an unknown
  family; `.svd_safe()` refuses a `mean_vec` or `sd_vec` of the wrong
  type or length.

### Packaging

- `DESCRIPTION`: the title and description are rewritten for CRAN and
  cite the paper; ‘Rmpfr’ and ‘sparseMatrixStats’ are no longer needed
  (the log-scale p-values and the sparse standard deviations replace
  them); ‘Rcpp’ moved from `Depends` to `Imports`; ‘stats’ and ‘utils’
  are imported; ‘devtools’, ‘EnhancedVolcano’ and ‘npregfast’ leave
  `Suggests` and ‘ggplot2’, ‘ggrepel’, ‘rmarkdown’ and ‘withr’ join it;
  `biocViews` is dropped and `BugReports` added.
- `LICENSE` is the two-line CRAN form for MIT, and `NEWS.md` and
  `cran-comments.md` exist.
- `NAMESPACE` exports only the functions marked `@export`; the pattern
  export that exposed every non-dot object, including the raw Rcpp
  bindings that take external pointers, is gone.
- Every exported function has documentation and a runnable example, and
  about 35 misleading comments and roxygen descriptions in `R/` and
  `src/` are corrected.
- The test suite grows from 12 files and 31 blocks to 29 files, 298
  blocks and about 2,100 expectations, with fixtures regenerated by
  `tests/assets/data_generation.R` (the shipped fixture shrinks from 10
  MB to 0.4 MB).
- The vignette `eSVD2.Rmd` runs without ‘Seurat’ or ‘ggplot2’ (those
  chunks are skipped) and gains sections on
  [`report_results()`](https://linnykos.github.io/eSVD2/reference/report_results.md),
  the over-dispersion diagnostics and
  [`recompute_pvalue()`](https://linnykos.github.io/eSVD2/reference/recompute_pvalue.md).
  The two ASD tutorials, which need multi-gigabyte downloads, are
  pkgdown articles under `vignettes/articles/` and were rerun under
  1.2.0 through
  [`eSVD_helper()`](https://linnykos.github.io/eSVD2/reference/eSVD_helper.md),
  with the diagnostic plots and a comparison of caps.
- `.Rbuildignore` keeps the collaboration material
  (`additional_context/`, the `CLAUDE*.md` and `HISTORY_*.md` notes,
  `.githooks/`, `oldcode/`) out of the tarball; it stays on GitHub.

## eSVD2 1.0.1.07

The `master` branch on GitHub from April 2026 until 1.2.0: small fixes
on top of 1.0.0.

## eSVD2 1.0.0

GitHub release accompanying Lin, Qiu and Roeder (2024),
<doi:10.1186/s12859-024-05724-7>.
