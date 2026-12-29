# Compute the log2 fold change and its standard error

Computes, for every gene, a covariate-adjusted log2 fold change between
the case and the control individuals and a standard error for it, from a
weighted regression of the individuals' log mean expression. `eSVD` and
`eSVD_helper` call this function themselves; call it directly only at
the end of a stage-by-stage analysis, after `compute_pvalue`. Called
directly, the function stops on an input it cannot handle; inside `eSVD`
and `eSVD_helper` the same stop becomes a warning and both vectors are
`NA`, so that the fit and its p-values are not lost.

## Usage

``` r
compute_log_fold_change(input_obj, ...)

# S3 method for class 'eSVD'
compute_log_fold_change(input_obj, seurat_obj = NULL, verbose = 0, ...)
```

## Arguments

- input_obj:

  `eSVD` object on which `estimate_nuisance`, `compute_posterior` and
  `compute_test_statistic` (or `compute_test_per_gene`) have been run.

- ...:

  Unused.

- seurat_obj:

  `NULL`, or the `Seurat` object the fit was built from. Needed only
  when `input_obj` no longer holds `dat` and `covariates` (an object of
  `eSVD(bool_diet = TRUE)`); the counts and covariates are then rebuilt
  from it and checked against the fit, as `recompute_pvalue` does. It is
  ignored when `input_obj` holds both.

- verbose:

  Integer; `0` is silent.

## Value

`input_obj` with two named numeric vectors added or overwritten, each
with one entry per gene of the object in the order of `teststat_vec`:
`log2fc_vec` (the centred log2 fold change, case over control) and
`log2fc_se_vec` (its standard error, on the log2 scale); a gene that was
not analysed is `NA` in both. Four entries of `param` are added or
overwritten: `log2fc_shift` (the number subtracted from every fold
change by the centring, in log2 units; `0` when there was none),
`log2fc_null_method` (the estimator of the empirical null that
`multtest` used, or `"none"`), `log2fc_design_kept` and
`log2fc_design_dropped` (character vectors: the covariates that entered
the individual-level design, and those dropped from it as dependent).
The entry `log2fc_error`, which `eSVD` writes when its own call of this
function stopped, is removed.

## Details

**The fold change and the p-value are two different estimators.** The
p-value of the package (`compute_pvalue`) comes from the Gamma-Poisson
posterior and a Welch statistic on the individuals' posterior means. The
pair computed here is Wald-like: an estimate and its standard error from
a regression. `log2fc_vec / log2fc_se_vec` is therefore *not* the
statistic behind the p-value, the two can disagree on a gene, and the
package derives and stores no p-value from the pair.

The steps, for the individuals the test compared
(`param$test_case_individuals` and `param$test_control_individuals`;
cells of any other individual are not used):

1.  Each cell's library size is the exponential of the covariates that
    `compute_posterior` treated as the library, times their fitted
    coefficients, read at the settings recorded in `param`. Unlike the
    posterior, it is not floored at `library_min`.

2.  Counts and library sizes are summed within each individual, and the
    individual's log expression is the log of (count sum plus one half)
    over the library sum. The half count keeps the logarithm finite for
    an individual with no count; it attenuates the fold change of a very
    sparse gene (more than about 95% zeros) toward zero.

3.  The individual-level design holds a constant, the case indicator,
    and every covariate that is constant within each tested individual.
    A covariate that is, across the tested individuals, nearly a
    combination of the columns before it is dropped with a warning; the
    fold change is then not adjusted for it. A covariate that varies
    within an individual is not in this design; it is adjusted for
    through the library of step 1, which holds it when
    `compute_posterior` was run with `bool_covariates_as_library = TRUE`
    (the default). With `FALSE` such a covariate is in neither place:
    the function warns, naming it, and the fold change is not adjusted
    for it.

4.  One offset per individual (the median over genes of its
    least-squares residuals) is removed, and the variance of a log
    expression is modelled as \\\tau^2 + \phi / \mu\\, with \\\mu\\ the
    fitted expected count, estimated across all genes.

5.  Each gene is fitted by weighted least squares with the inverse of
    that variance as weights. The gene's residual variance is moderated
    toward a smooth trend in its expression level (Smyth, 2004), and the
    standard error is the square root of the usual weighted-regression
    variance with the moderated residual variance.

6.  The fold changes are centred: `multtest` fits the empirical null to
    the ratios of fold change to standard error, and the null's mean
    times the median standard error is subtracted from every fold
    change. The standard errors are not changed. With fewer than 50
    analysed genes there is no centring, and a warning says so.

**What is estimated.** The fold change is the coefficient of the case
indicator in a regression of *log* expression, so it estimates the
difference between the arms of the mean log expression of an individual,
adjusted for the individual-level covariates. This is not the log ratio
of the arms' mean expression; the two agree only when the arms have the
same individual-to-individual variance on the log scale.

A gene with no count among the tested individuals enters no step and is
`NA` in both vectors. The function stops when fewer than 10 genes have a
count, when the design leaves no residual degree of freedom (individuals
minus design columns), when the cohort would be refused a p-value (see
`compute_test_statistic`), when `input_obj` names no case-control column
(`initialize_esvd` was called with `case_control_variable = NULL`), and
when the arms recorded by the test step no longer agree with
`input_obj$case_control` or name an individual with no cell left.

## References

Smyth, G. K. (2004). Linear models and empirical Bayes methods for
assessing differential expression in microarray experiments.
*Statistical Applications in Genetics and Molecular Biology*, 3(1).

## Examples

``` r
# \donttest{
if(requireNamespace("SeuratObject", quietly = TRUE)){
  set.seed(10)
  sim <- generate_null(cell_per_person = 15, num_genes = 60,
                       num_individuals = 8)
  meta_df <- data.frame(sim$covariates[, c("CC", "Sex", "Age")])
  meta_df$Sex <- factor(meta_df$Sex)
  meta_df$Individual <- sim$metadata_individual
  rownames(meta_df) <- rownames(sim$obs_mat)
  # Seurat rewrites "gene_1" as "gene-1" (with a warning); rename first
  count_mat <- Matrix::t(sim$obs_mat)
  rownames(count_mat) <- gsub("_", "", rownames(count_mat))
  seurat_obj <- SeuratObject::CreateSeuratObject(counts = count_mat,
                                                 meta.data = meta_df)

  # eSVD() has already called the function; with the default
  # bool_diet = TRUE the object no longer holds the counts, so a second
  # call needs the Seurat object and gives the same two vectors
  esvd_obj <- eSVD(batch_var_prefix = NULL,
                   case_control_levels = c("0", "1"),
                   case_control_var = "CC",
                   categorical_vars = "Sex",
                   id_var = "Individual",
                   numerical_vars = "Age",
                   seurat_obj = seurat_obj,
                   k = 2,
                   max_iter = 5)
  esvd_obj <- compute_log_fold_change(esvd_obj, seurat_obj = seurat_obj)
  print(utils::head(cbind(log2fc = esvd_obj$log2fc_vec,
                          log2fc_se = esvd_obj$log2fc_se_vec)))
  print(esvd_obj$param$log2fc_shift)
  print(esvd_obj$param$log2fc_design_kept)
}
#>           log2fc log2fc_se
#> gene1 -1.1494010 0.3634663
#> gene2 -1.6539627 0.4209958
#> gene3 -0.8939218 0.3603748
#> gene4 -0.7770282 0.3756578
#> gene5 -1.2354374 0.4089885
#> gene6 -1.3108373 0.4077577
#> [1] -0.1003684
#> [1] "Age"   "Sex_1"
# }
```
