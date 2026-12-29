# Report the DE results from eSVD

Report the DE results from eSVD

## Usage

``` r
report_results(input_obj)
```

## Arguments

- input_obj:

  `eSVD` object output from `compute_pvalue`.

## Value

a data frame with one row per gene (in the order of
`input_obj$teststat_vec`) and columns `genes`, `logFC` and `logFC_se`
(the log2 fold change, case over control, and its standard error on the
log2 scale: `input_obj$log2fc_vec` and `input_obj$log2fc_se_vec` of
`compute_log_fold_change`, matched to the genes by name; both are `NA`
for a gene that was not analysed and for every gene of an object on
which that function was not run), `log10pvalue` (\\-\log\_{10}\\ of the
two-sided p-value), `pvalue`, `pvalue_adj` (Benjamini-Hochberg) and
`nuisance_status` (a factor: what `estimate_nuisance` did with the
gene's over-dispersion, one of `estimated`, `capped`, `boundary`,
`failed`; `NA` for a gene that was not analyzed, and for every gene of
an object built before version 1.2.0). The statistic of a `capped` or
`boundary` gene reflects the cap on its rate, and that of a `failed`
gene the floor. `pvalue` underflows to `0` for any gene with
`log10pvalue` above about 308, so genes should be ranked by
`log10pvalue`, which keeps the distinction.

**The p-value columns and the fold-change columns are two different
estimators.** `log10pvalue`, `pvalue` and `pvalue_adj` come from the
Gamma-Poisson posterior and a Welch statistic on the individuals'
posterior means. `logFC` and `logFC_se` are Wald-like, from a weighted
regression of the individuals' log expression. `logFC / logFC_se` is
therefore not the statistic behind `pvalue`, and the package derives no
p-value from it.

## Examples

``` r
set.seed(10)
sim <- generate_null(cell_per_person = 15, num_genes = 40,
                     num_individuals = 8)
esvd_obj <- initialize_esvd(dat = sim$obs_mat,
                            covariates = sim$covariates,
                            metadata_individual = sim$metadata_individual,
                            case_control_variable = "CC",
                            bool_intercept = TRUE,
                            k = 2,
                            lambda = 0.1)
esvd_obj <- reparameterization_esvd_covariates(input_obj = esvd_obj,
                                               fit_name = "fit_Init",
                                               omitted_variables = "Log_UMI")
esvd_obj <- opt_esvd(input_obj = esvd_obj,
                     max_iter = 5,
                     offset_variables = setdiff(colnames(esvd_obj$covariates), "CC"),
                     fit_name = "fit_First",
                     fit_previous = "fit_Init")
esvd_obj <- reparameterization_esvd_covariates(input_obj = esvd_obj,
                                               fit_name = "fit_First",
                                               omitted_variables = "Log_UMI")
esvd_obj <- estimate_nuisance(input_obj = esvd_obj)
esvd_obj <- compute_posterior(input_obj = esvd_obj,
                              alpha_max = 2 * max(sim$obs_mat))
esvd_obj <- compute_test_statistic(input_obj = esvd_obj)
esvd_obj <- compute_pvalue(input_obj = esvd_obj)
# 40 genes are fewer than the 50 needed to centre the fold changes
esvd_obj <- suppressWarnings(compute_log_fold_change(input_obj = esvd_obj))
result_df <- report_results(esvd_obj)
utils::head(result_df[order(result_df$log10pvalue, decreasing = TRUE), ])
#>           genes     logFC  logFC_se log10pvalue     pvalue pvalue_adj
#> gene_6   gene_6  1.689312 0.3577708    1.701819 0.01986921  0.4332071
#> gene_1   gene_1 -1.289880 0.2744355    1.393840 0.04037943  0.4332071
#> gene_8   gene_8 -1.261260 0.2975099    1.372885 0.04237547  0.4332071
#> gene_4   gene_4  1.621015 0.3335556    1.363304 0.04332071  0.4332071
#> gene_2   gene_2 -1.781687 0.3214840    1.191151 0.06439447  0.4531028
#> gene_10 gene_10  1.421248 0.3632612    1.167712 0.06796542  0.4531028
#>         nuisance_status
#> gene_6        estimated
#> gene_1        estimated
#> gene_8        estimated
#> gene_4        estimated
#> gene_2        estimated
#> gene_10       estimated
```
