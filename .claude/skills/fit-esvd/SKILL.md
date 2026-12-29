---
name: fit-esvd
description: Use when fitting eSVD-DE (the `eSVD2` package) to a single-cell cohort, testing case against control donors with it, choosing or changing its tuning parameters (`k`, `cap_multiplier`, covariates), reading an `eSVD` object or its `report_results()` table, or resolving an error from `eSVD()` or `eSVD_helper()`. The plots that check a finished fit are in plot-esvd-diagnostics.
---

# Fitting eSVD-DE

eSVD-DE tests, for every gene, whether mean expression differs between case and
control **donors**. The entry point is `eSVD2::eSVD_helper()`: one call on a
Seurat object, one `eSVD` object back.

## What goes wrong silently

These give a result and no error, so check them on every fit.

- **`case_control_levels` is control first, then case.** Reversed, every sign
  flips.
- **`batch_var_prefix` is a regular expression** matched against the names of
  `categorical_vars`, and then against the covariate columns. A short pattern
  such as `"a"` also catches variables that are not batches.
- **An old installation.** This guide describes eSVD2 1.3.0 or later. Earlier
  versions have a different over-dispersion bound and no fold change in this form.
  Confirm `utils::packageVersion("eSVD2")` in the R session that will run the fit.
- **An object fitted before the missing-value check** (1.3.0 builds before
  2026-12-29, and all earlier versions). A cell with a missing categorical
  covariate was fitted as the reference level. When the metadata has such
  cells, refit.

## 1. Check the input

| Input | Requirement |
|---|---|
| `seurat_obj` | Assay named `"RNA"` with one `"counts"` layer of raw whole-number counts. Join split layers (`counts.1`, `counts.2`) first with `SeuratObject::JoinLayers()` |
| Genes | Every gene in the object is fitted and the cost grows with their number, so subset beforehand (the ASD article uses about 6,600 variable genes). At least 10 to run at all, and 50 for centred fold changes |
| `id_var` | The donor. It is the unit of inference and never a covariate |
| `case_control_var` | Exactly two levels in the object. Each donor is in one arm |
| `categorical_vars` | Names of factor or character columns, or `NULL` |
| `numerical_vars` | Names of numeric columns, or `NULL` |

```r
metadata_df <- seurat_obj@meta.data
adjust_vars <- c("sex", "batch", "age")

SeuratObject::Layers(seurat_obj[["RNA"]])
colSums(is.na(metadata_df[, c("donor", "dx", adjust_vars)]))
table(metadata_df$donor, metadata_df$dx)

# Which covariates are constant within every donor?
sapply(adjust_vars, function(variable){
  all(tapply(as.character(metadata_df[[variable]]), metadata_df$donor,
             function(x){ length(unique(x)) == 1 }))
})

# Columns determined by the others. An empty result means the design is usable.
covariate_df <- metadata_df[, c("dx", adjust_vars)]
design_mat <- stats::model.matrix(~ ., data = covariate_df)
qr_res <- qr(design_mat)
colnames(design_mat)[qr_res$pivot[-seq_len(qr_res$rank)]]
```

The input is ready when all four hold. Otherwise fix it and run the block again.

1. No missing value in any column used; the fit stops on one. Drop those cells or,
   for a categorical covariate, make the missingness its own level, and tell the
   user which.
2. At least two donors per arm, more than four in total, after donors with fewer
   than 3 cells are dropped.
3. No design column is determined by the others. When one is, remove one variable of the
   collinear set, usually the coarser one (`site` when each batch comes from one
   site), and tell the user that the two effects cannot be separated.
4. More donors than donor-level columns: the intercept, the arm, and each column of a
   covariate that is constant within donors. Every added donor-level covariate
   costs a degree of freedom of the fold change.

Leave the log sequencing depth out of `numerical_vars`: `Log_UMI` is always added.

## 2. Fit

```r
esvd_obj <- eSVD2::eSVD_helper(
  batch_var_prefix = "^batch",            # or NULL
  case_control_levels = c("Control", "Disease"),
  case_control_var = "dx",
  categorical_vars = c("sex", "batch"),
  id_var = "donor",
  numerical_vars = "age",
  seurat_obj = seurat_obj,
  k = 30,
  intermediate_save = "esvd_tmp.RData",   # for a long run
  verbose = 1
)
stopifnot(inherits(esvd_obj, "eSVD"))
saveRDS(esvd_obj, "esvd_fit.rds")
```

- **Time.** Single core, `k = 30`: 13,000 cells by 6,600 genes took 30 minutes,
  and 82,000 cells by 5,300 genes took 66 to 83. Run it in the background, and
  first try the same call with `max_iter = 5` on a few hundred genes, which
  finds input errors in seconds.
- **A return of `NA`** means the cohort was rejected. The warning names the threshold
  (`min_cells`, `min_ids`, `min_ids_per_arm`, `min_cells_casecontrol`). Lowering
  one is the user's decision.
- **Keep the Seurat object** as it was fitted. The default object
  (`bool_diet = TRUE`) holds no counts, and `recompute_pvalue()`,
  `plot_fitted_vs_observed()` and `compute_log_fold_change()` need
  `seurat_obj =` to rebuild them. They stop if the metadata was edited since.
- **An error**: read `references/errors.md`.
- `eSVD2::eSVD()` is the same fit without the cohort filter. It refuses what
  the helper filters. For the pipeline one stage at a time (no Seurat object, a
  custom design matrix, or a stage to alter), read
  `references/stage-by-stage.md`.

## 3. Read the result

```r
result_df <- eSVD2::report_results(esvd_obj)
result_df <- result_df[order(result_df$log10pvalue, decreasing = TRUE), ]
```

| Column | Meaning |
|---|---|
| `logFC`, `logFC_se` | log2 fold change, case over control, and its standard error |
| `log10pvalue` | **Minus** log10 of the two-sided p-value. Rank by this, since `pvalue` underflows to 0 |
| `pvalue`, `pvalue_adj` | The p-value, and its Benjamini-Hochberg adjustment |
| `nuisance_status` | `estimated`, `capped`, `boundary` or `failed`; `NA` for a gene that was not analyzed |

- **The p-value and the fold change are two estimators.** The p-value comes from
  the Gamma-Poisson posterior and a Welch statistic calibrated by an empirical
  null. The fold change is a donor-level regression of log expression.
  `logFC / logFC_se` is not the statistic behind `pvalue`, and an interval may
  cover zero for a significant gene (it did for 48% of them in the ASD article).
  Take significance from `pvalue_adj`, and derive no p-value from the ratio.
- **`pvalue_list$null_sd` says how much the empirical null contributes.** Below 1,
  it makes more genes significant than N(0, 1) would. Section 4 of
  `plot-esvd-diagnostics` has the code for both counts.
- **An all-zero gene** has `NA` estimates and a p-value of 1. It was not tested, so
  leave it out of counts of tested genes (`esvd_obj$gene_status`).

| Element | Holds |
|---|---|
| `esvd_obj[[esvd_obj$latest_Fit]]` | The final fit: `x_mat` (cells by `k`), `y_mat` (genes by `k`), `z_mat` (genes by covariates), `loss` (one value per iteration), and the per-gene `nuisance_vec`, `nuisance_mle_vec`, `nuisance_status`. The two earlier fits are kept only with `bool_diet = FALSE` |
| `teststat_vec`, `case_mean`, `control_mean` | Welch statistic, and the posterior mean of each arm |
| `pvalue_list` | `gaussian_teststat`, `null_mean`, `null_sd`, `method` (`"locfdr"` unless it fell back), `log10pvalue`, `fdr_vec` |
| `param` | Every setting; `log2fc_design_kept` (donor-level covariates that the fold change adjusts for), `log2fc_shift` (its centring), `log2fc_error` (present only when the fold change failed and is `NA`) |

`nuisance_vec` is a Gamma **rate**: a larger value is *less* over-dispersion.

## 4. Tune

Leave everything at its default for a first fit, and draw the diagnostics
(`plot-esvd-diagnostics`) before changing anything. Choose settings by design
and diagnostics, never by which gives more discoveries, and report every setting
that was tried.

**Worth a decision**

| Argument (default) | What it trades off | Refit? |
|---|---|---|
| The covariates | What the comparison is adjusted for. Decide from the study design | Yes |
| `k` (30) | Too small leaves shared structure (cell states) in the residual, which inflates over-dispersion. Too large follows noise, and pushes genes to the cap. Must not exceed the number of genes. No automatic choice exists: refit at two or three values and compare the genes called | Yes |
| `cap_multiplier` (10) | Bound on each gene's rate, in units of its median library size. It is a calibration device. Smaller lets the posterior trust the gene's own counts more; `Inf` removes the bound and inflates genes with no finite estimate | No |
| `batch_var_prefix` (no default) | Names the batch variables, which are then left out of the reparameterization | Yes |
| `max_iter` (100), `tol` (1e-6) | Raise `max_iter` if the final fit used all of its iterations and its last relative change in `loss` is above 10 times `tol` | Yes |
| `min_cells_per_id` (3) | Drops donors with fewer cells. `0`, or at least `3` | Yes |

The cap can be changed on the finished fit, in a small part of the time:

```r
esvd_cap1 <- eSVD2::recompute_pvalue(input_obj = esvd_obj,
                                     cap_multiplier = 1,
                                     seurat_obj = seurat_obj)
```

The fold change does not depend on the cap, so it stays as it was.

**Leave at the default**

| Argument (default) | Role |
|---|---|
| `lambda` (0.1), `l2pen` (0.1) | Ridge penalty of the starting point, and L2 penalty of the optimization |
| `bool_covariates_as_library` (`TRUE`) | Removes covariate effects as if they were sequencing depth. With `FALSE` they stay in the expression being compared |
| `bool_intercept`, `bool_library_includes_interept` (`TRUE`) | The second is spelled this way in the package |
| `bool_stabilize_underdispersion` (`TRUE`) | Rescales the rates when their geometric mean is above 1 |
| `bool_adjust_covariates` (`FALSE`) | Experimental. Refused together with `bool_covariates_as_library = TRUE` |
| `alpha_max` (`NULL`), `library_min` (0.1), `pseudocount` (0) | Guards of the posterior. `NULL` is twice the largest count |
| `bool_use_log` (`FALSE`) | Numerical route of the rate estimate |

`eSVD_helper()` takes the filter thresholds by name and passes every other
argument above on to `eSVD()` through `...`, so `?eSVD2::eSVD` documents them.

## 5. Report to the user

The report is complete when it states:

- the exact call, and the eSVD2 version;
- donors and cells per arm after filtering, and any donor dropped;
- covariates left out, and what they are confounded with;
- genes analyzed, and genes with `pvalue_adj` at or below 0.05, up and down;
- the share of genes `capped` or `boundary`, and `null_sd`;
- every warning raised, and whether the diagnostics have been drawn.
