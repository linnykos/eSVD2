# Errors and warnings of an eSVD-DE fit

Look up the message, make the fix, and rerun the input check of `SKILL.md` before
the fit.

## Before the fit

| Message contains | Cause | Fix |
|---|---|---|
| `nrow(dat) == nrow(covariate_df) is not TRUE` | Split count layers (Seurat v5), so only one layer was read | `seurat_obj <- SeuratObject::JoinLayers(seurat_obj)` |
| `not integer counts` | Normalized or ambient-corrected values in the `counts` layer | Supply raw counts. `round()` only when the reported largest distance is rounding error |
| `outside case_control_levels` | A third level, a missing value, or a misspelled level | Correct the spelling, or subset the object to the two arms |
| `are not columns of seurat_obj@meta.data` | A misspelled variable | Compare with `colnames(seurat_obj@meta.data)` |
| `matches none of categorical_vars` | `batch_var_prefix` matches no variable name | List the batch variable in `categorical_vars`, or pass `NULL` |
| `is rank deficient` | Collinear covariates. The message names one column that the others determine | Remove one variable of the set and report the confounding |
| `missing value(s) in the categorical variable(s)` | A missing category or a missing donor. The message names each variable | Drop those cells, or recode a missing category as a level such as `"unknown"`. A cell without a donor can only be dropped |
| `NA or non-finite entries` | A missing numerical covariate, or a cell with no counts (`Log_UMI` is `-Inf`) | Drop those cells |
| `non-numeric argument to binary operator` | A character column in `numerical_vars` | Convert it to numeric, or move it to `categorical_vars` |
| `appear in both the case and the control arm` | A donor in both arms | The method compares separate groups of donors. Take a paired design back to the user |
| `no residual degrees of freedom` | Too many donor-level covariates for the number of donors | Drop donor-level covariates |
| `needs at least 10 genes` | Too few genes left after all-zero genes were removed | Fit more genes |
| `gene(s) are all zero` | `eSVD()` was called directly | Call `eSVD_helper()` |
| `exceeds the number of genes` | `k` is too large for the genes that remain | Lower `k` |

## Warnings, with a result

| Message contains | Meaning |
|---|---|
| `dropping ... individual(s)` | Donors below `min_cells_per_id`. Report them |
| `returning NA` | The cohort was rejected. The message names the threshold |
| `locfdr could not estimate the empirical null` | A cruder estimator was used, usually because there are too few genes. Treat the p-values as approximate, and check `pvalue_list$method` |
| `reported uncentred` | Fewer than 50 genes, or no usable null. The fold changes are not centred |
| `nearly a combination of` | A donor-level covariate was dropped from the fold change's design only. See `param$log2fc_design_dropped` |
| `compute_log_fold_change() stopped` | The p-values are valid and the fold changes are `NA`. The reason is in `param$log2fc_error` |

## During the fit

`The fit has diverged` means that the objective became non-finite. Look for a covariate
on an extreme scale or a cell with almost no counts first, and then raise `l2pen`.
