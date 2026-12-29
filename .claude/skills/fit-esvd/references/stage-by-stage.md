# The pipeline one stage at a time

These calls reproduce `eSVD_helper()` at its defaults (Welch statistics equal to
2e-14 on a simulated cohort). The order of the stages is fixed. Each fit is
followed by its own reparameterization, which makes the latent factors orthogonal to the
covariates. Without that step the case-control coefficient is not identifiable.

Without a Seurat object, start from `count_mat` (cells by genes, whole numbers,
named rows and columns, no all-zero gene) and `metadata_df` (one row per cell, in
the same order), and drop donors with fewer than 3 cells yourself.

```r
filter_res <- eSVD2::filter_cohort(seurat_obj = seurat_obj,
                                   id_var = "donor",
                                   case_control_var = "dx")
stopifnot(is.list(filter_res))  # NA when the cohort is rejected
seurat_obj <- filter_res$seurat_obj
metadata_df <- seurat_obj@meta.data
count_mat <- Matrix::t(SeuratObject::LayerData(seurat_obj,
                                               assay = "RNA",
                                               layer = "counts"))
count_mat <- count_mat[, Matrix::colSums(count_mat) > 0]

# The first level is the reference. The wrapper uses the most common one.
order_levels <- function(x){
  factor(x, levels = names(sort(table(x), decreasing = TRUE)))
}
covariate_df <- data.frame(
  sex = order_levels(metadata_df$sex),
  batch = order_levels(metadata_df$batch),
  age = metadata_df$age,
  dx = factor(metadata_df$dx, levels = c("Control", "Disease")),
  row.names = rownames(metadata_df)
)
covariates <- eSVD2::format_covariates(dat = count_mat,
                                       covariate_df = covariate_df,
                                       rescale_numeric_variables = "age")
case_control_variable <- "dx_Disease"  # <variable>_<case level>
batch_columns <- grep("^batch_", colnames(covariates), value = TRUE)

# Starting point: ridge Poisson regression per gene, then an SVD
esvd_obj <- eSVD2::initialize_esvd(
  dat = count_mat,
  covariates = covariates,
  case_control_variable = case_control_variable,
  bool_intercept = TRUE,
  k = 30,
  lambda = 0.1,
  metadata_individual = factor(metadata_df$donor)
)
esvd_obj <- eSVD2::reparameterization_esvd_covariates(
  input_obj = esvd_obj,
  fit_name = "fit_Init",
  omitted_variables = c("Log_UMI", batch_columns)
)

# Round 1: every coefficient but the case-control one is held fixed
esvd_obj <- eSVD2::opt_esvd(
  input_obj = esvd_obj,
  l2pen = 0.1,
  max_iter = 100,
  offset_variables = setdiff(colnames(covariates), case_control_variable),
  tol = 1e-6,
  fit_name = "fit_First",
  fit_previous = "fit_Init"
)
esvd_obj <- eSVD2::reparameterization_esvd_covariates(
  input_obj = esvd_obj,
  fit_name = "fit_First",
  omitted_variables = c("Log_UMI", batch_columns)
)

# Round 2: every coefficient is free, and Log_UMI is no longer omitted
esvd_obj <- eSVD2::opt_esvd(
  input_obj = esvd_obj,
  l2pen = 0.1,
  max_iter = 100,
  offset_variables = NULL,
  tol = 1e-6,
  fit_name = "fit_Second",
  fit_previous = "fit_First"
)
esvd_obj <- eSVD2::reparameterization_esvd_covariates(
  input_obj = esvd_obj,
  fit_name = "fit_Second",
  omitted_variables = batch_columns  # NULL without batch variables
)

# Over-dispersion, posterior, test, fold change
esvd_obj <- eSVD2::estimate_nuisance(input_obj = esvd_obj,
                                     cap_multiplier = 10)
esvd_obj <- eSVD2::compute_posterior(input_obj = esvd_obj,
                                     alpha_max = 2 * max(count_mat),
                                     library_min = 0.1)
esvd_obj <- eSVD2::compute_test_statistic(input_obj = esvd_obj)
esvd_obj <- eSVD2::compute_pvalue(input_obj = esvd_obj)
esvd_obj <- eSVD2::compute_log_fold_change(input_obj = esvd_obj)
```

- **Memory.** `compute_posterior()` stores two dense cell-by-gene matrices.
  `eSVD2::compute_test_per_gene()`, with the same `alpha_max` and `library_min`,
  replaces it, `compute_test_statistic()` and `compute_pvalue()`, and stores neither.
- **`bool_covariates_as_library`** must have the same value in
  `estimate_nuisance()` and in the posterior, or the two use different library sizes.
- **After any rerun of the test stage**, run `compute_log_fold_change()` again:
  the earlier fold change is removed.
- The object keeps its counts, so later functions need no `seurat_obj`.
