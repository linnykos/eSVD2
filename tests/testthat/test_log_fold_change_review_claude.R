context("Test compute_log_fold_change: findings of the Phase 4 code review")

# Two tests added in Phase 4, after `/code-review` on the port's diff. Each
# pins a fix that no test of the plan catches. They are Claude's additions
# and were not approved by ID; they decide nothing new (both turn a stop
# with R's own "missing value where TRUE/FALSE needed" into the stop the
# package already meant to give).
# Drafted by Claude; not yet reviewed.

## Review finding V1. `eSVD()` builds the donor-level design before the
## fit (decision Q11), and that code compares each covariate with its donor
## means. An NA in a covariate made the comparison NA, so `eSVD()` stopped
## inside `if()` and no longer reached `initialize_esvd()`'s message, which
## 1.2.0 gave for the same input.
##
## `initialize_esvd()` is mocked to stop, as in X12: the test fails if the
## message comes from the fit's first step and not from before it.
test_that("V1: eSVD() names the covariates when one holds an NA", {
  .skip_without_port()
  skip_if_not_installed("SeuratObject")
  covariate_df <- .tiny_data()$covariate_df
  covariate_df$Age[1] <- NA
  seurat_obj <- suppressWarnings(.tiny_seurat(covariate_df = covariate_df))

  local_mocked_bindings(
    initialize_esvd = function(...) stop("the fit was started")
  )
  expect_error(eSVD(batch_var_prefix = NULL,
                    case_control_levels = c("0", "1"),
                    case_control_var = "CC",
                    categorical_vars = c("Sex"),
                    id_var = "Individual",
                    numerical_vars = "Age",
                    seurat_obj = seurat_obj,
                    k = 2),
               regexp = "`covariates` contains NA")
})

## Review finding V2. When no gene has a positive residual variance the
## trend has no gene to be fitted on. The guard of M9 took the
## interquartile range of an empty vector, which is NA, and stopped inside
## its own `if()`. It must give its own message, with the count 0.
test_that("V2: no gene with a positive variance is M9's error, not an NA in if()", {
  .skip_without_port()
  num_genes <- 12
  var_vec <- stats::setNames(rep(0, num_genes),
                             paste0("g", seq_len(num_genes)))
  level_vec <- seq_len(num_genes) / 3

  expect_error(.moderate_variance(var_vec = var_vec, df = 6,
                                  covariate_vec = level_vec),
               regexp = "distinct")
  expect_error(.moderate_variance(var_vec = var_vec, df = 6,
                                  covariate_vec = level_vec),
               regexp = "\\b0 genes\\b")
})
