context("Test compute_log_fold_change: decisions S1 and S2 of round 7")

# The tests of Kevin's answers to S1 and S2, the two findings of round 6, at
# the end of additional_context/test-plan_2026-12-05_donor-wls-phase5.md (his
# answers are in
# additional_context/2026-12-29_test-plan-donor-wls_decisions_round7.txt).
# Written before the fixes. Drafted by Claude.

.round7_param_names <- function(){
  c("log2fc_shift", "log2fc_null_method", "log2fc_design_kept",
    "log2fc_design_dropped", "log2fc_error")
}

## S1 (option b). R2 refused a `metadata_individual` named by the cells in
## another order. `covariates` and `metadata_case_control` are read by
## position too, and were accepted in another order without a word, so the
## p-values were computed with the wrong covariates or arms.
test_that("S1: initialize_esvd() refuses covariates and arms of reordered cells", {
  dat <- .tiny_counts()
  covariates <- .tiny_covariates()
  cc_vec <- covariates[, "CC_1"]
  expect_identical(names(cc_vec), rownames(dat))
  init <- function(dat, covariates, metadata_case_control){
    suppressWarnings(
      initialize_esvd(dat = dat,
                      covariates = covariates,
                      metadata_individual = .tiny_data()$individual_vec,
                      bool_intercept = TRUE,
                      case_control_variable = "CC_1",
                      k = 2,
                      lambda = 0.1,
                      metadata_case_control = metadata_case_control)
    )
  }
  set.seed(10)
  permutation_idx <- sample(nrow(dat))

  expect_error(init(dat, covariates[permutation_idx, ], NULL),
               regexp = "`covariates`.*another order")
  expect_error(init(dat, covariates, cc_vec[permutation_idx]),
               regexp = "`metadata_case_control`.*another order")

  # The right order, and vectors with no names, still initialize alike.
  reference <- init(dat, covariates, NULL)
  for(accepted_vec in list(cc_vec, unname(cc_vec))){
    res <- init(dat, covariates, accepted_vec)
    expect_equal(unname(res$case_control), unname(reference$case_control))
    expect_identical(res$fit_Init$z_mat, reference$fit_Init$z_mat)
  }
  unnamed_covariates <- covariates
  rownames(unnamed_covariates) <- NULL
  expect_true(inherits(init(dat, unnamed_covariates, NULL), "eSVD"))
})

## S2 (option b). The test step stored new statistics and left the fold
## change of the earlier arms on the object, so after a change of the arms
## `report_results()` put the old fold change beside the new p-value.
##
## The arms are swapped, which flips the sign of the statistic, so the old
## pair would be plainly wrong. Both routes store statistics, so both are run.
test_that("S2: rerunning the test step removes the old fold change", {
  skip_if_not_installed("SeuratObject")
  esvd_obj <- .wide_esvd_obj(bool_diet = FALSE)
  expect_true(all(is.finite(esvd_obj$log2fc_vec)))
  esvd_obj$param[["log2fc_error"]] <- "a message of an earlier failure"
  esvd_obj$case_control <- 1 - esvd_obj$case_control

  rerun_list <- list(
    matrix = function(obj) compute_pvalue(compute_test_statistic(obj)),
    per_gene = function(obj) compute_test_per_gene(obj)
  )
  for(route in names(rerun_list)){
    res <- .muffle_locfdr_fallback(rerun_list[[route]](esvd_obj))
    expect_false(any(c("log2fc_vec", "log2fc_se_vec") %in% names(res)),
                 info = route)
    expect_length(intersect(.round7_param_names(), names(res$param)), 0)
    report_df <- report_results(res)
    expect_true(all(is.na(report_df$logFC)), info = route)
    expect_true(all(is.na(report_df$logFC_se)), info = route)
    expect_true(all(is.finite(report_df$log10pvalue)), info = route)

    # Rerunning the fold change fills it, for the new arms.
    res <- .muffle_lfc_null(compute_log_fold_change(res))
    expect_true(stats::cor(res$log2fc_vec, esvd_obj$log2fc_vec) < -0.9,
                info = route)
  }
})

## S2, the exception. `recompute_pvalue()` goes through the test step, but
## at the same arms, and the pair does not depend on the cap. It must
## return the pair, its `param` entries and the layout of the object as
## they came: with the matrices, without them, with genes that
## `eSVD_helper()` reinserted, after a failed fold change, and on an object
## that never had a pair.
test_that("S2: recompute_pvalue() keeps the fold change as it was", {
  skip_if_not_installed("SeuratObject")
  seurat_obj <- .wide_seurat()
  dat_list <- .wide_data()
  zero_dat <- dat_list$dat
  zero_dat[, c(3, 17)] <- 0
  zero_seurat <- .tiny_seurat(dat = zero_dat,
                              covariate_df = dat_list$covariate_df,
                              individual_vec = dat_list$individual_vec)
  helper_obj <- .muffle_locfdr_fallback(
    eSVD_helper(batch_var_prefix = NULL,
                case_control_levels = c("0", "1"),
                case_control_var = "CC",
                categorical_vars = "Sex",
                id_var = "Individual",
                numerical_vars = "Age",
                seurat_obj = zero_seurat,
                k = 2,
                max_iter = 2)
  )
  failed_obj <- .wide_esvd_obj(bool_diet = TRUE)
  failed_obj$log2fc_vec[] <- NA_real_
  failed_obj$log2fc_se_vec[] <- NA_real_
  failed_obj$param[.round7_param_names()] <- NULL
  failed_obj$param[["log2fc_error"]] <- "planted"
  no_pair_obj <- .wide_esvd_obj(bool_diet = TRUE)
  no_pair_obj[c("log2fc_vec", "log2fc_se_vec")] <- NULL
  no_pair_obj$param[.round7_param_names()] <- NULL

  case_list <- list(full = list(.wide_esvd_obj(bool_diet = FALSE), NULL),
                    diet = list(.wide_esvd_obj(bool_diet = TRUE), seurat_obj),
                    helper = list(helper_obj, zero_seurat),
                    failed = list(failed_obj, seurat_obj),
                    no_pair = list(no_pair_obj, seurat_obj))
  for(label in names(case_list)){
    before <- case_list[[label]][[1]]
    after <- .muffle_locfdr_fallback(
      recompute_pvalue(before, cap_multiplier = 2,
                       seurat_obj = case_list[[label]][[2]])
    )
    # the test really was redone
    expect_false(identical(after$teststat_vec, before$teststat_vec),
                 info = label)
    expect_identical(after$log2fc_vec, before$log2fc_vec, info = label)
    expect_identical(after$log2fc_se_vec, before$log2fc_se_vec, info = label)
    expect_identical(names(after), names(before), info = label)
    expect_identical(names(after$param), names(before$param), info = label)
    entry_vec <- intersect(.round7_param_names(), names(before$param))
    expect_identical(after$param[entry_vec], before$param[entry_vec],
                     info = label)
  }
})

## S2, the limit of that exception, found by the code review. The test step
## reads the arms from the object as it is now, so when `case_control` was
## changed since the pair was computed, the p-values follow the new arms and
## the pair would not. It is then left out, and a warning says so.
test_that("S2: recompute_pvalue() drops the fold change of other arms", {
  skip_if_not_installed("SeuratObject")
  for(bool_diet in c(FALSE, TRUE)){
    label <- paste0("bool_diet = ", bool_diet)
    esvd_obj <- .wide_esvd_obj(bool_diet = bool_diet)
    esvd_obj$case_control <- 1 - esvd_obj$case_control
    expect_warning(
      res <- .muffle_locfdr_fallback(
        recompute_pvalue(esvd_obj, cap_multiplier = 2,
                         seurat_obj = .wide_seurat())
      ),
      regexp = "arms.*compute_log_fold_change",
      info = label
    )
    expect_true(stats::cor(res$teststat_vec, esvd_obj$teststat_vec) < 0,
                info = label)
    expect_false(any(c("log2fc_vec", "log2fc_se_vec") %in% names(res)),
                 info = label)
    expect_length(intersect(.round7_param_names(), names(res$param)), 0)
  }

  # With no pair on the object there is nothing to warn about.
  esvd_obj[c("log2fc_vec", "log2fc_se_vec")] <- NULL
  expect_warning(
    .muffle_locfdr_fallback(
      recompute_pvalue(esvd_obj, cap_multiplier = 2,
                       seurat_obj = .wide_seurat())
    ),
    regexp = NA
  )
})
