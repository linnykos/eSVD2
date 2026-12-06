context("Test compute_log_fold_change: decisions V3 to V5 of round 4")

# The tests of Kevin's answers to V3, V4 and V5 of
# additional_context/phase4_2026-12-05_donor-wls.md (his answers are in
# additional_context/2026-12-05_test-plan-donor-wls_decisions_round4.txt).
# Written before the three fixes. Drafted by Claude; not yet reviewed.

.round4_esvd <- function(seurat_obj, bool_diet){
  .muffle_locfdr_fallback(
    eSVD(batch_var_prefix = NULL,
         case_control_levels = c("0", "1"),
         case_control_var = "CC",
         categorical_vars = c("Sex"),
         id_var = "Individual",
         numerical_vars = "Age",
         seurat_obj = seurat_obj,
         bool_diet = bool_diet,
         k = 2,
         max_iter = 2)
  )
}

## V3 (decision V3, option b). The fold change is the last step of `eSVD()`
## and has stops that no check before the fit can make (a summed library
## that is zero, no positive part in the variance model, too few distinct
## gene levels). Any of them ended `eSVD()` with an error and no object,
## after a fit that takes an hour on a real cohort, where 1.2.0 returned
## p-values. `eSVD()` alone now catches an error of that step: it warns
## with the step's message and returns the object with both vectors NA.
##
## The failure is planted by mocking the step, so the test does not depend
## on which of the step's own stops a toy cohort can reach. The comparison
## with an unmocked run is what shows that nothing but the pair was lost,
## and the diet route is run as well because its clean-up comes after the
## step. The last block is the other half of the decision: called directly,
## the function still stops.
test_that("V3: eSVD() keeps the fit and its p-values when the fold change stops", {
  skip_if_not_installed("SeuratObject")
  seurat_obj <- .tiny_seurat()

  for(bool_diet in c(TRUE, FALSE)){
    label <- paste0("bool_diet = ", bool_diet)
    reference <- .muffle_uncentred_fold_change(
      .round4_esvd(seurat_obj, bool_diet = bool_diet)
    )

    expect_warning(
      res <- with_mocked_bindings(
        .round4_esvd(seurat_obj, bool_diet = bool_diet),
        compute_log_fold_change = function(...){
          stop("planted failure of the last step")
        }
      ),
      regexp = "planted failure of the last step",
      info = label
    )

    expect_true(inherits(res, "eSVD"), info = label)
    expect_true(length(res$teststat_vec) > 0, info = label)
    expect_equal(res$teststat_vec, reference$teststat_vec, info = label)
    expect_equal(res$pvalue_list, reference$pvalue_list, info = label)
    expect_identical(is.null(res$dat), bool_diet, info = label)
    expect_identical(is.null(res$covariates), bool_diet, info = label)

    for(element_name in c("log2fc_vec", "log2fc_se_vec")){
      vec <- res[[element_name]]
      expect_true(is.numeric(vec), info = paste0(label, " ", element_name))
      expect_identical(names(vec), names(res$teststat_vec),
                       info = paste0(label, " ", element_name))
      expect_true(all(is.na(vec)) && length(vec) > 0,
                  info = paste0(label, " ", element_name))
    }

    result_df <- report_results(res)
    expect_true(all(is.na(result_df$logFC)), info = label)
    expect_true(all(is.na(result_df$logFC_se)), info = label)
    expect_true(all(is.finite(result_df$pvalue)), info = label)
  }

  # The warning names the step, so the user knows what to rerun.
  expect_warning(
    with_mocked_bindings(
      .round4_esvd(seurat_obj, bool_diet = TRUE),
      compute_log_fold_change = function(...){
        stop("planted failure of the last step")
      }
    ),
    regexp = "compute_log_fold_change"
  )

  # Called directly, the function stops as before.
  stale_obj <- .muffle_uncentred_fold_change(
    .round4_esvd(seurat_obj, bool_diet = FALSE)
  )
  stale_obj$case_control[1] <- 1 - stale_obj$case_control[1]
  expect_error(compute_log_fold_change(stale_obj), regexp = "stale")
})

## V4 (decision V4, option a). `initialize_esvd()` allows
## `case_control_variable = NULL` when `metadata_case_control` is given,
## and the p-value steps run on such an object. The fold change is the
## coefficient of the case-control column, so it has nothing to report: the
## method stops first, with a message that says the column must be named.
## Before the fix the stop came from deep inside the worker and named
## nothing of the user's.
##
## Both ways an object can lack the name are swept: the entry holding NULL,
## and the entry absent.
test_that("V4: the method stops by name when no case-control column is named", {
  skip_if_not_installed("SeuratObject")
  esvd_obj <- .wide_esvd_obj(bool_diet = FALSE)
  expect_true(is.character(esvd_obj$param$init_case_control_variable))

  null_obj <- esvd_obj
  null_obj$param["init_case_control_variable"] <- list(NULL)
  absent_obj <- esvd_obj
  absent_obj$param$init_case_control_variable <- NULL
  expect_true("init_case_control_variable" %in% names(null_obj$param))
  expect_false("init_case_control_variable" %in% names(absent_obj$param))

  obj_list <- list(null = null_obj, absent = absent_obj)
  for(label in names(obj_list)){
    expect_error(compute_log_fold_change(obj_list[[label]]),
                 regexp = "case-control column", info = label)
    expect_error(compute_log_fold_change(obj_list[[label]]),
                 regexp = "case_control_variable", info = label)
  }
})

## V5 (decision V5, option b). The slope of the variance model is a
## covariance over the variance of the reciprocal fitted counts. When those
## reciprocals are all the same number the slope is 0/0, and `.donor_wls()`
## stopped with R's "missing value where TRUE/FALSE needed" inside its own
## guard. It must stop with its own message when either raw constant is not
## finite.
##
## Two inputs reach it exactly (not only up to rounding, which gives finite
## numbers and is finding F7): log expression that is the same number for
## every donor and gene with a constant library, and fitted counts so large
## that every reciprocal underflows to 0.
test_that("V5: .donor_wls() names the variance model when its slope is 0/0", {
  num_donors <- 6
  num_genes <- 12
  design_mat <- cbind(Intercept = 1, CC_1 = rep(c(1, 0), each = 3))
  rownames(design_mat) <- paste0("d", seq_len(num_donors))
  dimnames_list <- list(rownames(design_mat), paste0("g", seq_len(num_genes)))

  set.seed(10)
  noise_mat <- matrix(stats::rnorm(num_donors * num_genes),
                      nrow = num_donors, dimnames = dimnames_list)
  input_list <- list(
    constant = list(
      log_mat = matrix(0, nrow = num_donors, ncol = num_genes,
                       dimnames = dimnames_list),
      library_sum = matrix(1, nrow = num_donors, ncol = num_genes,
                           dimnames = dimnames_list)
    ),
    underflow = list(
      log_mat = 800 + noise_mat,
      library_sum = matrix(1, nrow = num_donors, ncol = num_genes,
                           dimnames = dimnames_list)
    )
  )

  for(label in names(input_list)){
    expect_error(.donor_wls(log_mat = input_list[[label]]$log_mat,
                            library_sum = input_list[[label]]$library_sum,
                            design_mat = design_mat),
                 regexp = "variance model.*not finite", info = label)
  }

  # Ordinary input next to it still runs: the guard is not a blanket stop.
  res <- .donor_wls(log_mat = noise_mat,
                    library_sum = matrix(1, nrow = num_donors,
                                         ncol = num_genes,
                                         dimnames = dimnames_list),
                    design_mat = design_mat)
  expect_true(all(is.finite(res$variance_coef_raw)))
})
