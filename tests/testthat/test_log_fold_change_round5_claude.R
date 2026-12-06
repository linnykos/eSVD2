context("Test compute_log_fold_change: decisions E1 to E13 of round 5")

# The tests of Kevin's answers to E1 to E10 of
# additional_context/test-plan_2026-12-05_donor-wls-phase5.md (his answers
# are in additional_context/2026-12-05_test-plan-donor-wls_decisions_round5.txt)
# and the three tests of behaviour already decided, E11 to E13. E1 to E7 and
# E10 were written before their fixes. E8 changes nothing and E9 is an
# example, so neither has a test. Drafted by Claude; not yet reviewed.

.round5_init <- function(dat){
  dat_list <- .tiny_data()
  covariates <- .tiny_covariates()
  suppressWarnings(
    initialize_esvd(dat = dat,
                    covariates = covariates,
                    metadata_individual = dat_list$individual_vec,
                    bool_intercept = TRUE,
                    case_control_variable = "CC_1",
                    k = 2,
                    lambda = 0.1,
                    metadata_case_control = covariates[, "CC_1"],
                    verbose = 0)
  )
}

.round5_as_sparse <- function(dat){
  methods::as(methods::as(dat * 1.0, "dMatrix"), "CsparseMatrix")
}

.round5_esvd <- function(seurat_obj, bool_diet, ...){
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
         max_iter = 2,
         ...)
  )
}

.round5_planted_stop <- function(...){
  stop("planted failure of the last step")
}

## E1 (decision E1, option a). Every step up to `compute_pvalue()` works on
## the genes by position and `compute_log_fold_change()` stores its pair by
## name, so with two genes of one name the first received the second one's
## fold change and the second was NA, silently. The most upstream function
## refuses such a matrix, as it refuses a negative count (D1), and a matrix
## whose genes have no name at all.
##
## The duplicated name is "gene7", which is the prefix of no other gene
## name, so the pattern cannot be met by another gene's name in the message.
test_that("E1: initialize_esvd() refuses duplicated or missing gene names", {
  grid <- expand.grid(storage = c("dense", "sparse"),
                      fault = c("duplicated", "none", "NA", "empty"),
                      stringsAsFactors = FALSE)
  for(i in seq_len(nrow(grid))){
    label <- paste0(grid$storage[i], ", ", grid$fault[i])
    dat <- .tiny_counts()
    if(grid$fault[i] == "duplicated") colnames(dat)[2] <- "gene7"
    if(grid$fault[i] == "none") colnames(dat) <- NULL
    if(grid$fault[i] == "NA") colnames(dat)[2] <- NA
    if(grid$fault[i] == "empty") colnames(dat)[2] <- ""
    if(grid$storage[i] == "sparse") dat <- .round5_as_sparse(dat)

    regexp <- if(grid$fault[i] == "duplicated") "gene7" else "gene names"
    expect_error(.round5_init(dat), regexp = regexp, info = label)
  }

  # The fixture as it is still initializes: the check is not a blanket stop.
  expect_true(inherits(.round5_init(.tiny_counts()), "eSVD"))
})

## E10 (Kevin: "Non-integer inputs are not allowed"). Nothing in `R/`
## asserted that the counts are whole numbers, and one entry of 2.5 ran the
## whole pipeline without a word. The check is beside D1's, and gives the
## number of offending entries. A matrix of whole numbers stored as doubles
## is a count matrix and must still run.
test_that("E10: initialize_esvd() refuses non-integer counts, dense and sparse", {
  grid <- expand.grid(storage = c("dense", "sparse"),
                      num_fractional = c(1, 3),
                      stringsAsFactors = FALSE)
  for(i in seq_len(nrow(grid))){
    label <- paste0(grid$storage[i], ", ", grid$num_fractional[i],
                    " fractional")
    dat <- .tiny_counts() * 1.0
    dat[cbind(c(4, 50, 97)[seq_len(grid$num_fractional[i])],
              c(2, 9, 15)[seq_len(grid$num_fractional[i])])] <- 2.5
    if(grid$storage[i] == "sparse") dat <- .round5_as_sparse(dat)

    expect_error(.round5_init(dat), regexp = "integer", info = label)
    expect_error(.round5_init(dat),
                 regexp = paste0("\\b", grid$num_fractional[i], "\\b"),
                 info = label)
  }

  expect_true(inherits(.round5_init(.tiny_counts() * 1.0), "eSVD"))
  expect_true(inherits(.round5_init(.round5_as_sparse(.tiny_counts())),
                       "eSVD"))
})

## E2 (decision E2, option a). The library is formed `block_size` cells at
## a time with `seq(1, n, by = block_size)`; at 2.5 some cells were skipped
## and others counted twice, and the result was finite (shift 0.078 against
## 0.056). The size must be a whole number of at least 1.
##
## The whole sizes next to the refused ones are what show that the block
## walk itself is untouched.
test_that("E2: a block size that is not a whole number of at least 1 is refused", {
  cohort <- .lfc_cohort(num_donors = 8, num_cells = 15, num_genes = 60)
  reference <- .lfc_run(cohort)

  for(block_size in list(2.5, 0.5, 0, -3, NA_real_, Inf, c(10, 20))){
    expect_error(.lfc_run(cohort, block_size = block_size),
                 regexp = "block_size",
                 info = paste0(block_size, collapse = ", "))
  }
  for(block_size in c(1, 7, 1e6)){
    res <- .lfc_run(cohort, block_size = block_size)
    expect_equal(res$log2fc_uncentered_vec, reference$log2fc_uncentered_vec,
                 tolerance = 1e-12, info = paste0("block_size ", block_size))
  }
})

## E3 (decision E3, option b). Under `options(warn = 2)` the warning of V3
## is an error and `eSVD()` returns nothing, and the last save to
## `intermediate_save` was before the test step, so the p-values were lost
## with the object. `eSVD()` now saves once more after the p-values and
## before the fold change.
##
## The step is mocked to stop, so the file can only have been written
## before it. Both routes are run because each had its last save at a
## different stage. The second block is the case the decision is about.
test_that("E3: intermediate_save holds the p-values when the fold change stops", {
  skip_if_not_installed("SeuratObject")
  seurat_obj <- .tiny_seurat()

  for(bool_diet in c(TRUE, FALSE)){
    label <- paste0("bool_diet = ", bool_diet)
    save_file <- withr::local_tempfile(fileext = ".RData")
    expect_warning(
      res <- with_mocked_bindings(
        .round5_esvd(seurat_obj, bool_diet = bool_diet,
                     intermediate_save = save_file),
        compute_log_fold_change = .round5_planted_stop
      ),
      regexp = "planted failure of the last step",
      info = label
    )

    saved_env <- new.env()
    load(save_file, envir = saved_env)
    saved_obj <- saved_env$eSVD_obj
    expect_true(!is.null(saved_obj$pvalue_list), info = label)
    expect_equal(saved_obj$teststat_vec, res$teststat_vec, info = label)
    expect_equal(saved_obj$pvalue_list, res$pvalue_list, info = label)
  }

  save_file <- withr::local_tempfile(fileext = ".RData")
  withr::local_options(warn = 2)
  expect_error(
    with_mocked_bindings(
      .round5_esvd(seurat_obj, bool_diet = TRUE,
                   intermediate_save = save_file),
      compute_log_fold_change = .round5_planted_stop
    ),
    regexp = "planted failure of the last step"
  )
  saved_env <- new.env()
  load(save_file, envir = saved_env)
  expect_true(!is.null(saved_env$eSVD_obj$pvalue_list))
  expect_true(all(is.finite(saved_env$eSVD_obj$teststat_vec)))
})

## E5 (decision E5, option c). `eSVD()` turns any error of the last step
## into a warning, and once the warning has scrolled away an object with an
## all-NA pair does not say why. The message is recorded as
## `param$log2fc_error`, and the next successful call removes it.
##
## The non-diet object is used so that the later call needs nothing but
## the object.
test_that("E5: the failure is recorded in param and cleared by a success", {
  skip_if_not_installed("SeuratObject")
  seurat_obj <- .tiny_seurat()

  expect_warning(
    failed_obj <- with_mocked_bindings(
      .round5_esvd(seurat_obj, bool_diet = FALSE),
      compute_log_fold_change = .round5_planted_stop
    ),
    regexp = "planted failure of the last step"
  )
  expect_identical(failed_obj$param$log2fc_error,
                   "planted failure of the last step")
  expect_true(all(is.na(failed_obj$log2fc_vec)))

  fixed_obj <- .muffle_lfc_null(compute_log_fold_change(failed_obj))
  expect_false("log2fc_error" %in% names(fixed_obj$param))
  expect_true(all(is.finite(fixed_obj$log2fc_vec)))
  expect_true(all(.lfc_param_names() %in% names(fixed_obj$param)))

  # A run with no failure records none.
  clean_obj <- .muffle_lfc_null(.round5_esvd(seurat_obj, bool_diet = FALSE))
  expect_false("log2fc_error" %in% names(clean_obj$param))
})

## E4 (decision E4, option b). With `bool_covariates_as_library = FALSE`
## the library is `Log_UMI` and the intercept alone, and the donor-level
## design takes only covariates that are constant within a donor. A
## covariate that varies within donors is then adjusted nowhere (0.63 log2
## of bias on the null genes in the probe), and the function said nothing.
## It warns and names the covariate.
##
## `Age` is donor-level and so in the design under both settings: the
## warning must name `Pct` and not `Age`. Under `TRUE` every covariate is
## in the library and there is nothing to warn about.
test_that("E4: a covariate in neither the library nor the design is named", {
  cohort <- .lfc_cohort(num_donors = 8, num_cells = 15, num_genes = 60,
                        bool_cell_covariate = TRUE)
  collect_warnings <- function(bool_covariates_as_library){
    message_vec <- character(0)
    withCallingHandlers(
      do.call(.compute_log_fold_change,
              c(.lfc_args(cohort),
                list(bool_covariates_as_library = bool_covariates_as_library))),
      warning = function(cnd){
        message_vec <<- c(message_vec, conditionMessage(cnd))
        invokeRestart("muffleWarning")
      }
    )
    message_vec
  }

  false_vec <- grep("not adjusted", collect_warnings(FALSE), value = TRUE)
  expect_length(false_vec, 1)
  expect_match(false_vec, "`Pct`", fixed = TRUE)
  expect_false(grepl("Age", false_vec, fixed = TRUE))
  expect_match(false_vec, "bool_covariates_as_library", fixed = TRUE)

  expect_length(grep("not adjusted", collect_warnings(TRUE), value = TRUE), 0)

  # With no cell-level covariate the setting alone does not warn.
  cohort <- .lfc_cohort(num_donors = 8, num_cells = 15, num_genes = 60)
  expect_length(grep("not adjusted", collect_warnings(FALSE), value = TRUE), 0)
})

## E6 (decision E6, option b). Three stops blamed the wrong input: a count
## that is NA or Inf ended in "the fitted expected counts are all equal", a
## covariate that is NA in "the fitted coefficients of that gene are out of
## range" for every gene, and a pair without names in `report_results()`
## as "!is.null(names(vec)) is not TRUE". None is reachable from an object
## the package built; each message now names what is wrong.
test_that("E6: three stops name the input that is at fault", {
  cohort <- .lfc_cohort(num_donors = 6, num_cells = 12, num_genes = 15)

  for(bad_value in c(NA_real_, Inf)){
    bad_cohort <- cohort
    storage.mode(bad_cohort$dat) <- "double"
    bad_cohort$dat[3, 2] <- bad_value
    expect_error(.lfc_stages(bad_cohort), regexp = "summed count",
                 info = paste0("count ", bad_value))
    expect_error(.lfc_stages(bad_cohort), regexp = "`g2`",
                 info = paste0("count ", bad_value))
  }

  bad_cohort <- cohort
  bad_cohort$covariates[3, "Log_UMI"] <- NA
  expect_error(.lfc_stages(bad_cohort),
               regexp = "the covariates or the fitted coefficients")
})

test_that("E6: report_results() names a pair that has no gene names", {
  skip_if_not_installed("SeuratObject")
  esvd_obj <- .wide_esvd_obj(bool_diet = FALSE)

  for(element_name in c("log2fc_vec", "log2fc_se_vec")){
    unnamed_obj <- esvd_obj
    names(unnamed_obj[[element_name]]) <- NULL
    expect_error(report_results(unnamed_obj), regexp = element_name,
                 info = paste0(element_name, " unnamed"))

    other_obj <- esvd_obj
    names(other_obj[[element_name]])[1] <- "not_a_gene"
    expect_error(report_results(other_obj), regexp = element_name,
                 info = paste0(element_name, " other genes"))
  }

  expect_true(is.data.frame(report_results(esvd_obj)))
})

## E7 (decision E7, option b). The worker checks `covariates` against `dat`
## by row name and did not check the individuals: a named vector in another
## cell order was used by position and returned numbers (every fold change
## changed). A vector named by the cells of `dat` in another order is
## refused.
##
## Kevin narrowed the decision when the first version (any names must equal
## the row names) stopped test I2: names that are not cell names at all are
## what `lookup_vec[as.character(x)]` leaves behind, and are ignored. So a
## vector named as `dat`, one with a lookup's names and one compared with
## an unnamed `dat` all give the reference exactly.
test_that("E7: an individual vector named by reordered cells is refused", {
  cohort <- .lfc_cohort(num_donors = 8, num_cells = 15, num_genes = 60)
  reference <- .lfc_run(cohort)

  set.seed(10)
  permutation_idx <- sample(nrow(cohort$dat))
  permuted_vec <- cohort$individual_vec
  names(permuted_vec) <- rownames(cohort$dat)
  permuted_vec <- permuted_vec[permutation_idx]
  expect_error(.lfc_run(cohort, individual_vec = permuted_vec),
               regexp = "individual_vec")

  named_vec <- cohort$individual_vec
  names(named_vec) <- rownames(cohort$dat)
  res <- .lfc_run(cohort, individual_vec = named_vec)
  expect_identical(res$log2fc_uncentered_vec, reference$log2fc_uncentered_vec)

  lookup_vec <- stats::setNames(levels(cohort$individual_vec),
                                levels(cohort$individual_vec))
  leftover_vec <- factor(lookup_vec[as.character(cohort$individual_vec)],
                         levels = levels(cohort$individual_vec))
  expect_false(is.null(names(leftover_vec)))
  res <- .lfc_run(cohort, individual_vec = leftover_vec)
  expect_identical(res$log2fc_uncentered_vec, reference$log2fc_uncentered_vec)

  # Without names on either side there is nothing to compare.
  unnamed_cohort <- cohort
  rownames(unnamed_cohort$dat) <- NULL
  rownames(unnamed_cohort$covariates) <- NULL
  res <- .lfc_run(unnamed_cohort, individual_vec = named_vec)
  expect_identical(res$log2fc_uncentered_vec, reference$log2fc_uncentered_vec)
})

## E11. Decision V3 through `eSVD_helper()`: the helper removes the
## all-zero genes, runs `eSVD()` and reinserts them, so a failure of the
## last step must leave a pair with one NA per gene of the padded object,
## and the object must still be usable by the two functions a user would
## call next.
test_that("E11: eSVD_helper() pads the NA pair of a failed fold change", {
  skip_if_not_installed("SeuratObject")
  dat_list <- .wide_data()
  dat <- dat_list$dat
  zero_idx <- c(3, 17)
  dat[, zero_idx] <- 0
  seurat_obj <- .tiny_seurat(dat = dat,
                             covariate_df = dat_list$covariate_df,
                             individual_vec = dat_list$individual_vec)

  expect_warning(
    res <- with_mocked_bindings(
      .muffle_locfdr_fallback(
        eSVD_helper(batch_var_prefix = NULL,
                    case_control_levels = c("0", "1"),
                    case_control_var = "CC",
                    categorical_vars = "Sex",
                    id_var = "Individual",
                    numerical_vars = "Age",
                    seurat_obj = seurat_obj,
                    k = 2,
                    max_iter = 2)
      ),
      compute_log_fold_change = .round5_planted_stop
    ),
    regexp = "planted failure of the last step"
  )

  expect_length(res$teststat_vec, ncol(dat))
  for(element_name in c("log2fc_vec", "log2fc_se_vec")){
    expect_identical(names(res[[element_name]]), names(res$teststat_vec),
                     info = element_name)
    expect_true(all(is.na(res[[element_name]])), info = element_name)
  }

  recomputed_obj <- .muffle_locfdr_fallback(
    recompute_pvalue(res, cap_multiplier = 5, seurat_obj = seurat_obj)
  )
  expect_identical(names(recomputed_obj$log2fc_vec),
                   names(res$teststat_vec))

  filled_obj <- .muffle_lfc_null(
    compute_log_fold_change(res, seurat_obj = seurat_obj)
  )
  expect_identical(names(filled_obj$log2fc_vec), names(res$teststat_vec))
  expect_equal(unname(which(is.na(filled_obj$log2fc_vec))), zero_idx)
  expect_equal(unname(which(is.na(filled_obj$log2fc_se_vec))), zero_idx)
})

## E12. A diet object rebuilds its counts and covariates from the Seurat
## object. X2 covers the Seurat object as fitted; a user's object may have
## been reordered since, and the pair must not depend on that order.
##
## `seurat_obj[gene_idx, cell_idx]` keeps the object's own order (the
## Phase 5 probe OBJ-5 used it and so compared the object with itself), so
## the reordered object is built from reordered inputs, and the test first
## asserts that both orders really differ.
test_that("E12: a reordered Seurat object gives a diet object the same pair", {
  skip_if_not_installed("SeuratObject")
  diet_obj <- .wide_esvd_obj(bool_diet = TRUE)
  seurat_obj <- .wide_seurat()
  dat_list <- .wide_data()

  set.seed(10)
  cell_idx <- sample(nrow(dat_list$dat))
  set.seed(11)
  gene_idx <- sample(ncol(dat_list$dat))
  shuffled_seurat <- .tiny_seurat(
    dat = dat_list$dat[cell_idx, gene_idx],
    covariate_df = dat_list$covariate_df[cell_idx, , drop = FALSE],
    individual_vec = dat_list$individual_vec[cell_idx]
  )
  expect_false(identical(colnames(shuffled_seurat), colnames(seurat_obj)))
  expect_false(identical(rownames(shuffled_seurat), rownames(seurat_obj)))
  expect_setequal(colnames(shuffled_seurat), colnames(seurat_obj))

  res <- .muffle_lfc_null(
    compute_log_fold_change(diet_obj, seurat_obj = shuffled_seurat)
  )
  expect_equal(res$log2fc_vec, diet_obj$log2fc_vec, tolerance = 1e-12)
  expect_equal(res$log2fc_se_vec, diet_obj$log2fc_se_vec, tolerance = 1e-12)
})

## E13. The rule is invariant to the scale of the library (a constant
## added to `Log_UMI` moves every donor's log expression of every gene by
## the same number, which the intercept takes) and must be stable under a
## perturbation of the fitted coefficients far below their precision. The
## tolerances are those of finding F1: rounding upstream of the trend,
## 1e-4 relative downstream.
test_that("E13: the pair is invariant to the library's scale and stable in z_mat", {
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 20, num_genes = 200,
                        effect = 1)
  reference <- .lfc_run(cohort)

  for(log_scale in c(log(1e6), -log(1e6))){
    scaled_cohort <- cohort
    scaled_cohort$covariates[, "Log_UMI"] <-
      scaled_cohort$covariates[, "Log_UMI"] + log_scale
    .expect_same_lfc_result(.lfc_run(scaled_cohort), reference,
                            label = paste0("log scale ", signif(log_scale, 3)))
  }

  for(seed_number in seq_len(3)){
    set.seed(seed_number)
    perturbed_cohort <- cohort
    perturbed_cohort$z_mat <- perturbed_cohort$z_mat +
      1e-9 * matrix(stats::rnorm(length(cohort$z_mat)),
                    nrow = nrow(cohort$z_mat))
    .expect_same_lfc_result(.lfc_run(perturbed_cohort), reference,
                            label = paste0("perturbation, seed ", seed_number))
  }
})
