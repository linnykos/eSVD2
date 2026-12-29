context("Test compute_log_fold_change: decisions R1 to R4 of round 6")

# The tests of Kevin's answers to R1 to R4, the four findings that the code
# review of round 5 left open, at the end of
# additional_context/test-plan_2026-12-05_donor-wls-phase5.md (his answers
# are in additional_context/2026-12-29_test-plan-donor-wls_decisions_round6.txt).
# Written before the fixes. Drafted by Claude.

# The wide fixture with one covariate, `Pct`, that varies within individuals.
.round6_seurat <- function(){
  dat_list <- .wide_data()
  covariate_df <- dat_list$covariate_df
  set.seed(10)
  covariate_df$Pct <- stats::runif(nrow(covariate_df), min = 1, max = 2)
  .tiny_seurat(dat = dat_list$dat,
               covariate_df = covariate_df,
               individual_vec = dat_list$individual_vec)
}

.round6_esvd <- function(seurat_obj, ...){
  .muffle_locfdr_fallback(
    eSVD(batch_var_prefix = NULL,
         case_control_levels = c("0", "1"),
         case_control_var = "CC",
         categorical_vars = "Sex",
         id_var = "Individual",
         seurat_obj = seurat_obj,
         k = 2,
         max_iter = 2,
         ...)
  )
}

.round6_init <- function(dat = .tiny_counts(),
                         individual_vec = .tiny_data()$individual_vec){
  covariates <- .tiny_covariates()
  suppressWarnings(
    initialize_esvd(dat = dat,
                    covariates = covariates,
                    metadata_individual = individual_vec,
                    bool_intercept = TRUE,
                    case_control_variable = "CC_1",
                    k = 2,
                    lambda = 0.1,
                    metadata_case_control = covariates[, "CC_1"],
                    verbose = 0)
  )
}

.round6_as_sparse <- function(dat){
  methods::as(methods::as(dat * 1.0, "dMatrix"), "CsparseMatrix")
}

# Evaluates `expr` and returns its value with the messages of its warnings.
.round6_collect_warnings <- function(expr){
  message_vec <- character(0)
  value <- withCallingHandlers(expr, warning = function(cnd){
    message_vec <<- c(message_vec, conditionMessage(cnd))
    invokeRestart("muffleWarning")
  })
  list(message_vec = message_vec, value = value)
}

## R1 (option b). The warning of E4, a covariate that the fold change is
## adjusted for nowhere, depends on the input alone, but came from the last
## step, after the fit. `eSVD()` now gives it before the fit, and the
## worker's own copy is muffled inside `eSVD()`.
##
## `initialize_esvd()` is mocked to stop, so a warning seen in the first
## block can only have come before the fit. The second block counts the
## warnings of a whole run: one, not two and not none.
test_that("R1: eSVD() names an unadjusted covariate once, before the fit", {
  skip_if_not_installed("SeuratObject")
  seurat_obj <- .round6_seurat()
  numerical_vars <- c("Age", "Pct")

  res <- .round6_collect_warnings(
    try(with_mocked_bindings(
      .round6_esvd(seurat_obj,
                   numerical_vars = numerical_vars,
                   bool_covariates_as_library = FALSE),
      initialize_esvd = function(...) stop("the fit was reached")
    ), silent = TRUE)
  )
  expect_match(as.character(res$value), "the fit was reached")
  early_vec <- grep("not adjusted", res$message_vec, value = TRUE)
  expect_length(early_vec, 1)
  expect_match(early_vec, "`Pct`", fixed = TRUE)
  expect_false(grepl("Age", early_vec, fixed = TRUE))

  for(bool_diet in c(TRUE, FALSE)){
    res <- .round6_collect_warnings(
      .round6_esvd(seurat_obj,
                   numerical_vars = numerical_vars,
                   bool_covariates_as_library = FALSE,
                   bool_diet = bool_diet)
    )
    expect_length(grep("not adjusted", res$message_vec), 1)
    expect_true(any(is.finite(res$value$log2fc_vec)),
                info = paste0("bool_diet = ", bool_diet))
  }

  # Called directly, after eSVD(), the function still warns.
  expect_warning(.muffle_lfc_null(compute_log_fold_change(res$value)),
                 regexp = "not adjusted")

  # Under the default setting there is nothing to warn about.
  res <- .round6_collect_warnings(
    .round6_esvd(seurat_obj, numerical_vars = numerical_vars)
  )
  expect_length(grep("not adjusted", res$message_vec), 0)
})

## R1, the case the decision is about: under `options(warn = 2)` the run
## must stop before the fit, and not after it with the object lost.
test_that("R1: under warn = 2 the unadjusted covariate stops eSVD() early", {
  skip_if_not_installed("SeuratObject")
  seurat_obj <- .round6_seurat()
  bool_fit_reached <- FALSE

  withr::local_options(warn = 2)
  expect_error(
    with_mocked_bindings(
      .round6_esvd(seurat_obj,
                   numerical_vars = c("Age", "Pct"),
                   bool_covariates_as_library = FALSE),
      initialize_esvd = function(...){
        bool_fit_reached <<- TRUE
        stop("the fit was reached")
      }
    ),
    regexp = "not adjusted"
  )
  expect_false(bool_fit_reached)
})

## R2 (option b). The comparison of E7 was made by the last step only.
## `initialize_esvd()` stored a `metadata_individual` named by the cells in
## another order, and the test steps read it by position, so the p-values
## were computed with the wrong individuals before the fold change refused
## the vector.
##
## As in E7, only the cell names in another order are refused: names left
## behind by `lookup_vec[as.character(x)]` are not cell names.
test_that("R2: initialize_esvd() refuses individuals named by reordered cells", {
  dat <- .tiny_counts()
  individual_vec <- .tiny_data()$individual_vec
  named_vec <- stats::setNames(individual_vec, rownames(dat))
  set.seed(10)
  permuted_vec <- named_vec[sample(length(named_vec))]
  expect_false(identical(names(permuted_vec), rownames(dat)))

  for(storage in c("dense", "sparse")){
    storage_dat <- if(storage == "sparse") .round6_as_sparse(dat) else dat
    expect_error(.round6_init(dat = storage_dat,
                              individual_vec = permuted_vec),
                 regexp = "`metadata_individual`.*another order",
                 info = storage)
  }

  reference <- .round6_init()
  lookup_vec <- stats::setNames(levels(individual_vec),
                                levels(individual_vec))
  leftover_vec <- factor(lookup_vec[as.character(individual_vec)],
                         levels = levels(individual_vec))
  expect_false(is.null(names(leftover_vec)))
  for(accepted_vec in list(named_vec, leftover_vec)){
    res <- .round6_init(individual_vec = accepted_vec)
    expect_identical(as.character(res$individual),
                     as.character(reference$individual))
    expect_identical(res$fit_Init$z_mat, reference$fit_Init$z_mat)
  }

  # Without cell names on the counts there is nothing to compare.
  unnamed_dat <- dat
  rownames(unnamed_dat) <- NULL
  expect_true(inherits(.round6_init(dat = unnamed_dat,
                                    individual_vec = named_vec), "eSVD"))
})

## R3 (option a). The whole-number check of E10 stays exact, and its message
## now lets a user tell rounding error (counts that went through
## `expm1(log1p())`) from counts that are not counts: it gives the largest
## distance from a whole number and suggests `round()`.
##
## 3 + 2^-40 is stored exactly, so the distance printed is 9.09e-13. The
## 0.25 beside it in the second case shows that it is the largest one.
test_that("R3: the non-integer message gives the largest distance and round()", {
  for(storage in c("dense", "sparse")){
    dat <- .tiny_counts() * 1.0
    dat[4, 2] <- 3 + 2^-40
    dat[50, 9] <- 5 - 2^-41
    small_dat <- if(storage == "sparse") .round6_as_sparse(dat) else dat
    expect_error(.round6_init(dat = small_dat),
                 regexp = "\\b2 entries.*9\\.09e-13.*round\\(\\)",
                 info = storage)
    # What the message suggests must work.
    expect_true(inherits(.round6_init(dat = round(small_dat)), "eSVD"),
                info = storage)

    dat[97, 15] <- 2.75
    large_dat <- if(storage == "sparse") .round6_as_sparse(dat) else dat
    expect_error(.round6_init(dat = large_dat),
                 regexp = "\\b3 entries.*0\\.25", info = storage)

    # An infinite entry has no distance, and `round()` does not repair it.
    dat <- .tiny_counts() * 1.0
    dat[4, 2] <- Inf
    inf_dat <- if(storage == "sparse") .round6_as_sparse(dat) else dat
    message_val <- tryCatch(.round6_init(dat = inf_dat),
                            error = conditionMessage)
    expect_match(message_val, "infinite", info = storage)
    expect_false(grepl("round()", message_val, fixed = TRUE), info = storage)
    expect_false(grepl("NaN|-Inf", message_val), info = storage)
  }
})

## R4 (option b). The save after the p-values (E3) was unguarded, so a full
## disk or a dropped network path at that moment lost a finished fit. Its
## error is now a warning. The earlier saves still stop: the work is not
## done when they run.
##
## The step just before the last save is mocked to delete the folder after
## doing its work, so that the last save is the only one that fails. That
## step differs between the two routes.
test_that("R4: a failure of the last save does not lose the fit", {
  skip_if_not_installed("SeuratObject")
  seurat_obj <- .wide_seurat()

  for(bool_diet in c(TRUE, FALSE)){
    label <- paste0("bool_diet = ", bool_diet)
    save_dir <- withr::local_tempfile()
    dir.create(save_dir)
    save_file <- file.path(save_dir, "esvd.RData")
    run <- function(){
      .round6_esvd(seurat_obj, numerical_vars = "Age", bool_diet = bool_diet,
                   intermediate_save = save_file)
    }

    if(bool_diet){
      original <- compute_test_per_gene
      res <- .round6_collect_warnings(with_mocked_bindings(
        run(),
        compute_test_per_gene = function(...){
          obj <- original(...)
          expect_true(file.exists(save_file))
          unlink(save_dir, recursive = TRUE)
          obj
        }
      ))
    } else {
      original <- compute_pvalue
      res <- .round6_collect_warnings(with_mocked_bindings(
        run(),
        compute_pvalue = function(...){
          obj <- original(...)
          expect_true(file.exists(save_file))
          unlink(save_dir, recursive = TRUE)
          obj
        }
      ))
    }

    expect_length(grep("`intermediate_save`", res$message_vec, fixed = TRUE),
                  1)
    expect_true(!is.null(res$value$pvalue_list), info = label)
    expect_true(any(is.finite(res$value$log2fc_vec)), info = label)
    expect_false("log2fc_error" %in% names(res$value$param), info = label)
  }

  # The first save fails before any work is done, and still stops.
  expect_error(suppressWarnings(
    .round6_esvd(seurat_obj, numerical_vars = "Age",
                 intermediate_save = file.path(withr::local_tempfile(),
                                               "esvd.RData"))
  ))
})
