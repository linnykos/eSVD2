context("Test the wiring of compute_log_fold_change")

# Section 9 of additional_context/test-plan_2026-12-04_donor-wls.md (X1 to
# X12), with the tests of sections 4 and 10 that need an `eSVD` object (G6,
# I8, I9): the exported method `compute_log_fold_change()`, and what
# `eSVD()`, `eSVD_helper()`, `report_results()` and `recompute_pvalue()` do
# with the pair. Each test carries its plan ID.
# Drafted by Claude before the function was written; not yet reviewed.
#
# Two fitted fixtures. F-WIDE (60 genes, 8 individuals) is centred; F-TINY
# (20 genes, 6 individuals) has fewer than 50 genes, so the port reports it
# uncentred with a warning, which `.muffle_lfc_null()` muffles where the
# test is about something else.

# ---- fixtures ---------------------------------------------------------------

.port <- function(...){
  .muffle_lfc_null(compute_log_fold_change(...))
}

.lfc_object_names <- function(){
  c("log2fc_vec", "log2fc_se_vec")
}

.expect_same_stored_pair <- function(res, reference, tolerance = 1e-8,
                                     label = ""){
  for(element_name in .lfc_object_names()){
    expect_equal(res[[element_name]], reference[[element_name]],
                 tolerance = tolerance, info = paste0(label, element_name))
  }
  for(param_name in .lfc_param_names()){
    expect_equal(res$param[[param_name]], reference$param[[param_name]],
                 tolerance = tolerance, info = paste0(label, param_name))
  }
}

# The steps of `eSVD()` on F-WIDE, called one by one with `eSVD()`'s
# defaults, up to and including the p-values and WITHOUT the fold change:
# what a user of the stepwise pipeline of the vignette holds.
.wide_stepwise_obj <- function(){
  if(!is.null(.fixture_cache$wide_stepwise)){
    return(.fixture_cache$wide_stepwise)
  }
  seurat_obj <- .wide_seurat()
  mat <- .extract_count_matrix(seurat_obj)
  input_list <- .prepare_esvd_covariates(mat = mat,
                                         metadata_df = seurat_obj@meta.data,
                                         case_control_levels = c("0", "1"),
                                         case_control_var = "CC",
                                         categorical_vars = "Sex",
                                         id_var = "Individual",
                                         numerical_vars = "Age")
  covariates <- input_list$covariates
  cc_variable <- input_list$case_control_variable

  esvd_obj <- initialize_esvd(dat = mat,
                              covariates = covariates,
                              case_control_variable = cc_variable,
                              bool_intercept = TRUE,
                              k = 2,
                              lambda = 0.1,
                              metadata_case_control = covariates[, cc_variable],
                              metadata_individual = input_list$individual_vec,
                              verbose = 0)
  esvd_obj <- reparameterization_esvd_covariates(input_obj = esvd_obj,
                                                 fit_name = "fit_Init",
                                                 omitted_variables = "Log_UMI")
  esvd_obj <- opt_esvd(input_obj = esvd_obj,
                       l2pen = 0.1,
                       max_iter = 100,
                       offset_variables = setdiff(colnames(esvd_obj$covariates),
                                                  cc_variable),
                       tol = 1e-6,
                       verbose = 0,
                       fit_name = "fit_First",
                       fit_previous = "fit_Init")
  esvd_obj <- reparameterization_esvd_covariates(input_obj = esvd_obj,
                                                 fit_name = "fit_First",
                                                 omitted_variables = "Log_UMI")
  esvd_obj <- opt_esvd(input_obj = esvd_obj,
                       l2pen = 0.1,
                       max_iter = 100,
                       offset_variables = NULL,
                       tol = 1e-6,
                       verbose = 0,
                       fit_name = "fit_Second",
                       fit_previous = "fit_First")
  esvd_obj <- reparameterization_esvd_covariates(input_obj = esvd_obj,
                                                 fit_name = "fit_Second",
                                                 omitted_variables = NULL)
  esvd_obj <- estimate_nuisance(input_obj = esvd_obj,
                                bool_covariates_as_library = TRUE,
                                bool_library_includes_interept = TRUE,
                                bool_use_log = FALSE,
                                cap_multiplier = 10,
                                verbose = 0)
  esvd_obj <- compute_posterior(input_obj = esvd_obj,
                                bool_adjust_covariates = FALSE,
                                alpha_max = 2 * max(esvd_obj$dat),
                                bool_covariates_as_library = TRUE,
                                bool_stabilize_underdispersion = TRUE,
                                library_min = 0.1,
                                pseudocount = 0)
  esvd_obj <- compute_test_statistic(input_obj = esvd_obj,
                                     min_cells_per_individual = 3,
                                     verbose = 0)
  esvd_obj <- .muffle_locfdr_fallback(
    compute_pvalue(input_obj = esvd_obj, min_cells_per_individual = 3)
  )

  .fixture_cache$wide_stepwise <- esvd_obj
  esvd_obj
}

# ---- X1 to X3: eSVD() and eSVD_helper() carry the pair ----------------------

## X1 (decisions A3, A5, Q2). `eSVD()` computes the pair on both paths,
## after the test step has recorded its individuals and before
## `bool_diet = TRUE` drops the counts, and the two paths agree. The port
## adds exactly two elements to the object and exactly four entries to
## `param`; `log2fc_design_dropped` is `character(0)` and not `NULL` when
## nothing was dropped, so the entry exists on every object.
test_that("X1: both paths of eSVD() carry the same pair and the same four param entries", {
  .skip_without_port()
  full_obj <- .wide_esvd_obj(bool_diet = FALSE)
  diet_obj <- .wide_esvd_obj(bool_diet = TRUE)
  expect_null(diet_obj$dat)
  expect_null(diet_obj$covariates)

  for(esvd_obj in list(full_obj, diet_obj)){
    expect_true(all(.lfc_object_names() %in% names(esvd_obj)))
    expect_true(all(.lfc_param_names() %in% names(esvd_obj$param)))
    expect_identical(names(esvd_obj$log2fc_vec), names(esvd_obj$teststat_vec))
    expect_identical(names(esvd_obj$log2fc_se_vec),
                     names(esvd_obj$teststat_vec))
    expect_true(all(is.finite(esvd_obj$log2fc_vec)))
    expect_true(all(is.finite(esvd_obj$log2fc_se_vec) &
                      esvd_obj$log2fc_se_vec > 0))
  }
  .expect_same_stored_pair(diet_obj, full_obj, tolerance = 1e-8)

  expect_true(full_obj$param$log2fc_shift != 0)
  expect_true(full_obj$param$log2fc_null_method %in%
                c("locfdr", "truncated_mle", "simple"))
  expect_identical(full_obj$param$log2fc_design_kept, c("Age", "Sex_M"))
  expect_identical(full_obj$param$log2fc_design_dropped, character(0))

  # Exactly those: the object before and after the port is called on it.
  before_obj <- .wide_stepwise_obj()
  after_obj <- .port(before_obj)
  expect_setequal(setdiff(names(after_obj), names(before_obj)),
                  .lfc_object_names())
  expect_setequal(setdiff(names(after_obj$param), names(before_obj$param)),
                  .lfc_param_names())
  for(element_name in names(before_obj)){
    if(element_name == "param") next
    expect_identical(after_obj[[element_name]], before_obj[[element_name]],
                     info = element_name)
  }
  expect_identical(after_obj$param[names(before_obj$param)], before_obj$param)
  expect_identical(class(after_obj), class(before_obj))
})

## X2 (decision A4). The pair stored by `eSVD()` is what the exported
## function returns when called on the object afterwards; on a diet object
## the counts are rebuilt from `seurat_obj`, which is then required. When
## the object still has its counts `seurat_obj` is ignored: a Seurat object
## of ANOTHER cohort is passed, and the answer does not change.
test_that("X2: the exported function reproduces eSVD()'s pair, with and without counts", {
  .skip_without_port()
  full_obj <- .wide_esvd_obj(bool_diet = FALSE)
  diet_obj <- .wide_esvd_obj(bool_diet = TRUE)

  .expect_same_stored_pair(.port(full_obj), full_obj, tolerance = 1e-10,
                           label = "non-diet ")
  .expect_same_stored_pair(.port(diet_obj, seurat_obj = .wide_seurat()),
                           diet_obj, tolerance = 1e-8, label = "diet ")
  expect_error(.port(diet_obj), regexp = "seurat_obj")
  .expect_same_stored_pair(.port(full_obj, seurat_obj = .tiny_seurat()),
                           full_obj, tolerance = 1e-10,
                           label = "another cohort's seurat_obj ")

  # The diet object is returned as a diet object.
  redone_obj <- .port(diet_obj, seurat_obj = .wide_seurat())
  expect_null(redone_obj$dat)
  expect_null(redone_obj$covariates)
  expect_identical(names(redone_obj), names(diet_obj))
})

## X3. `eSVD_helper()` removes all-zero genes before the fit and reinserts
## them afterwards. The reinserted genes are `NA` in both vectors, the
## others equal the fit on the cohort without those genes, and both vectors
## are in the original gene order. `.reinsert_genes()` pads a fixed list of
## per-gene elements and `.remove_reinserted_genes()` strips the same list;
## both lists were emptied of the old names on 2026-12-04 and must name the
## new ones, or the vectors come back short.
test_that("X3: eSVD_helper() pads the pair with NA for the genes it removed", {
  .skip_without_port()
  dat <- .tiny_counts_with_zero_genes()
  zero_idx <- attr(dat, "zero_idx")
  helper_obj <- .muffle_lfc_null(.helper_run(dat = dat))
  reference_obj <- .muffle_lfc_null(.esvd_run(dat = .tiny_counts()[, -zero_idx]))

  for(element_name in .lfc_object_names()){
    vec <- helper_obj[[element_name]]
    expect_identical(names(vec), colnames(dat), info = element_name)
    expect_identical(unname(which(is.na(vec))), as.integer(zero_idx),
                     info = element_name)
    expect_equal(vec[-zero_idx], reference_obj[[element_name]],
                 tolerance = 1e-8, info = element_name)
  }
  expect_identical(names(helper_obj$log2fc_vec),
                   names(helper_obj$teststat_vec))

  # The stored pair is still what the exported function returns on the
  # padded object.
  seurat_obj <- .tiny_seurat(dat = dat)
  .expect_same_stored_pair(.port(helper_obj, seurat_obj = seurat_obj),
                           helper_obj, tolerance = 1e-8)

  report_df <- report_results(helper_obj)
  expect_true(all(is.na(report_df$logFC[zero_idx])))
  expect_true(all(is.na(report_df$logFC_se[zero_idx])))
})

# ---- X4, X11: report_results() ----------------------------------------------

## X4 (decisions A5, A9, Q1). `report_results()` fills `logFC` and
## `logFC_se` from the two stored vectors BY NAME: with the stored vectors
## permuted the report is unchanged. An object with neither vector (the
## stepwise pipeline before the port is called) gives `NA` in both columns
## and no warning; nothing asks which version made the object. The existing
## tests assert the column names only.
test_that("X4: report_results() reports the stored pair, joined by gene name", {
  .skip_without_port()
  esvd_obj <- .wide_esvd_obj(bool_diet = FALSE)
  report_df <- report_results(esvd_obj)

  expect_identical(report_df$genes, names(esvd_obj$teststat_vec))
  expect_equal(report_df$logFC, unname(esvd_obj$log2fc_vec[report_df$genes]),
               tolerance = 1e-12)
  expect_equal(report_df$logFC_se,
               unname(esvd_obj$log2fc_se_vec[report_df$genes]),
               tolerance = 1e-12)
  expect_true(all(is.finite(report_df$logFC)))
  expect_true(stats::sd(report_df$logFC) > 0)

  set.seed(10)
  permute_idx <- sample(length(esvd_obj$log2fc_vec))
  permuted_obj <- esvd_obj
  permuted_obj$log2fc_vec <- esvd_obj$log2fc_vec[permute_idx]
  permuted_obj$log2fc_se_vec <- esvd_obj$log2fc_se_vec[rev(permute_idx)]
  expect_equal(report_results(permuted_obj), report_df, tolerance = 1e-12)

  expect_identical(rownames(report_results(.wide_esvd_obj(bool_diet = TRUE))),
                   report_df$genes)
})

test_that("X4: report_results() gives NA and no warning for an object without the pair", {
  esvd_obj <- .small_esvd_obj()
  expect_false(any(.lfc_object_names() %in% names(esvd_obj)))

  expect_silent(report_df <- report_results(esvd_obj))
  expect_true(all(is.na(report_df$logFC)))
  expect_true(all(is.na(report_df$logFC_se)))
  expect_true(is.numeric(report_df$logFC) && is.numeric(report_df$logFC_se))
})

## X11 (the standing instruction of pass 1, decision A6). No Wald quantity
## is stored or reported: the p-value stays the posterior-based one. The
## report has exactly the columns it has today; the three p-value columns
## are identical before and after the port is called; and no element of
## the object or of `param` and no column of the report is named like a
## Wald statistic or a fold-change p-value. Fails if a `logFC_pvalue`
## column is added.
test_that("X11: no Wald p-value is stored or reported", {
  .skip_without_port()
  before_obj <- .wide_stepwise_obj()
  after_obj <- .port(before_obj)
  before_df <- report_results(before_obj)
  after_df <- report_results(after_obj)

  expect_identical(colnames(after_df),
                   c("genes", "logFC", "logFC_se", "log10pvalue", "pvalue",
                     "pvalue_adj", "nuisance_status"))
  for(column in c("genes", "log10pvalue", "pvalue", "pvalue_adj",
                  "nuisance_status")){
    expect_identical(after_df[[column]], before_df[[column]], info = column)
  }
  expect_identical(after_obj$pvalue_list, before_obj$pvalue_list)
  expect_identical(after_obj$teststat_vec, before_obj$teststat_vec)

  pattern <- "wald|logfc_p|log2fc_p|pval.*fc|fc.*pval|log2fc_df|logfc_df"
  for(esvd_obj in list(after_obj, .wide_esvd_obj(bool_diet = FALSE),
                       .wide_esvd_obj(bool_diet = TRUE))){
    name_vec <- c(names(esvd_obj), names(esvd_obj$param),
                  names(esvd_obj$pvalue_list),
                  names(esvd_obj[[esvd_obj$latest_Fit]]),
                  colnames(report_results(esvd_obj)))
    expect_length(grep(pattern, name_vec, ignore.case = TRUE, value = TRUE),
                  0)
    # The port's own additions are two per-gene vectors, one number, one
    # string and two character vectors: no statistic and no degrees of
    # freedom among them.
    expect_setequal(grep("log2fc|logfc", name_vec, ignore.case = TRUE,
                         value = TRUE),
                    c(.lfc_object_names(), .lfc_param_names(), "logFC",
                      "logFC_se"))
    expect_true(is.numeric(esvd_obj$param$log2fc_shift) &&
                  length(esvd_obj$param$log2fc_shift) == 1)
    expect_true(is.character(esvd_obj$param$log2fc_null_method) &&
                  length(esvd_obj$param$log2fc_null_method) == 1)
    expect_true(is.character(esvd_obj$param$log2fc_design_kept))
    expect_true(is.character(esvd_obj$param$log2fc_design_dropped))
  }
})

## C2 on the object (decision Q2): the centring can be undone from a saved
## object, `log2fc_vec + param$log2fc_shift` being the worker's uncentred
## value, and the recorded estimator is the worker's.
test_that("C2: the stored shift undoes the centring", {
  .skip_without_port()
  esvd_obj <- .wide_esvd_obj(bool_diet = FALSE)
  worker_res <- .lfc_run(.lfc_cohort_from_obj(esvd_obj))

  expect_equal(esvd_obj$log2fc_vec + esvd_obj$param$log2fc_shift,
               worker_res$log2fc_uncentered_vec, tolerance = 1e-10)
  expect_identical(esvd_obj$param$log2fc_null_method, worker_res$null_method)
  expect_equal(esvd_obj$log2fc_se_vec, worker_res$log2fc_se_vec,
               tolerance = 1e-10)

  # With no centring the shift is exactly 0 and the method "none".
  tiny_obj <- .port(.small_esvd_obj())
  expect_identical(tiny_obj$param$log2fc_shift, 0)
  expect_identical(tiny_obj$param$log2fc_null_method, "none")
})

## L1 on the object (decision L1(b)). The library follows the settings the
## nuisance and posterior steps recorded in `param`, not "every column but
## the arm": on an object fitted with the intercept out of the library, or
## with the covariates out of it, the stored pair is the worker's at those
## settings, and differs from the worker's at the defaults. Every other
## fixture uses the defaults, where a method that ignored `param` would pass.
test_that("L1: the stored pair follows the library settings recorded in param", {
  .skip_without_port()
  setting_list <- list(
    list(bool_library_includes_interept = FALSE),
    list(bool_covariates_as_library = FALSE)
  )
  for(setting in setting_list){
    label <- paste0(names(setting), " = FALSE")
    esvd_obj <- do.call(.wide_esvd_obj, c(list(bool_diet = FALSE), setting))
    cohort <- .lfc_cohort_from_obj(esvd_obj)
    recorded_res <- do.call(.lfc_run, c(list(cohort), setting))
    default_res <- .lfc_run(cohort)

    expect_equal(esvd_obj$log2fc_se_vec, recorded_res$log2fc_se_vec,
                 tolerance = 1e-10, info = label)
    expect_equal(esvd_obj$log2fc_vec, recorded_res$log2fc_vec,
                 tolerance = 1e-10, info = label)
    expect_true(max(abs(default_res$log2fc_se_vec /
                          recorded_res$log2fc_se_vec - 1)) > 1e-4,
                info = label)
    .expect_same_stored_pair(
      do.call(.wide_esvd_obj, c(list(bool_diet = TRUE), setting)), esvd_obj,
      tolerance = 1e-8, label = paste0(label, ", diet ")
    )
  }
})

## The warning of an uncentred cohort (decision C3) reaches the user of the
## exported function, once.
test_that("C3a: the exported function warns once when it does not centre", {
  .skip_without_port()
  warning_vec <- character(0)
  withCallingHandlers(
    compute_log_fold_change(.small_esvd_obj()),
    warning = function(cnd){
      warning_vec <<- c(warning_vec, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )

  expect_length(warning_vec, 1)
  expect_match(warning_vec, regexp = "20.*50")
})

# ---- X5 to X10: the other steps ---------------------------------------------

## X5 (decisions X5, Q2). `recompute_pvalue()` at another cap changes the
## nuisance rate and the posterior, neither of which the fold change reads,
## so the pair and its four `param` entries are identical before and after.
## And the replay of `param` must not read the four entries as arguments of
## a step: what it returns for the test is what it returns for the same
## object without them. (It has no argument that changes the two library
## booleans, which is what keeps the stored pair and a recomputed posterior
## on one library.)
test_that("X5: recompute_pvalue() leaves the pair and its param entries untouched", {
  .skip_without_port()
  expect_false(any(c("bool_covariates_as_library",
                     "bool_library_includes_interept") %in%
                     names(formals(recompute_pvalue))))

  object_list <- list(
    `non-diet` = list(esvd_obj = .wide_esvd_obj(bool_diet = FALSE),
                      seurat_obj = NULL),
    diet = list(esvd_obj = .wide_esvd_obj(bool_diet = TRUE),
                seurat_obj = .wide_seurat())
  )
  for(label in names(object_list)){
    esvd_obj <- object_list[[label]]$esvd_obj
    seurat_obj <- object_list[[label]]$seurat_obj
    redo_obj <- .muffle_locfdr_fallback(
      recompute_pvalue(esvd_obj, cap_multiplier = 3, seurat_obj = seurat_obj)
    )
    expect_identical(redo_obj[.lfc_object_names()],
                     unclass(esvd_obj)[.lfc_object_names()], info = label)
    expect_identical(redo_obj$param[.lfc_param_names()],
                     esvd_obj$param[.lfc_param_names()], info = label)

    stripped_obj <- esvd_obj
    stripped_obj[.lfc_object_names()] <- NULL
    stripped_obj$param[.lfc_param_names()] <- NULL
    stripped_redo <- .muffle_locfdr_fallback(
      recompute_pvalue(stripped_obj, cap_multiplier = 3,
                       seurat_obj = seurat_obj)
    )
    for(element_name in c("teststat_vec", "case_mean", "control_mean",
                          "pvalue_list")){
      expect_identical(redo_obj[[element_name]],
                       stripped_redo[[element_name]],
                       info = paste0(label, ", ", element_name))
    }
    # Teeth: the redo did change the test.
    expect_false(isTRUE(all.equal(redo_obj$teststat_vec,
                                  esvd_obj$teststat_vec)), info = label)
  }
})

## X5 with reinserted genes: the redo strips the genes `eSVD_helper()`
## reinserted and pads them back, and the pair must survive the round trip
## with its `NA`s in place.
test_that("X5: recompute_pvalue() keeps the padded pair of an eSVD_helper() object", {
  .skip_without_port()
  dat <- .tiny_counts_with_zero_genes()
  helper_obj <- .muffle_lfc_null(.helper_run(dat = dat))
  redo_obj <- .muffle_lfc_null(
    recompute_pvalue(helper_obj, cap_multiplier = 3,
                     seurat_obj = .tiny_seurat(dat = dat))
  )

  expect_identical(redo_obj[.lfc_object_names()],
                   unclass(helper_obj)[.lfc_object_names()])
  expect_identical(redo_obj$param[.lfc_param_names()],
                   helper_obj$param[.lfc_param_names()])
})

## X6, G6e. A rerun of the test step on a changed cohort refreshes
## `param$test_case_individuals` and `test_control_individuals` (the part
## of the deleted T-LFC-19 that was not about the fold change; nothing else
## asserts it), and the port called afterwards uses the new cohort and
## overwrites all four of its `param` entries. The oracle for the pair is
## the worker called on the object's matrices with the new arms.
test_that("X6, G6e: after the test step is rerun on a changed cohort the port follows it", {
  .skip_without_port()
  esvd_obj <- .port(.small_esvd_obj())
  expect_identical(as.character(esvd_obj$param$test_case_individuals),
                   c("indiv_4", "indiv_5", "indiv_6"))

  changed_obj <- esvd_obj
  changed_obj$case_control[changed_obj$individual == "indiv_3"] <- 1
  changed_obj$param$log2fc_design_dropped <- "stale"
  changed_obj$param$log2fc_shift <- 99
  changed_obj <- compute_test_statistic(changed_obj, verbose = 0)
  expect_setequal(as.character(changed_obj$param$test_case_individuals),
                  c("indiv_3", "indiv_4", "indiv_5", "indiv_6"))
  expect_setequal(as.character(changed_obj$param$test_control_individuals),
                  c("indiv_1", "indiv_2"))

  redone_obj <- .port(changed_obj)
  worker_res <- .lfc_run(.lfc_cohort_from_obj(changed_obj))
  expect_equal(redone_obj$log2fc_vec, worker_res$log2fc_vec,
               tolerance = 1e-10)
  expect_equal(redone_obj$log2fc_se_vec, worker_res$log2fc_se_vec,
               tolerance = 1e-10)
  expect_identical(redone_obj$param$log2fc_design_dropped,
                   worker_res$design_dropped)
  expect_identical(redone_obj$param$log2fc_shift, worker_res$shift)
  expect_false(isTRUE(all.equal(redone_obj$log2fc_vec, esvd_obj$log2fc_vec,
                                tolerance = 1e-3)))
})

## X7. The stepwise pipeline of the vignette, each step called with
## `eSVD()`'s defaults and the port last, gives the pair `eSVD()` stores.
test_that("X7: the stepwise pipeline gives the pair eSVD() stores", {
  .skip_without_port()
  stepwise_obj <- .port(.wide_stepwise_obj())

  .expect_same_stored_pair(stepwise_obj, .wide_esvd_obj(bool_diet = FALSE),
                           tolerance = 1e-8)
})

## X8 (decisions X8, Q8, A8). Called before the test step, the port stops
## and names the step to run. The arms are never derived from
## `case_control` and `individual`: the recorded vectors are the one
## definition of the cohort.
test_that("X8: before the test step the port stops, naming compute_test_statistic()", {
  .skip_without_port()
  esvd_obj <- .small_esvd_obj()
  for(param_name in c("test_case_individuals", "test_control_individuals")){
    early_obj <- esvd_obj
    early_obj$param[[param_name]] <- NULL
    expect_error(compute_log_fold_change(early_obj),
                 regexp = "compute_test_statistic", info = param_name)
  }
})

## X9. `verbose` is read: silent at 0, printing at 1 and at 2. (An argument
## accepted and never read passes every other test.)
test_that("X9: verbose prints only above 0", {
  .skip_without_port()
  esvd_obj <- .wide_stepwise_obj()

  expect_output(res_0 <- .port(esvd_obj, verbose = 0), regexp = NA)
  expect_output(res_1 <- .port(esvd_obj, verbose = 1), regexp = ".")
  expect_output(res_2 <- .port(esvd_obj, verbose = 2), regexp = ".")
  expect_identical(res_1, res_0)
  expect_identical(res_2, res_0)
  expect_output(res_default <- .port(esvd_obj), regexp = NA)
  expect_identical(res_default, res_0)
})

## X10. The pair and the four `param` entries survive `saveRDS()` /
## `readRDS()`, and the port gives the same answer on the reloaded object.
test_that("X10: the pair survives a save and reload", {
  .skip_without_port()
  esvd_obj <- .wide_esvd_obj(bool_diet = FALSE)
  rds_path <- tempfile(fileext = ".rds")
  on.exit(unlink(rds_path), add = TRUE)
  saveRDS(esvd_obj, file = rds_path)
  reloaded_obj <- readRDS(rds_path)

  expect_identical(reloaded_obj[.lfc_object_names()],
                   unclass(esvd_obj)[.lfc_object_names()])
  expect_identical(reloaded_obj$param[.lfc_param_names()],
                   esvd_obj$param[.lfc_param_names()])
  .expect_same_stored_pair(.port(reloaded_obj), esvd_obj, tolerance = 1e-10)
})

## X12a, X12b (decision Q11). The two refusals of the port that depend on
## the input alone, fewer than 10 genes (P6) and no residual degrees of
## freedom in the donor design (P7), are made by `eSVD()` BEFORE any
## fitting: the port runs last, after a fit that takes 40 to 80 minutes on
## a real cohort. `initialize_esvd()` is mocked to stop, so the test fails
## if the check runs after the fit has started. X12c: the message is the
## worker's own.
test_that("X12: eSVD() refuses up front a cohort the fold change would refuse", {
  .skip_without_port()
  run_esvd <- function(seurat_obj){
    eSVD(batch_var_prefix = NULL,
         case_control_levels = c("0", "1"),
         case_control_var = "CC",
         categorical_vars = c("Sex"),
         id_var = "Individual",
         numerical_vars = "Age",
         seurat_obj = seurat_obj,
         k = 2)
  }
  worker_message <- function(seurat_obj){
    mat <- .extract_count_matrix(seurat_obj)
    input_list <- .prepare_esvd_covariates(mat = mat,
                                           metadata_df = seurat_obj@meta.data,
                                           case_control_levels = c("0", "1"),
                                           case_control_var = "CC",
                                           categorical_vars = "Sex",
                                           id_var = "Individual",
                                           numerical_vars = "Age")
    covariates <- input_list$covariates
    z_mat <- matrix(0, nrow = ncol(mat), ncol = ncol(covariates),
                    dimnames = list(colnames(mat), colnames(covariates)))
    individual_vec <- input_list$individual_vec
    bool_case <- covariates[, "CC_1"] == 1
    tryCatch(
      .compute_log_fold_change(
        dat = mat, covariates = covariates, z_mat = z_mat,
        individual_vec = individual_vec,
        case_individuals = unique(as.character(individual_vec[bool_case])),
        control_individuals = unique(as.character(individual_vec[!bool_case])),
        case_control_variable = "CC_1"
      ),
      error = function(cnd) conditionMessage(cnd)
    )
  }

  nine_gene_seurat <- .tiny_seurat(dat = .tiny_counts()[, 1:9])
  four_donor_list <- .build_tiny_data(num_cells_per_individual = 20,
                                      num_genes = 20,
                                      num_individuals = 4,
                                      seed_number = 40)
  four_donor_seurat <- .tiny_seurat(
    dat = four_donor_list$dat,
    covariate_df = four_donor_list$covariate_df,
    individual_vec = four_donor_list$individual_vec
  )
  nine_gene_message <- worker_message(nine_gene_seurat)
  four_donor_message <- worker_message(four_donor_seurat)
  expect_match(nine_gene_message, regexp = "\\b9\\b")
  expect_match(four_donor_message, regexp = "degrees of freedom")

  local_mocked_bindings(
    initialize_esvd = function(...) stop("the fit was started")
  )
  expect_error(run_esvd(nine_gene_seurat), regexp = "\\b10\\b")
  expect_error(run_esvd(nine_gene_seurat), regexp = nine_gene_message,
               fixed = TRUE)
  expect_error(run_esvd(four_donor_seurat), regexp = "4 .*4")
  expect_error(run_esvd(four_donor_seurat), regexp = four_donor_message,
               fixed = TRUE)
  # Teeth: a cohort that passes both checks does reach the fit.
  expect_error(run_esvd(.tiny_seurat()), regexp = "the fit was started")
})

# ---- G6: the recorded arms against the cells --------------------------------

## G6a to G6d (defect P4, decision Q10). The arm of a donor is the recorded
## vector it is in, and a tested donor whose cells disagree with that
## record is an error naming the donor. The rule file read the arm from the
## donor's FIRST cell: flipping that one cell moved the donor to the other
## arm and the fold change by up to 2.36, silently. Both `eSVD()` and
## `compute_test_statistic()` already refuse a donor in both arms, so a
## disagreement reaches the port only when the object was changed after the
## test step: the record is stale, and the message says to rerun the step
## (G6e is X6 above).
test_that("G6: a tested donor whose cells disagree with its recorded arm is an error", {
  .skip_without_port()
  esvd_obj <- .small_esvd_obj()
  first_cell <- which(esvd_obj$individual == "indiv_1")[1]

  one_cell_obj <- esvd_obj
  one_cell_obj$case_control[first_cell] <- 1
  expect_error(compute_log_fold_change(one_cell_obj), regexp = "indiv_1")
  expect_error(compute_log_fold_change(one_cell_obj),
               regexp = "compute_test_statistic")

  every_cell_obj <- esvd_obj
  every_cell_obj$case_control[esvd_obj$individual == "indiv_1"] <- 1
  expect_error(compute_log_fold_change(every_cell_obj), regexp = "indiv_1")

  both_arms_obj <- esvd_obj
  both_arms_obj$param$test_case_individuals <- factor(
    c("indiv_1", as.character(esvd_obj$param$test_case_individuals)),
    levels = levels(esvd_obj$individual)
  )
  expect_error(compute_log_fold_change(both_arms_obj), regexp = "indiv_1")
})

test_that("G6d: a cell of a donor in neither recorded arm is not checked and not used", {
  .skip_without_port()
  esvd_obj <- .small_esvd_obj()
  # indiv_3 leaves the recorded controls: two controls remain.
  esvd_obj$param$test_control_individuals <- droplevels(
    esvd_obj$param$test_control_individuals[
      esvd_obj$param$test_control_individuals != "indiv_3"
    ]
  )
  reference_obj <- .port(esvd_obj)

  flipped_obj <- esvd_obj
  flipped_obj$case_control[which(esvd_obj$individual == "indiv_3")[1:5]] <- 1
  .expect_same_stored_pair(.port(flipped_obj), reference_obj,
                           tolerance = 1e-12)

  # Teeth: indiv_3 is indeed left out of the sums.
  full_obj <- .port(.small_esvd_obj())
  expect_false(isTRUE(all.equal(full_obj$log2fc_vec,
                                reference_obj$log2fc_vec, tolerance = 1e-3)))
})

## G6f (finding F8 of the red set). A tested donor that has no cell is an
## error naming the donor. Inside `eSVD()` it cannot occur, because the
## arms are computed from the cells; it occurs when cells are removed from
## a finished object, so that the arms the test step recorded name a donor
## that is gone. Without a guard the donor's sums are an empty sum: a count
## of 0 over a library of 0. The worker is given the same guard, since it
## can be handed arms that its cells do not carry.
test_that("G6f: a recorded donor with no cell left is an error naming the donor", {
  .skip_without_port()
  esvd_obj <- .small_esvd_obj()
  keep_idx <- which(esvd_obj$individual != "indiv_1")
  removed_obj <- esvd_obj
  removed_obj$dat <- esvd_obj$dat[keep_idx, , drop = FALSE]
  removed_obj$covariates <- esvd_obj$covariates[keep_idx, , drop = FALSE]
  removed_obj$individual <- esvd_obj$individual[keep_idx]
  removed_obj$case_control <- esvd_obj$case_control[keep_idx]
  expect_true("indiv_1" %in% c(
    as.character(removed_obj$param$test_case_individuals),
    as.character(removed_obj$param$test_control_individuals)
  ))

  expect_error(compute_log_fold_change(removed_obj), regexp = "indiv_1")
  expect_error(compute_log_fold_change(removed_obj), regexp = "no cell")

  # The same with the unused level dropped from the factor.
  removed_obj$individual <- droplevels(removed_obj$individual)
  expect_error(compute_log_fold_change(removed_obj), regexp = "indiv_1")
})

test_that("G6f: the worker refuses an arm that names a donor without cells", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 20, num_genes = 60)

  expect_error(
    .lfc_run(cohort,
             control_individuals = c(cohort$control_individuals, "d99")),
    regexp = "d99"
  )
  expect_error(
    .lfc_run(cohort,
             control_individuals = c(cohort$control_individuals, "d99")),
    regexp = "no cell"
  )
})

# ---- I8, I9: how the object codes its cohort --------------------------------

## I8. The sign follows `case_control_levels`, control then case, as
## documented for `eSVD()`: whether the variable is coded 0/1, as character
## labels, or as a factor with either level first. F-TINY plants a positive
## effect of 0.8 nats on its first five genes.
test_that("I8: the sign of the fold change is case over control under every coding", {
  .skip_without_port()
  dat_list <- .tiny_data()
  label_vec <- ifelse(dat_list$cc_vec == 1, "disease", "healthy")
  coding_list <- list(
    numeric = list(cc = dat_list$cc_vec, levels = c("0", "1")),
    character = list(cc = label_vec, levels = c("healthy", "disease")),
    factor_control_first = list(cc = factor(label_vec,
                                            levels = c("healthy", "disease")),
                                levels = c("healthy", "disease")),
    factor_case_first = list(cc = factor(label_vec,
                                         levels = c("disease", "healthy")),
                             levels = c("healthy", "disease"))
  )

  for(coding in names(coding_list)){
    covariate_df <- dat_list$covariate_df
    covariate_df$CC <- coding_list[[coding]]$cc
    seurat_obj <- .tiny_seurat(covariate_df = covariate_df)
    esvd_obj <- .muffle_lfc_null(.muffle_locfdr_fallback(
      eSVD(batch_var_prefix = NULL,
           case_control_levels = coding_list[[coding]]$levels,
           case_control_var = "CC",
           categorical_vars = c("Sex"),
           id_var = "Individual",
           numerical_vars = "Age",
           seurat_obj = seurat_obj,
           k = 2)
    ))
    expect_true(all(esvd_obj$log2fc_vec[1:5] > 0.3), info = coding)
    expect_true(abs(stats::median(esvd_obj$log2fc_vec[6:20])) < 0.3,
                info = coding)
  }
})

## I8, by hand: one gene whose case donors carry ten times the counts.
test_that("I8: a gene with ten times the counts in cases has a positive fold change", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 200,
                        base_range = c(0, 2))
  bool_case <- cohort$individual_vec %in% cohort$case_individuals
  cohort$dat[bool_case, "g17"] <- 10 * cohort$dat[bool_case, "g17"]
  res <- .lfc_run(cohort)

  expect_equal(unname(res$log2fc_vec["g17"]), log2(10), tolerance = 0.25)
  expect_identical(unname(which.max(res$log2fc_vec)), 17L)
})

## I9. The `individual` and `case_control` vectors of the object named by
## cell or unnamed give the same pair. Covariates whose rows are the cells
## in ANOTHER order are an error, not a silent positional match.
test_that("I9: unnamed vectors are fine, misordered covariates are an error", {
  .skip_without_port()
  esvd_obj <- .small_esvd_obj()
  reference_obj <- .port(esvd_obj)

  unnamed_obj <- esvd_obj
  unnamed_obj$case_control <- unname(esvd_obj$case_control)
  unnamed_obj$individual <- unname(esvd_obj$individual)
  .expect_same_stored_pair(.port(unnamed_obj), reference_obj,
                           tolerance = 1e-12)

  misordered_obj <- esvd_obj
  misordered_obj$covariates <- esvd_obj$covariates[
    rev(seq_len(nrow(esvd_obj$covariates))),
  ]
  expect_error(.port(misordered_obj), regexp = "covariates")
})
