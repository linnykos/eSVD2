# helper-log-fold-change_claude.R
#
# Fixtures for the tests of the reported log2 fold change and its standard
# error (additional_context/test-plan_2026-12-04_donor-wls.md). Drafted by
# Claude; not yet reviewed.
#
# The tests were written BEFORE the function. Each test names the unexported
# helper it calls, so this file and the three test files together state the
# interface the port is built to:
#   compute_log_fold_change(input_obj, seurat_obj = NULL, verbose = 0)
#   .compute_log_fold_change(dat, covariates, z_mat, individual_vec,
#                            case_individuals, control_individuals,
#                            case_control_variable, ...)   the worker
#   .summarize_donors(), .compute_unfloored_library(), .donor_design(),
#   .donor_wls(), .trigamma_inverse(), .moderate_variance(),
#   .center_log_fold_change()
#
# The cohorts are generated here from the model the rule assumes (a donor's
# log expression is normal around its arm's mean; counts are Poisson given
# the cell's library), with no eSVD fit, so a cohort of 20 donors and 300
# genes costs milliseconds (decision D3 of the plan).

# Every test of the port skips until the port exists.
.skip_without_port <- function(){
  skip_if_not(exists(".compute_log_fold_change", mode = "function") &&
                exists("compute_log_fold_change", mode = "function"),
              "compute_log_fold_change() is not written yet")
}

# The rule file the studies scored, sourced unedited into its own environment
# (it defines `.donor_design()` and `.moderate_variance()` under the names
# the port uses). It is not in the tarball, so the tests that read it skip
# under `R CMD check` (decision Q9).
.lfc_rule_env <- function(){
  rule_path <- testthat::test_path("..", "..", "autoresearch_lfcse", "notes",
                                   "RULE_nov11_claude.R")
  skip_if_not(file.exists(rule_path),
              "the rule file is not in the tarball (decision Q9)")
  if(is.null(.fixture_cache$lfc_rule_env)){
    rule_env <- new.env(parent = globalenv())
    sys.source(rule_path, envir = rule_env)
    .fixture_cache$lfc_rule_env <- rule_env
  }
  .fixture_cache$lfc_rule_env
}

# The port warns when it does not centre (fewer than 50 analysed genes) and
# lets `multtest()`'s fallback warning through. Tests that are about
# something else muffle exactly those two; every other warning surfaces.
.muffle_lfc_null <- function(expr){
  withCallingHandlers(expr, warning = function(cnd){
    if(grepl("locfdr could not estimate the empirical null|uncentred|uncentered",
             conditionMessage(cnd))){
      invokeRestart("muffleWarning")
    }
  })
}

# Two runs of the worker that must agree (finding F1 of the red set).
# `stats::smooth.spline()` chooses its smoothing parameter by minimizing a
# criterion numerically, and where that criterion is flat a change of 1e-15
# in the variances moves the fitted trend by up to 6e-5 relative. Two runs
# that reach the trend with inputs differing in rounding therefore agree to
# about 1e-5 downstream of it and to rounding upstream of it. So the
# uncentred fold change (upstream) is held to `upstream_tolerance`, and the
# standard error, the shift and the centred fold change (downstream) to
# `trend_tolerance`. The upstream comparison is what keeps the teeth: a
# fault in the sums, the design or the regression moves the uncentred fold
# change.
.expect_same_lfc_result <- function(res,
                                    reference,
                                    label = "",
                                    trend_tolerance = 1e-4,
                                    upstream_tolerance = 1e-8){
  expect_equal(res$log2fc_uncentered_vec, reference$log2fc_uncentered_vec,
               tolerance = upstream_tolerance,
               info = paste0(label, " log2fc_uncentered_vec"))
  for(element_name in c("log2fc_se_vec", "log2fc_vec", "shift")){
    expect_equal(res[[element_name]], reference[[element_name]],
                 tolerance = trend_tolerance,
                 info = paste0(label, " ", element_name))
  }
}

# A cohort drawn from the rule's own model.
#
# Donor-level quantities are drawn first and cell-level ones after, so two
# calls that differ only in `num_cells` share their donors (test R6).
#   log expression of donor d, gene g = base_g + age_coef_g * age_d
#                                       + effect_g * arm_d + donor_sd * N(0,1)
#   count of cell i | donor d         ~ Poisson(exp(depth_i) * that)
# The fitted coefficients handed to the port are the truth: `z_mat` has the
# gene's level under `Intercept`, 1 under `Log_UMI`, the age coefficient
# under `Age` and the effect under `CC_1`, so the unfloored library is
# exp(base_g + depth_i + age_coef_g * age_d).
.lfc_cohort <- function(num_donors = 12,
                        num_cells = 30,
                        num_genes = 200,
                        base_range = c(-2, 2),
                        bool_age = TRUE,
                        bool_cell_covariate = FALSE,
                        case_depth_shift = 0,
                        donor_sd = 0.2,
                        donor_sd_case = donor_sd,
                        effect = 0,
                        num_case = NULL,
                        num_effect = 10,
                        seed_number = 1){
  set.seed(seed_number)
  n <- num_donors * num_cells
  p <- num_genes
  donor_vec <- paste0("d", seq_len(num_donors))
  if(is.null(num_case)){
    arm_by_donor <- rep(c(0, 1), length.out = num_donors)
  } else {
    arm_by_donor <- rep(c(1, 0), times = c(num_case, num_donors - num_case))
  }
  age_by_donor <- stats::rnorm(num_donors)
  base_vec <- stats::runif(p, min = base_range[1], max = base_range[2])
  age_coef_vec <- if(bool_age) stats::rnorm(p, sd = 0.1) else rep(0, p)
  sd_by_donor <- ifelse(arm_by_donor == 1, donor_sd_case, donor_sd)
  donor_effect_mat <- matrix(stats::rnorm(num_donors * p), nrow = num_donors,
                             ncol = p) * sd_by_donor
  effect_vec <- c(rep(effect, min(num_effect, p)),
                  rep(0, max(p - num_effect, 0)))

  set.seed(seed_number + 1)
  donor_idx <- rep(seq_len(num_donors), each = num_cells)
  depth_vec <- stats::rnorm(n, sd = 0.3)
  pct_vec <- stats::runif(n)
  log_expression_mat <- rep(1, num_donors) %o% base_vec +
    age_by_donor %o% age_coef_vec +
    arm_by_donor %o% effect_vec +
    donor_effect_mat
  eta_mat <- log_expression_mat[donor_idx, , drop = FALSE] + depth_vec +
    case_depth_shift * arm_by_donor[donor_idx]
  dat <- matrix(stats::rpois(n * p, lambda = as.numeric(exp(eta_mat))),
                nrow = n, ncol = p)
  rownames(dat) <- paste0("c", seq_len(n))
  colnames(dat) <- paste0("g", seq_len(p))

  covariates <- cbind(Intercept = 1, CC_1 = arm_by_donor[donor_idx])
  z_mat <- cbind(Intercept = base_vec, CC_1 = effect_vec)
  if(bool_age){
    covariates <- cbind(covariates, Age = age_by_donor[donor_idx])
    z_mat <- cbind(z_mat, Age = age_coef_vec)
  }
  if(bool_cell_covariate){
    # In the design matrix of the fit and with a zero coefficient: it must
    # stay out of the donor-level design and change nothing.
    covariates <- cbind(covariates, Pct = pct_vec)
    z_mat <- cbind(z_mat, Pct = 0)
  }
  covariates <- cbind(covariates, Log_UMI = depth_vec)
  z_mat <- cbind(z_mat, Log_UMI = 1)
  rownames(covariates) <- rownames(dat)
  rownames(z_mat) <- colnames(dat)

  list(case_control_variable = "CC_1",
       case_control_vec = arm_by_donor[donor_idx],
       case_individuals = donor_vec[arm_by_donor == 1],
       control_individuals = donor_vec[arm_by_donor == 0],
       covariates = covariates,
       dat = dat,
       individual_vec = factor(donor_vec[donor_idx], levels = donor_vec),
       log_expression_mat = log_expression_mat,
       truth_vec = effect_vec,
       z_mat = z_mat)
}

# The worker's arguments, taken from a cohort.
.lfc_args <- function(cohort){
  cohort[c("dat", "covariates", "z_mat", "individual_vec", "case_individuals",
           "control_individuals", "case_control_variable")]
}

# The worker on a cohort, with any argument overridden through `...`.
.lfc_run <- function(cohort, ...){
  arg_list <- utils::modifyList(.lfc_args(cohort), list(...))
  .muffle_lfc_null(do.call(.compute_log_fold_change, arg_list))
}

# The donors in the worker's order (cases, then controls) and their arms.
.lfc_donors <- function(cohort){
  list(arm_vec = rep(c(1, 0), times = c(length(cohort$case_individuals),
                                        length(cohort$control_individuals))),
       donor_vec = c(as.character(cohort$case_individuals),
                     as.character(cohort$control_individuals)))
}

# The stages of the rule up to the regression, for the tests that enter the
# pipeline in the middle.
.lfc_stages <- function(cohort){
  donor_list <- .lfc_donors(cohort)
  summary_list <- .summarize_donors(
    dat = cohort$dat,
    covariates = cohort$covariates,
    z_mat = cohort$z_mat,
    individual_vec = cohort$individual_vec,
    donor_vec = donor_list$donor_vec,
    case_control_variable = cohort$case_control_variable
  )
  design_list <- .donor_design(
    covariates = cohort$covariates,
    individual_vec = cohort$individual_vec,
    donor_vec = donor_list$donor_vec,
    arm_vec = donor_list$arm_vec,
    case_control_variable = cohort$case_control_variable
  )
  c(donor_list, summary_list, design_list)
}

# The cells x genes unfloored library, as the studies built it
# (`.make_library()`, variant `esvd_nofloor`): every column but the arm.
.lfc_library_mat <- function(cohort){
  name_vec <- setdiff(colnames(cohort$covariates),
                      cohort$case_control_variable)
  library_mat <- exp(tcrossprod(cohort$covariates[, name_vec, drop = FALSE],
                                cohort$z_mat[, name_vec, drop = FALSE]))
  dimnames(library_mat) <- dimnames(cohort$dat)
  library_mat
}

# What the rule file reads.
.lfc_rule_view <- function(cohort){
  list(case_control_vec = cohort$case_control_vec,
       covariates = cohort$covariates,
       dat = as.matrix(cohort$dat),
       individual_vec = cohort$individual_vec,
       library_mat = .lfc_library_mat(cohort))
}

# A fitted object as a cohort: what the worker and the rule file read from
# an `eSVD` object that still has its counts.
.lfc_cohort_from_obj <- function(esvd_obj){
  fit <- esvd_obj[[esvd_obj$latest_Fit]]
  list(case_control_variable = esvd_obj$param$init_case_control_variable,
       case_control_vec = unname(esvd_obj$case_control),
       case_individuals = as.character(esvd_obj$param$test_case_individuals),
       control_individuals = as.character(
         esvd_obj$param$test_control_individuals
       ),
       covariates = esvd_obj$covariates,
       dat = as.matrix(esvd_obj$dat),
       individual_vec = esvd_obj$individual,
       z_mat = fit$z_mat)
}

# F-WIDE: the generator of F-TINY at 60 genes and 8 individuals, so that the
# port centres (50 analysed genes or more) and the donor-level design
# (intercept, arm, age, sex) leaves 4 residual degrees of freedom.
.wide_data <- function(){
  if(is.null(.fixture_cache$wide)){
    .fixture_cache$wide <- .build_tiny_data(num_cells_per_individual = 20,
                                            num_genes = 60,
                                            num_individuals = 8,
                                            seed_number = 30)
  }
  .fixture_cache$wide
}

.wide_seurat <- function(){
  dat_list <- .wide_data()
  .tiny_seurat(dat = dat_list$dat,
               covariate_df = dat_list$covariate_df,
               individual_vec = dat_list$individual_vec)
}

# `eSVD()` on F-WIDE, cached by its settings.
.wide_esvd_obj <- function(bool_diet = FALSE, k = 2, ...){
  extra_list <- list(...)
  cache_key <- paste0("wide_esvd_", bool_diet, "_", k, "_",
                      paste0(names(extra_list), unlist(extra_list),
                             collapse = "_"))
  if(is.null(.fixture_cache[[cache_key]])){
    seurat_obj <- .wide_seurat()
    .fixture_cache[[cache_key]] <- .muffle_lfc_null(
      eSVD(batch_var_prefix = NULL,
           case_control_levels = c("0", "1"),
           case_control_var = "CC",
           categorical_vars = c("Sex"),
           id_var = "Individual",
           numerical_vars = "Age",
           seurat_obj = seurat_obj,
           bool_diet = bool_diet,
           k = k,
           ...)
    )
  }
  .fixture_cache[[cache_key]]
}

# The four entries the port records in `param` (decision Q2).
.lfc_param_names <- function(){
  c("log2fc_shift", "log2fc_null_method", "log2fc_design_kept",
    "log2fc_design_dropped")
}
