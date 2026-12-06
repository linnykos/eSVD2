# SCRATCH trial port of `donor_wls@esvd_nofloor`, written in Phase 3 only to
# check that the tests of test-plan_2026-12-04_donor-wls.md can pass. Not
# reviewed; Phase 4 writes the real file.

.log2fc_min_genes <- function() 10
.log2fc_min_genes_centering <- function() 50
.log2fc_tol_dependence <- function() 1e-2
.log2fc_tol_donor_level <- function() sqrt(.Machine$double.eps)

#' @export
compute_log_fold_change <- function(input_obj, ...){
  UseMethod("compute_log_fold_change")
}

#' @export
compute_log_fold_change.eSVD <- function(input_obj,
                                         seurat_obj = NULL,
                                         verbose = 0,
                                         ...){
  stopifnot(inherits(input_obj, "eSVD"), "latest_Fit" %in% names(input_obj),
            input_obj[["latest_Fit"]] %in% names(input_obj),
            inherits(input_obj[[input_obj[["latest_Fit"]]]], "eSVD_Fit"))
  param <- input_obj$param
  if(is.null(param[["test_case_individuals"]]) ||
     is.null(param[["test_control_individuals"]])){
    stop("`input_obj$param` does not record the case and control ",
         "individuals of the test; run `compute_test_statistic()` (or ",
         "`compute_test_per_gene()`) first")
  }
  missing_vec <- setdiff(c("nuisance_bool_library_includes_interept",
                           "posterior_bool_covariates_as_library"),
                         names(param))
  if(length(missing_vec) > 0){
    stop("`input_obj$param` has no `", paste0(missing_vec, collapse = "`, `"),
         "`; run `estimate_nuisance()` and `compute_posterior()` first")
  }
  .check_fit_is_named(input_obj)

  if(verbose > 0) print("Gathering the counts and covariates")
  input_list <- .get_counts_and_covariates(input_obj = input_obj,
                                           seurat_obj = seurat_obj)
  dat <- input_list$dat
  covariates <- input_list$covariates
  fit <- input_obj[[input_obj[["latest_Fit"]]]]
  z_mat <- fit$z_mat[colnames(dat), , drop = FALSE]
  individual_vec <- input_obj[["individual"]]
  case_individuals <- as.character(param[["test_case_individuals"]])
  control_individuals <- as.character(param[["test_control_individuals"]])

  .check_recorded_arms(case_control_vec = input_obj[["case_control"]],
                       individual_vec = individual_vec,
                       case_individuals = case_individuals,
                       control_individuals = control_individuals)

  res <- .compute_log_fold_change(
    dat = dat,
    covariates = covariates,
    z_mat = z_mat,
    individual_vec = individual_vec,
    case_individuals = case_individuals,
    control_individuals = control_individuals,
    case_control_variable = param[["init_case_control_variable"]],
    bool_covariates_as_library = param[["posterior_bool_covariates_as_library"]],
    bool_library_includes_interept = param[["nuisance_bool_library_includes_interept"]],
    library_size_variable = param[["init_library_size_variable"]],
    min_cells_per_individual = .get_param_or_default(
      input_obj, "test_min_cells_per_individual", 3
    ),
    verbose = verbose - 1
  )

  # One entry per gene of the object, the genes `eSVD_helper` reinserted
  # included (NA).
  gene_vec <- rownames(fit$y_mat)
  log2fc_vec <- stats::setNames(rep(NA_real_, length(gene_vec)), gene_vec)
  log2fc_se_vec <- log2fc_vec
  log2fc_vec[names(res$log2fc_vec)] <- res$log2fc_vec
  log2fc_se_vec[names(res$log2fc_se_vec)] <- res$log2fc_se_vec

  input_obj[["log2fc_vec"]] <- log2fc_vec
  input_obj[["log2fc_se_vec"]] <- log2fc_se_vec
  input_obj$param[c("log2fc_shift", "log2fc_null_method",
                    "log2fc_design_kept",
                    "log2fc_design_dropped")] <- list(res$shift,
                                                      res$null_method,
                                                      res$design_kept,
                                                      res$design_dropped)
  input_obj
}

.check_recorded_arms <- function(case_control_vec,
                                 individual_vec,
                                 case_individuals,
                                 control_individuals){
  both_vec <- intersect(case_individuals, control_individuals)
  if(length(both_vec) > 0){
    stop(length(both_vec), " individual(s) are recorded in both the case ",
         "and the control arm of the test (",
         paste0(utils::head(both_vec, 5), collapse = ", "),
         if(length(both_vec) > 5) ", ..." else "",
         "); rerun `compute_test_statistic()`")
  }
  individual_chr <- as.character(individual_vec)
  # Finding F8 of the red set: cells removed after the test step leave a
  # recorded individual with no cell.
  missing_vec <- setdiff(c(case_individuals, control_individuals),
                         individual_chr)
  if(length(missing_vec) > 0){
    stop(length(missing_vec), " individual(s) recorded by the test step ",
         "have no cell left in `input_obj` (",
         paste0(utils::head(missing_vec, 5), collapse = ", "),
         if(length(missing_vec) > 5) ", ..." else "",
         "); the record is stale, rerun `compute_test_statistic()`")
  }
  recorded_vec <- rep(NA_real_, length(individual_chr))
  recorded_vec[individual_chr %in% case_individuals] <- 1
  recorded_vec[individual_chr %in% control_individuals] <- 0
  bool_disagree <- !is.na(recorded_vec) &
    (is.na(case_control_vec) | case_control_vec != recorded_vec)
  if(any(bool_disagree)){
    donor_vec <- unique(individual_chr[bool_disagree])
    stop(length(donor_vec), " tested individual(s) have cells whose ",
         "`case_control` entry disagrees with the arm recorded by the test ",
         "step (", paste0(utils::head(donor_vec, 5), collapse = ", "),
         if(length(donor_vec) > 5) ", ..." else "",
         "); the record is stale, rerun `compute_test_statistic()`")
  }
  invisible(TRUE)
}

.check_log2fc_gene_count <- function(num_genes){
  if(num_genes < .log2fc_min_genes()){
    stop("the log fold change needs at least ", .log2fc_min_genes(),
         " genes with a count among the tested individuals; found ",
         num_genes)
  }
  invisible(TRUE)
}

.check_log2fc_residual_df <- function(num_donors, num_columns){
  if(num_donors - num_columns < 1){
    stop("the donor-level design has no residual degrees of freedom: ",
         num_donors, " tested individuals and a design of rank ",
         num_columns, " (intercept, arm and the donor-level covariates)")
  }
  invisible(TRUE)
}

.compute_log_fold_change <- function(dat,
                                     covariates,
                                     z_mat,
                                     individual_vec,
                                     case_individuals,
                                     control_individuals,
                                     case_control_variable,
                                     bool_covariates_as_library = TRUE,
                                     bool_library_includes_interept = TRUE,
                                     block_size = 2000,
                                     library_size_variable = "Log_UMI",
                                     min_cells_per_individual = 3,
                                     verbose = 0){
  case_individuals <- as.character(case_individuals)
  control_individuals <- as.character(control_individuals)
  both_vec <- intersect(case_individuals, control_individuals)
  if(length(both_vec) > 0){
    stop("individual(s) `", paste0(both_vec, collapse = "`, `"),
         "` appear in both the case and the control arm")
  }
  .check_cohort_is_testable(case_individuals = case_individuals,
                            control_individuals = control_individuals,
                            individual_vec = individual_vec,
                            min_cells_per_individual = min_cells_per_individual)
  donor_vec <- c(case_individuals, control_individuals)
  arm_vec <- rep(c(1, 0), times = c(length(case_individuals),
                                    length(control_individuals)))

  if(verbose > 0) print("Summarizing the donors")
  summary_list <- .summarize_donors(
    dat = dat,
    covariates = covariates,
    z_mat = z_mat,
    individual_vec = individual_vec,
    donor_vec = donor_vec,
    case_control_variable = case_control_variable,
    bool_covariates_as_library = bool_covariates_as_library,
    bool_library_includes_interept = bool_library_includes_interept,
    block_size = block_size,
    library_size_variable = library_size_variable
  )
  gene_vec <- colnames(dat)
  analyzed_idx <- setdiff(seq_along(gene_vec),
                          .which_all_zero(summary_list$count_sum))
  .check_log2fc_gene_count(length(analyzed_idx))

  design_list <- .donor_design(covariates = covariates,
                               individual_vec = individual_vec,
                               donor_vec = donor_vec,
                               arm_vec = arm_vec,
                               case_control_variable = case_control_variable)
  .check_log2fc_residual_df(num_donors = length(donor_vec),
                            num_columns = ncol(design_list$design_mat))

  if(verbose > 0) print("Weighted least squares")
  wls_list <- .donor_wls(
    log_mat = summary_list$log_mat[, analyzed_idx, drop = FALSE],
    library_sum = summary_list$library_sum[, analyzed_idx, drop = FALSE],
    design_mat = design_list$design_mat
  )
  moderate_list <- .moderate_variance(var_vec = wls_list$residual_var_vec,
                                      df = wls_list$residual_df,
                                      covariate_vec = colMeans(wls_list$fit_mat))
  lfc_vec <- wls_list$arm_coef_vec / log(2)
  se_vec <- sqrt(wls_list$arm_var_vec * moderate_list$var_vec) / log(2)
  bool_bad <- !is.finite(se_vec) | !is.finite(lfc_vec)
  lfc_vec[bool_bad] <- NA_real_
  se_vec[bool_bad] <- NA_real_

  if(verbose > 0) print("Centring")
  center_list <- .center_log_fold_change(lfc_vec = lfc_vec, se_vec = se_vec)

  fill_vector <- function(vec){
    out <- stats::setNames(rep(NA_real_, length(gene_vec)), gene_vec)
    out[analyzed_idx] <- vec
    out
  }

  list(design_dropped = design_list$design_dropped,
       design_kept = design_list$design_kept,
       log2fc_se_vec = fill_vector(se_vec),
       log2fc_uncentered_vec = fill_vector(lfc_vec),
       log2fc_vec = fill_vector(center_list$log2fc_vec),
       null_method = center_list$null_method,
       offset_vec = wls_list$offset_vec,
       prior_df = moderate_list$prior_df,
       residual_df = wls_list$residual_df,
       shift = center_list$shift,
       variance_coef = wls_list$variance_coef)
}

.donor_indicator <- function(individual_vec, donor_vec){
  individual_chr <- as.character(individual_vec)
  if(anyNA(individual_chr)){
    stop("`individual_vec` has ", sum(is.na(individual_chr)),
         " missing value(s); every cell needs an individual")
  }
  idx_vec <- match(individual_chr, donor_vec)
  keep_idx <- which(!is.na(idx_vec))
  missing_vec <- setdiff(donor_vec, individual_chr)
  if(length(missing_vec) > 0){
    stop("tested individual(s) `", paste0(missing_vec, collapse = "`, `"),
         "` have no cell in `individual_vec`")
  }
  Matrix::sparseMatrix(i = keep_idx, j = idx_vec[keep_idx], x = 1,
                       dims = c(length(individual_chr), length(donor_vec)))
}

.compute_unfloored_library <- function(covariates,
                                       z_mat,
                                       individual_vec,
                                       donor_vec,
                                       case_control_variable,
                                       bool_covariates_as_library = TRUE,
                                       bool_library_includes_interept = TRUE,
                                       block_size = 2000,
                                       library_size_variable = "Log_UMI"){
  stopifnot(!is.null(colnames(covariates)), !is.null(colnames(z_mat)),
            nrow(covariates) == length(individual_vec), block_size >= 1)
  only_cov <- setdiff(colnames(covariates), colnames(z_mat))
  only_z <- setdiff(colnames(z_mat), colnames(covariates))
  if(length(only_cov) > 0 || length(only_z) > 0){
    stop("`covariates` and `z_mat` must have the same column names; ",
         if(length(only_cov) > 0) paste0("`", paste0(only_cov, collapse = "`, `"),
                                         "` only in `covariates`; ") else "",
         if(length(only_z) > 0) paste0("`", paste0(only_z, collapse = "`, `"),
                                       "` only in `z_mat`") else "")
  }
  z_mat <- z_mat[, colnames(covariates), drop = FALSE]
  library_idx <- .nuisance_library_idx(
    covariates = covariates,
    case_control_variable = case_control_variable,
    library_size_variable = library_size_variable,
    bool_covariates_as_library = bool_covariates_as_library,
    bool_library_includes_interept = bool_library_includes_interept
  )
  indicator_mat <- .donor_indicator(individual_vec, donor_vec)
  cell_idx <- which(Matrix::rowSums(indicator_mat) > 0)
  library_sum <- matrix(0, nrow = length(donor_vec), ncol = nrow(z_mat))
  block_start_vec <- seq(1, length(cell_idx), by = block_size)
  for(block_start in block_start_vec){
    idx <- cell_idx[block_start:min(block_start + block_size - 1,
                                    length(cell_idx))]
    library_block <- exp(tcrossprod(covariates[idx, library_idx, drop = FALSE],
                                    z_mat[, library_idx, drop = FALSE]))
    library_sum <- library_sum +
      as.matrix(Matrix::crossprod(indicator_mat[idx, , drop = FALSE],
                                  library_block))
  }
  dimnames(library_sum) <- list(donor_vec, rownames(z_mat))
  library_sum
}

.summarize_donors <- function(dat,
                              covariates,
                              z_mat,
                              individual_vec,
                              donor_vec,
                              case_control_variable,
                              bool_covariates_as_library = TRUE,
                              bool_library_includes_interept = TRUE,
                              block_size = 2000,
                              library_size_variable = "Log_UMI"){
  stopifnot(inherits(dat, c("matrix", "dgCMatrix")),
            nrow(dat) == nrow(covariates),
            nrow(dat) == length(individual_vec))
  if(is.null(colnames(dat))){
    stop("`dat` needs gene names as column names")
  }
  if(!identical(colnames(dat), rownames(z_mat))){
    stop("the column names of `dat` and the row names of `z_mat` must be ",
         "the same genes in the same order")
  }
  if(!is.null(rownames(dat)) && !is.null(rownames(covariates)) &&
     !identical(rownames(dat), rownames(covariates))){
    stop("the row names of `covariates` and of `dat` must be the same ",
         "cells in the same order")
  }
  donor_vec <- as.character(donor_vec)
  indicator_mat <- .donor_indicator(individual_vec, donor_vec)
  count_sum <- as.matrix(Matrix::crossprod(indicator_mat, dat))
  dimnames(count_sum) <- list(donor_vec, colnames(dat))
  library_sum <- .compute_unfloored_library(
    covariates = covariates,
    z_mat = z_mat,
    individual_vec = individual_vec,
    donor_vec = donor_vec,
    case_control_variable = case_control_variable,
    bool_covariates_as_library = bool_covariates_as_library,
    bool_library_includes_interept = bool_library_includes_interept,
    block_size = block_size,
    library_size_variable = library_size_variable
  )
  bool_bad <- !is.finite(library_sum) | library_sum <= 0
  if(any(bool_bad)){
    arr_idx <- which(bool_bad, arr.ind = TRUE)
    stop(sum(bool_bad), " summed fitted library size(s) are zero or not ",
         "finite, the first for gene `", colnames(dat)[arr_idx[1, 2]],
         "` and individual `", donor_vec[arr_idx[1, 1]],
         "`; the fitted coefficients of that gene are out of range")
  }

  list(count_sum = count_sum,
       library_sum = library_sum,
       log_mat = log((count_sum + 0.5) / library_sum))
}

.donor_design <- function(covariates,
                          individual_vec,
                          donor_vec,
                          arm_vec,
                          case_control_variable,
                          bool_warn = TRUE){
  donor_vec <- as.character(donor_vec)
  indicator_mat <- .donor_indicator(individual_vec, donor_vec)
  cell_idx <- which(Matrix::rowSums(indicator_mat) > 0)
  donor_idx <- match(as.character(individual_vec)[cell_idx], donor_vec)
  num_cells_vec <- Matrix::colSums(indicator_mat)
  candidate_vec <- setdiff(colnames(covariates),
                           c("Intercept", case_control_variable))

  design_mat <- cbind(1, arm_vec)
  colnames(design_mat) <- c("Intercept", case_control_variable)
  rownames(design_mat) <- donor_vec
  design_kept <- character(0)
  rho_dropped_vec <- numeric(0)
  for(variable in candidate_vec){
    col_vec <- covariates[cell_idx, variable]
    mean_vec <- as.numeric(Matrix::crossprod(indicator_mat[cell_idx, , drop = FALSE],
                                             col_vec)) / num_cells_vec
    scale_val <- max(abs(col_vec))
    # Not donor-level: a cell-level covariate stays in the library only.
    if(max(abs(col_vec - mean_vec[donor_idx])) >
       .log2fc_tol_donor_level() * scale_val) next

    centered_norm <- sqrt(sum((mean_vec - mean(mean_vec))^2))
    if(centered_norm <= .log2fc_tol_donor_level() * max(abs(mean_vec))){
      rho <- 0
    } else {
      rho <- sqrt(sum(qr.resid(qr(design_mat), mean_vec)^2)) / centered_norm
    }
    if(rho >= .log2fc_tol_dependence()){
      # Centred and scaled: the span is the same, and the normal equations
      # stay well conditioned whatever the covariate's unit and origin.
      design_mat <- cbind(design_mat,
                          (mean_vec - mean(mean_vec)) / centered_norm)
      colnames(design_mat)[ncol(design_mat)] <- variable
      design_kept <- c(design_kept, variable)
    } else {
      rho_dropped_vec <- c(rho_dropped_vec, stats::setNames(rho, variable))
    }
  }
  if(length(rho_dropped_vec) > 0 && bool_warn){
    warning("donor-level covariate(s) ",
            paste0("`", names(rho_dropped_vec), "` (rho = ",
                   signif(rho_dropped_vec, 3), ")", collapse = ", "),
            " are, across the tested individuals, nearly a combination of ",
            "the intercept, the arm and the covariates before them, and ",
            "were dropped from the donor-level design; the log fold change ",
            "is not adjusted for them")
  }

  list(design_dropped = as.character(names(rho_dropped_vec)),
       design_kept = design_kept,
       design_mat = design_mat)
}

.donor_wls <- function(log_mat, library_sum, design_mat){
  num_donors <- nrow(design_mat)
  residual_df <- num_donors - ncol(design_mat)
  .check_log2fc_residual_df(num_donors = num_donors,
                            num_columns = ncol(design_mat))

  hat_fit <- function(mat){
    design_mat %*% solve(crossprod(design_mat), crossprod(design_mat, mat))
  }
  fit_mat <- hat_fit(log_mat)
  offset_vec <- apply(log_mat - fit_mat, 1, stats::median)
  log_mat <- log_mat - offset_vec
  fit_mat <- hat_fit(log_mat)

  inverse_count_vec <- as.numeric(exp(-(fit_mat + log(library_sum))))
  squared_vec <- as.numeric((log_mat - fit_mat)^2) * num_donors / residual_df
  slope <- stats::cov(squared_vec, inverse_count_vec) /
    stats::var(inverse_count_vec)
  variance_coef_raw <- c(tau2 = mean(squared_vec) -
                           slope * mean(inverse_count_vec),
                         phi = slope)
  variance_coef <- pmax(variance_coef_raw, 0)
  if(all(variance_coef == 0)){
    stop("the variance model of the log donor means has no positive part: ",
         "tau^2 = ", signif(variance_coef_raw[["tau2"]], 3), " and phi = ",
         signif(variance_coef_raw[["phi"]], 3), " before the clamp at zero")
  }
  weight_mat <- matrix(1 / (variance_coef[["tau2"]] +
                              variance_coef[["phi"]] * inverse_count_vec),
                       nrow = num_donors, dimnames = dimnames(log_mat))

  num_genes <- ncol(log_mat)
  arm_coef_vec <- numeric(num_genes)
  arm_var_vec <- numeric(num_genes)
  residual_var_vec <- numeric(num_genes)
  for(j in seq_len(num_genes)){
    weighted_design <- design_mat * weight_mat[, j]
    gram_inv_mat <- solve(crossprod(design_mat, weighted_design))
    coef_vec <- gram_inv_mat %*% crossprod(weighted_design, log_mat[, j])
    arm_coef_vec[j] <- coef_vec[2]
    arm_var_vec[j] <- gram_inv_mat[2, 2]
    residual_var_vec[j] <- sum(weight_mat[, j] *
                                 (log_mat[, j] - design_mat %*% coef_vec)^2) /
      residual_df
  }
  names(arm_coef_vec) <- colnames(log_mat)
  names(arm_var_vec) <- colnames(log_mat)
  names(residual_var_vec) <- colnames(log_mat)
  names(offset_vec) <- rownames(design_mat)

  list(arm_coef_vec = arm_coef_vec,
       arm_var_vec = arm_var_vec,
       fit_mat = fit_mat,
       offset_vec = offset_vec,
       residual_df = residual_df,
       residual_var_vec = residual_var_vec,
       variance_coef = variance_coef,
       variance_coef_raw = variance_coef_raw,
       weight_mat = weight_mat)
}

.trigamma_inverse <- function(x_val){
  if(!is.numeric(x_val) || length(x_val) != 1 || !is.finite(x_val) ||
     x_val <= 0){
    stop("the trigamma function has an inverse only at one finite, strictly ",
         "positive number")
  }
  y_val <- 0.5 + 1 / x_val
  bool_converged <- FALSE
  for(iter in seq_len(50)){
    tri <- trigamma(y_val)
    step <- tri * (1 - tri / x_val) / psigamma(y_val, deriv = 2)
    y_val <- y_val + step
    if(-step / y_val < 1e-8){
      bool_converged <- TRUE
      break
    }
  }
  if(!bool_converged){
    stop("the inverse of the trigamma function did not converge at ", x_val)
  }
  y_val
}

.moderate_variance <- function(var_vec, df, covariate_vec){
  bool_bad <- !is.finite(var_vec) | var_vec < 0 | !is.finite(covariate_vec)
  if(any(bool_bad)){
    warning(sum(bool_bad), " gene(s) have a residual variance that is not ",
            "finite; their log fold change and standard error are NA")
  }
  out_vec <- rep(NA_real_, length(var_vec))
  names(out_vec) <- names(var_vec)
  good_idx <- which(!bool_bad)
  idx <- good_idx[var_vec[good_idx] > 0]
  log_vec <- log(var_vec[idx])
  .check_log2fc_gene_levels(covariate_vec[idx])
  spline_fit <- stats::smooth.spline(x = covariate_vec[idx], y = log_vec)
  trend_vec <- stats::predict(spline_fit, x = covariate_vec[good_idx])$y
  trend_idx_vec <- stats::predict(spline_fit, x = covariate_vec[idx])$y
  excess <- mean((log_vec - trend_idx_vec)^2) - trigamma(df / 2)
  if(excess <= 0){
    out_vec[good_idx] <- exp(trend_vec - digamma(df / 2) + log(df / 2))
    return(list(prior_df = Inf, var_vec = out_vec))
  }
  prior_df <- 2 * .trigamma_inverse(excess)
  prior_vec <- exp(trend_vec - digamma(df / 2) + log(df / 2) +
                     digamma(prior_df / 2) - log(prior_df / 2))
  out_vec[good_idx] <- (prior_df * prior_vec + df * var_vec[good_idx]) /
    (prior_df + df)

  list(prior_df = prior_df, var_vec = out_vec)
}

# Finding F8 of the red set. `stats::smooth.spline()` stops on its own when
# it finds fewer than four distinct `x`, or when the interquartile range of
# `x` is zero. It counts as tied two values closer than 1e-6 of that range
# (`xx <- round((x - mean(x)) / tol)` in its source), so the levels are
# counted the same way here and not with `unique()` alone.
.check_log2fc_gene_levels <- function(level_vec){
  tol <- 1e-6 * stats::IQR(level_vec)
  if(tol > 0){
    num_levels <- length(unique(round((level_vec - mean(level_vec)) / tol)))
  } else {
    num_levels <- length(unique(level_vec))
  }
  if(tol <= 0 || num_levels < 4){
    stop("the trend of the residual variance cannot be fitted: the gene ",
         "levels (mean fitted log expression) of the ", length(level_vec),
         " genes with a positive variance take ", num_levels,
         " distinct value(s)",
         if(tol <= 0) " and their interquartile range is zero" else "",
         "; at least 4 distinct levels and a positive interquartile range ",
         "are needed")
  }
  invisible(TRUE)
}

.center_log_fold_change <- function(lfc_vec, se_vec){
  good_idx <- which(is.finite(lfc_vec) & is.finite(se_vec) & se_vec > 0)
  out_vec <- rep(NA_real_, length(lfc_vec))
  names(out_vec) <- names(lfc_vec)
  out_vec[good_idx] <- lfc_vec[good_idx]
  none_list <- list(log2fc_vec = out_vec, null_method = "none", shift = 0)

  if(length(good_idx) < .log2fc_min_genes_centering()){
    warning(length(good_idx), " genes were analysed, fewer than the ",
            .log2fc_min_genes_centering(), " needed to centre the log fold ",
            "changes on the empirical null; they are reported uncentred")
    return(none_list)
  }
  z_vec <- lfc_vec[good_idx] / se_vec[good_idx]
  null_res <- tryCatch(multtest(z_vec), error = function(e) NULL)
  if(is.null(null_res) || !is.finite(null_res$null_mean)){
    warning("no estimator of the empirical null returned a finite mean; ",
            "the log fold changes are reported uncentred")
    return(none_list)
  }
  shift <- null_res$null_mean * stats::median(se_vec[good_idx])
  out_vec[good_idx] <- lfc_vec[good_idx] - shift

  list(log2fc_vec = out_vec, null_method = null_res$method, shift = shift)
}
