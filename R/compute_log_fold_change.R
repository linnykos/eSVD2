# The reported log2 fold change and its standard error: the rule
# `donor_wls@esvd_nofloor` of the two autoresearch loops, ported into the
# package. The estimator is written out in formulas in
# additional_context/test-plan_2026-12-04_donor-wls.md; the step numbers in
# the comments below are that section's.

# ---- constants ---------------------------------------------------------------

# Fewer analysed genes than this and the function stops: the variance model,
# the trend and the moderation are all fitted across genes.
.log2fc_min_genes <- function() 10

# Fewer analysed genes than this and the fold changes are not centred: the
# empirical null is not estimable from so few statistics.
.log2fc_min_genes_centering <- function() 50

# A donor-level covariate is dropped from the design when the columns before
# it explain all but this share of its centred norm (1e-2 on the norm is
# 99.99% of the variance).
.log2fc_tol_dependence <- function() 1e-2

# A covariate is donor-level when it is constant inside every tested
# individual up to this relative tolerance.
.log2fc_tol_donor_level <- function() sqrt(.Machine$double.eps)

# ---- the exported method -----------------------------------------------------

#' Compute the log2 fold change and its standard error
#'
#' Computes, for every gene, a covariate-adjusted log2 fold change between
#' the case and the control individuals and a standard error for it, from a
#' weighted regression of the individuals' log mean expression. \code{eSVD}
#' and \code{eSVD_helper} call this function themselves; call it directly
#' only at the end of a stage-by-stage analysis, after
#' \code{compute_pvalue}. Called directly, the function stops on an input
#' it cannot handle; inside \code{eSVD} and \code{eSVD_helper} the same
#' stop becomes a warning and both vectors are \code{NA}, so that the fit
#' and its p-values are not lost.
#'
#' \strong{The fold change and the p-value are two different estimators.}
#' The p-value of the package (\code{compute_pvalue}) comes from the
#' Gamma-Poisson posterior and a Welch statistic on the individuals'
#' posterior means. The pair computed here is Wald-like: an estimate and its
#' standard error from a regression. \code{log2fc_vec / log2fc_se_vec} is
#' therefore \emph{not} the statistic behind the p-value, the two can
#' disagree on a gene, and the package derives and stores no p-value from
#' the pair.
#'
#' The steps, for the individuals the test compared
#' (\code{param$test_case_individuals} and
#' \code{param$test_control_individuals}; cells of any other individual are
#' not used):
#' \enumerate{
#'   \item Each cell's library size is the exponential of the covariates
#'   that \code{compute_posterior} treated as the library, times their
#'   fitted coefficients, read at the settings recorded in \code{param}.
#'   Unlike the posterior, it is not floored at \code{library_min}.
#'   \item Counts and library sizes are summed within each individual, and
#'   the individual's log expression is the log of (count sum plus one
#'   half) over the library sum. The half count keeps the logarithm finite
#'   for an individual with no count; it attenuates the fold change of a
#'   very sparse gene (more than about 95\% zeros) toward zero.
#'   \item The individual-level design holds a constant, the case
#'   indicator, and every covariate that is constant within each tested
#'   individual. A covariate that is, across the tested individuals, nearly
#'   a combination of the columns before it is dropped with a warning; the
#'   fold change is then not adjusted for it. A covariate that varies
#'   within an individual is not in this design; it is adjusted for through
#'   the library of step 1, which holds it when \code{compute_posterior}
#'   was run with \code{bool_covariates_as_library = TRUE} (the default).
#'   With \code{FALSE} such a covariate is in neither place: the function
#'   warns, naming it, and the fold change is not adjusted for it.
#'   \item One offset per individual (the median over genes of its
#'   least-squares residuals) is removed, and the variance of a log
#'   expression is modelled as \eqn{\tau^2 + \phi / \mu}, with \eqn{\mu} the
#'   fitted expected count, estimated across all genes.
#'   \item Each gene is fitted by weighted least squares with the inverse
#'   of that variance as weights. The gene's residual variance is moderated
#'   toward a smooth trend in its expression level (Smyth, 2004), and the
#'   standard error is the square root of the usual weighted-regression
#'   variance with the moderated residual variance.
#'   \item The fold changes are centred: \code{multtest} fits the empirical
#'   null to the ratios of fold change to standard error, and the null's
#'   mean times the median standard error is subtracted from every fold
#'   change. The standard errors are not changed. With fewer than 50
#'   analysed genes there is no centring, and a warning says so.
#' }
#'
#' \strong{What is estimated.} The fold change is the coefficient of the
#' case indicator in a regression of \emph{log} expression, so it estimates
#' the difference between the arms of the mean log expression of an
#' individual, adjusted for the individual-level covariates. This is not the
#' log ratio of the arms' mean expression; the two agree only when the arms
#' have the same individual-to-individual variance on the log scale.
#'
#' A gene with no count among the tested individuals enters no step and is
#' \code{NA} in both vectors. The function stops when fewer than 10 genes
#' have a count, when the design leaves no residual degree of freedom
#' (individuals minus design columns), when the cohort would be refused a
#' p-value (see \code{compute_test_statistic}), when \code{input_obj} names
#' no case-control column (\code{initialize_esvd} was called with
#' \code{case_control_variable = NULL}), and when the arms recorded
#' by the test step no longer agree with \code{input_obj$case_control} or
#' name an individual with no cell left.
#'
#' @param input_obj   \code{eSVD} object on which \code{estimate_nuisance},
#'                    \code{compute_posterior} and
#'                    \code{compute_test_statistic} (or
#'                    \code{compute_test_per_gene}) have been run.
#' @param seurat_obj  \code{NULL}, or the \code{Seurat} object the fit was
#'                    built from. Needed only when \code{input_obj} no
#'                    longer holds \code{dat} and \code{covariates} (an
#'                    object of \code{eSVD(bool_diet = TRUE)}); the counts
#'                    and covariates are then rebuilt from it and checked
#'                    against the fit, as \code{recompute_pvalue} does. It
#'                    is ignored when \code{input_obj} holds both.
#' @param verbose     Integer; \code{0} is silent.
#' @param ...         Unused.
#'
#' @returns \code{input_obj} with two named numeric vectors added or
#' overwritten, each with one entry per gene of the object in the order of
#' \code{teststat_vec}: \code{log2fc_vec} (the centred log2 fold change,
#' case over control) and \code{log2fc_se_vec} (its standard error, on the
#' log2 scale); a gene that was not analysed is \code{NA} in both. Four
#' entries of \code{param} are added or overwritten: \code{log2fc_shift}
#' (the number subtracted from every fold change by the centring, in log2
#' units; \code{0} when there was none), \code{log2fc_null_method} (the
#' estimator of the empirical null that \code{multtest} used, or
#' \code{"none"}), \code{log2fc_design_kept} and
#' \code{log2fc_design_dropped} (character vectors: the covariates that
#' entered the individual-level design, and those dropped from it as
#' dependent). The entry \code{log2fc_error}, which \code{eSVD} writes
#' when its own call of this function stopped, is removed.
#' @references Smyth, G. K. (2004). Linear models and empirical Bayes
#' methods for assessing differential expression in microarray experiments.
#' \emph{Statistical Applications in Genetics and Molecular Biology}, 3(1).
#' @examples
#' \donttest{
#' if(requireNamespace("SeuratObject", quietly = TRUE)){
#'   set.seed(10)
#'   sim <- generate_null(cell_per_person = 15, num_genes = 60,
#'                        num_individuals = 8)
#'   meta_df <- data.frame(sim$covariates[, c("CC", "Sex", "Age")])
#'   meta_df$Sex <- factor(meta_df$Sex)
#'   meta_df$Individual <- sim$metadata_individual
#'   rownames(meta_df) <- rownames(sim$obs_mat)
#'   # Seurat rewrites "gene_1" as "gene-1" (with a warning); rename first
#'   count_mat <- Matrix::t(sim$obs_mat)
#'   rownames(count_mat) <- gsub("_", "", rownames(count_mat))
#'   seurat_obj <- SeuratObject::CreateSeuratObject(counts = count_mat,
#'                                                  meta.data = meta_df)
#'
#'   # eSVD() has already called the function; with the default
#'   # bool_diet = TRUE the object no longer holds the counts, so a second
#'   # call needs the Seurat object and gives the same two vectors
#'   esvd_obj <- eSVD(batch_var_prefix = NULL,
#'                    case_control_levels = c("0", "1"),
#'                    case_control_var = "CC",
#'                    categorical_vars = "Sex",
#'                    id_var = "Individual",
#'                    numerical_vars = "Age",
#'                    seurat_obj = seurat_obj,
#'                    k = 2,
#'                    max_iter = 5)
#'   esvd_obj <- compute_log_fold_change(esvd_obj, seurat_obj = seurat_obj)
#'   print(utils::head(cbind(log2fc = esvd_obj$log2fc_vec,
#'                           log2fc_se = esvd_obj$log2fc_se_vec)))
#'   print(esvd_obj$param$log2fc_shift)
#'   print(esvd_obj$param$log2fc_design_kept)
#' }
#' }
#' @export
compute_log_fold_change <- function(input_obj, ...){
  UseMethod("compute_log_fold_change")
}

#' @rdname compute_log_fold_change
#' @export
compute_log_fold_change.eSVD <- function(input_obj,
                                         seurat_obj = NULL,
                                         verbose = 0,
                                         ...){
  stopifnot(inherits(input_obj, "eSVD"),
            "latest_Fit" %in% names(input_obj),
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
  # `initialize_esvd()` allows an object with no named case-control column
  # (the arms then come from `metadata_case_control`), and the p-value
  # steps run on it. The fold change is that column's coefficient.
  if(is.null(param[["init_case_control_variable"]])){
    stop("the log fold change needs the case-control column of ",
         "`covariates` to be named, and `input_obj` records none; pass ",
         "`case_control_variable` to `initialize_esvd()`")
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

  # The arms are read from `param`, which the test step wrote. An object
  # whose cells or `case_control` entries were edited since then is refused
  # here, before any computation, and not analysed with the stale arms.
  .check_recorded_arms(case_control_vec = input_obj[["case_control"]],
                       individual_vec = individual_vec,
                       case_individuals = case_individuals,
                       control_individuals = control_individuals)

  # The library is the one the posterior used, so the two booleans are read
  # from `param` and are not arguments of this method.
  res <- .compute_log_fold_change(
    dat = dat,
    covariates = covariates,
    z_mat = z_mat,
    individual_vec = individual_vec,
    case_individuals = case_individuals,
    control_individuals = control_individuals,
    case_control_variable = param[["init_case_control_variable"]],
    bool_covariates_as_library =
      param[["posterior_bool_covariates_as_library"]],
    bool_library_includes_interept =
      param[["nuisance_bool_library_includes_interept"]],
    library_size_variable = param[["init_library_size_variable"]],
    min_cells_per_individual = .get_param_or_default(
      input_obj, "test_min_cells_per_individual", 3
    ),
    verbose = verbose - 1
  )

  # One entry per gene of the object, in the order of the fit: the genes
  # that `eSVD_helper()` reinserted are in `y_mat` and not in `dat`, and
  # stay NA.
  gene_vec <- rownames(fit$y_mat)
  log2fc_vec <- stats::setNames(rep(NA_real_, length(gene_vec)), gene_vec)
  log2fc_se_vec <- log2fc_vec
  log2fc_vec[names(res$log2fc_vec)] <- res$log2fc_vec
  log2fc_se_vec[names(res$log2fc_se_vec)] <- res$log2fc_se_vec

  input_obj[["log2fc_vec"]] <- log2fc_vec
  input_obj[["log2fc_se_vec"]] <- log2fc_se_vec
  # Assigned as a list so that an empty `design_dropped` overwrites the
  # entry of an earlier call and does not delete it.
  input_obj$param[c("log2fc_shift",
                    "log2fc_null_method",
                    "log2fc_design_kept",
                    "log2fc_design_dropped")] <- list(res$shift,
                                                      res$null_method,
                                                      res$design_kept,
                                                      res$design_dropped)
  # `eSVD()` records here the message of a call that stopped; this call
  # did not, so the record no longer describes the pair.
  input_obj$param[["log2fc_error"]] <- NULL

  input_obj
}

# ---- clearing and restoring the pair -----------------------------------------

# Everything `compute_log_fold_change()` and the guard in `eSVD()` store, in
# one place so that clearing it and restoring it cannot drift.
.log2fc_elements <- function(){
  c("log2fc_vec", "log2fc_se_vec")
}
.log2fc_param_names <- function(){
  c("log2fc_shift", "log2fc_null_method", "log2fc_design_kept",
    "log2fc_design_dropped", "log2fc_error")
}

#' Remove the log fold change from an eSVD object
#'
#' Called by the two functions that store a test statistic. The arms may
#' have changed since the pair was computed, and \code{report_results} would
#' put the old fold change beside the new p-value.
#'
#' @param input_obj  \code{eSVD} object.
#'
#' @returns \code{input_obj} without the two vectors and their entries in
#' \code{param}.
#' @noRd
.clear_log_fold_change <- function(input_obj){
  input_obj[.log2fc_elements()] <- NULL
  input_obj$param[.log2fc_param_names()] <- NULL

  input_obj
}

#' Put the log fold change of one eSVD object back on another
#'
#' For \code{recompute_pvalue}, which redoes the test at the same arms: the
#' pair does not depend on the cap on the nuisance rate, so it is still
#' right.
#'
#' @param input_obj      \code{eSVD} object without the pair.
#' @param reference_obj  \code{eSVD} object to copy it from; what it does
#'                       not have is not added.
#'
#' @returns \code{input_obj} with the pair, its entries of \code{param} at
#' the positions they have in \code{reference_obj}.
#' @noRd
.restore_log_fold_change <- function(input_obj, reference_obj){
  element_vec <- intersect(.log2fc_elements(), names(reference_obj))
  input_obj[element_vec] <- unclass(reference_obj)[element_vec]

  param <- input_obj$param
  name_vec <- intersect(.log2fc_param_names(), names(reference_obj$param))
  param[name_vec] <- reference_obj$param[name_vec]
  input_obj$param <- param[c(intersect(names(reference_obj$param),
                                       names(param)),
                             setdiff(names(param),
                                     names(reference_obj$param)))]

  input_obj
}

# ---- checks ------------------------------------------------------------------

#' Check the arms recorded by the test step against the object as it is now
#'
#' Stops when an individual is recorded in both arms, when a recorded
#' individual has no cell in \code{individual_vec}, or when a cell of a
#' recorded individual has a \code{case_control} entry other than its
#' recorded arm (1 for a case, 0 for a control; \code{NA} disagrees). Cells
#' of individuals in neither arm are not looked at.
#'
#' @param case_control_vec     Numeric vector, one entry per cell.
#' @param individual_vec       Factor or character vector, one entry per cell.
#' @param case_individuals     Character vector, the recorded cases.
#' @param control_individuals  Character vector, the recorded controls.
#'
#' @returns \code{TRUE}, invisibly.
#' @noRd
.check_recorded_arms <- function(case_control_vec,
                                 individual_vec,
                                 case_individuals,
                                 control_individuals){
  list_individuals <- function(vec){
    paste0(paste0(utils::head(vec, 5), collapse = ", "),
           if(length(vec) > 5) ", ..." else "")
  }

  both_vec <- intersect(case_individuals, control_individuals)
  if(length(both_vec) > 0){
    stop(length(both_vec), " individual(s) are recorded in both the case ",
         "and the control arm of the test (", list_individuals(both_vec),
         "); rerun `compute_test_statistic()`")
  }

  # A factor keeps the level of an individual whose cells were all removed,
  # so the comparison is with the entries and not with the levels.
  individual_chr <- as.character(individual_vec)
  missing_vec <- setdiff(c(case_individuals, control_individuals),
                         individual_chr)
  if(length(missing_vec) > 0){
    stop(length(missing_vec), " individual(s) recorded by the test step ",
         "have no cell left in `input_obj` (", list_individuals(missing_vec),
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
         "step (", list_individuals(donor_vec),
         "); the record is stale, rerun `compute_test_statistic()`")
  }

  invisible(TRUE)
}

#' Stop when too few genes can be analysed
#'
#' Shared by the worker and by \code{eSVD}, which makes the same refusal
#' before the fit.
#'
#' @param num_genes  Number of genes with a count among the tested
#'                   individuals.
#'
#' @returns \code{TRUE}, invisibly.
#' @noRd
.check_log2fc_gene_count <- function(num_genes){
  if(num_genes < .log2fc_min_genes()){
    stop("the log fold change needs at least ", .log2fc_min_genes(),
         " genes with a count among the tested individuals; found ",
         num_genes)
  }

  invisible(TRUE)
}

#' Stop when the donor-level design leaves no residual degree of freedom
#'
#' Shared by the worker, by \code{.donor_wls} and by \code{eSVD}, which makes
#' the same refusal before the fit.
#'
#' @param num_donors   Number of tested individuals.
#' @param num_columns  Number of columns of the donor-level design.
#'
#' @returns \code{TRUE}, invisibly.
#' @noRd
.check_log2fc_residual_df <- function(num_donors, num_columns){
  if(num_donors - num_columns < 1){
    stop("the donor-level design has no residual degrees of freedom: ",
         num_donors, " tested individuals and a design of rank ",
         num_columns, " (intercept, arm and the donor-level covariates)")
  }

  invisible(TRUE)
}

#' Stop when the gene levels cannot carry a smoothing spline
#'
#' \code{stats::smooth.spline} stops on its own, with a message that names
#' nothing of ours, when it finds fewer than four distinct \code{x} or when
#' the interquartile range of \code{x} is zero. It counts as tied two values
#' closer than 1e-6 of that range (\code{round((x - mean(x)) / tol)} in its
#' source), so the levels are counted the same way here and not with
#' \code{unique} alone.
#'
#' @param level_vec  Numeric vector, the levels of the genes that enter the
#'                   trend.
#'
#' @returns \code{TRUE}, invisibly.
#' @noRd
.check_log2fc_gene_levels <- function(level_vec){
  # With no gene at all the interquartile range is NA.
  if(length(level_vec) == 0){
    tol <- 0
  } else {
    tol <- 1e-6 * stats::IQR(level_vec)
  }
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

#' Warn about covariates the fold change is adjusted for nowhere
#'
#' The fold change adjusts for a covariate in one of two places: the
#' library (the columns \code{.nuisance_library_idx} names, which follow
#' the posterior's settings) or the donor-level design (the covariates that
#' are constant within every tested donor). With
#' \code{bool_covariates_as_library = FALSE} a covariate that varies within
#' donors is in neither, and a difference of its mean between the arms
#' stays in the fold change. A covariate that \code{.donor_design} dropped
#' as dependent has that function's own warning and is not repeated here.
#' With \code{bool_covariates_as_library = TRUE} every covariate is in the
#' library and nothing is warned about.
#'
#' Called by the worker and by \code{eSVD}, which gives the warning before
#' the fit and muffles the worker's by its class,
#' \code{esvd_unadjusted_covariates}.
#'
#' @param covariates,case_control_variable,bool_covariates_as_library,bool_library_includes_interept,library_size_variable
#'                     See \code{.compute_log_fold_change}.
#' @param design_list  The value of \code{.donor_design}.
#'
#' @returns The names of the unadjusted covariates, invisibly.
#' @noRd
.warn_unadjusted_covariates <- function(covariates,
                                        design_list,
                                        case_control_variable,
                                        bool_covariates_as_library,
                                        bool_library_includes_interept,
                                        library_size_variable){
  library_idx <- .nuisance_library_idx(
    covariates = covariates,
    case_control_variable = case_control_variable,
    library_size_variable = library_size_variable,
    bool_covariates_as_library = bool_covariates_as_library,
    bool_library_includes_interept = bool_library_includes_interept
  )
  unadjusted_vec <- setdiff(colnames(covariates),
                            c("Intercept",
                              case_control_variable,
                              colnames(covariates)[library_idx],
                              design_list$design_kept,
                              design_list$design_dropped))
  if(length(unadjusted_vec) > 0){
    message_val <- paste0(
      "covariate(s) `", paste0(unadjusted_vec, collapse = "`, `"),
      "` vary within individuals, so they are not in the donor-level ",
      "design, and they are not part of the library size ",
      "(`bool_covariates_as_library = ", bool_covariates_as_library,
      "`); the log fold change is not adjusted for them"
    )
    # The class lets `eSVD()`, which gives this warning before the fit,
    # muffle the second one. `warningCondition()` needs R 3.6.
    warning(structure(class = c("esvd_unadjusted_covariates",
                                "warning", "condition"),
                      list(message = message_val, call = NULL)))
  }

  invisible(unadjusted_vec)
}

# ---- the worker --------------------------------------------------------------

#' The log2 fold change and its standard error, on matrices
#'
#' The whole rule, steps 1 to 9 of the plan. The method for \code{eSVD}
#' objects only gathers the arguments and stores the result. Donors are
#' ordered as cases, then controls, each in the order given. An all-zero
#' gene (no count among the tested individuals) enters no fit and is
#' \code{NA} in the three per-gene vectors, as is a gene whose fold change
#' or standard error is not finite.
#'
#' @param dat                    Counts, rows are cells and columns are genes;
#'                               a \code{matrix} or \code{dgCMatrix} with
#'                               gene names as column names. Never densified.
#' @param covariates             Numeric matrix, rows are the cells of
#'                               \code{dat}, with named columns.
#' @param z_mat                  Fitted coefficients, rows are the genes of
#'                               \code{dat} in the same order, columns are
#'                               matched to \code{covariates} by name.
#' @param individual_vec         Factor or character vector, the individual
#'                               of each cell, in the order of the rows of
#'                               \code{dat}. No \code{NA}. It is used by
#'                               position; names that are the row names of
#'                               \code{dat} in another order are an error,
#'                               any other names are ignored.
#' @param case_individuals       The individuals of the case arm.
#' @param control_individuals    The individuals of the control arm.
#' @param case_control_variable  The name of the case-control column of
#'                               \code{covariates}.
#' @param bool_covariates_as_library,bool_library_includes_interept,library_size_variable
#'                               Which columns form the library; see
#'                               \code{.nuisance_library_idx}.
#' @param block_size             Number of cells whose cell-by-gene library
#'                               is held dense at one time; a whole number
#'                               of at least 1. Read by
#'                               \code{.compute_unfloored_library} alone.
#' @param min_cells_per_individual  See \code{compute_test_statistic}.
#' @param verbose                Integer; \code{0} is silent.
#'
#' @returns List with \code{design_dropped} and \code{design_kept}
#' (character vectors), \code{log2fc_se_vec}, \code{log2fc_uncentered_vec}
#' and \code{log2fc_vec} (numeric vectors named by gene, one entry per column
#' of \code{dat}), \code{null_method} (character), \code{offset_vec} (one
#' offset per donor, in nats), \code{prior_df} (\code{Inf} when every gene
#' takes the trend), \code{residual_df}, \code{shift} (log2 units) and
#' \code{variance_coef} (\code{tau2} and \code{phi}).
#' @noRd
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
  # The same check as the test step, so that a cohort that is refused a
  # p-value is refused a fold change.
  .check_cohort_is_testable(case_individuals = case_individuals,
                            control_individuals = control_individuals,
                            individual_vec = individual_vec,
                            min_cells_per_individual = min_cells_per_individual)
  donor_vec <- c(case_individuals, control_individuals)
  arm_vec <- rep(c(1, 0), times = c(length(case_individuals),
                                    length(control_individuals)))

  if(verbose > 0) print("Summarizing the individuals")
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
  # A gene with no count among the tested donors carries no information on
  # the fold change and would pull the variance model toward its half
  # counts. It enters nothing below.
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
  .warn_unadjusted_covariates(
    covariates = covariates,
    design_list = design_list,
    case_control_variable = case_control_variable,
    bool_covariates_as_library = bool_covariates_as_library,
    bool_library_includes_interept = bool_library_includes_interept,
    library_size_variable = library_size_variable
  )

  if(verbose > 0) print("Fitting the weighted regressions")
  wls_list <- .donor_wls(
    log_mat = summary_list$log_mat[, analyzed_idx, drop = FALSE],
    library_sum = summary_list$library_sum[, analyzed_idx, drop = FALSE],
    design_mat = design_list$design_mat
  )
  moderate_list <- .moderate_variance(
    var_vec = wls_list$residual_var_vec,
    df = wls_list$residual_df,
    covariate_vec = colMeans(wls_list$fit_mat)
  )
  lfc_vec <- wls_list$arm_coef_vec / log(2)
  se_vec <- sqrt(wls_list$arm_var_vec * moderate_list$var_vec) / log(2)
  bool_bad <- !is.finite(se_vec) | !is.finite(lfc_vec)
  lfc_vec[bool_bad] <- NA_real_
  se_vec[bool_bad] <- NA_real_

  if(verbose > 0) print("Centering the fold changes")
  center_list <- .center_log_fold_change(lfc_vec = lfc_vec, se_vec = se_vec)

  fill_vector <- function(vec){
    out_vec <- stats::setNames(rep(NA_real_, length(gene_vec)), gene_vec)
    out_vec[analyzed_idx] <- vec
    out_vec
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

# ---- steps 1 and 2: the library and the donor summaries ----------------------

#' Cells-by-donors indicator matrix
#'
#' Stops when \code{individual_vec} has an \code{NA} and when a donor of
#' \code{donor_vec} has no cell.
#'
#' @param individual_vec  Factor or character vector, one entry per cell.
#' @param donor_vec       Character vector, the tested donors.
#'
#' @returns Sparse matrix, rows are cells and columns are the donors of
#' \code{donor_vec} in that order; a cell of no tested donor is an all-zero
#' row.
#' @noRd
.donor_indicator <- function(individual_vec, donor_vec){
  individual_chr <- as.character(individual_vec)
  if(anyNA(individual_chr)){
    stop("`individual_vec` has ", sum(is.na(individual_chr)),
         " missing value(s); every cell needs an individual")
  }
  missing_vec <- setdiff(donor_vec, individual_chr)
  if(length(missing_vec) > 0){
    stop("tested individual(s) `", paste0(missing_vec, collapse = "`, `"),
         "` have no cell in `individual_vec`")
  }
  idx_vec <- match(individual_chr, donor_vec)
  keep_idx <- which(!is.na(idx_vec))

  Matrix::sparseMatrix(i = keep_idx,
                       j = idx_vec[keep_idx],
                       x = 1,
                       dims = c(length(individual_chr), length(donor_vec)))
}

#' Sum of the unfloored fitted library within each donor
#'
#' Step 1 of the rule. The library of a cell and gene is
#' \code{exp(covariates[, library] \%*\% t(z_mat[, library]))} over the
#' columns \code{.nuisance_library_idx} names, with no floor (the posterior
#' floors it at \code{library_min}). The cells-by-genes matrix is formed
#' \code{block_size} cells at a time and never held whole. The columns of
#' \code{z_mat} are matched to those of \code{covariates} by name; the two
#' sets of names must be equal. Stops when \code{block_size} is not one
#' whole number of at least 1.
#'
#' @param covariates,z_mat,individual_vec,case_control_variable,bool_covariates_as_library,bool_library_includes_interept,block_size,library_size_variable
#'                   See \code{.compute_log_fold_change}.
#' @param donor_vec  Character vector, the tested donors.
#'
#' @returns Numeric matrix, rows are the donors in the order of
#' \code{donor_vec} and columns are the genes (the rows of \code{z_mat}).
#' @noRd
.compute_unfloored_library <- function(covariates,
                                       z_mat,
                                       individual_vec,
                                       donor_vec,
                                       case_control_variable,
                                       bool_covariates_as_library = TRUE,
                                       bool_library_includes_interept = TRUE,
                                       block_size = 2000,
                                       library_size_variable = "Log_UMI"){
  stopifnot(!is.null(colnames(covariates)),
            !is.null(colnames(z_mat)),
            nrow(covariates) == length(individual_vec))
  # `seq(1, n, by = 2.5)` runs: a fractional size skips some cells and
  # counts others twice, and the sums are finite and wrong.
  if(length(block_size) != 1 || !is.finite(block_size) ||
     block_size < 1 || block_size %% 1 != 0){
    stop("`block_size` = ", paste0(block_size, collapse = ", "),
         " must be one whole number of at least 1")
  }
  only_covariates <- setdiff(colnames(covariates), colnames(z_mat))
  only_z <- setdiff(colnames(z_mat), colnames(covariates))
  if(length(only_covariates) > 0 || length(only_z) > 0){
    stop("`covariates` and `z_mat` must have the same column names; ",
         if(length(only_covariates) > 0){
           paste0("`", paste0(only_covariates, collapse = "`, `"),
                  "` only in `covariates`; ")
         } else "",
         if(length(only_z) > 0){
           paste0("`", paste0(only_z, collapse = "`, `"), "` only in `z_mat`")
         } else "")
  }
  # By name: a `z_mat` whose columns are in another order would otherwise
  # give a library that is finite, positive and wrong.
  z_mat <- z_mat[, colnames(covariates), drop = FALSE]
  library_idx <- .nuisance_library_idx(
    covariates = covariates,
    case_control_variable = case_control_variable,
    library_size_variable = library_size_variable,
    bool_covariates_as_library = bool_covariates_as_library,
    bool_library_includes_interept = bool_library_includes_interept
  )

  indicator_mat <- .donor_indicator(individual_vec = individual_vec,
                                    donor_vec = donor_vec)
  cell_idx <- which(Matrix::rowSums(indicator_mat) > 0)
  library_sum <- matrix(0, nrow = length(donor_vec), ncol = nrow(z_mat))
  block_start_vec <- seq(1, length(cell_idx), by = block_size)
  for(block_start in block_start_vec){
    block_end <- min(block_start + block_size - 1, length(cell_idx))
    idx_vec <- cell_idx[seq(block_start, block_end)]
    library_block <- exp(tcrossprod(
      covariates[idx_vec, library_idx, drop = FALSE],
      z_mat[, library_idx, drop = FALSE]
    ))
    library_sum <- library_sum +
      as.matrix(Matrix::crossprod(indicator_mat[idx_vec, , drop = FALSE],
                                  library_block))
  }
  dimnames(library_sum) <- list(donor_vec, rownames(z_mat))

  library_sum
}

#' Donor sums of the counts and of the library, and the log donor expression
#'
#' Step 2 of the rule. The counts are summed by a sparse indicator product,
#' so a sparse \code{dat} is never densified. Stops when a summed count is
#' not finite and when a summed library is zero or not finite, naming the
#' first gene and donor, and when \code{individual_vec} is named by the
#' row names of \code{dat} in another order.
#'
#' @param dat,covariates,z_mat,individual_vec,case_control_variable,bool_covariates_as_library,bool_library_includes_interept,block_size,library_size_variable
#'                   See \code{.compute_log_fold_change}.
#' @param donor_vec  Character vector, the tested donors.
#'
#' @returns List of three numeric matrices, rows are the donors in the order
#' of \code{donor_vec} and columns are the genes of \code{dat}:
#' \code{count_sum}, \code{library_sum} and \code{log_mat}, the natural log
#' of \code{(count_sum + 0.5) / library_sum}.
#' @noRd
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
  # The individuals are used by position. When the vector is named by the
  # cells of `dat` in another order, it would be read against the wrong
  # cells, and it is refused. Names that are not the cells of `dat` are
  # ignored: `lookup_vec[as.character(x)]` leaves the lookup's names on its
  # value, and such a vector is in the right order.
  .check_cell_order(name_vec = names(individual_vec),
                    cell_vec = rownames(dat),
                    arg_name = "individual_vec")
  donor_vec <- as.character(donor_vec)

  indicator_mat <- .donor_indicator(individual_vec = individual_vec,
                                    donor_vec = donor_vec)
  count_sum <- as.matrix(Matrix::crossprod(indicator_mat, dat))
  dimnames(count_sum) <- list(donor_vec, colnames(dat))
  # `initialize_esvd()` zeroes NA counts, so only an object edited since can
  # reach this; the sum would otherwise travel on to the variance model,
  # whose stop blames the fit.
  bool_bad <- !is.finite(count_sum)
  if(any(bool_bad)){
    arr_idx <- which(bool_bad, arr.ind = TRUE)
    stop(sum(bool_bad), " summed count(s) are not finite, the first for gene `",
         colnames(dat)[arr_idx[1, 2]], "` and individual `",
         donor_vec[arr_idx[1, 1]], "`; `dat` has NA or infinite entries")
  }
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
  # Without the floor a fitted coefficient that is far out of range gives a
  # library of 0 or Inf, and the logarithm below would pass it on silently.
  bool_bad <- !is.finite(library_sum) | library_sum <= 0
  if(any(bool_bad)){
    arr_idx <- which(bool_bad, arr.ind = TRUE)
    stop(sum(bool_bad), " summed fitted library size(s) are zero or not ",
         "finite, the first for gene `", colnames(dat)[arr_idx[1, 2]],
         "` and individual `", donor_vec[arr_idx[1, 1]],
         "`; the covariates or the fitted coefficients of that gene are ",
         "missing or out of range")
  }

  list(count_sum = count_sum,
       library_sum = library_sum,
       log_mat = log((count_sum + 0.5) / library_sum))
}

# ---- step 3: the donor-level design ------------------------------------------

#' The donor-level design: constant, arm, and the donor-level covariates
#'
#' Step 3 of the rule. A column of \code{covariates} other than
#' \code{"Intercept"} and the case-control one is a candidate when it is
#' constant within every tested donor up to a relative tolerance
#' (\code{.log2fc_tol_donor_level}); a cell-level covariate is skipped
#' silently, since it stays in the library. Candidates are taken in the
#' order of the columns of \code{covariates}. One is dropped when the
#' columns already in the design explain it: when the norm of its residual
#' on them is below \code{.log2fc_tol_dependence} times the norm of the
#' centred covariate (a covariate that is constant across the donors is
#' dropped the same way).
#'
#' A kept covariate enters as its donor values, centred over the tested
#' donors and divided by the norm of the centred values. The column space
#' is that of the raw values, so the arm coefficient and its variance are
#' unchanged, and the normal equations stay well conditioned whatever the
#' covariate's unit and origin (ages recorded as 1e6 + age made the raw
#' design computationally singular).
#'
#' @param covariates,individual_vec,case_control_variable
#'                    See \code{.compute_log_fold_change}.
#' @param donor_vec   Character vector, the tested donors.
#' @param arm_vec     Numeric vector, 1 for a case and 0 for a control, in
#'                    the order of \code{donor_vec}.
#' @param bool_warn   If \code{FALSE}, a dropped covariate gives no warning;
#'                    for the caller that only needs the number of columns.
#'
#' @returns List with \code{design_dropped} and \code{design_kept}
#' (character vectors of covariate names) and \code{design_mat} (numeric
#' matrix, rows are the donors in the order of \code{donor_vec}; column 1 is
#' the constant, column 2 the arm, then one column per kept covariate).
#' @noRd
.donor_design <- function(covariates,
                          individual_vec,
                          donor_vec,
                          arm_vec,
                          case_control_variable,
                          bool_warn = TRUE){
  donor_vec <- as.character(donor_vec)
  indicator_mat <- .donor_indicator(individual_vec = individual_vec,
                                    donor_vec = donor_vec)
  cell_idx <- which(Matrix::rowSums(indicator_mat) > 0)
  indicator_mat <- indicator_mat[cell_idx, , drop = FALSE]
  donor_idx <- match(as.character(individual_vec)[cell_idx], donor_vec)
  num_cells_vec <- Matrix::colSums(indicator_mat)
  candidate_vec <- setdiff(colnames(covariates),
                           c("Intercept", case_control_variable))

  design_mat <- cbind(1, arm_vec)
  dimnames(design_mat) <- list(donor_vec,
                               c("Intercept", case_control_variable))
  design_kept <- character(0)
  rho_dropped_vec <- numeric(0)
  for(variable in candidate_vec){
    col_vec <- covariates[cell_idx, variable]
    mean_vec <- as.numeric(Matrix::crossprod(indicator_mat, col_vec)) /
      num_cells_vec
    # Not donor-level: a cell-level covariate stays in the library only.
    # The comparison is relative, since a donor-level covariate that went
    # through a scaling is constant inside a donor only up to rounding.
    if(max(abs(col_vec - mean_vec[donor_idx])) >
       .log2fc_tol_donor_level() * max(abs(col_vec))) next

    centered_vec <- mean_vec - mean(mean_vec)
    centered_norm <- sqrt(sum(centered_vec^2))
    if(centered_norm <= .log2fc_tol_donor_level() * max(abs(mean_vec))){
      # Constant across the donors: a copy of the intercept.
      rho <- 0
    } else {
      rho <- sqrt(sum(qr.resid(qr(design_mat), mean_vec)^2)) / centered_norm
    }
    if(rho >= .log2fc_tol_dependence()){
      design_mat <- cbind(design_mat, centered_vec / centered_norm)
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

# ---- steps 4 to 6: offsets, variance model, weighted least squares -----------

#' Donor offsets, the pooled variance model, and the weighted regressions
#'
#' Steps 4 to 6 of the rule, on the analysed genes only. The median over
#' genes of each donor's least-squares residuals is removed; the squared
#' residuals of the refit, rescaled by \code{n / (n - q)}, are regressed on
#' the reciprocal of the fitted expected count to give \code{tau2}
#' (intercept) and \code{phi} (slope), each clamped at zero; and every gene
#' is fitted by weighted least squares with weights
#' \code{1 / (tau2 + phi / mu)}.
#'
#' Stops when the design leaves no residual degree of freedom, when either
#' variance constant is not finite before the clamp (the fitted expected
#' counts are all equal, so the slope is 0/0), and when
#' both variance constants are \emph{exactly} zero after the clamp. Log
#' donor expression that is constant only up to rounding gives constants of
#' the order of 1e-32, which are not zero: the function then returns
#' numbers. No real cohort is in that case.
#'
#' @param log_mat      Numeric matrix, donors by genes: the log donor
#'                     expression, natural log.
#' @param library_sum  Numeric matrix of the same shape, the summed library.
#' @param design_mat   Numeric matrix, donors by design columns, of full
#'                     column rank; column 2 is the arm.
#'
#' @returns List with \code{arm_coef_vec} (the arm coefficient of each gene,
#' in nats), \code{arm_var_vec} (the arm's diagonal entry of the inverse
#' weighted Gram matrix), \code{fit_mat} (donors by genes, the unweighted fit
#' after the offsets were removed), \code{offset_vec} (one per donor),
#' \code{residual_df}, \code{residual_var_vec} (weighted residual sum of
#' squares over \code{residual_df}), \code{variance_coef} (\code{tau2},
#' \code{phi}, clamped), \code{variance_coef_raw} (before the clamp) and
#' \code{weight_mat} (donors by genes).
#' @noRd
.donor_wls <- function(log_mat, library_sum, design_mat){
  num_donors <- nrow(design_mat)
  num_genes <- ncol(log_mat)
  residual_df <- num_donors - ncol(design_mat)
  .check_log2fc_residual_df(num_donors = num_donors,
                            num_columns = ncol(design_mat))

  gram_inv_mat <- solve(crossprod(design_mat))
  hat_fit <- function(mat){
    design_mat %*% (gram_inv_mat %*% crossprod(design_mat, mat))
  }

  # Step 4. The offset of a donor is common to all its genes: depth that
  # the fitted library missed.
  offset_vec <- apply(log_mat - hat_fit(log_mat), 1, stats::median)
  names(offset_vec) <- rownames(design_mat)
  log_mat <- log_mat - offset_vec
  fit_mat <- hat_fit(log_mat)

  # Step 5. A least-squares residual has variance sigma^2 (1 - h_dd) and the
  # h_dd average to q / n, so the factor n / (n - q) makes the squared
  # residuals unbiased for the variance on average over the donors.
  inverse_count_vec <- as.numeric(exp(-(fit_mat + log(library_sum))))
  squared_vec <- as.numeric((log_mat - fit_mat)^2) * num_donors / residual_df
  slope <- stats::cov(squared_vec, inverse_count_vec) /
    stats::var(inverse_count_vec)
  variance_coef_raw <- c(
    tau2 = mean(squared_vec) - slope * mean(inverse_count_vec),
    phi = slope
  )
  # The slope is 0/0 when the reciprocal counts are all one number, and
  # `pmax()` would pass the NaN on to the comparison below.
  if(!all(is.finite(variance_coef_raw))){
    stop("the variance model of the log donor means cannot be fitted: ",
         "tau^2 = ", signif(variance_coef_raw[["tau2"]], 3), " and phi = ",
         signif(variance_coef_raw[["phi"]], 3), " are not finite; the ",
         "fitted expected counts are all equal, or one of them is zero or ",
         "not finite")
  }
  variance_coef <- pmax(variance_coef_raw, 0)
  if(all(variance_coef == 0)){
    stop("the variance model of the log donor means has no positive part: ",
         "tau^2 = ", signif(variance_coef_raw[["tau2"]], 3), " and phi = ",
         signif(variance_coef_raw[["phi"]], 3), " before the clamp at zero")
  }
  # `inverse_count_vec` runs down the columns of a donors-by-genes matrix,
  # and `matrix()` fills by column, so the weights land where they belong.
  weight_mat <- matrix(1 / (variance_coef[["tau2"]] +
                              variance_coef[["phi"]] * inverse_count_vec),
                       nrow = num_donors,
                       dimnames = dimnames(log_mat))

  # Step 6.
  arm_coef_vec <- stats::setNames(numeric(num_genes), colnames(log_mat))
  arm_var_vec <- arm_coef_vec
  residual_var_vec <- arm_coef_vec
  for(j in seq_len(num_genes)){
    weighted_design <- design_mat * weight_mat[, j]
    weighted_gram_inv_mat <- solve(crossprod(design_mat, weighted_design))
    coef_vec <- weighted_gram_inv_mat %*%
      crossprod(weighted_design, log_mat[, j])
    residual_vec <- log_mat[, j] - design_mat %*% coef_vec
    arm_coef_vec[j] <- coef_vec[2]
    arm_var_vec[j] <- weighted_gram_inv_mat[2, 2]
    residual_var_vec[j] <- sum(weight_mat[, j] * residual_vec^2) / residual_df
  }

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

# ---- step 7: moderation of the residual variance -----------------------------

#' The inverse of the trigamma function
#'
#' Newton's iteration on \code{1 / trigamma}, which is nearly linear
#' (Smyth, 2004, appendix), started at \code{0.5 + 1 / x_val}. Stops when
#' \code{x_val} is not one finite, strictly positive number, and when the
#' iteration has not converged in 50 steps.
#'
#' @param x_val  One strictly positive number.
#'
#' @returns The \code{y} with \code{trigamma(y) == x_val}.
#' @noRd
.trigamma_inverse <- function(x_val){
  if(!is.numeric(x_val) || length(x_val) != 1 || !is.finite(x_val) ||
     x_val <= 0){
    stop("the trigamma function has an inverse only at one finite, strictly ",
         "positive number")
  }
  y_val <- 0.5 + 1 / x_val
  bool_converged <- FALSE
  for(iter in seq_len(50)){
    trigamma_val <- trigamma(y_val)
    step_val <- trigamma_val * (1 - trigamma_val / x_val) /
      psigamma(y_val, deriv = 2)
    y_val <- y_val + step_val
    if(-step_val / y_val < 1e-8){
      bool_converged <- TRUE
      break
    }
  }
  if(!bool_converged){
    stop("the inverse of the trigamma function did not converge at ", x_val)
  }

  y_val
}

#' Moderate the residual variances toward a trend in the gene level
#'
#' Step 7 of the rule (Smyth, 2004, with a trend). A smoothing spline of
#' the log variance on \code{covariate_vec} is fitted to the genes with a
#' finite, strictly positive variance. When the spread of the log variances
#' around the trend does not exceed the sampling variance
#' \code{trigamma(df / 2)}, every gene takes the trend's variance and
#' \code{prior_df} is \code{Inf}; otherwise each variance is shrunk toward
#' the trend with \code{prior_df} prior degrees of freedom.
#'
#' A variance of exactly zero is a legitimate value: the gene is left out
#' of the trend (its log is not finite) and is moderated like any other. A
#' variance that is negative or not finite, or a gene level that is not
#' finite, gives \code{NA} for that gene and one warning that counts the
#' genes. Stops when the levels of the genes that enter the trend cannot
#' carry a spline (\code{.check_log2fc_gene_levels}).
#'
#' @param var_vec        Numeric vector, one residual variance per gene.
#' @param df             The residual degrees of freedom of every variance.
#' @param covariate_vec  Numeric vector, the level of each gene (its mean
#'                       fitted log expression).
#'
#' @returns List with \code{prior_df} and \code{var_vec} (the moderated
#' variances, with the names of the input).
#' @noRd
.moderate_variance <- function(var_vec, df, covariate_vec){
  bool_bad <- !is.finite(var_vec) | var_vec < 0 | !is.finite(covariate_vec)
  if(any(bool_bad)){
    warning(sum(bool_bad), " gene(s) have a residual variance that is ",
            "negative or not finite, or a level that is not finite; their ",
            "log fold change and standard error are NA")
  }
  out_vec <- stats::setNames(rep(NA_real_, length(var_vec)), names(var_vec))
  good_idx <- which(!bool_bad)
  trend_idx <- good_idx[var_vec[good_idx] > 0]

  log_vec <- log(var_vec[trend_idx])
  .check_log2fc_gene_levels(covariate_vec[trend_idx])
  spline_fit <- stats::smooth.spline(x = covariate_vec[trend_idx],
                                     y = log_vec)
  trend_good_vec <- stats::predict(spline_fit, x = covariate_vec[good_idx])$y
  trend_fit_vec <- stats::predict(spline_fit, x = covariate_vec[trend_idx])$y

  # log(S) has mean log(sigma^2) + digamma(df / 2) - log(df / 2), so the
  # trend of the log variances is moved by that much to be a variance.
  log_trend_var_vec <- trend_good_vec - digamma(df / 2) + log(df / 2)
  excess_val <- mean((log_vec - trend_fit_vec)^2) - trigamma(df / 2)
  if(excess_val <= 0){
    out_vec[good_idx] <- exp(log_trend_var_vec)
    return(list(prior_df = Inf, var_vec = out_vec))
  }

  prior_df <- 2 * .trigamma_inverse(excess_val)
  prior_var_vec <- exp(log_trend_var_vec +
                         digamma(prior_df / 2) - log(prior_df / 2))
  out_vec[good_idx] <- (prior_df * prior_var_vec + df * var_vec[good_idx]) /
    (prior_df + df)

  list(prior_df = prior_df, var_vec = out_vec)
}

# ---- step 9: centring --------------------------------------------------------

#' Centre the log fold changes on the empirical null
#'
#' Step 9 of the rule. Over the genes whose fold change and standard error
#' are finite and whose standard error is positive, \code{multtest} fits the
#' empirical null to \code{lfc_vec / se_vec}, and the null's mean times the
#' median standard error of those same genes is subtracted from every fold
#' change. \code{multtest}'s own warning (an estimator other than
#' \code{locfdr}) is let through. With fewer of those genes than
#' \code{.log2fc_min_genes_centering}, or when no estimator returns a
#' finite mean, nothing is subtracted and a warning says so. Any other gene
#' is \code{NA} in the output and enters neither the null nor the median.
#'
#' @param lfc_vec  Numeric vector, the uncentred log2 fold changes.
#' @param se_vec   Numeric vector, their standard errors (log2).
#'
#' @returns List with \code{log2fc_vec} (the centred fold changes, with the
#' names of \code{lfc_vec}), \code{null_method} (\code{multtest}'s
#' \code{method}, or \code{"none"}) and \code{shift} (what was subtracted;
#' \code{0} when nothing was).
#' @noRd
.center_log_fold_change <- function(lfc_vec, se_vec){
  good_idx <- which(is.finite(lfc_vec) & is.finite(se_vec) & se_vec > 0)
  out_vec <- stats::setNames(rep(NA_real_, length(lfc_vec)), names(lfc_vec))
  out_vec[good_idx] <- lfc_vec[good_idx]
  uncentered_list <- list(log2fc_vec = out_vec,
                          null_method = "none",
                          shift = 0)

  if(length(good_idx) < .log2fc_min_genes_centering()){
    warning(length(good_idx), " genes were analysed, fewer than the ",
            .log2fc_min_genes_centering(), " needed to centre the log fold ",
            "changes on the empirical null; they are reported uncentred")
    return(uncentered_list)
  }

  z_vec <- lfc_vec[good_idx] / se_vec[good_idx]
  null_res <- tryCatch(multtest(z_vec), error = function(e) NULL)
  if(is.null(null_res) || !is.finite(null_res$null_mean)){
    warning("no estimator of the empirical null returned a finite mean; ",
            "the log fold changes are reported uncentred")
    return(uncentered_list)
  }
  shift <- null_res$null_mean * stats::median(se_vec[good_idx])
  out_vec[good_idx] <- lfc_vec[good_idx] - shift

  list(log2fc_vec = out_vec,
       null_method = null_res$method,
       shift = shift)
}
