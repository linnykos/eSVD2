#' Report the DE results from eSVD
#'
#' @param input_obj \code{eSVD} object output from \code{compute_pvalue}.
#'
#' @returns a data frame with one row per gene (in the order of
#' \code{input_obj$teststat_vec}) and columns \code{genes}, \code{logFC}
#' and \code{logFC_se} (the log2 fold change, case over control, and its
#' standard error on the log2 scale: \code{input_obj$log2fc_vec} and
#' \code{input_obj$log2fc_se_vec} of \code{compute_log_fold_change}, matched
#' to the genes by name; both are \code{NA} for a gene that was not analysed
#' and for every gene of an object on which that function was not run),
#' \code{log10pvalue} (\eqn{-\log_{10}} of the two-sided p-value),
#' \code{pvalue}, \code{pvalue_adj} (Benjamini-Hochberg) and
#' \code{nuisance_status} (a factor: what \code{estimate_nuisance} did with
#' the gene's over-dispersion, one of \code{estimated}, \code{capped},
#' \code{boundary}, \code{failed}; \code{NA} for a gene that was not
#' analyzed, and for every gene of an object built before version 1.2.0). The
#' statistic of a \code{capped} or \code{boundary} gene reflects the cap on
#' its rate, and that of a \code{failed} gene the floor. \code{pvalue}
#' underflows to \code{0} for any gene with \code{log10pvalue} above about
#' 308, so genes should be ranked by \code{log10pvalue}, which keeps the
#' distinction.
#'
#' \strong{The p-value columns and the fold-change columns are two different
#' estimators.} \code{log10pvalue}, \code{pvalue} and \code{pvalue_adj} come
#' from the Gamma-Poisson posterior and a Welch statistic on the
#' individuals' posterior means. \code{logFC} and \code{logFC_se} are
#' Wald-like, from a weighted regression of the individuals' log expression.
#' \code{logFC / logFC_se} is therefore not the statistic behind
#' \code{pvalue}, and the package derives no p-value from it.
#' @examples
#' set.seed(10)
#' sim <- generate_null(cell_per_person = 15, num_genes = 40,
#'                      num_individuals = 8)
#' esvd_obj <- initialize_esvd(dat = sim$obs_mat,
#'                             covariates = sim$covariates,
#'                             metadata_individual = sim$metadata_individual,
#'                             case_control_variable = "CC",
#'                             bool_intercept = TRUE,
#'                             k = 2,
#'                             lambda = 0.1)
#' esvd_obj <- reparameterization_esvd_covariates(input_obj = esvd_obj,
#'                                                fit_name = "fit_Init",
#'                                                omitted_variables = "Log_UMI")
#' esvd_obj <- opt_esvd(input_obj = esvd_obj,
#'                      max_iter = 5,
#'                      offset_variables = setdiff(colnames(esvd_obj$covariates), "CC"),
#'                      fit_name = "fit_First",
#'                      fit_previous = "fit_Init")
#' esvd_obj <- reparameterization_esvd_covariates(input_obj = esvd_obj,
#'                                                fit_name = "fit_First",
#'                                                omitted_variables = "Log_UMI")
#' esvd_obj <- estimate_nuisance(input_obj = esvd_obj)
#' esvd_obj <- compute_posterior(input_obj = esvd_obj,
#'                               alpha_max = 2 * max(sim$obs_mat))
#' esvd_obj <- compute_test_statistic(input_obj = esvd_obj)
#' esvd_obj <- compute_pvalue(input_obj = esvd_obj)
#' # 40 genes are fewer than the 50 needed to centre the fold changes
#' esvd_obj <- suppressWarnings(compute_log_fold_change(input_obj = esvd_obj))
#' result_df <- report_results(esvd_obj)
#' utils::head(result_df[order(result_df$log10pvalue, decreasing = TRUE), ])
#' @export
report_results <- function(input_obj){
  if(all(c("pvalue_list", "case_mean", "control_mean", "teststat_vec") %in% names(input_obj))){
    log10pvalue <- input_obj$pvalue_list$log10pvalue
    pvalue <- 10^(-log10pvalue)
    pvalue_adj <- input_obj$pvalue_list$fdr_vec
    genes <- names(input_obj$teststat_vec)

    # By name and never by position: the pair is written by another function
    # than the statistics, and a pair in another gene order would otherwise
    # be reported against the wrong genes. An object without the pair gives
    # NA columns, so the layout of the data frame does not depend on it.
    fill_by_name <- function(element_name){
      vec <- input_obj[[element_name]]
      if(is.null(vec)) return(rep(NA_real_, length(genes)))
      if(is.null(names(vec)) || !setequal(names(vec), genes)){
        stop("`input_obj$", element_name, "` must be named by the genes of ",
             "`input_obj$teststat_vec`, and it ",
             if(is.null(names(vec))) "has no names" else "names other genes",
             "; run `compute_log_fold_change()` on the object again")
      }
      vec[genes]
    }
    logFC <- fill_by_name("log2fc_vec")
    logFC_se <- fill_by_name("log2fc_se_vec")

    nuisance_status <- .get_nuisance_status(input_obj = input_obj,
                                            genes = genes)

    df <- data.frame(genes = genes,
                     logFC = unname(logFC),
                     logFC_se = unname(logFC_se),
                     log10pvalue = unname(log10pvalue),
                     pvalue = unname(pvalue),
                     pvalue_adj = unname(pvalue_adj),
                     nuisance_status = unname(nuisance_status))
    rownames(df) <- df$genes
    return(df)

  } else {
    message("input_obj does not have all the results computed yet")
    invisible()
  }
}

#' The nuisance status of each gene, in the order of the results
#'
#' @param input_obj  \code{eSVD} object.
#' @param genes      Character vector, the genes of the results.
#'
#' @returns Factor of the length of \code{genes} with the levels of
#' \code{estimate_nuisance}. All \code{NA} when the object carries no
#' status (built before version 1.2.0).
#' @noRd
.get_nuisance_status <- function(input_obj, genes){
  latest_Fit <- input_obj[["latest_Fit"]]
  nuisance_status <- NULL
  if(!is.null(latest_Fit)) nuisance_status <- input_obj[[latest_Fit]]$nuisance_status

  if(is.null(nuisance_status)){
    return(factor(rep(NA_character_, length(genes)),
                  levels = .nuisance_status_levels()))
  }

  # The column is joined to the others by position.
  stopifnot(identical(names(nuisance_status), genes))
  nuisance_status
}
