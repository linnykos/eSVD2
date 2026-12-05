# Second probe for additional_context/test-plan_2026-12-04_donor-wls.md,
# written for the review pass of 2026-12-05 (items W4, G4, M2, C3).
# Drafted by Claude for Kevin Z. Lin, 2026-12-05.
#
# Run from the repository root: Rscript <this file>. The rule file is sourced
# unedited into its own environment; nothing in R/ or tests/ is changed.

library(devtools)
library(stats)

suppressMessages(devtools::load_all(".", quiet = TRUE))
rule_env <- new.env(parent = globalenv())
sys.source(file.path("autoresearch_lfcse", "notes", "RULE_nov11_claude.R"),
           envir = rule_env)
rule <- rule_env$report_lfc_se

################################################################################
# A view with one "cell" per donor, so the donor sums are the rows themselves
# and a shift of the log donor means can be applied exactly.
################################################################################

.make_donor_view <- function(num_donors = 16, num_genes = 300,
                             seed_number = 10){
  if(!is.null(seed_number)) set.seed(seed_number)
  arm_vec <- rep(c(0, 1), length.out = num_donors)
  age_vec <- stats::rnorm(num_donors)
  depth_vec <- exp(stats::rnorm(num_donors, sd = 0.4)) * 2000
  base_vec <- stats::runif(num_genes, min = -6, max = -2)
  donor_mat <- matrix(stats::rnorm(num_donors * num_genes, sd = 0.25),
                      nrow = num_donors)
  mean_mat <- exp(outer(log(depth_vec), base_vec, FUN = "+") + donor_mat)
  dat <- matrix(stats::rpois(num_donors * num_genes, lambda = mean_mat),
                nrow = num_donors)
  dimnames(dat) <- list(paste0("d", seq_len(num_donors)),
                        paste0("g", seq_len(num_genes)))
  covariates <- cbind(Intercept = 1, CC_1 = arm_vec, Age = age_vec)
  rownames(covariates) <- rownames(dat)
  library_mat <- matrix(depth_vec, nrow = num_donors, ncol = num_genes,
                        dimnames = dimnames(dat))

  list(case_control_vec = arm_vec,
       covariates = covariates,
       dat = dat,
       individual_vec = rownames(dat),
       library_mat = library_mat)
}

# Adds `shift_vec[d]` to every gene of donor d in log((y + 1/2) / L), with the
# library untouched: y becomes (y + 1/2) * exp(shift) - 1/2.
.shift_log_donor_means <- function(view, shift_vec){
  view$dat <- (view$dat + 0.5) * exp(shift_vec) - 0.5
  view
}

view <- .make_donor_view()
base_df <- rule(view)
design_mat <- view$covariates
hat_mat <- design_mat %*% solve(crossprod(design_mat), t(design_mat))

print("W4: a donor-wide shift orthogonal to the design")
set.seed(11)
raw_vec <- stats::rnorm(nrow(design_mat), sd = 0.5)
orthogonal_vec <- as.numeric(raw_vec - hat_mat %*% raw_vec)
orthogonal_df <- rule(.shift_log_donor_means(view, orthogonal_vec))
print(c(max_abs_diff_log2fc = max(abs(orthogonal_df$log2fc - base_df$log2fc)),
        max_rel_diff_se = max(abs(orthogonal_df$se / base_df$se - 1))))

print("W4: a donor-wide shift of 0.3 nats on the case donors")
arm_shift <- 0.3
arm_df <- rule(.shift_log_donor_means(view, arm_shift * design_mat[, "CC_1"]))
print(c(shift_in_log2 = arm_shift / log(2),
        max_abs_diff_log2fc = max(abs(arm_df$log2fc - base_df$log2fc)),
        median_diff_log2fc = stats::median(arm_df$log2fc - base_df$log2fc),
        max_rel_diff_se = max(abs(arm_df$se / base_df$se - 1))))

################################################################################
# G4: which near-copies of the arm does qr()'s default tolerance drop?
################################################################################

print("G4: a covariate equal to the arm plus noise of a given size")
set.seed(12)
noise_vec <- stats::rnorm(nrow(design_mat))
for(noise_size in 10^c(-9, -8, -7, -6, -4, -2)){
  near_view <- view
  near_view$covariates <- cbind(view$covariates,
                                Near = view$covariates[, "CC_1"] +
                                  noise_size * noise_vec)
  kept_mat <- rule_env$.donor_design(
    covariates = near_view$covariates,
    individual_vec = near_view$individual_vec,
    arm_vec = near_view$case_control_vec,
    donor_vec = near_view$individual_vec
  )
  near_df <- tryCatch(rule(near_view), error = function(e) NULL)
  se_ratio <- if(is.null(near_df)) NA else stats::median(near_df$se / base_df$se)
  print(paste0("noise ", noise_size, ": columns kept ", ncol(kept_mat),
               ", median SE ratio ", signif(se_ratio, 4)))
}

################################################################################
# M2: the trigamma inverse at its ends and outside its domain
################################################################################

print("M2: .trigamma_inverse() at the ends and at x <= 0")
for(x_val in c(1e-12, 1e-6, 1, 1e4, 1e8, 0, -1)){
  y_val <- tryCatch(rule_env$.trigamma_inverse(x_val),
                    warning = function(w) paste("warning:", conditionMessage(w)),
                    error = function(e) paste("error:", conditionMessage(e)))
  back_val <- if(is.numeric(y_val)) suppressWarnings(trigamma(y_val)) else NA
  print(paste0("x = ", x_val, ": inverse ", format(y_val),
               ", trigamma(inverse) ", format(back_val)))
}

################################################################################
# C3: at which gene count does locfdr stop fitting, and how noisy is the
# null mean that centres every gene?
################################################################################

print("C3: multtest() on standard normal statistics, 200 draws per gene count")
num_trials <- 200
for(num_genes in c(10, 20, 30, 40, 50, 75, 100, 200, 500, 1000)){
  method_vec <- character(num_trials)
  mean_vec <- numeric(num_trials)
  for(trial in seq_len(num_trials)){
    set.seed(1000 * num_genes + trial)
    stat_vec <- stats::rnorm(num_genes)
    res <- tryCatch(suppressWarnings(multtest(stat_vec)),
                    error = function(e) NULL)
    method_vec[trial] <- if(is.null(res)) "error" else res$method
    mean_vec[trial] <- if(is.null(res)) NA else res$null_mean
  }
  print(paste0(num_genes, " genes: locfdr ",
               round(mean(method_vec == "locfdr"), 2),
               ", truncated_mle ", round(mean(method_vec == "truncated_mle"), 2),
               ", simple ", round(mean(method_vec == "simple"), 2),
               ", error ", round(mean(method_vec == "error"), 2),
               "; SD of null_mean ",
               signif(stats::sd(mean_vec, na.rm = TRUE), 3),
               ", times sqrt(genes) ",
               signif(stats::sd(mean_vec, na.rm = TRUE) * sqrt(num_genes), 3)))
}
