context("Test compute_log_fold_change")

# Sections 0, 7, 8 and 10 of
# additional_context/test-plan_2026-12-04_donor-wls.md, on the unexported
# worker `.compute_log_fold_change()`, which takes matrices: the defects of
# the rule file as package code (P), the centring on a whole cohort (C), the
# whole rule against the rule file and against the generating truth (R), and
# the invariances (I). Each test carries its plan ID. The wiring into
# `eSVD()` and the object method are in
# test_log_fold_change_wiring_claude.R.
# Drafted by Claude before the function was written; not yet reviewed.

# ---- fixtures ---------------------------------------------------------------

.expect_same_pair <- function(res, reference, tolerance = 1e-8, label = ""){
  expect_equal(res$log2fc_vec, reference$log2fc_vec, tolerance = tolerance,
               info = paste0(label, " log2fc_vec"))
  expect_equal(res$log2fc_se_vec, reference$log2fc_se_vec,
               tolerance = tolerance, info = paste0(label, " log2fc_se_vec"))
}

# The rule file on a cohort, as a list shaped like the worker's.
.rule_run <- function(cohort, library_mat = .lfc_library_mat(cohort)){
  rule_env <- .lfc_rule_env()
  view <- .lfc_rule_view(cohort)
  view$library_mat <- library_mat
  res_df <- rule_env$report_lfc_se(view)
  list(log2fc_se_vec = stats::setNames(res_df$se, res_df$gene),
       log2fc_vec = stats::setNames(res_df$log2fc, res_df$gene))
}

# The grid of R2 on the direct generator: with and without a donor
# covariate, with and without a cell-level covariate, balanced and
# unbalanced arms (a third of the donors are cases), 6 and 20 donors.
.lfc_grid <- function(){
  grid <- expand.grid(bool_age = c(TRUE, FALSE),
                      bool_cell_covariate = c(TRUE, FALSE),
                      bool_balanced = c(TRUE, FALSE),
                      num_donors = c(6, 20))
  grid$label <- paste0("age ", grid$bool_age, ", cell covariate ",
                       grid$bool_cell_covariate, ", balanced ",
                       grid$bool_balanced, ", ", grid$num_donors, " donors")
  grid
}

.lfc_grid_cohort <- function(grid, i){
  num_donors <- grid$num_donors[i]
  .lfc_cohort(num_donors = num_donors,
              num_cells = 20,
              num_genes = 60,
              bool_age = grid$bool_age[i],
              bool_cell_covariate = grid$bool_cell_covariate[i],
              effect = 0.7,
              num_case = if(grid$bool_balanced[i]) NULL else num_donors %/% 3,
              seed_number = 100 + i)
}

# ---- section 0: the defects of the rule file as package code ----------------

## Defects P1 and P2 (decisions P1, P2, C4, Q4). A gene with no count among
## the tested donors got a finite fold change and the SMALLEST standard
## error of the cohort (every donor's log mean is log(0.5 / L)), and moved
## every other gene's answer by up to 13% through the pooled variance model
## and the centring. It is `NA` in both vectors, and the other genes' output
## must not depend on its presence, at any column position: the oracle is
## the cohort with that column removed.
test_that("P1, P2: an all-zero gene is NA and does not move any other gene", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 200)
  reference <- .lfc_run(cohort)
  expect_false(anyNA(reference$log2fc_vec))

  for(position in c(1, 3, 201)){
    label <- paste0("zero gene at column ", position)
    before_idx <- seq_len(position - 1)
    after_idx <- setdiff(seq_len(200), before_idx)
    with_zero <- cohort
    with_zero$dat <- cbind(cohort$dat[, before_idx, drop = FALSE], g_zero = 0,
                           cohort$dat[, after_idx, drop = FALSE])
    with_zero$z_mat <- rbind(cohort$z_mat[before_idx, , drop = FALSE],
                             g_zero = cohort$z_mat[3, ],
                             cohort$z_mat[after_idx, , drop = FALSE])
    res <- .lfc_run(with_zero)

    expect_identical(names(res$log2fc_vec), colnames(with_zero$dat),
                     info = label)
    expect_identical(unname(res$log2fc_vec["g_zero"]), NA_real_, info = label)
    expect_identical(unname(res$log2fc_se_vec["g_zero"]), NA_real_,
                     info = label)
    expect_equal(res$log2fc_vec[colnames(cohort$dat)], reference$log2fc_vec,
                 tolerance = 1e-10, info = label)
    expect_equal(res$log2fc_se_vec[colnames(cohort$dat)],
                 reference$log2fc_se_vec, tolerance = 1e-10, info = label)
    expect_equal(res$shift, reference$shift, tolerance = 1e-10, info = label)
    expect_equal(res$offset_vec, reference$offset_vec, tolerance = 1e-10,
                 info = label)
    expect_equal(res$variance_coef, reference$variance_coef,
                 tolerance = 1e-10, info = label)
  }
})

## P1, the reading of "no count": over the TESTED donors. A gene whose only
## counts are in cells of a donor outside both arm vectors is `NA` too.
test_that("P1: a gene with counts only in untested donors is NA", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 200)
  cohort$case_individuals <- setdiff(cohort$case_individuals, "d2")
  cohort$dat[cohort$individual_vec != "d2", 5] <- 0
  expect_true(sum(cohort$dat[, 5]) > 0)

  res <- .lfc_run(cohort)
  expect_identical(which(is.na(res$log2fc_vec)), c(g5 = 5L))
  expect_identical(which(is.na(res$log2fc_se_vec)), c(g5 = 5L))
})

## Defect P3 at the level of the pair. Rounding noise of 1e-12 in a donor
## covariate dropped it from the rule file's design (an exact comparison of
## doubles) and moved the fold change by up to 0.096.
test_that("P3: a covariate constant within donors up to rounding stays in the design", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 200)
  reference <- .lfc_run(cohort)
  set.seed(10)
  noisy <- cohort
  noisy$covariates[, "Age"] <- cohort$covariates[, "Age"] +
    1e-12 * stats::rnorm(nrow(cohort$dat))
  res <- .lfc_run(noisy)

  expect_identical(res$design_kept, "Age")
  # Finding F1: 1e-8 upstream of the variance trend, 1e-4 downstream.
  .expect_same_lfc_result(res, reference)
})

## Defect P5 at the level of the pair: sparse counts were refused with
## "'x' must be numeric".
test_that("P5: sparse and dense counts give the same pair", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 200)
  reference <- .lfc_run(cohort)
  cohort$dat <- methods::as(methods::as(cohort$dat * 1.0, "dMatrix"),
                            "CsparseMatrix")

  .expect_same_pair(.lfc_run(cohort), reference, tolerance = 1e-12)
})

## Defect P6 (decisions P6, Q3). Fewer than four genes with distinct levels
## stopped inside `smooth.spline()`. The function stops under 10 ANALYSED
## genes with a message that gives the count: 10 run, 9 stop, and 12
## columns of which 3 are all-zero stop.
test_that("P6: fewer than 10 analysed genes is an error naming the count", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 12)
  subset_genes <- function(idx){
    out <- cohort
    out$dat <- cohort$dat[, idx, drop = FALSE]
    out$z_mat <- cohort$z_mat[idx, , drop = FALSE]
    out
  }

  res <- .lfc_run(subset_genes(1:10))
  expect_true(all(is.finite(res$log2fc_vec)))
  expect_true(all(is.finite(res$log2fc_se_vec) & res$log2fc_se_vec > 0))

  expect_error(.lfc_run(subset_genes(1:9)), regexp = "\\b10\\b")
  expect_error(.lfc_run(subset_genes(1:9)), regexp = "\\b9\\b")

  three_zero <- cohort
  three_zero$dat[, c(2, 6, 11)] <- 0
  expect_error(.lfc_run(three_zero), regexp = "\\b9\\b")
})

## Defect P7 (decision P7), and X12c: as many design columns as donors
## stopped inside the spline with "'tol' must be strictly positive". The
## worker stops before any fitting and gives both numbers. The count is of
## columns KEPT (decision G4): with `Sex` a copy of the arm it is dropped
## and the same four donors run on one degree of freedom.
test_that("P7, X12c: no residual degrees of freedom is an error naming both numbers", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 4, num_cells = 30, num_genes = 30)
  sex_by_donor <- c(d1 = 1, d2 = 0, d3 = 0, d4 = 1)
  with_sex <- cohort
  with_sex$covariates <- cbind(
    cohort$covariates,
    Sex = sex_by_donor[as.character(cohort$individual_vec)]
  )
  with_sex$z_mat <- cbind(cohort$z_mat, Sex = 0)

  expect_error(.lfc_run(with_sex), regexp = "degrees of freedom")
  expect_error(.lfc_run(with_sex), regexp = "4 .*4")

  one_df <- .lfc_run(cohort)
  expect_equal(one_df$residual_df, 1)
  expect_true(all(is.finite(one_df$log2fc_se_vec)))

  arm_copy <- with_sex
  arm_copy$covariates[, "Sex"] <- cohort$case_control_vec
  expect_warning(res <- .lfc_run(arm_copy), regexp = "Sex")
  expect_equal(res$residual_df, 1)
  .expect_same_pair(res, one_df, tolerance = 1e-8)
})

## Defect P8 (decisions P8, A8). One donor in an arm returned 200 finite
## rows where `.check_cohort_is_testable()` stops the test statistic. The
## cohort that is refused a p-value is refused a fold change, by the same
## check, and `min_cells_per_individual = 0` stays the way through for a
## donor with few cells (a new guard must not close an existing escape
## hatch).
test_that("P8: the cohort check of the test statistic guards the fold change", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 8, num_cells = 20, num_genes = 60)

  one_case <- cohort
  one_case$case_individuals <- cohort$case_individuals[1]
  expect_error(.lfc_run(one_case), regexp = "at least 2 individuals")

  keep_idx <- c(1, 2, 21:nrow(cohort$dat))
  few_cells <- cohort
  few_cells$dat <- cohort$dat[keep_idx, ]
  few_cells$covariates <- cohort$covariates[keep_idx, ]
  few_cells$individual_vec <- cohort$individual_vec[keep_idx]
  expect_error(.lfc_run(few_cells), regexp = "d1 \\(2 cells\\)")
  expect_error(.lfc_run(few_cells, min_cells_per_individual = 3),
               regexp = "fewer than 3")

  res <- .lfc_run(few_cells, min_cells_per_individual = 0)
  expect_true(all(is.finite(res$log2fc_vec)))
})

## Decision Q10 at the worker: a donor named in both arm vectors has no arm.
test_that("G6c: a donor in both arm vectors is an error naming the donor", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 8, num_cells = 20, num_genes = 60)
  cohort$control_individuals <- c(cohort$control_individuals, "d2")

  expect_error(.lfc_run(cohort), regexp = "d2")
})

# ---- section 7: centring, on a whole cohort ---------------------------------

## C2 (decisions A5, Q2). The worker returns the shift, in log2 units, so
## the centring can be undone: the reported fold change plus the shift is
## the arm coefficient over log(2).
test_that("C2: the reported fold change plus the shift is the uncentred one", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 200,
                        case_depth_shift = 0.4)
  res <- .lfc_run(cohort)

  expect_true(abs(res$shift) > 0.1)
  expect_true(res$null_method %in% c("locfdr", "truncated_mle", "simple"))
  expect_equal(res$log2fc_vec + res$shift, res$log2fc_uncentered_vec,
               tolerance = 1e-12)

  # The uncentred value is the weighted arm coefficient over log(2).
  stage_list <- .lfc_stages(cohort)
  wls_res <- .donor_wls(log_mat = stage_list$log_mat,
                        library_sum = stage_list$library_sum,
                        design_mat = stage_list$design_mat)
  expect_equal(res$log2fc_uncentered_vec, wls_res$arm_coef_vec / log(2),
               tolerance = 1e-10)
})

## C3a, C3c (decisions C3, Q3). The count that decides the centring is of
## ANALYSED genes: 55 columns of which 10 are all-zero are not centred. The
## warning gives the count; the pair is the uncentred one.
test_that("C3a, C3c: under 50 analysed genes the cohort is reported uncentred, with a warning", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 55,
                        case_depth_shift = 0.4)
  centred <- .lfc_run(cohort)
  expect_true(centred$shift != 0)

  cohort$dat[, 46:55] <- 0
  expect_warning(res <- do.call(.compute_log_fold_change, .lfc_args(cohort)),
                 regexp = "45.*50")
  expect_identical(res$shift, 0)
  expect_identical(res$null_method, "none")
  expect_equal(sum(is.finite(res$log2fc_vec)), 45)
  expect_identical(res$log2fc_vec, res$log2fc_uncentered_vec)
})

## C5. A depth error between the arms (every case donor sequenced exp(c)
## deeper than its library says) is a shift common to all genes and not a
## fold change. Uncentred, every gene carries it; centred, the median is
## within half a typical SE of zero. Five seeds, all must pass.
test_that("C5: a depth difference between the arms is removed by the centring", {
  .skip_without_port()
  shift_nats <- 0.5
  for(seed_number in c(11, 12, 13, 14, 15)){
    label <- paste0("seed ", seed_number)
    cohort <- .lfc_cohort(num_donors = 20, num_cells = 30, num_genes = 300,
                          case_depth_shift = shift_nats,
                          seed_number = seed_number)
    res <- .lfc_run(cohort)
    median_se <- stats::median(res$log2fc_se_vec)

    expect_true(abs(stats::median(res$log2fc_uncentered_vec) -
                      shift_nats / log(2)) < 0.15, info = label)
    expect_true(abs(stats::median(res$log2fc_vec)) < 0.5 * median_se,
                info = label)
  }
})

## C6. The centring must not remove a real effect carried by a minority of
## the genes: with 1 nat planted on 10% of them, the mean reported fold
## change of the planted genes is within 3 standard errors of the truth, on
## the scale the rule estimates (decision R4). Teeth: centring by the MEAN
## of all z, in place of the empirical null's mean, misses by more than
## that, and the test asserts it does.
test_that("C6: the centring keeps an effect planted on a tenth of the genes", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 20, num_cells = 30, num_genes = 500,
                        effect = 1, num_effect = 50, seed_number = 5)
  res <- .lfc_run(cohort)
  planted_idx <- which(cohort$truth_vec != 0)
  truth <- 1 / log(2)
  tolerance <- 3 * sqrt(mean(res$log2fc_se_vec[planted_idx]^2) /
                          length(planted_idx))

  expect_true(abs(mean(res$log2fc_vec[planted_idx]) - truth) < tolerance)
  expect_true(abs(mean(res$log2fc_vec[-planted_idx])) < tolerance)

  z_vec <- res$log2fc_uncentered_vec / res$log2fc_se_vec
  mean_centred_vec <- res$log2fc_uncentered_vec -
    mean(z_vec) * stats::median(res$log2fc_se_vec)
  expect_true(abs(mean(mean_centred_vec[planted_idx]) - truth) > tolerance)
})

# ---- section 8: the whole rule ----------------------------------------------

## R1 (rule file; skipped under R CMD check, decision Q9). On a fitted
## `eSVD` object the worker is the rule the studies scored: the rule file,
## sourced unedited, is called on a view of the same object carrying the
## unfloored library, and the two pairs agree gene by gene. This shows the
## port is the rule that was studied; it is not evidence that either is
## correct, which rests on the oracles that do not read the rule file.
## Finding F1: the rule file returns only the centred fold change and the
## SE, both downstream of the variance trend, so the two are compared at
## 1e-4 relative. The regression stage is compared with the rule file at a
## tight tolerance by W1.
test_that("R1: on a fitted object the worker equals the rule file", {
  .skip_without_port()
  .lfc_rule_env()
  cohort <- .lfc_cohort_from_obj(.wide_esvd_obj(bool_diet = FALSE))
  res <- .lfc_run(cohort)
  rule_res <- .rule_run(cohort)

  expect_true(res$shift != 0)
  expect_identical(res$design_kept, c("Age", "Sex_M"))
  .expect_same_pair(res, rule_res, tolerance = 1e-4)
})

## R2. R1 over a grid and not at one setting: with and without a donor
## covariate, with a cell-level covariate, balanced and unbalanced arms, 6
## and 20 donors, on the direct generator; then a fit at rank 5, and a fit
## whose library leaves the intercept out (decision L1(b)), where the rule
## file is handed the port's own library. Compared at 1e-4 relative, as R1
## (finding F1).
test_that("R2: the worker equals the rule file over a grid of cohorts", {
  .skip_without_port()
  .lfc_rule_env()
  grid <- .lfc_grid()
  for(i in seq_len(nrow(grid))){
    cohort <- .lfc_grid_cohort(grid, i)
    .expect_same_pair(.lfc_run(cohort), .rule_run(cohort), tolerance = 1e-4,
                      label = grid$label[i])
  }

  cohort <- .lfc_cohort_from_obj(.wide_esvd_obj(bool_diet = FALSE, k = 5))
  .expect_same_pair(.lfc_run(cohort), .rule_run(cohort), tolerance = 1e-4,
                    label = "k = 5")

  esvd_obj <- .wide_esvd_obj(bool_diet = FALSE,
                             bool_library_includes_interept = FALSE)
  cohort <- .lfc_cohort_from_obj(esvd_obj)
  name_vec <- setdiff(colnames(cohort$covariates), c("Intercept", "CC_1"))
  library_mat <- exp(tcrossprod(cohort$covariates[, name_vec],
                                cohort$z_mat[, name_vec]))
  dimnames(library_mat) <- dimnames(cohort$dat)
  res <- .lfc_run(cohort, bool_library_includes_interept = FALSE)
  .expect_same_pair(res, .rule_run(cohort, library_mat = library_mat),
                    tolerance = 1e-4, label = "library without intercept")
  # Teeth: the setting is read, so the library differs from the default's.
  default_res <- .lfc_run(cohort)
  expect_true(max(abs(default_res$log2fc_se_vec / res$log2fc_se_vec - 1)) >
                1e-4)
})

## R3. Null calibration against the generating model: on five simulated
## null cohorts (20 donors, 300 genes, donor-level log-normal variation) the
## SD over genes of log2fc / se lies in [0.85, 1.15]. The interval is the
## estimator's own spread, not a tight tolerance; the seeds are fixed and
## all five must pass.
test_that("R3: on null cohorts log2fc / se has standard deviation near 1", {
  .skip_without_port()
  for(seed_number in c(21, 22, 23, 24, 25)){
    cohort <- .lfc_cohort(num_donors = 20, num_cells = 30, num_genes = 300,
                          seed_number = seed_number)
    res <- .lfc_run(cohort)
    z_sd <- stats::sd(res$log2fc_vec / res$log2fc_se_vec)

    expect_true(z_sd > 0.85 && z_sd < 1.15,
                info = paste0("seed ", seed_number, ", sd = ",
                              round(z_sd, 3)))
  }
})

## R5 (decision R4). The estimand is the difference between arms of the
## MEAN LOG donor expression, not the log ratio of the arms' mean
## expression. With a donor SD of 0.7 nats among cases and 0.2 among
## controls on the planted genes the two differ by (0.7^2 - 0.2^2) / 2 =
## 0.225 nats, and the port must recover the first and not the second.
## Counts are large so that the half count and Poisson noise are
## negligible beside the gap.
test_that("R5: the fold change is the difference of mean log donor expression", {
  .skip_without_port()
  set.seed(10)
  cohort <- .lfc_cohort(num_donors = 60, num_cells = 20, num_genes = 400,
                        base_range = c(2, 4), effect = 1, num_effect = 40,
                        seed_number = 7)
  # Redraw the planted genes' counts with unequal donor variance by arm.
  planted_idx <- which(cohort$truth_vec != 0)
  donor_vec <- levels(cohort$individual_vec)
  arm_by_donor <- as.numeric(donor_vec %in% cohort$case_individuals)
  sd_by_donor <- ifelse(arm_by_donor == 1, 0.7, 0.2)
  set.seed(11)
  log_expression_mat <- rep(1, 60) %o% cohort$z_mat[planted_idx, "Intercept"] +
    cohort$covariates[match(donor_vec, cohort$individual_vec), "Age"] %o%
    cohort$z_mat[planted_idx, "Age"] +
    arm_by_donor %o% rep(1, 40) +
    matrix(stats::rnorm(60 * 40), nrow = 60) * sd_by_donor
  donor_idx <- as.integer(cohort$individual_vec)
  eta_mat <- log_expression_mat[donor_idx, ] + cohort$covariates[, "Log_UMI"]
  cohort$dat[, planted_idx] <- stats::rpois(length(eta_mat),
                                            lambda = as.numeric(exp(eta_mat)))

  res <- .lfc_run(cohort)
  mean_log_truth <- 1 / log(2)
  log_mean_truth <- (1 + (0.7^2 - 0.2^2) / 2) / log(2)
  estimate <- mean(res$log2fc_vec[planted_idx])

  expect_true(abs(estimate - mean_log_truth) < 0.1)
  expect_true(abs(estimate - log_mean_truth) > 0.2)
})

## R6. The unit is the donor: with four times the cells per donor and the
## same donors, the median SE falls by less than a factor of 1.3, where a
## cell-level SE would halve. Replaces the intent of the deleted T-LFC-07.
test_that("R6: more cells per donor do not shrink the SE at the cell rate", {
  .skip_without_port()
  few <- .lfc_cohort(num_donors = 16, num_cells = 25, num_genes = 200,
                     base_range = c(0, 3), donor_sd = 0.3)
  many <- .lfc_cohort(num_donors = 16, num_cells = 100, num_genes = 200,
                      base_range = c(0, 3), donor_sd = 0.3)
  expect_equal(few$log_expression_mat, many$log_expression_mat)

  ratio <- stats::median(.lfc_run(few)$log2fc_se_vec) /
    stats::median(.lfc_run(many)$log2fc_se_vec)
  expect_true(ratio < 1.3)
  expect_true(ratio > 0.9)
})

## R7. Nothing is drawn: the random-number stream is where it was after a
## call (`multtest()` and `locfdr` included), and two calls are identical.
## This is why the function has no `seed_number`.
test_that("R7: the function draws no random numbers", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 200)
  set.seed(99)
  seed_before <- .Random.seed
  res <- .lfc_run(cohort)
  expect_identical(.Random.seed, seed_before)

  set.seed(100)
  expect_identical(.lfc_run(cohort), res)
})

## R8. The output never holds `NaN` or `Inf`: over the grid of R2 and over
## the degenerate inputs of section 0 that are not errors, every entry is
## finite or `NA_real_`, the two vectors are `NA` for the same genes, the
## SEs are positive, and the return is two named numeric vectors whatever
## the input.
test_that("R8: every entry is finite or NA, and the two vectors are NA together", {
  .skip_without_port()
  grid <- .lfc_grid()
  cohort_list <- lapply(seq_len(nrow(grid)), function(i){
    .lfc_grid_cohort(grid, i)
  })
  names(cohort_list) <- grid$label

  zero_gene <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 60)
  zero_gene$dat[, c(1, 30, 60)] <- 0
  one_count <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 60)
  one_count$dat[, 4] <- 0
  one_count$dat[7, 4] <- 1
  cohort_list <- c(cohort_list, list(
    `three all-zero genes` = zero_gene,
    `a gene with one count` = one_count,
    `10 genes` = .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 10),
    `one residual df` = .lfc_cohort(num_donors = 4, num_cells = 30,
                                    num_genes = 60),
    `sparse genes` = .lfc_cohort(num_donors = 12, num_cells = 10,
                                 num_genes = 60, base_range = c(-6, -3))
  ))

  for(label in names(cohort_list)){
    cohort <- cohort_list[[label]]
    res <- .lfc_run(cohort)
    for(element_name in c("log2fc_vec", "log2fc_se_vec")){
      vec <- res[[element_name]]
      expect_true(is.numeric(vec) && is.null(dim(vec)),
                  info = paste0(label, ", ", element_name))
      expect_identical(names(vec), colnames(cohort$dat),
                       info = paste0(label, ", ", element_name))
      expect_false(any(is.nan(vec) | is.infinite(vec)),
                   info = paste0(label, ", ", element_name))
    }
    expect_identical(is.na(res$log2fc_vec), is.na(res$log2fc_se_vec),
                     info = label)
    expect_true(all(res$log2fc_se_vec > 0, na.rm = TRUE), info = label)
    expect_identical(unname(which(is.na(res$log2fc_vec))),
                     unname(which(colSums(cohort$dat) == 0)), info = label)
  }
})

## R9. Both vectors carry the gene names in the order of `colnames(dat)`,
## and the result on gene-permuted input, permuted back, is the same. The
## pooled steps are invariant to gene order only up to floating point, so
## the uncentred fold change is compared at 1e-8 and not by identity, and
## what is downstream of the variance trend at 1e-4 (finding F1).
test_that("R9: the vectors follow the genes' names and order", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 200,
                        effect = 0.7)
  reference <- .lfc_run(cohort)
  expect_identical(names(reference$log2fc_vec), colnames(cohort$dat))
  expect_identical(names(reference$log2fc_se_vec), colnames(cohort$dat))

  set.seed(10)
  permute_idx <- sample(ncol(cohort$dat))
  permuted <- cohort
  permuted$dat <- cohort$dat[, permute_idx]
  permuted$z_mat <- cohort$z_mat[permute_idx, ]
  res <- .lfc_run(permuted)

  expect_identical(names(res$log2fc_vec), colnames(permuted$dat))
  expect_equal(res$log2fc_uncentered_vec[colnames(cohort$dat)],
               reference$log2fc_uncentered_vec, tolerance = 1e-8)
  expect_equal(res$log2fc_vec[colnames(cohort$dat)], reference$log2fc_vec,
               tolerance = 1e-4)
  expect_equal(res$log2fc_se_vec[colnames(cohort$dat)],
               reference$log2fc_se_vec, tolerance = 1e-4)
  expect_equal(res$shift, reference$shift, tolerance = 1e-4)

  # A mismatch between the genes of `dat` and of `z_mat` is not matched by
  # position.
  mismatched <- cohort
  mismatched$z_mat <- cohort$z_mat[permute_idx, ]
  expect_error(.lfc_run(mismatched), regexp = "z_mat")
})

## R10 (added when the red set was closed). The worker assembles the pair
## from its helpers: the SE is sqrt(arm variance factor x moderated
## variance) / log(2), the uncentred fold change the arm coefficient /
## log(2), with the gene level handed to the moderation being the mean over
## donors of the fitted log donor mean. Both sides run the same code on the
## same numbers, so the tolerance is 1e-10. Without this test only the rule
## file (R1, R2, skipped under R CMD check) saw the assembly: an SE
## multiplied by 1.001 there passed every other test.
test_that("R10: the worker's pair is assembled from its helpers", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 200,
                        effect = 0.7)
  res <- .lfc_run(cohort)
  expect_false(anyNA(res$log2fc_se_vec))

  stage_list <- .lfc_stages(cohort)
  wls_list <- .donor_wls(log_mat = stage_list$log_mat,
                         library_sum = stage_list$library_sum,
                         design_mat = stage_list$design_mat)
  moderate_list <- .moderate_variance(
    var_vec = wls_list$residual_var_vec,
    df = wls_list$residual_df,
    covariate_vec = colMeans(wls_list$fit_mat)
  )

  expect_equal(res$log2fc_se_vec,
               sqrt(wls_list$arm_var_vec * moderate_list$var_vec) / log(2),
               tolerance = 1e-10)
  expect_equal(res$log2fc_uncentered_vec, wls_list$arm_coef_vec / log(2),
               tolerance = 1e-10)
  expect_equal(res$prior_df, moderate_list$prior_df, tolerance = 1e-10)
  # Teeth: the moderation is not the identity on this cohort.
  expect_true(max(abs(moderate_list$var_vec / wls_list$residual_var_vec -
                        1)) > 0.05)
})

# ---- section 10: invariances ------------------------------------------------

## I1. Permuting the cells changes nothing (the stock fixture is sorted by
## donor, which hides any reliance on contiguous cells). Finding F1: 1e-8
## upstream of the variance trend, 1e-4 downstream.
test_that("I1: permuting the cells leaves the pair unchanged", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 200,
                        effect = 0.7)
  reference <- .lfc_run(cohort)
  set.seed(10)
  permute_idx <- sample(nrow(cohort$dat))
  permuted <- cohort
  permuted$dat <- cohort$dat[permute_idx, ]
  permuted$covariates <- cohort$covariates[permute_idx, ]
  permuted$individual_vec <- cohort$individual_vec[permute_idx]

  .expect_same_lfc_result(.lfc_run(permuted), reference)
})

## I2. Renaming the donors so that their sort order reverses (d1..d12 to
## z12..z01) changes nothing: no step may depend on the order `rowsum()` or
## `table()` gives the donors. Finding F1: 1e-8 upstream of the variance
## trend, 1e-4 downstream.
test_that("I2: renaming the donors leaves the pair unchanged", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 200,
                        effect = 0.7)
  reference <- .lfc_run(cohort)
  new_name_vec <- stats::setNames(sprintf("z%02d", 12:1), paste0("d", 1:12))
  renamed <- cohort
  renamed$individual_vec <- factor(
    new_name_vec[as.character(cohort$individual_vec)]
  )
  renamed$case_individuals <- unname(new_name_vec[cohort$case_individuals])
  renamed$control_individuals <- unname(
    new_name_vec[cohort$control_individuals]
  )

  .expect_same_lfc_result(.lfc_run(renamed), reference)
})

## I3. The donors as a factor, as character, as integers, and as a factor
## with an unused level and reversed levels; the arm vectors as character
## or as a factor.
test_that("I3: the type of the individuals does not matter", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 200,
                        effect = 0.7)
  reference <- .lfc_run(cohort)
  individual_chr <- as.character(cohort$individual_vec)
  id_vec <- stats::setNames(100 + seq_len(12), paste0("d", 1:12))
  variant_list <- list(
    character = list(individual_vec = individual_chr),
    unused_level = list(
      individual_vec = factor(individual_chr,
                              levels = c("zz_unused",
                                         rev(unique(individual_chr))))
    ),
    factor_arms = list(
      case_individuals = factor(cohort$case_individuals,
                                levels = rev(unique(individual_chr))),
      control_individuals = factor(cohort$control_individuals,
                                   levels = rev(unique(individual_chr)))
    ),
    integer = list(
      individual_vec = unname(id_vec[individual_chr]),
      case_individuals = unname(id_vec[cohort$case_individuals]),
      control_individuals = unname(id_vec[cohort$control_individuals])
    )
  )

  for(variant in names(variant_list)){
    res <- do.call(.lfc_run, c(list(cohort), variant_list[[variant]]))
    .expect_same_pair(res, reference, tolerance = 1e-10, label = variant)
  }
})

## I4 (decision I4, finding F1). Swapping the arms negates the fold change,
## the centring included (the empirical null of -z has mean -d0), and leaves
## the SE unchanged. The uncentred fold change is negated to 1e-8. The SE,
## the shift and the centred fold change are downstream of the variance
## trend, whose spline is reproducible only to about 1e-5 relative between
## two runs whose variances differ in rounding (the swap reorders the
## donors), so they are compared at 1e-4. That asymmetry was traced to
## `stats::smooth.spline()` and not to `multtest()`, whose null mean of -z
## is minus that of z to 4e-16; an asymmetry above 1e-4 is a finding.
test_that("I4: swapping the arms negates the fold change and keeps the SE", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 200,
                        effect = 0.7, case_depth_shift = 0.3)
  reference <- .lfc_run(cohort)
  swapped <- .lfc_run(cohort,
                      case_individuals = cohort$control_individuals,
                      control_individuals = cohort$case_individuals)

  expect_true(abs(reference$shift) > 0.05)
  expect_equal(swapped$log2fc_uncentered_vec,
               -reference$log2fc_uncentered_vec, tolerance = 1e-8)
  expect_equal(swapped$log2fc_vec, -reference$log2fc_vec, tolerance = 1e-4)
  expect_equal(swapped$log2fc_se_vec, reference$log2fc_se_vec,
               tolerance = 1e-4)
  expect_equal(swapped$shift, -reference$shift, tolerance = 1e-4)
})

## I4, upstream of the variance trend. The arm coefficient, its variance
## factor and the residual variance do not pass through `smooth.spline()`
## or `multtest()`, so for them the symmetry is exact to rounding. This
## separates a sign or ordering error in the regression from numerical
## noise of the trend fit, which is all that I4 above can show beyond this.
test_that("I4: swapping the arms negates the arm coefficient exactly", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 200,
                        effect = 0.7, case_depth_shift = 0.3)
  swapped_cohort <- cohort
  swapped_cohort$case_individuals <- cohort$control_individuals
  swapped_cohort$control_individuals <- cohort$case_individuals
  stage_list <- .lfc_stages(cohort)
  swapped_list <- .lfc_stages(swapped_cohort)
  reference <- .donor_wls(log_mat = stage_list$log_mat,
                          library_sum = stage_list$library_sum,
                          design_mat = stage_list$design_mat)
  swapped <- .donor_wls(log_mat = swapped_list$log_mat,
                        library_sum = swapped_list$library_sum,
                        design_mat = swapped_list$design_mat)

  expect_true(stats::median(abs(reference$arm_coef_vec)) > 0.1)
  expect_equal(swapped$arm_coef_vec, -reference$arm_coef_vec,
               tolerance = 1e-10)
  expect_equal(swapped$arm_var_vec, reference$arm_var_vec, tolerance = 1e-10)
  expect_equal(swapped$residual_var_vec, reference$residual_var_vec,
               tolerance = 1e-10)
  expect_equal(colMeans(swapped$fit_mat), colMeans(reference$fit_mat),
               tolerance = 1e-10)
})

## I5. Multiplying the whole library by a constant (adding log(7) to every
## gene's intercept coefficient) is absorbed by the constant column of the
## design.
test_that("I5: rescaling the library leaves the pair unchanged", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 200,
                        effect = 0.7)
  reference <- .lfc_run(cohort)
  rescaled <- cohort
  rescaled$z_mat[, "Intercept"] <- cohort$z_mat[, "Intercept"] + log(7)

  .expect_same_pair(.lfc_run(rescaled), reference, tolerance = 1e-8)
})

## I6. Multiplying ONE gene's library by a constant leaves that gene's
## uncentred fold change unchanged. Its SE is NOT invariant, and is not
## asserted: the gene's level moves along the variance trend. (An
## invariance the model does not have must not be asserted.)
test_that("I6: rescaling one gene's library leaves that gene's fold change unchanged", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 200,
                        effect = 0.7)
  reference <- .lfc_run(cohort)
  rescaled <- cohort
  rescaled$z_mat["g8", "Intercept"] <- cohort$z_mat["g8", "Intercept"] +
    log(50)
  res <- .lfc_run(rescaled)

  expect_equal(res$log2fc_uncentered_vec, reference$log2fc_uncentered_vec,
               tolerance = 1e-8)
  expect_true(abs(res$log2fc_se_vec["g8"] / reference$log2fc_se_vec["g8"] -
                    1) > 1e-6)
})

## I7. A constant c added to the log library of every CASE donor lowers
## every gene's uncentred arm coefficient by exactly c and changes neither
## the weights nor the residual variance (the fitted expected counts are
## unchanged: the fit and the library move in opposite directions). The
## centring then removes the common part, exactly here because every z
## moves and the null's mean moves with them up to the null fit; the
## tolerance is a quarter of a typical SE.
test_that("I7: a library shift on the case donors moves every uncentred coefficient by it", {
  .skip_without_port()
  stage_list <- .lfc_stages(.lfc_cohort(num_donors = 16, num_cells = 30,
                                        num_genes = 300))
  shift_nats <- 0.3
  bool_case <- stage_list$arm_vec == 1
  shifted_library <- stage_list$library_sum
  shifted_library[bool_case, ] <- shifted_library[bool_case, ] *
    exp(shift_nats)
  shifted_log <- stage_list$log_mat
  shifted_log[bool_case, ] <- shifted_log[bool_case, ] - shift_nats

  reference <- .donor_wls(log_mat = stage_list$log_mat,
                          library_sum = stage_list$library_sum,
                          design_mat = stage_list$design_mat)
  shifted <- .donor_wls(log_mat = shifted_log, library_sum = shifted_library,
                        design_mat = stage_list$design_mat)

  expect_equal(shifted$arm_coef_vec, reference$arm_coef_vec - shift_nats,
               tolerance = 1e-8)
  expect_equal(shifted$arm_var_vec, reference$arm_var_vec, tolerance = 1e-8)
  expect_equal(shifted$residual_var_vec, reference$residual_var_vec,
               tolerance = 1e-8)
  expect_equal(shifted$weight_mat, reference$weight_mat, tolerance = 1e-8)

  moderated_vec <- .moderate_variance(
    var_vec = reference$residual_var_vec, df = reference$residual_df,
    covariate_vec = colMeans(reference$fit_mat)
  )$var_vec
  se_vec <- sqrt(reference$arm_var_vec * moderated_vec) / log(2)
  centre_reference <- .muffle_lfc_null(
    .center_log_fold_change(lfc_vec = reference$arm_coef_vec / log(2),
                            se_vec = se_vec)
  )
  centre_shifted <- .muffle_lfc_null(
    .center_log_fold_change(lfc_vec = shifted$arm_coef_vec / log(2),
                            se_vec = se_vec)
  )
  expect_true(abs(centre_shifted$shift - centre_reference$shift +
                    shift_nats / log(2)) < 0.25 * stats::median(se_vec))
  expect_true(max(abs(centre_shifted$log2fc_vec -
                        centre_reference$log2fc_vec)) <
                0.25 * stats::median(se_vec))
})
