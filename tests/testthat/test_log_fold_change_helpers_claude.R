context("Test the helpers of compute_log_fold_change")

# Sections 2 to 7 of additional_context/test-plan_2026-12-04_donor-wls.md:
# the unfloored library (L), the donor summaries (S), the donor-level design
# (G), the variance model and the weighted regression (W), the moderation of
# the variance (M) and the centring (C). Each test carries its plan ID.
# Drafted by Claude before the function was written; not yet reviewed.

# ---- fixtures ---------------------------------------------------------------

# Donor sums of a cells x genes matrix by an explicit loop, rows in the
# order of `donor_vec`: the oracle of S1.
.loop_donor_sum <- function(mat, individual_vec, donor_vec){
  out <- t(sapply(donor_vec, function(donor){
    Matrix::colSums(mat[which(as.character(individual_vec) == donor), ,
                        drop = FALSE])
  }))
  dimnames(out) <- list(donor_vec, colnames(mat))
  out
}

.library_sum <- function(cohort, ...){
  donor_list <- .lfc_donors(cohort)
  arg_list <- utils::modifyList(
    list(covariates = cohort$covariates,
         z_mat = cohort$z_mat,
         individual_vec = cohort$individual_vec,
         donor_vec = donor_list$donor_vec,
         case_control_variable = cohort$case_control_variable),
    list(...)
  )
  do.call(.compute_unfloored_library, arg_list)
}

# A donors x genes input for `.donor_wls()` in which the residual variance
# RISES with the expected count, so that the fitted slope of the squared
# residuals on 1 / mu is negative and `phi` is clamped at zero. Two arms, no
# covariate. Used by W3, W5 and W7.
.clamped_wls_input <- function(num_donors = 16, num_genes = 60,
                               seed_number = 1){
  set.seed(seed_number)
  arm_vec <- rep(c(1, 0), each = num_donors / 2)
  level_vec <- seq(-1, 3, length.out = num_genes)
  sd_vec <- seq(0.05, 0.6, length.out = num_genes)
  log_mat <- rep(1, num_donors) %o% level_vec +
    arm_vec %o% stats::rnorm(num_genes, sd = 0.3) +
    matrix(stats::rnorm(num_donors * num_genes), nrow = num_donors) *
    rep(sd_vec, each = num_donors)
  dimnames(log_mat) <- list(paste0("d", seq_len(num_donors)),
                            paste0("g", seq_len(num_genes)))
  design_mat <- cbind(Intercept = 1, CC_1 = arm_vec)
  rownames(design_mat) <- rownames(log_mat)
  library_sum <- matrix(1, nrow = num_donors, ncol = num_genes,
                        dimnames = dimnames(log_mat))
  list(arm_vec = arm_vec, design_mat = design_mat, library_sum = library_sum,
       log_mat = log_mat)
}

# ---- section 2: the unfloored library ---------------------------------------

## L2. The port's library is the posterior's, before the posterior's floor,
## at every combination of the two library booleans (decision L1(b)), not
## only at the default. The oracle is the posterior's own denominator
## (library + rate) with the rate subtracted; the rate is left untouched by
## switching off its floor and its recentring.
test_that("L2: the library is the posterior's before its floor, at every setting", {
  .skip_without_port()
  esvd_obj <- .small_esvd_obj()
  fit <- esvd_obj[[esvd_obj$latest_Fit]]
  donor_vec <- levels(esvd_obj$individual)
  grid <- expand.grid(cov_lib = c(TRUE, FALSE), incl_int = c(TRUE, FALSE))

  for(i in seq_len(nrow(grid))){
    label <- paste0("cov_lib = ", grid$cov_lib[i], ", incl_int = ",
                    grid$incl_int[i])
    posterior_res <- compute_posterior(
      input_obj = as.matrix(esvd_obj$dat),
      case_control_variable = "CC_1",
      covariates = esvd_obj$covariates,
      esvd_res = fit,
      library_size_variable = "Log_UMI",
      nuisance_vec = fit$nuisance_vec,
      alpha_max = NULL,
      bool_covariates_as_library = grid$cov_lib[i],
      bool_library_includes_interept = grid$incl_int[i],
      bool_return_components = TRUE,
      bool_stabilize_underdispersion = FALSE,
      library_min = NULL,
      nuisance_lower_quantile = NULL
    )
    library_mat <- sweep(posterior_res$denominator_mat, MARGIN = 2,
                         STATS = fit$nuisance_vec, FUN = "-")
    oracle_mat <- .loop_donor_sum(library_mat, esvd_obj$individual, donor_vec)

    res <- .compute_unfloored_library(
      covariates = esvd_obj$covariates,
      z_mat = fit$z_mat,
      individual_vec = esvd_obj$individual,
      donor_vec = donor_vec,
      case_control_variable = "CC_1",
      bool_covariates_as_library = grid$cov_lib[i],
      bool_library_includes_interept = grid$incl_int[i],
      library_size_variable = "Log_UMI"
    )
    expect_equal(unname(res), unname(oracle_mat), tolerance = 1e-8,
                 info = label)
    expect_identical(dimnames(res), list(donor_vec, colnames(esvd_obj$dat)),
                     info = label)
  }
})

## L3. The library is summed donor by donor in blocks of cells and never
## held as a cells x genes matrix (decision P5). A block size of 1 and one
## that does not divide the number of cells are where an off-by-one in the
## block boundaries shows.
test_that("L3: the blocked donor sums equal the sums of the full matrix", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 6, num_cells = 11, num_genes = 15)
  donor_vec <- .lfc_donors(cohort)$donor_vec
  oracle_mat <- rowsum(.lfc_library_mat(cohort),
                       group = as.character(cohort$individual_vec))[donor_vec, ]

  for(block_size in c(1, 7, nrow(cohort$dat), 10 * nrow(cohort$dat))){
    res <- .library_sum(cohort, block_size = block_size)
    expect_equal(res, oracle_mat, tolerance = 1e-10,
                 info = paste0("block_size = ", block_size))
  }
})

## L4. The posterior floors the library at 0.1; the port does not. A fixture
## whose cells mostly sit below the floor, with the precondition asserted so
## the test cannot pass on a fixture that never reaches the floor.
test_that("L4: the library has no floor", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 6, num_cells = 12, num_genes = 15)
  cohort$z_mat[, "Intercept"] <- cohort$z_mat[, "Intercept"] - 4
  library_mat <- .lfc_library_mat(cohort)
  expect_true(mean(library_mat < 0.1) > 0.25)

  donor_vec <- .lfc_donors(cohort)$donor_vec
  group_vec <- as.character(cohort$individual_vec)
  unfloored_mat <- rowsum(library_mat, group = group_vec)[donor_vec, ]
  floored_mat <- rowsum(pmax(library_mat, 0.1), group = group_vec)[donor_vec, ]
  res <- .library_sum(cohort)

  expect_equal(res, unfloored_mat, tolerance = 1e-10)
  expect_true(all(res <= floored_mat * (1 + 1e-12)))
  expect_true(stats::median(res / floored_mat) < 0.9)
})

## L5. The case-control column is left out of the library by name. Moving it
## to the first or the last position of both matrices changes nothing; a
## selection by position would then drop another column.
test_that("L5: the case-control column is excluded by name, not position", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 6, num_cells = 12, num_genes = 15)
  cohort$z_mat[, "CC_1"] <- 3
  reference <- .library_sum(cohort)
  other_vec <- setdiff(colnames(cohort$covariates), "CC_1")

  for(order_vec in list(c("CC_1", other_vec), c(other_vec, "CC_1"))){
    moved <- cohort
    moved$covariates <- cohort$covariates[, order_vec]
    moved$z_mat <- cohort$z_mat[, order_vec]
    expect_equal(.library_sum(moved), reference, tolerance = 1e-12,
                 info = paste0("CC_1 at position ",
                               which(order_vec == "CC_1")))
  }
})

## L6. `covariates` and `z_mat` are matched by column name. A positional
## match would pair each covariate with another one's coefficient and return
## a finite, wrong library.
test_that("L6: covariates and z_mat are matched by column name", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 6, num_cells = 12, num_genes = 15)
  reference <- .library_sum(cohort)

  permuted <- cohort
  permuted$z_mat <- cohort$z_mat[, rev(colnames(cohort$z_mat))]
  expect_equal(.library_sum(permuted), reference, tolerance = 1e-12)

  extra_z <- cohort
  extra_z$z_mat <- cbind(cohort$z_mat, Batch_b = 0.1)
  expect_error(.library_sum(extra_z), regexp = "Batch_b")

  extra_covariate <- cohort
  extra_covariate$covariates <- cbind(cohort$covariates, Batch_b = 1)
  expect_error(.library_sum(extra_covariate), regexp = "Batch_b")
})

## L7. A case-control name that is a substring of another column's name
## (`CC` and `CC_batch`). A pattern match (`grep()`, `startsWith()`) would
## drop the batch column from the library too, silently. The two calls
## differ only in the batch column's NAME, so they must agree.
test_that("L7: a covariate whose name contains the case-control name stays in the library", {
  .skip_without_port()
  set.seed(10)
  n <- 40
  individual_vec <- factor(rep(paste0("d", 1:4), each = 10))
  covariates <- cbind(Intercept = 1,
                      CC = rep(c(1, 1, 0, 0), each = 10),
                      CC_batch = rep(c(1, 0, 1, 0), each = 10),
                      Log_UMI = stats::rnorm(n, sd = 0.3))
  z_mat <- cbind(Intercept = stats::rnorm(6), CC = 1, CC_batch = 0.7,
                 Log_UMI = 1)
  rownames(z_mat) <- paste0("g", 1:6)
  arg_list <- list(individual_vec = individual_vec,
                   donor_vec = paste0("d", 1:4),
                   case_control_variable = "CC")

  res <- do.call(.compute_unfloored_library,
                 c(list(covariates = covariates, z_mat = z_mat), arg_list))
  colnames(covariates)[3] <- "Batch"
  colnames(z_mat)[3] <- "Batch"
  res_renamed <- do.call(.compute_unfloored_library,
                         c(list(covariates = covariates, z_mat = z_mat),
                           arg_list))

  expect_equal(res, res_renamed, tolerance = 1e-12)
  # Teeth: the batch column does enter the library.
  oracle_mat <- rowsum(exp(tcrossprod(covariates[, -2], z_mat[, -2])),
                       group = as.character(individual_vec))
  expect_equal(unname(res), unname(oracle_mat), tolerance = 1e-12)
})

# ---- section 3: donor summaries ---------------------------------------------

## S1, S7. Donor sums of the counts and of the library against an explicit
## loop over donors, with one donor cut down to a single cell (S7: the rule
## weights by expected count, so a one-cell donor is summarized like any
## other).
test_that("S1, S7: the donor sums equal a loop over donors, a one-cell donor included", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 6, num_cells = 12, num_genes = 15)
  keep_idx <- c(1, 13:nrow(cohort$dat))
  cohort$dat <- cohort$dat[keep_idx, ]
  cohort$covariates <- cohort$covariates[keep_idx, ]
  cohort$individual_vec <- cohort$individual_vec[keep_idx]
  expect_equal(sum(cohort$individual_vec == "d1"), 1)

  res <- .lfc_stages(cohort)
  count_oracle <- .loop_donor_sum(cohort$dat, cohort$individual_vec,
                                  res$donor_vec)
  library_oracle <- .loop_donor_sum(.lfc_library_mat(cohort),
                                    cohort$individual_vec, res$donor_vec)

  expect_equal(res$count_sum, count_oracle, tolerance = 1e-12)
  expect_equal(res$library_sum, library_oracle, tolerance = 1e-10)
  expect_equal(res$log_mat, log((count_oracle + 0.5) / library_oracle),
               tolerance = 1e-10)
  expect_identical(rownames(res$log_mat), res$donor_vec)
  expect_identical(colnames(res$log_mat), colnames(cohort$dat))
})

## S2 (defect P5). An `eSVD` object stores its counts as a `dgCMatrix`, and
## the rule file's `rowsum()` refuses one. Dense and sparse counts must give
## the same summaries.
test_that("S2: dense and sparse counts give the same summaries", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 6, num_cells = 12, num_genes = 15)
  dense_res <- .lfc_stages(cohort)
  cohort$dat <- methods::as(methods::as(cohort$dat * 1.0, "dMatrix"),
                            "CsparseMatrix")
  sparse_res <- .lfc_stages(cohort)

  expect_true(is.matrix(sparse_res$count_sum))
  for(element_name in c("count_sum", "library_sum", "log_mat")){
    expect_equal(sparse_res[[element_name]], dense_res[[element_name]],
                 tolerance = 1e-12, info = element_name)
  }
})

## S3. The half count, in closed form on a hand-built input: two donors of
## two cells, two genes, a library of exactly exp(1) per cell.
test_that("S3: a donor with no count has log(0.5 / L), one with one count log(1.5 / L)", {
  .skip_without_port()
  dat <- matrix(c(0, 0, 1, 0,
                  3, 4, 0, 0), nrow = 4, ncol = 2,
                dimnames = list(paste0("c", 1:4), c("g1", "g2")))
  covariates <- cbind(Intercept = 1, CC_1 = c(1, 1, 0, 0), Log_UMI = 0)
  rownames(covariates) <- rownames(dat)
  z_mat <- cbind(Intercept = c(1, 1), CC_1 = c(5, 5), Log_UMI = c(1, 1))
  rownames(z_mat) <- colnames(dat)

  res <- .summarize_donors(dat = dat, covariates = covariates, z_mat = z_mat,
                           individual_vec = factor(c("a", "a", "b", "b")),
                           donor_vec = c("a", "b"),
                           case_control_variable = "CC_1")

  library_val <- 2 * exp(1)
  expect_equal(unname(res$count_sum), matrix(c(0, 1, 7, 0), nrow = 2))
  expect_equal(unname(res$library_sum), matrix(library_val, 2, 2),
               tolerance = 1e-12)
  expect_equal(res$log_mat["a", "g1"], log(0.5 / library_val),
               tolerance = 1e-12)
  expect_equal(res$log_mat["b", "g1"], log(1.5 / library_val),
               tolerance = 1e-12)
  expect_equal(res$log_mat["a", "g2"], log(7.5 / library_val),
               tolerance = 1e-12)
})

## S4. `individual_vec` as a factor, as character, as a factor whose levels
## are in reverse order, and as a factor with an unused level: the same
## rows, in the order of `donor_vec`, and no row for the unused level.
## Indexing a named vector by a factor uses the integer codes; this is the
## test that catches it.
test_that("S4: the type and the levels of individual_vec do not matter", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 6, num_cells = 12, num_genes = 15)
  reference <- .lfc_stages(cohort)
  individual_chr <- as.character(cohort$individual_vec)
  variant_list <- list(
    character = individual_chr,
    reversed = factor(individual_chr, levels = rev(unique(individual_chr))),
    unused = factor(individual_chr,
                    levels = c("zz_unused", rev(unique(individual_chr))))
  )

  for(variant in names(variant_list)){
    cohort$individual_vec <- variant_list[[variant]]
    res <- .lfc_stages(cohort)
    expect_identical(rownames(res$count_sum), reference$donor_vec,
                     info = variant)
    for(element_name in c("count_sum", "library_sum", "log_mat",
                          "design_mat")){
      expect_equal(res[[element_name]], reference[[element_name]],
                   tolerance = 1e-12, info = paste0(variant, ", ",
                                                    element_name))
    }
  }
})

## S5 (decision A8). Cells of a donor that is in neither arm vector are left
## out of the sums, so the result is that of the cohort subset to the tested
## donors. A silent intersection the other way (tested donors with no cell)
## is not allowed either.
test_that("S5: cells of an untested donor are left out", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 8, num_cells = 12, num_genes = 15)
  tested <- cohort
  tested$case_individuals <- setdiff(cohort$case_individuals, "d2")
  tested$control_individuals <- setdiff(cohort$control_individuals, "d5")
  res <- .lfc_stages(tested)

  keep_idx <- which(!cohort$individual_vec %in% c("d2", "d5"))
  subset_cohort <- tested
  subset_cohort$dat <- cohort$dat[keep_idx, ]
  subset_cohort$covariates <- cohort$covariates[keep_idx, ]
  subset_cohort$individual_vec <- droplevels(cohort$individual_vec[keep_idx])
  subset_res <- .lfc_stages(subset_cohort)

  expect_equal(nrow(res$count_sum), 6)
  expect_false(any(c("d2", "d5") %in% rownames(res$count_sum)))
  for(element_name in c("count_sum", "library_sum", "log_mat", "design_mat")){
    expect_equal(res[[element_name]], subset_res[[element_name]],
                 tolerance = 1e-12, info = element_name)
  }
})

## S6. `rowsum()` makes a group out of `NA`, and `%in%` hides it. A cell
## with no donor is an error, not a dropped cell.
test_that("S6: a missing individual is an error", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 6, num_cells = 12, num_genes = 15)
  cohort$individual_vec[5] <- NA

  expect_error(.lfc_stages(cohort), regexp = "individual")
})

## Defect P9. Counts without gene names stopped inside `data.frame()` with a
## message about differing numbers of rows.
test_that("P9: counts without gene names are refused by name", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 6, num_cells = 12, num_genes = 15)
  colnames(cohort$dat) <- NULL

  expect_error(.lfc_stages(cohort), regexp = "names")
})

## Defect P10. A summed library of zero (the linear predictor underflows) or
## of `Inf` (it overflows) stopped inside the spline with "'tol' must be
## strictly positive". The message names the gene and the donor; the gene
## here has counts, since the fault is the fit's and not the counts'.
test_that("P10: a zero or infinite summed library is refused, naming gene and donor", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 6, num_cells = 12, num_genes = 15)

  underflow <- cohort
  underflow$z_mat["g4", "Intercept"] <- -800
  expect_error(.lfc_stages(underflow), regexp = "g4")
  expect_error(.lfc_stages(underflow),
               regexp = .lfc_donors(cohort)$donor_vec[1])

  overflow <- cohort
  overflow$z_mat["g7", "Intercept"] <- 800
  expect_error(.lfc_stages(overflow), regexp = "g7")
})

# ---- section 4: the donor-level design --------------------------------------

## G1, G2 (defect P3). A covariate enters the donor-level design when it is
## constant within every tested donor up to a relative tolerance: exactly
## constant and constant up to 1e-12 enter, a cell-level covariate and one
## that varies by 1% within donors do not. The rule file compared doubles
## exactly, so rounding noise of 1e-12 dropped `Age` without a word. The
## NUMBER of kept columns is asserted, since `all()` over an empty set of
## columns is `TRUE`.
test_that("G1, G2: donor-level covariates enter the design, cell-level ones do not", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 6, num_cells = 12, num_genes = 15,
                        bool_cell_covariate = TRUE)
  set.seed(10)
  n <- nrow(cohort$dat)
  age_vec <- cohort$covariates[, "Age"]
  sex_by_donor <- c(d1 = 1, d2 = 0, d3 = 0, d4 = 1, d5 = 1, d6 = 0)
  cohort$covariates <- cbind(
    cohort$covariates,
    Sex = sex_by_donor[as.character(cohort$individual_vec)],
    Age_rounding = 2 * age_vec + 0.3 * sex_by_donor[
      as.character(cohort$individual_vec)
    ] + 1e-12 * stats::rnorm(n),
    Age_varying = age_vec * (1 + 0.01 * stats::rnorm(n))
  )
  cohort$covariates[, "Age_rounding"] <- cohort$covariates[, "Age_rounding"] +
    c(d1 = 0.5, d2 = -1, d3 = 0.2, d4 = 0, d5 = 1.3, d6 = -0.4)[
      as.character(cohort$individual_vec)
    ]
  cohort$z_mat <- cbind(cohort$z_mat, Sex = 0, Age_rounding = 0,
                        Age_varying = 0)
  res <- .lfc_stages(cohort)

  expect_identical(res$design_kept, c("Age", "Sex", "Age_rounding"))
  expect_identical(res$design_dropped, character(0))
  expect_equal(dim(res$design_mat), c(6, 5))
  expect_identical(rownames(res$design_mat), res$donor_vec)
  expect_equal(unname(res$design_mat[, 1]), rep(1, 6))
  expect_equal(unname(res$design_mat[, 2]), res$arm_vec)

  # Each kept column is the donor's value of that covariate up to an affine
  # map (the port may centre or rescale a column; the fit does not change).
  first_idx <- match(res$donor_vec, as.character(cohort$individual_vec))
  for(variable in res$design_kept){
    residual_vec <- stats::lm.fit(x = cbind(1, cohort$covariates[first_idx,
                                                                 variable]),
                                  y = res$design_mat[, variable])$residuals
    expect_true(max(abs(residual_vec)) < 1e-8, info = variable)
    expect_true(stats::sd(res$design_mat[, variable]) > 0, info = variable)
  }
})

## G3. The intercept and the arm are in the design once, whatever the
## position of those two columns in `covariates` and whether or not
## `covariates` has an intercept column at all (`bool_intercept = FALSE`
## fits exist). They are removed by name and without a warning.
test_that("G3: the intercept and the arm appear once, wherever they sit in covariates", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 6, num_cells = 12, num_genes = 15)
  name_vec <- colnames(cohort$covariates)
  variant_list <- list(
    as_built = name_vec,
    reversed = rev(name_vec),
    arm_last = c(setdiff(name_vec, "CC_1"), "CC_1"),
    no_intercept = setdiff(name_vec, "Intercept")
  )

  for(variant in names(variant_list)){
    moved <- cohort
    moved$covariates <- cohort$covariates[, variant_list[[variant]]]
    moved$z_mat <- cohort$z_mat[, variant_list[[variant]]]
    donor_list <- .lfc_donors(moved)
    expect_silent(
      res <- .donor_design(covariates = moved$covariates,
                           individual_vec = moved$individual_vec,
                           donor_vec = donor_list$donor_vec,
                           arm_vec = donor_list$arm_vec,
                           case_control_variable = "CC_1")
    )
    expect_equal(ncol(res$design_mat), 3, info = variant)
    expect_equal(qr(res$design_mat)$rank, 3, info = variant)
    expect_equal(unname(res$design_mat[, 1]), rep(1, 6), info = variant)
    expect_equal(unname(res$design_mat[, 2]), donor_list$arm_vec,
                 info = variant)
    expect_identical(res$design_kept, "Age", info = variant)
  }
})

## G4 (defect P13, decisions G4 and Q5). A donor covariate that the columns
## before it explain to more than 99.99% of its variance is dropped, named
## in one warning, and recorded. The rule file left this to `qr()`'s silent
## pivoting at 1e-7 of the UNCENTRED column, which kept a copy of the arm
## with noise of 1e-7 and multiplied every SE by 6.7 million.
test_that("G4a: a near copy of the arm is dropped, named, and the fit is the one without it", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 16, num_cells = 20, num_genes = 60)
  set.seed(10)
  noise_by_donor <- stats::setNames(stats::rnorm(16), paste0("d", 1:16))
  with_copy <- cohort
  with_copy$covariates <- cbind(
    cohort$covariates,
    Arm_copy = cohort$case_control_vec +
      1e-9 * noise_by_donor[as.character(cohort$individual_vec)]
  )
  with_copy$z_mat <- cbind(cohort$z_mat, Arm_copy = 0)

  expect_warning(res <- .lfc_run(with_copy), regexp = "Arm_copy")
  expect_warning(.lfc_run(with_copy), regexp = "not adjusted")
  reference <- .lfc_run(cohort)

  expect_identical(res$design_dropped, "Arm_copy")
  expect_identical(res$design_kept, "Age")
  # Finding F1: 1e-8 upstream of the variance trend, 1e-4 downstream.
  .expect_same_lfc_result(res, reference)
})

## G4, the tolerance itself (decision Q5): 1e-2 on the centred column, and
## not `qr()`'s 1e-7. A copy of the arm with noise of 1e-3 is kept by 1e-7
## (with every SE multiplied by several hundred) and dropped by 1e-2; one
## with noise of 0.1 is kept by both. The measure rho = sqrt(1 - R^2) of
## each column is computed here and asserted to sit on the intended side.
test_that("G4: the dependence tolerance is 1e-2 on the centred column", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 16, num_cells = 20, num_genes = 60,
                        bool_age = FALSE)
  set.seed(10)
  noise_by_donor <- stats::setNames(stats::rnorm(16), paste0("d", 1:16))
  donor_list <- .lfc_donors(cohort)
  design <- function(noise){
    copy_by_donor <- as.numeric(names(noise_by_donor) %in%
                                  cohort$case_individuals) +
      noise * noise_by_donor
    covariates <- cbind(
      cohort$covariates,
      Arm_copy = copy_by_donor[as.character(cohort$individual_vec)]
    )
    copy_vec <- copy_by_donor[donor_list$donor_vec]
    rho <- sqrt(sum(stats::lm.fit(x = cbind(1, donor_list$arm_vec),
                                  y = copy_vec)$residuals^2) /
                  sum((copy_vec - mean(copy_vec))^2))
    res <- suppressWarnings(
      .donor_design(covariates = covariates,
                    individual_vec = cohort$individual_vec,
                    donor_vec = donor_list$donor_vec,
                    arm_vec = donor_list$arm_vec,
                    case_control_variable = "CC_1")
    )
    list(res = res, rho = rho)
  }

  below <- design(noise = 1e-3)
  expect_true(below$rho > 1e-5 && below$rho < 1e-2)
  expect_identical(below$res$design_dropped, "Arm_copy")
  expect_equal(ncol(below$res$design_mat), 2)

  above <- design(noise = 0.1)
  expect_true(above$rho > 1e-2 && above$rho < 0.5)
  expect_identical(above$res$design_kept, "Arm_copy")
  expect_identical(above$res$design_dropped, character(0))
})

## G4b. Between the tolerance and independence a column is kept without a
## word: a covariate that is the arm plus noise of SD 0.5 is ordinary
## regression. (That the fit on such a design is right is W2.)
test_that("G4b: a covariate correlated with the arm is kept without a warning", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 16, num_cells = 20, num_genes = 60)
  set.seed(10)
  noise_by_donor <- stats::setNames(stats::rnorm(16), paste0("d", 1:16))
  cohort$covariates <- cbind(
    cohort$covariates,
    Arm_noisy = cohort$case_control_vec +
      0.5 * noise_by_donor[as.character(cohort$individual_vec)]
  )
  donor_list <- .lfc_donors(cohort)

  expect_silent(
    res <- .donor_design(covariates = cohort$covariates,
                         individual_vec = cohort$individual_vec,
                         donor_vec = donor_list$donor_vec,
                         arm_vec = donor_list$arm_vec,
                         case_control_variable = "CC_1")
  )
  expect_identical(res$design_kept, c("Age", "Arm_noisy"))
  expect_identical(res$design_dropped, character(0))
})

## G4c, G4f. Exact dependence: two indicator columns that sum to the
## constant (the later one goes), and a covariate that does not vary across
## the tested donors (a copy of the constant).
test_that("G4c, G4f: the column that completes a dependence is dropped and named", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 16, num_cells = 20, num_genes = 60,
                        bool_age = FALSE)
  batch_by_donor <- stats::setNames(rep(c(1, 1, 0, 0), times = 4),
                                    paste0("d", 1:16))
  batch_vec <- batch_by_donor[as.character(cohort$individual_vec)]
  cohort$covariates <- cbind(cohort$covariates,
                             Batch_a = batch_vec,
                             Batch_b = 1 - batch_vec,
                             Site = 3)
  donor_list <- .lfc_donors(cohort)

  expect_warning(
    res <- .donor_design(covariates = cohort$covariates,
                         individual_vec = cohort$individual_vec,
                         donor_vec = donor_list$donor_vec,
                         arm_vec = donor_list$arm_vec,
                         case_control_variable = "CC_1"),
    regexp = "Batch_b.*Site"
  )
  expect_identical(res$design_kept, "Batch_a")
  expect_identical(res$design_dropped, c("Batch_b", "Site"))
  expect_equal(ncol(res$design_mat), 3)

  # `bool_warn = FALSE` is how `eSVD()` builds the design up front (X12):
  # the same design, no warning.
  expect_silent(
    res_quiet <- .donor_design(covariates = cohort$covariates,
                               individual_vec = cohort$individual_vec,
                               donor_vec = donor_list$donor_vec,
                               arm_vec = donor_list$arm_vec,
                               case_control_variable = "CC_1",
                               bool_warn = FALSE)
  )
  expect_equal(res_quiet$design_mat, res$design_mat)
})

## G4d. The arm is never the column dropped: it is second in the order,
## whether its near copy sits first or last among the covariates.
test_that("G4d: the arm is kept wherever its near copy sits", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 16, num_cells = 20, num_genes = 60)
  set.seed(10)
  noise_by_donor <- stats::setNames(stats::rnorm(16), paste0("d", 1:16))
  copy_vec <- cohort$case_control_vec +
    1e-9 * noise_by_donor[as.character(cohort$individual_vec)]
  donor_list <- .lfc_donors(cohort)
  variant_list <- list(
    first = cbind(Arm_copy = copy_vec, cohort$covariates),
    last = cbind(cohort$covariates, Arm_copy = copy_vec)
  )

  for(variant in names(variant_list)){
    res <- suppressWarnings(
      .donor_design(covariates = variant_list[[variant]],
                    individual_vec = cohort$individual_vec,
                    donor_vec = donor_list$donor_vec,
                    arm_vec = donor_list$arm_vec,
                    case_control_variable = "CC_1")
    )
    expect_equal(unname(res$design_mat[, 2]), donor_list$arm_vec,
                 info = variant)
    expect_identical(res$design_dropped, "Arm_copy", info = variant)
    expect_identical(res$design_kept, "Age", info = variant)
  }
})

## G4e. The dependence measure is on the CENTRED column, so the unit and the
## origin of a covariate (age in years or in decades, centred or not) change
## neither which columns are kept nor the reported pair. `qr()`'s own test
## is on the uncentred column and judges a covariate with a large mean more
## leniently.
test_that("G4e: rescaling or shifting a covariate changes nothing", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 16, num_cells = 20, num_genes = 60)
  reference <- .lfc_run(cohort)
  variant_list <- list(times_1e6 = function(x) 1e6 * x,
                       plus_1e6 = function(x) x + 1e6)

  for(variant in names(variant_list)){
    changed <- cohort
    changed$covariates[, "Age"] <- variant_list[[variant]](
      cohort$covariates[, "Age"]
    )
    # The library must not change with the unit, so the coefficient moves
    # with it; the shift's constant goes to the gene's intercept.
    if(variant == "times_1e6"){
      changed$z_mat[, "Age"] <- cohort$z_mat[, "Age"] / 1e6
    } else {
      changed$z_mat[, "Intercept"] <- cohort$z_mat[, "Intercept"] -
        1e6 * cohort$z_mat[, "Age"]
    }
    res <- .lfc_run(changed)
    expect_identical(res$design_kept, reference$design_kept, info = variant)
    expect_identical(res$design_dropped, reference$design_dropped,
                     info = variant)
    # Finding F1: 1e-4 downstream of the variance trend. Upstream the
    # tolerance is 1e-6 and not 1e-8, because a covariate of order 1e6
    # costs that many digits in the fitted library.
    .expect_same_lfc_result(res, reference, label = variant,
                            upstream_tolerance = 1e-6)
  }
})

## G5. A factor level carried by one donor gives a column that fits that
## donor exactly: the design gains a column, the residual degrees of freedom
## drop by one, and the donor contributes nothing to the arm coefficient.
## Given the port's weights, the arm coefficient therefore equals the
## weighted fit WITHOUT that donor and that column.
test_that("G5: a level carried by one donor removes that donor from the arm coefficient", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 20, num_genes = 40,
                        bool_age = FALSE)
  cohort$covariates <- cbind(cohort$covariates,
                             Batch_x = as.numeric(cohort$individual_vec == "d3"))
  cohort$z_mat <- cbind(cohort$z_mat, Batch_x = 0)
  res <- .lfc_stages(cohort)
  expect_identical(res$design_kept, "Batch_x")

  wls_res <- .donor_wls(log_mat = res$log_mat, library_sum = res$library_sum,
                        design_mat = res$design_mat)
  expect_equal(wls_res$residual_df, 12 - 3)

  donor_idx <- which(res$donor_vec == "d3")
  adjusted_mat <- res$log_mat - wls_res$offset_vec
  for(j in c(1, 17, 40)){
    oracle_fit <- stats::lm.wfit(x = res$design_mat[-donor_idx, 1:2],
                                 y = adjusted_mat[-donor_idx, j],
                                 w = wls_res$weight_mat[-donor_idx, j])
    expect_equal(unname(wls_res$arm_coef_vec[j]),
                 unname(oracle_fit$coefficients[2]), tolerance = 1e-8,
                 info = paste0("gene ", j))
  }
})

## G7. The rows of the design are the donors of the summaries, in the same
## order, when the donors are named so that sort order ("d10" before "d2")
## differs from the order of appearance. Each donor's covariate value is
## checked against the cells of that donor BY NAME.
test_that("G7: the design's rows match the summaries' rows when names sort differently", {
  .skip_without_port()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 12, num_genes = 15)
  res <- .lfc_stages(cohort)
  expect_true(is.unsorted(res$donor_vec))
  expect_identical(rownames(res$design_mat), rownames(res$log_mat))
  expect_identical(rownames(res$design_mat), res$donor_vec)

  age_by_donor <- tapply(cohort$covariates[, "Age"],
                         as.character(cohort$individual_vec), mean)
  arm_by_donor <- tapply(cohort$case_control_vec,
                         as.character(cohort$individual_vec), mean)
  expect_equal(unname(res$design_mat[, 2]),
               as.numeric(arm_by_donor[res$donor_vec]))
  expect_equal(abs(stats::cor(res$design_mat[, "Age"],
                              as.numeric(age_by_donor[res$donor_vec]))), 1,
               tolerance = 1e-10)
})

# ---- section 5: the variance model and the weighted regression --------------

## W2, W8. Given the port's own weights, the arm coefficient, its variance
## factor a_g = [(D' W_g D)^-1]_arm and the residual variance S_g of every
## gene are those of `stats::lm.wfit()` on the offset-adjusted log donor
## means. 12 donors by 200 genes and 7 by 5: on neither shape can the
## weight matrix be transposed or recycled without changing the answer.
test_that("W2, W8: the weighted fit of each gene equals stats::lm.wfit()", {
  .skip_without_port()
  cohort_list <- list(
    wide = .lfc_cohort(num_donors = 12, num_cells = 20, num_genes = 200),
    # Few cells and low counts, so that the sampling part of the variance
    # is fitted positive and the weights differ within a gene.
    w8 = .lfc_cohort(num_donors = 7, num_cells = 10, num_genes = 5,
                     base_range = c(-3, 0), bool_age = FALSE)
  )

  for(label in names(cohort_list)){
    res <- .lfc_stages(cohort_list[[label]])
    wls_res <- .donor_wls(log_mat = res$log_mat,
                          library_sum = res$library_sum,
                          design_mat = res$design_mat)
    expect_equal(dim(wls_res$weight_mat), dim(res$log_mat), info = label)
    expect_true(max(wls_res$weight_mat) > 1.5 * min(wls_res$weight_mat),
                info = label)

    adjusted_mat <- res$log_mat - wls_res$offset_vec
    num_genes <- ncol(adjusted_mat)
    oracle_mat <- t(sapply(seq_len(num_genes), function(j){
      weight_vec <- wls_res$weight_mat[, j]
      fit <- stats::lm.wfit(x = res$design_mat, y = adjusted_mat[, j],
                            w = weight_vec)
      c(fit$coefficients[2],
        chol2inv(qr.R(fit$qr))[2, 2],
        sum(weight_vec * fit$residuals^2) / fit$df.residual)
    }))

    expect_equal(unname(wls_res$arm_coef_vec), unname(oracle_mat[, 1]),
                 tolerance = 1e-8, info = label)
    expect_equal(unname(wls_res$arm_var_vec), oracle_mat[, 2],
                 tolerance = 1e-8, info = label)
    expect_equal(unname(wls_res$residual_var_vec), oracle_mat[, 3],
                 tolerance = 1e-8, info = label)
    expect_identical(names(wls_res$arm_coef_vec), colnames(res$log_mat),
                     info = label)
  }
})

## W2, the limma half (decision A11): `limma::lmFit()` with observation
## weights is a third implementation of the same weighted fit.
test_that("W2: the weighted fit equals limma::lmFit() with weights", {
  .skip_without_port()
  skip_if_not_installed("limma")
  res <- .lfc_stages(.lfc_cohort(num_donors = 12, num_cells = 20,
                                 num_genes = 200))
  wls_res <- .donor_wls(log_mat = res$log_mat, library_sum = res$library_sum,
                        design_mat = res$design_mat)
  limma_fit <- limma::lmFit(t(res$log_mat - wls_res$offset_vec),
                            design = res$design_mat,
                            weights = t(wls_res$weight_mat))

  expect_equal(unname(wls_res$arm_coef_vec),
               unname(limma_fit$coefficients[, 2]), tolerance = 1e-8)
  expect_equal(unname(wls_res$arm_var_vec),
               unname(limma_fit$stdev.unscaled[, 2]^2), tolerance = 1e-8)
  expect_equal(unname(wls_res$residual_var_vec), unname(limma_fit$sigma^2),
               tolerance = 1e-8)
})

## W1 (rule file; skipped under R CMD check, decision Q9). The body of the
## rule file's `report_lfc_se()` is re-run statement by statement up to the
## end of its gene loop, and the port's `.donor_wls()` must reproduce its
## variance constants, weights, arm coefficients, variance factors and
## residual variances. This says at which step a disagreement in R1 starts.
test_that("W1: the regression stage reproduces the rule file's intermediate values", {
  .skip_without_port()
  rule_env <- .lfc_rule_env()
  cohort <- .lfc_cohort(num_donors = 12, num_cells = 20, num_genes = 200)
  res <- .lfc_stages(cohort)
  wls_res <- .donor_wls(log_mat = res$log_mat, library_sum = res$library_sum,
                        design_mat = res$design_mat)

  body_env <- new.env(parent = rule_env)
  body_env$view <- .lfc_rule_view(cohort)
  statement_list <- as.list(body(rule_env$report_lfc_se))[-1]
  loop_idx <- which(sapply(statement_list, function(statement){
    is.call(statement) && identical(statement[[1]], as.name("for"))
  }))
  expect_length(loop_idx, 1)
  for(statement in statement_list[seq_len(loop_idx)]){
    eval(statement, envir = body_env)
  }

  # The rule file orders donors by name, the port by arm.
  donor_vec <- res$donor_vec
  expect_equal(unname(wls_res$variance_coef),
               unname(body_env$variance_coef), tolerance = 1e-8)
  expect_equal(unname(wls_res$weight_mat),
               unname(body_env$weight_mat[match(donor_vec,
                                                body_env$donor_vec), ]),
               tolerance = 1e-8)
  expect_equal(unname(wls_res$offset_vec),
               unname(body_env$offset_vec[donor_vec]), tolerance = 1e-8)
  expect_equal(unname(wls_res$arm_coef_vec) / log(2), body_env$lfc_vec,
               tolerance = 1e-8)
  expect_equal(unname(wls_res$arm_var_vec), body_env$arm_var_vec,
               tolerance = 1e-8)
  expect_equal(unname(wls_res$residual_var_vec), body_env$residual_var,
               tolerance = 1e-8)
})

## W1b (pitfall "catastrophic cancellation in a one-pass variance"). The
## two variance constants are `cov / var` and `mean(s) - slope * mean(u)`,
## a one-pass formula. On a cohort with large counts (1 / mu down to 1e-5)
## they must still equal the two-pass least squares of the rescaled squared
## residuals on 1 / mu. Runs under R CMD check, unlike W1.
test_that("W1b: the variance constants equal a two-pass least squares", {
  .skip_without_port()
  for(base_range in list(c(-2, 2), c(4, 8))){
    label <- paste0("base in [", paste0(base_range, collapse = ", "), "]")
    res <- .lfc_stages(.lfc_cohort(num_donors = 12, num_cells = 20,
                                   num_genes = 100, base_range = base_range))
    wls_res <- .donor_wls(log_mat = res$log_mat,
                          library_sum = res$library_sum,
                          design_mat = res$design_mat)
    num_donors <- nrow(res$design_mat)
    adjusted_mat <- res$log_mat - wls_res$offset_vec
    fit_mat <- stats::lm.fit(x = res$design_mat, y = adjusted_mat)$fitted.values
    inverse_count_vec <- as.numeric(1 / (exp(fit_mat) * res$library_sum))
    squared_vec <- as.numeric((adjusted_mat - fit_mat)^2) * num_donors /
      (num_donors - ncol(res$design_mat))
    oracle_coef <- stats::lm.fit(x = cbind(1, inverse_count_vec),
                                 y = squared_vec)$coefficients

    expect_equal(unname(wls_res$variance_coef_raw), unname(oracle_coef),
                 tolerance = 1e-6, info = label)
    expect_equal(unname(wls_res$variance_coef),
                 pmax(unname(oracle_coef), 0), tolerance = 1e-6, info = label)
    expect_equal(wls_res$fit_mat, fit_mat, tolerance = 1e-8,
                 check.attributes = FALSE, info = label)
  }
})

## W5 (defect P12). The slope of the variance model is clamped at zero and
## the intercept is NOT refitted. That is harmless: with a constant weight
## 1 / tau^2 the coefficient does not depend on tau^2, and tau^2 cancels in
## a_g * S_g. So the result must equal UNWEIGHTED least squares. The
## precondition (a negative fitted slope) is asserted, so the test cannot
## pass on an input that never reaches the clamp.
test_that("W5: with the slope clamped at zero the fit is unweighted least squares", {
  .skip_without_port()
  input_list <- .clamped_wls_input()
  wls_res <- do.call(.donor_wls, input_list[c("log_mat", "library_sum",
                                              "design_mat")])

  expect_true(wls_res$variance_coef_raw[["phi"]] < 0)
  expect_identical(wls_res$variance_coef[["phi"]], 0)
  expect_true(wls_res$variance_coef[["tau2"]] > 0)
  expect_true(all(is.finite(wls_res$weight_mat)))
  expect_equal(max(wls_res$weight_mat), min(wls_res$weight_mat),
               tolerance = 1e-12)

  adjusted_mat <- input_list$log_mat - wls_res$offset_vec
  ols_fit <- stats::lm.fit(x = input_list$design_mat, y = adjusted_mat)
  residual_var_vec <- colSums(ols_fit$residuals^2) / ols_fit$df.residual
  arm_var <- chol2inv(qr.R(ols_fit$qr))[2, 2]
  expect_equal(unname(wls_res$arm_coef_vec),
               unname(ols_fit$coefficients[2, ]), tolerance = 1e-8)
  expect_equal(unname(wls_res$arm_var_vec * wls_res$residual_var_vec),
               unname(arm_var * residual_var_vec), tolerance = 1e-8)
})

## W3, W7. The degenerate case with an external oracle: two arms, no
## covariate, constant weights (the clamped input of W5). The arm
## coefficient is then the difference of the arms' mean log donor means,
## sqrt(a_g * S_g) is the pooled two-sample standard error of
## `stats::t.test(var.equal = TRUE)`, and tau^2 * S_g is the pooled
## `stats::var()`, on n - q and not n degrees of freedom (W7).
test_that("W3, W7: two arms with constant weights give the pooled two-sample t-test", {
  .skip_without_port()
  input_list <- .clamped_wls_input()
  wls_res <- do.call(.donor_wls, input_list[c("log_mat", "library_sum",
                                              "design_mat")])
  expect_identical(wls_res$variance_coef[["phi"]], 0)
  expect_equal(wls_res$residual_df, 14)

  adjusted_mat <- input_list$log_mat - wls_res$offset_vec
  bool_case <- input_list$arm_vec == 1
  for(j in seq_len(ncol(adjusted_mat))){
    label <- paste0("gene ", j)
    case_vec <- adjusted_mat[bool_case, j]
    control_vec <- adjusted_mat[!bool_case, j]
    test_res <- stats::t.test(case_vec, control_vec, var.equal = TRUE)
    pooled_var <- (7 * stats::var(case_vec) + 7 * stats::var(control_vec)) / 14

    expect_equal(unname(wls_res$arm_coef_vec[j]),
                 mean(case_vec) - mean(control_vec), tolerance = 1e-10,
                 info = label)
    expect_equal(unname(sqrt(wls_res$arm_var_vec[j] *
                               wls_res$residual_var_vec[j])),
                 test_res$stderr, tolerance = 1e-10, info = label)
    expect_equal(unname(wls_res$variance_coef[["tau2"]] *
                          wls_res$residual_var_vec[j]),
                 pooled_var, tolerance = 1e-10, info = label)
  }
})

## W4a (decisions W4, Q6). A donor-wide shift orthogonal to the design
## (depth the library missed) is removed exactly by the median step, so
## nothing downstream moves. Without the step the shift would enter each
## gene's WEIGHTED coefficient by a different amount, because "orthogonal to
## the design" is not "orthogonal under gene g's weights"; the test asserts
## that the weights differ across donors, which is what gives it teeth.
test_that("W4a: a donor shift orthogonal to the design changes nothing", {
  .skip_without_port()
  res <- .lfc_stages(.lfc_cohort(num_donors = 16, num_cells = 20,
                                 num_genes = 300))
  set.seed(10)
  shift_vec <- stats::lm.fit(x = res$design_mat,
                             y = stats::rnorm(16, sd = 0.5))$residuals
  expect_true(max(abs(crossprod(res$design_mat, shift_vec))) < 1e-10)

  reference <- .donor_wls(log_mat = res$log_mat,
                          library_sum = res$library_sum,
                          design_mat = res$design_mat)
  shifted <- .donor_wls(log_mat = res$log_mat + shift_vec,
                        library_sum = res$library_sum,
                        design_mat = res$design_mat)
  weight_ratio_vec <- apply(reference$weight_mat, 2, max) /
    apply(reference$weight_mat, 2, min)
  expect_true(stats::median(weight_ratio_vec) > 1.05)

  for(element_name in c("arm_coef_vec", "arm_var_vec", "residual_var_vec",
                        "fit_mat", "weight_mat", "variance_coef")){
    expect_equal(shifted[[element_name]], reference[[element_name]],
                 tolerance = 1e-8, info = element_name)
  }
})

## W4b. For an ARBITRARY donor shift c the offsets move by exactly the part
## of c orthogonal to the design, (I - H) c; the part in the span is left
## for the arm, the covariates and the intercept to absorb.
test_that("W4b: the donor offsets move by the part of a shift orthogonal to the design", {
  .skip_without_port()
  res <- .lfc_stages(.lfc_cohort(num_donors = 16, num_cells = 20,
                                 num_genes = 300))
  set.seed(11)
  shift_vec <- stats::rnorm(16, sd = 0.5)
  orthogonal_vec <- stats::lm.fit(x = res$design_mat, y = shift_vec)$residuals
  expect_true(max(abs(shift_vec - orthogonal_vec)) > 0.05)

  reference <- .donor_wls(log_mat = res$log_mat,
                          library_sum = res$library_sum,
                          design_mat = res$design_mat)
  shifted <- .donor_wls(log_mat = res$log_mat + shift_vec,
                        library_sum = res$library_sum,
                        design_mat = res$design_mat)

  expect_identical(names(reference$offset_vec), res$donor_vec)
  expect_equal(unname(shifted$offset_vec - reference$offset_vec),
               unname(orthogonal_vec), tolerance = 1e-10)
})

## W6 (decision W6, defect P12). Both variance constants zero made every
## weight 1 / 0. Log donor means that the design fits exactly (all zero
## here) give residuals of exactly zero and so both constants zero; that is
## an error which reports them.
test_that("W6: both variance constants at zero is an error", {
  .skip_without_port()
  input_list <- .clamped_wls_input(num_donors = 8, num_genes = 12)
  input_list$log_mat[] <- 0
  input_list$library_sum[] <- rep(seq(1, 5, length.out = 12), each = 8)

  expect_error(do.call(.donor_wls, input_list[c("log_mat", "library_sum",
                                                "design_mat")]),
               regexp = "tau")
})

## Defect P7 at the regression itself: no residual degrees of freedom
## stopped inside the spline with "'tol' must be strictly positive". One
## degree of freedom runs.
test_that("P7: a design with as many columns as donors is refused by the regression", {
  .skip_without_port()
  input_list <- .clamped_wls_input(num_donors = 4, num_genes = 12)
  design_mat <- cbind(input_list$design_mat, Age = c(0.3, -1, 0.5, 2),
                      Sex = c(1, 0, 0, 1))
  expect_equal(qr(design_mat)$rank, 4)

  expect_error(.donor_wls(log_mat = input_list$log_mat,
                          library_sum = input_list$library_sum,
                          design_mat = design_mat),
               regexp = "degrees of freedom")
  one_df <- .donor_wls(log_mat = input_list$log_mat,
                       library_sum = input_list$library_sum,
                       design_mat = design_mat[, 1:3])
  expect_equal(one_df$residual_df, 1)
  expect_true(all(is.finite(one_df$residual_var_vec)))
})

# ---- section 6: variance moderation -----------------------------------------

## M1. `.trigamma_inverse(x)` inverts the trigamma function over eleven
## decades, against a root found by `stats::uniroot()` on a fixed, wide
## bracket that is asserted to contain the root.
test_that("M1: .trigamma_inverse() inverts trigamma()", {
  .skip_without_port()
  for(x_val in 10^(-6:4)){
    label <- paste0("x = ", x_val)
    res <- .trigamma_inverse(x_val)
    expect_equal(trigamma(res), x_val, tolerance = 1e-8, info = label)

    expect_true(trigamma(1e-8) > x_val && trigamma(1e8) < x_val, info = label)
    root <- stats::uniroot(function(log_y) log(trigamma(exp(log_y))) -
                             log(x_val),
                           lower = log(1e-8), upper = log(1e8),
                           tol = 1e-12)$root
    expect_equal(res, exp(root), tolerance = 1e-6, info = label)
  }
})

## M2a. The two ends: trigamma(y) is about 1 / y for large y and 1 / y^2 for
## small y.
test_that("M2a: .trigamma_inverse() follows both asymptotes", {
  .skip_without_port()
  small <- .trigamma_inverse(1e-12)
  large <- .trigamma_inverse(1e8)

  expect_true(is.finite(small) && small > 0)
  expect_true(is.finite(large) && large > 0)
  expect_equal(small, 1e12, tolerance = 1e-6)
  expect_equal(large, 1e-4, tolerance = 1e-3)
})

## M2b (decision Q7). The trigamma function has no inverse at x <= 0. The
## rule file returned -107.6 for an input of -1, silently, and an error
## that names nothing for 0.
test_that("M2b: .trigamma_inverse() refuses anything but one finite positive number", {
  .skip_without_port()
  for(x_val in list(0, -1, NA_real_, Inf, c(1, 2), "1")){
    expect_error(.trigamma_inverse(x_val), regexp = "positive",
                 info = paste0("x = ", paste0(x_val, collapse = ", ")))
  }
})

## M2c. Continuity at the branch. As the spread of log S_g beyond sampling
## noise (the excess e) falls to zero the prior degrees of freedom go to
## infinity and the moderated variance tends to the trend alone, which is
## what the `e <= 0` branch returns. A smoothing spline chosen by GCV is
## equivariant to the scale of its response, so with log S_g = c * r the
## excess is c^2 * k - trigamma(df / 2) and the c at which it vanishes is
## known in closed form. A sign error in either branch fails here.
test_that("M2c: the moderated variance is continuous where the excess changes sign", {
  .skip_without_port()
  set.seed(10)
  num_genes <- 300
  df <- 6
  covariate_vec <- stats::runif(num_genes, min = -2, max = 2)
  pattern_vec <- stats::rnorm(num_genes)
  spline_fit <- stats::smooth.spline(x = covariate_vec, y = pattern_vec)
  spread <- mean((pattern_vec - stats::predict(spline_fit,
                                               x = covariate_vec)$y)^2)
  scale_at_zero <- sqrt(trigamma(df / 2) / spread)

  above <- .moderate_variance(var_vec = exp(scale_at_zero * 1.0005 *
                                              pattern_vec),
                              df = df, covariate_vec = covariate_vec)
  below <- .moderate_variance(var_vec = exp(scale_at_zero * 0.9995 *
                                              pattern_vec),
                              df = df, covariate_vec = covariate_vec)

  expect_true(is.finite(above$prior_df) && above$prior_df > 100)
  expect_identical(below$prior_df, Inf)
  expect_equal(above$var_vec, below$var_vec, tolerance = 1e-2)
  # The trend-only value is not the gene's own variance: the two differ by
  # far more than the tolerance above.
  expect_true(max(abs(log(below$var_vec) - 0.9995 * scale_at_zero *
                        pattern_vec)) > 0.5)
})

## M3 (decisions A11, M3). With no trend in the variances the moderation is
## limma's `squeezeVar()`: the prior degrees of freedom agree to 5%, and so
## do the moderated variances on average and for 95% of the genes one by
## one. Not for every gene: the port's trend is a spline that is nearly but
## not exactly flat here, and at its ends a gene differs by up to 10.5%.
## Every gene is therefore held to 15% (finding F6, option (c)), which
## catches a fault that wrecks a few genes and leaves the average alone.
## With a trend the two differ by design and are not compared.
test_that("M3: with a flat trend the moderation agrees with limma::squeezeVar()", {
  .skip_without_port()
  skip_if_not_installed("limma")
  set.seed(10)
  num_genes <- 2000
  df <- 8
  prior_df_true <- 6
  # limma's model: sigma_g^2 ~ s0^2 * d0 / chisq_d0, s_g^2 | sigma_g^2 ~
  # sigma_g^2 * chisq_df / df.
  sigma2_vec <- 0.5 * prior_df_true / stats::rchisq(num_genes,
                                                    df = prior_df_true)
  var_vec <- sigma2_vec * stats::rchisq(num_genes, df = df) / df
  covariate_vec <- stats::runif(num_genes)

  res <- .moderate_variance(var_vec = var_vec, df = df,
                            covariate_vec = covariate_vec)
  limma_res <- limma::squeezeVar(var_vec, df = df)

  expect_equal(res$prior_df, limma_res$df.prior, tolerance = 0.05)
  expect_equal(res$var_vec, limma_res$var.post, tolerance = 0.05)
  relative_vec <- abs(res$var_vec / limma_res$var.post - 1)
  expect_true(mean(relative_vec < 0.05) > 0.95)
  expect_true(max(relative_vec) < 0.15)
})

## M4. The branch `excess <= 0`: no spread beyond sampling noise, so every
## gene takes the trend and its own variance is not used. Equal variances
## reach it by construction (the precondition is the returned prior degrees
## of freedom, `Inf`). The value is the variance with the chi-square bias of
## its logarithm taken out.
test_that("M4: with no excess spread every gene takes the trend", {
  .skip_without_port()
  set.seed(10)
  covariate_vec <- stats::runif(50)
  df <- 5
  res <- .moderate_variance(var_vec = rep(0.37, 50), df = df,
                            covariate_vec = covariate_vec)

  expect_identical(res$prior_df, Inf)
  expect_equal(res$var_vec,
               rep(0.37 * exp(log(df / 2) - digamma(df / 2)), 50),
               tolerance = 1e-8)
})

## M5. Shrinkage lies between the gene's own variance and its prior
## variance. The prior is recomputed here from the same spline call and the
## port's returned prior degrees of freedom, which also pins the closed form
## (d0 * s0^2 + df * s^2) / (d0 + df).
test_that("M5: each moderated variance lies between the gene's own and its prior", {
  .skip_without_port()
  set.seed(10)
  num_genes <- 400
  df <- 6
  covariate_vec <- stats::runif(num_genes, min = -2, max = 2)
  var_vec <- exp(0.5 * covariate_vec) * 4 / stats::rchisq(num_genes, df = 4) *
    stats::rchisq(num_genes, df = df) / df
  res <- .moderate_variance(var_vec = var_vec, df = df,
                            covariate_vec = covariate_vec)
  expect_true(is.finite(res$prior_df))

  spline_fit <- stats::smooth.spline(x = covariate_vec, y = log(var_vec))
  prior_vec <- exp(stats::predict(spline_fit, x = covariate_vec)$y -
                     digamma(df / 2) + log(df / 2) +
                     digamma(res$prior_df / 2) - log(res$prior_df / 2))

  expect_true(all(res$var_vec >= pmin(var_vec, prior_vec) * (1 - 1e-10)))
  expect_true(all(res$var_vec <= pmax(var_vec, prior_vec) * (1 + 1e-10)))
  expect_equal(res$var_vec,
               (res$prior_df * prior_vec + df * var_vec) /
                 (res$prior_df + df), tolerance = 1e-8)
})

## M6 (decision M6). A zero variance is a legitimate value: the gene stays
## out of the trend fit only (its logarithm is -Inf) and gets the prior
## scaled by d0 / (d0 + df); no other gene's value depends on it. A
## non-finite variance becomes `NA` with a warning that counts the genes,
## and no other gene's value depends on it either (decision C4: no `NA` gene
## takes part in a pooled step).
test_that("M6: a zero variance is kept, a non-finite one becomes NA with a warning", {
  .skip_without_port()
  set.seed(10)
  num_genes <- 400
  df <- 6
  covariate_vec <- stats::runif(num_genes, min = -2, max = 2)
  var_vec <- exp(0.5 * covariate_vec) * 4 / stats::rchisq(num_genes, df = 4) *
    stats::rchisq(num_genes, df = df) / df
  names(var_vec) <- paste0("g", seq_len(num_genes))
  reference <- .moderate_variance(var_vec = var_vec[-7], df = df,
                                  covariate_vec = covariate_vec[-7])

  zero_vec <- var_vec
  zero_vec[7] <- 0
  expect_silent(
    zero_res <- .moderate_variance(var_vec = zero_vec, df = df,
                                   covariate_vec = covariate_vec)
  )
  spline_fit <- stats::smooth.spline(x = covariate_vec[-7],
                                     y = log(var_vec[-7]))
  prior_val <- exp(stats::predict(spline_fit, x = covariate_vec[7])$y -
                     digamma(df / 2) + log(df / 2) +
                     digamma(reference$prior_df / 2) -
                     log(reference$prior_df / 2))
  expect_equal(zero_res$prior_df, reference$prior_df, tolerance = 1e-10)
  expect_equal(zero_res$var_vec[-7], reference$var_vec, tolerance = 1e-10)
  expect_equal(unname(zero_res$var_vec[7]),
               reference$prior_df * prior_val / (reference$prior_df + df),
               tolerance = 1e-8)

  for(bad_val in c(NaN, Inf, NA_real_)){
    bad_vec <- var_vec
    bad_vec[c(7, 20)] <- bad_val
    expect_warning(
      bad_res <- .moderate_variance(var_vec = bad_vec, df = df,
                                    covariate_vec = covariate_vec),
      regexp = "2 gene"
    )
    two_out <- .moderate_variance(var_vec = var_vec[-c(7, 20)], df = df,
                                  covariate_vec = covariate_vec[-c(7, 20)])
    expect_identical(unname(bad_res$var_vec[c(7, 20)]), rep(NA_real_, 2),
                     info = paste0("value ", bad_val))
    expect_equal(bad_res$var_vec[-c(7, 20)], two_out$var_vec,
                 tolerance = 1e-10, info = paste0("value ", bad_val))
    expect_identical(names(bad_res$var_vec), names(var_vec))
  }
})

## M7 (pitfall "the fixture sits on a numerical coin flip"). The spline's
## smoothing parameter is chosen by generalized cross-validation, which can
## sit on a flat criterion. A perturbation of 1e-9 in the gene levels must
## not be amplified beyond 1e-6 relative.
test_that("M7: the moderation does not amplify a perturbation of the gene levels", {
  .skip_without_port()
  set.seed(10)
  num_genes <- 400
  df <- 6
  covariate_vec <- stats::runif(num_genes, min = -2, max = 2)
  var_vec <- exp(0.5 * covariate_vec) * 4 / stats::rchisq(num_genes, df = 4) *
    stats::rchisq(num_genes, df = df) / df
  reference <- .moderate_variance(var_vec = var_vec, df = df,
                                  covariate_vec = covariate_vec)
  set.seed(11)
  perturbed <- .moderate_variance(
    var_vec = var_vec, df = df,
    covariate_vec = covariate_vec + 1e-9 * stats::rnorm(num_genes)
  )

  expect_true(max(abs(perturbed$var_vec / reference$var_vec - 1)) < 1e-6)
})

## M8. Ties in the gene levels (`smooth.spline()` collapses tied x with
## weights): one value per gene, in gene order, and two identical genes get
## identical values.
test_that("M8: tied gene levels give one value per gene, in order", {
  .skip_without_port()
  set.seed(10)
  num_genes <- 200
  df <- 6
  covariate_vec <- round(stats::runif(num_genes, min = -2, max = 2), 1)
  var_vec <- exp(0.5 * covariate_vec) * stats::rchisq(num_genes, df = df) / df
  var_vec[c(31, 150)] <- 0.8
  covariate_vec[c(31, 150)] <- 0.4
  names(var_vec) <- paste0("g", seq_len(num_genes))
  expect_true(anyDuplicated(covariate_vec) > 0)

  res <- .moderate_variance(var_vec = var_vec, df = df,
                            covariate_vec = covariate_vec)
  expect_length(res$var_vec, num_genes)
  expect_identical(names(res$var_vec), names(var_vec))
  expect_true(all(is.finite(res$var_vec)))
  expect_identical(unname(res$var_vec[31]), unname(res$var_vec[150]))

  # In gene order: the result on permuted genes is the permuted result.
  permute_idx <- rev(seq_len(num_genes))
  permuted <- .moderate_variance(var_vec = var_vec[permute_idx], df = df,
                                 covariate_vec = covariate_vec[permute_idx])
  expect_equal(permuted$var_vec[names(var_vec)], res$var_vec,
               tolerance = 1e-8)
})

## M9 (finding F8 of the red set). The variance trend is a smoothing spline
## of the log variances on the gene levels, and `stats::smooth.spline()`
## stops on its own, with a message about `x` or `tol` that names nothing
## of ours, in two cases: fewer than four distinct levels, and levels whose
## interquartile range is zero. The moderation stops first, with a message
## that says "distinct" and gives the number of levels found.
##
## The spline does not count levels to the last bit: it treats two levels
## closer than 1e-6 of their interquartile range as tied. A guard written
## with `unique()` alone lets three levels and a fourth 1e-12 away through
## to the spline's own error, so that case is tested. So is a gene of zero
## variance, which is kept (M6) but does not enter the trend: its level
## does not count.
test_that("M9: too few distinct gene levels for the trend is an error giving the count", {
  .skip_without_port()
  set.seed(10)
  num_genes <- 12
  df <- 6
  var_vec <- stats::rchisq(num_genes, df = df) / df
  names(var_vec) <- paste0("g", seq_len(num_genes))
  three_vec <- rep(c(-1, 0, 1), times = 4)
  near_vec <- three_vec
  near_vec[12] <- 1 + 1e-12
  four_vec <- rep(c(-1, 0, 1, 2), times = 3)

  expect_error(.moderate_variance(var_vec = var_vec, df = df,
                                  covariate_vec = three_vec),
               regexp = "distinct")
  expect_error(.moderate_variance(var_vec = var_vec, df = df,
                                  covariate_vec = three_vec),
               regexp = "\\b3\\b")
  expect_error(.moderate_variance(var_vec = var_vec, df = df,
                                  covariate_vec = near_vec),
               regexp = "distinct")

  # Four levels, of which one is carried only by genes of zero variance.
  zero_var_vec <- var_vec
  zero_var_vec[four_vec == 2] <- 0
  expect_error(.moderate_variance(var_vec = zero_var_vec, df = df,
                                  covariate_vec = four_vec),
               regexp = "distinct")

  # Four distinct levels, but 13 of 16 genes share one: the interquartile
  # range of the levels is zero.
  set.seed(11)
  wide_var_vec <- stats::rchisq(16, df = df) / df
  expect_error(.moderate_variance(var_vec = wide_var_vec, df = df,
                                  covariate_vec = c(rep(0, 13), 1, 2, 3)),
               regexp = "distinct")

  # Four levels are enough.
  res <- .moderate_variance(var_vec = var_vec, df = df,
                            covariate_vec = four_vec)
  expect_length(res$var_vec, num_genes)
  expect_true(all(is.finite(res$var_vec)))
})

# ---- section 7: centring ----------------------------------------------------

# A pair with a common shift of the statistics, as a depth error between
# the arms gives: z has mean 0.8.
.centering_input <- function(num_genes, seed_number = 10){
  set.seed(seed_number)
  se_vec <- stats::runif(num_genes, min = 0.1, max = 0.4)
  lfc_vec <- se_vec * stats::rnorm(num_genes, mean = 0.8)
  names(lfc_vec) <- paste0("g", seq_len(num_genes))
  names(se_vec) <- names(lfc_vec)
  list(lfc_vec = lfc_vec, se_vec = se_vec)
}

## C1, C2. The shift is ONE number, the empirical null's mean of z times
## the median SE over the genes the null was fitted to; `multtest()` is
## called here on the same z as the oracle. The helper returns the shift and
## the estimator's name, so the centring can be undone.
test_that("C1, C2: the shift is the null mean of z times the median SE", {
  .skip_without_port()
  input_list <- .centering_input(num_genes = 400)
  res <- .muffle_lfc_null(
    .center_log_fold_change(lfc_vec = input_list$lfc_vec,
                            se_vec = input_list$se_vec)
  )
  null_res <- suppressWarnings(multtest(input_list$lfc_vec /
                                          input_list$se_vec))

  expect_length(res$shift, 1)
  expect_true(abs(res$shift) > 0.05)
  expect_equal(res$shift,
               null_res$null_mean * stats::median(input_list$se_vec),
               tolerance = 1e-10)
  expect_identical(res$null_method, null_res$method)
  expect_equal(res$log2fc_vec + res$shift, input_list$lfc_vec,
               tolerance = 1e-12)
  expect_identical(names(res$log2fc_vec), names(input_list$lfc_vec))
})

## Defect P11. The rule file wrapped the null fit in `suppressWarnings()`,
## which hid that `locfdr` had failed and a cruder estimator had set the
## shift of every gene. The warning now passes through, and the estimator
## that ran is returned.
test_that("P11: multtest()'s fallback warning is not suppressed", {
  .skip_without_port()
  input_list <- .centering_input(num_genes = 400)
  local_mocked_bindings(.multtest_locfdr = function(...){
    list(method = "locfdr", null_mean = NA_real_, null_sd = NA_real_)
  })

  expect_warning(
    res <- .center_log_fold_change(lfc_vec = input_list$lfc_vec,
                                   se_vec = input_list$se_vec),
    regexp = "locfdr could not estimate the empirical null"
  )
  expect_identical(res$null_method, "truncated_mle")
  expect_true(is.finite(res$shift) && res$shift != 0)
})

## C3a, C3b (decisions C3, Q3). Below 50 analysed genes there is no
## centring: the shift is exactly 0, the method is "none", `multtest()` is
## not called (it is mocked to stop), and one warning gives the gene count
## and the 50. At 50 the null is fitted.
test_that("C3a, C3b: no centring at 49 analysed genes, centring at 50", {
  .skip_without_port()
  input_49 <- .centering_input(num_genes = 49)
  input_50 <- .centering_input(num_genes = 50)
  res_50 <- .muffle_lfc_null(
    .center_log_fold_change(lfc_vec = input_50$lfc_vec,
                            se_vec = input_50$se_vec)
  )
  null_res <- suppressWarnings(multtest(input_50$lfc_vec / input_50$se_vec))
  expect_equal(res_50$shift,
               null_res$null_mean * stats::median(input_50$se_vec),
               tolerance = 1e-10)
  expect_identical(res_50$null_method, null_res$method)
  expect_true(res_50$shift != 0)

  local_mocked_bindings(multtest = function(...) stop("multtest was called"))
  expect_warning(
    res_49 <- .center_log_fold_change(lfc_vec = input_49$lfc_vec,
                                      se_vec = input_49$se_vec),
    regexp = "49.*50"
  )
  expect_identical(res_49$shift, 0)
  expect_identical(res_49$null_method, "none")
  expect_identical(res_49$log2fc_vec, input_49$lfc_vec)
})

## C3d (the last row of Q3's table). With 50 genes or more, a null fit that
## returns no finite estimate gives no centring and ONE warning in place of
## `multtest()`'s error: inside `eSVD()` that error would discard a finished
## fit over a centring constant.
test_that("C3d: a null fit that fails gives no centring and a warning, not an error", {
  .skip_without_port()
  input_list <- .centering_input(num_genes = 60)
  local_mocked_bindings(multtest = function(...) stop("no finite null"))

  warning_vec <- character(0)
  res <- withCallingHandlers(
    .center_log_fold_change(lfc_vec = input_list$lfc_vec,
                            se_vec = input_list$se_vec),
    warning = function(cnd){
      warning_vec <<- c(warning_vec, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )

  expect_length(warning_vec, 1)
  expect_match(warning_vec, regexp = "uncentred|uncentered")
  expect_identical(res$shift, 0)
  expect_identical(res$null_method, "none")
  expect_identical(res$log2fc_vec, input_list$lfc_vec)
})

## C4a (decisions C4, Q4). The median SE and the null fit are over one set,
## the genes with a finite pair. The rule file took `median(se)` over every
## gene, so one `NaN` SE made the shift, and every gene's logFC, `NA`.
test_that("C4a: a gene without a finite pair leaves the shift finite and unchanged", {
  .skip_without_port()
  input_list <- .centering_input(num_genes = 400)
  reference <- .muffle_lfc_null(
    .center_log_fold_change(lfc_vec = input_list$lfc_vec,
                            se_vec = input_list$se_vec)
  )

  for(bad_val in c(NaN, NA_real_, Inf)){
    label <- paste0("se = ", bad_val)
    lfc_vec <- c(input_list$lfc_vec[1:100], g_bad = 0.3,
                 input_list$lfc_vec[101:400])
    se_vec <- c(input_list$se_vec[1:100], g_bad = bad_val,
                input_list$se_vec[101:400])
    res <- .muffle_lfc_null(
      .center_log_fold_change(lfc_vec = lfc_vec, se_vec = se_vec)
    )

    expect_true(is.finite(res$shift), info = label)
    expect_equal(res$shift, reference$shift, tolerance = 1e-12, info = label)
    expect_identical(unname(res$log2fc_vec["g_bad"]), NA_real_, info = label)
    expect_equal(res$log2fc_vec[names(input_list$lfc_vec)],
                 reference$log2fc_vec, tolerance = 1e-12, info = label)
    expect_identical(names(res$log2fc_vec), names(lfc_vec), info = label)
  }
})
