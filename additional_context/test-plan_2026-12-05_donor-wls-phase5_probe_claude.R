# Phase 5 (adversarial pass) probe of compute_log_fold_change() and of what
# eSVD() does with it, for additional_context/test-plan_2026-12-05_donor-wls-phase5.md
# Drafted by Claude for Kevin Z. Lin, 2026-12-05.
#
# Run from the repository root: Rscript <this file>. It loads the working
# tree and the test helpers; nothing in R/ or tests/ is changed.

library(devtools)
library(testthat)
library(Matrix)
library(stats)

suppressMessages(devtools::load_all(".", quiet = TRUE))
source(file.path("tests", "testthat", "helper-fixtures.R"))
source(file.path("tests", "testthat", "helper-log-fold-change.R"))

# One probe: run `expr`, print how it ended (value summary, error message)
# and every warning it raised.
.probe <- function(id, expr, summarize = NULL){
  warning_vec <- character(0)
  res <- withCallingHandlers(
    tryCatch(expr, error = function(e) e),
    warning = function(cnd){
      warning_vec <<- c(warning_vec, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    }
  )
  if(inherits(res, "error")){
    outcome <- paste0("ERROR: ", conditionMessage(res))
  } else if(is.null(summarize)){
    outcome <- "ran"
  } else {
    outcome <- paste0("ran: ", summarize(res))
  }
  cat("\n[", id, "] ", substr(outcome, 1, 300), "\n", sep = "")
  for(msg in unique(warning_vec)){
    cat("    warning: ", substr(msg, 1, 200), "\n", sep = "")
  }
  invisible(res)
}

.summarize_lfc <- function(res){
  paste0("NA lfc ", sum(is.na(res$log2fc_vec)), "/", length(res$log2fc_vec),
         ", median se ", signif(stats::median(res$log2fc_se_vec,
                                              na.rm = TRUE), 3),
         ", shift ", signif(res$shift, 3), " (", res$null_method, ")",
         ", tau2 ", signif(res$variance_coef[["tau2"]], 3),
         ", phi ", signif(res$variance_coef[["phi"]], 3),
         ", prior_df ", signif(res$prior_df, 3))
}

.run <- function(cohort, ...){
  do.call(.compute_log_fold_change,
          utils::modifyList(.lfc_args(cohort), list(...)))
}

base_cohort <- .lfc_cohort(num_donors = 12, num_cells = 30, num_genes = 200,
                           effect = 1)
base_res <- .probe("BASE", .run(base_cohort), .summarize_lfc)

# Dimension --------------------------------------------------------------------

big_cohort <- .lfc_cohort(num_donors = 40, num_cells = 50, num_genes = 5000)
time_val <- system.time(
  .probe("DIM-1 5000 genes x 40 donors", .run(big_cohort), .summarize_lfc)
)[["elapsed"]]
cat("    elapsed ", round(time_val, 1), " s\n", sep = "")

wide_cohort <- .lfc_cohort(num_donors = 300, num_cells = 10, num_genes = 500)
time_val <- system.time(
  .probe("DIM-2 300 donors", .run(wide_cohort), .summarize_lfc)
)[["elapsed"]]
cat("    elapsed ", round(time_val, 1), " s\n", sep = "")

# Dependency range: the centring from 50 genes on -------------------------------

for(num_genes in c(50, 100, 500, 2000)){
  shift_vec <- numeric(0)
  method_vec <- character(0)
  ratio_vec <- numeric(0)
  for(seed_number in seq_len(30)){
    cohort <- .lfc_cohort(num_genes = num_genes, seed_number = seed_number)
    res <- suppressWarnings(.run(cohort))
    shift_vec <- c(shift_vec, res$shift)
    method_vec <- c(method_vec, res$null_method)
    ratio_vec <- c(ratio_vec, res$shift /
                     stats::median(res$log2fc_se_vec, na.rm = TRUE))
  }
  cat("\n[RANGE ", num_genes, " null genes, 30 seeds] SD of shift / median SE ",
      signif(stats::sd(ratio_vec), 3), ", max |.| ",
      signif(max(abs(ratio_vec)), 3), "; methods: ",
      paste0(names(table(method_vec)), " ", table(method_vec),
             collapse = ", "), "\n", sep = "")
}

# Imbalance --------------------------------------------------------------------

## One donor with 100 times the cells of the others.
cohort <- .lfc_cohort(num_cells = 300, num_genes = 200)
keep_vec <- cohort$individual_vec == "d1" |
  (ave(seq_along(cohort$individual_vec), cohort$individual_vec,
       FUN = seq_along) <= 3)
sub_cohort <- cohort
for(name in c("dat", "covariates")){
  sub_cohort[[name]] <- cohort[[name]][keep_vec, , drop = FALSE]
}
sub_cohort$individual_vec <- cohort$individual_vec[keep_vec]
sub_cohort$case_control_vec <- cohort$case_control_vec[keep_vec]
.probe("IMB-1 one donor with 300 cells, the rest 3", .run(sub_cohort),
       .summarize_lfc)

## Two cases against 18 controls.
.probe("IMB-2 2 cases, 18 controls",
       .run(.lfc_cohort(num_donors = 20, num_case = 2)), .summarize_lfc)

## One donor whose expression is shifted by 3 nats on every gene.
cohort <- .lfc_cohort(num_genes = 200)
bool_d1 <- cohort$individual_vec == "d1"
cohort$dat[bool_d1, ] <- matrix(
  stats::rpois(sum(bool_d1) * 200,
               lambda = 20 * as.numeric(cohort$dat[bool_d1, ] + 0.1)),
  nrow = sum(bool_d1)
)
res <- .probe("IMB-3 one donor 20 times deeper on every gene", .run(cohort),
              .summarize_lfc)
if(!inherits(res, "error")){
  cat("    offsets: ", paste0(signif(res$offset_vec, 2), collapse = " "),
      "\n", sep = "")
}

# Alignment --------------------------------------------------------------------

set.seed(10)
perm_idx <- sample(nrow(base_cohort$dat))
perm_cohort <- base_cohort
perm_cohort$dat <- base_cohort$dat[perm_idx, ]
perm_cohort$covariates <- base_cohort$covariates[perm_idx, ]
perm_cohort$individual_vec <- base_cohort$individual_vec[perm_idx]
res <- .probe("ALIGN-1 cells permuted together", .run(perm_cohort))
cat("    max |diff lfc| ", max(abs(res$log2fc_uncentered_vec -
                                     base_res$log2fc_uncentered_vec)), "\n")

## Only the label vector permuted: the worker cannot know, unless names say so.
mis_cohort <- base_cohort
mis_cohort$individual_vec <- base_cohort$individual_vec[perm_idx]
.probe("ALIGN-2 unnamed individual_vec permuted alone", .run(mis_cohort),
       .summarize_lfc)
mis_cohort$individual_vec <- stats::setNames(
  as.character(base_cohort$individual_vec), rownames(base_cohort$dat)
)[perm_idx]
.probe("ALIGN-3 NAMED individual_vec permuted alone", .run(mis_cohort),
       .summarize_lfc)

## z_mat rows in another gene order.
.probe("ALIGN-4 z_mat rows reversed",
       .run(base_cohort, z_mat = base_cohort$z_mat[rev(seq_len(200)), ]))

# Missingness ------------------------------------------------------------------

na_cohort <- base_cohort
na_cohort$dat[5, 7] <- NA
.probe("MISS-1 NA count", .run(na_cohort), .summarize_lfc)
na_cohort <- base_cohort
na_cohort$covariates[5, "Age"] <- NA
.probe("MISS-2 NA donor-level covariate", .run(na_cohort), .summarize_lfc)
na_cohort <- base_cohort
na_cohort$covariates[5, "Log_UMI"] <- NA
.probe("MISS-3 NA Log_UMI", .run(na_cohort), .summarize_lfc)
na_cohort <- base_cohort
na_cohort$z_mat[7, "Age"] <- NA
.probe("MISS-4 NA fitted coefficient", .run(na_cohort), .summarize_lfc)
na_cohort <- base_cohort
na_cohort$dat[5, 7] <- Inf
.probe("MISS-5 Inf count", .run(na_cohort), .summarize_lfc)
na_cohort <- base_cohort
na_cohort$dat[5, 7] <- 2.5
.probe("MISS-6 non-integer count", .run(na_cohort), .summarize_lfc)

# Naming -----------------------------------------------------------------------

name_cohort <- base_cohort
colnames(name_cohort$dat)[2] <- colnames(name_cohort$dat)[1]
rownames(name_cohort$z_mat) <- colnames(name_cohort$dat)
res <- .probe("NAME-1 duplicated gene name (worker)", .run(name_cohort),
              .summarize_lfc)
if(!inherits(res, "error")){
  cat("    names duplicated in output: ",
      anyDuplicated(names(res$log2fc_vec)) > 0, "\n", sep = "")
}

name_cohort <- base_cohort
levels(name_cohort$individual_vec)[1:2] <- c("donor (1)", "NA")
name_cohort$case_individuals <- sub("^d1$", "donor (1)",
                                    name_cohort$case_individuals)
name_cohort$control_individuals <- sub("^d1$", "donor (1)",
                                       name_cohort$control_individuals)
name_cohort$case_individuals <- sub("^d2$", "NA", name_cohort$case_individuals)
name_cohort$control_individuals <- sub("^d2$", "NA",
                                       name_cohort$control_individuals)
res <- .probe("NAME-2 donors named `donor (1)` and `NA`", .run(name_cohort))
if(!inherits(res, "error")){
  cat("    max |diff lfc| ", max(abs(res$log2fc_uncentered_vec -
                                       base_res$log2fc_uncentered_vec)), "\n")
}

name_cohort <- base_cohort
name_cohort$individual_vec <- as.integer(base_cohort$individual_vec)
name_cohort$case_individuals <- which(
  levels(base_cohort$individual_vec) %in% base_cohort$case_individuals
)
name_cohort$control_individuals <- which(
  levels(base_cohort$individual_vec) %in% base_cohort$control_individuals
)
res <- .probe("NAME-3 integer individuals", .run(name_cohort))
if(!inherits(res, "error")){
  cat("    max |diff lfc| ", max(abs(res$log2fc_uncentered_vec -
                                       base_res$log2fc_uncentered_vec),
                                 na.rm = TRUE), "\n")
}

## A covariate whose name contains another's, and one named like the arm.
name_cohort <- base_cohort
name_cohort$covariates <- cbind(name_cohort$covariates,
                                Age2 = name_cohort$covariates[, "Age"]^2)
name_cohort$z_mat <- cbind(name_cohort$z_mat, Age2 = 0)
res <- .probe("NAME-4 covariates `Age` and `Age2`", .run(name_cohort))
if(!inherits(res, "error")) cat("    kept: ", res$design_kept, "\n")

# Storage ----------------------------------------------------------------------

storage_cohort <- base_cohort
storage.mode(storage_cohort$dat) <- "integer"
res <- .probe("STORE-1 integer matrix", .run(storage_cohort))
storage_cohort$dat <- methods::as(methods::as(base_cohort$dat * 1.0, "dMatrix"),
                                  "TsparseMatrix")
.probe("STORE-2 dgTMatrix", .run(storage_cohort))
storage_cohort$dat <- as.data.frame(base_cohort$dat)
.probe("STORE-3 data.frame counts", .run(storage_cohort))
storage_cohort <- base_cohort
storage_cohort$covariates <- as.data.frame(base_cohort$covariates)
.probe("STORE-4 data.frame covariates", .run(storage_cohort), .summarize_lfc)

# Options ----------------------------------------------------------------------

grid <- expand.grid(bool_covariates_as_library = c(TRUE, FALSE),
                    bool_library_includes_interept = c(TRUE, FALSE))
for(i in seq_len(nrow(grid))){
  .probe(paste0("OPT-1 covariates_as_library ",
                grid$bool_covariates_as_library[i], ", includes_intercept ",
                grid$bool_library_includes_interept[i]),
         .run(base_cohort,
              bool_covariates_as_library = grid$bool_covariates_as_library[i],
              bool_library_includes_interept =
                grid$bool_library_includes_interept[i]),
         .summarize_lfc)
}
for(block_size in c(1, 7, 1e6)){
  res <- .probe(paste0("OPT-2 block_size ", block_size),
                .run(base_cohort, block_size = block_size))
  cat("    max |diff lfc| ", max(abs(res$log2fc_uncentered_vec -
                                       base_res$log2fc_uncentered_vec)), "\n")
}
.probe("OPT-3 block_size 0", .run(base_cohort, block_size = 0))
.probe("OPT-4 block_size 2.5", .run(base_cohort, block_size = 2.5),
       .summarize_lfc)
for(verbose in c(0, 1, 2)){
  out_vec <- utils::capture.output(
    .probe(paste0("OPT-5 verbose ", verbose),
           .run(base_cohort, verbose = verbose))
  )
  cat(out_vec[nzchar(out_vec)][1], " | printed lines: ",
      sum(grepl("^\\[1\\]", out_vec)), "\n", sep = "")
}
.probe("OPT-6 library_size_variable absent from covariates",
       .run(base_cohort, library_size_variable = "nUMI"), .summarize_lfc)

## A cell-level covariate with a real coefficient, and the posterior setting
## that keeps it out of the library.
cell_cohort <- .lfc_cohort(num_genes = 200, bool_cell_covariate = TRUE,
                           effect = 1)
set.seed(10)
pct_coef_vec <- stats::rnorm(200, mean = 1, sd = 0.2)
case_cell <- cell_cohort$case_control_vec == 1
cell_cohort$covariates[, "Pct"] <- cell_cohort$covariates[, "Pct"] +
  0.5 * case_cell
cell_cohort$z_mat[, "Pct"] <- pct_coef_vec
set.seed(11)
cell_cohort$dat[] <- stats::rpois(
  length(cell_cohort$dat),
  lambda = as.numeric(.lfc_library_mat(cell_cohort) *
                        exp(cell_cohort$log_expression_mat[
                          as.integer(cell_cohort$individual_vec), ] -
                            rep(1, nrow(cell_cohort$dat)) %o%
                            cell_cohort$z_mat[, "Intercept"] -
                            cell_cohort$covariates[, "Age"] %o%
                            cell_cohort$z_mat[, "Age"]))
)
for(bool_library in c(TRUE, FALSE)){
  res <- .probe(paste0("OPT-7 cell-level covariate unbalanced between arms, ",
                       "covariates_as_library ", bool_library),
                .run(cell_cohort, bool_covariates_as_library = bool_library))
  if(!inherits(res, "error")){
    cat("    median (uncentred lfc - truth), null genes: ",
        signif(stats::median((res$log2fc_uncentered_vec -
                                cell_cohort$truth_vec / log(2))[11:200]), 3),
        "; centred: ",
        signif(stats::median((res$log2fc_vec -
                                cell_cohort$truth_vec / log(2))[11:200]), 3),
        "\n", sep = "")
  }
}

# Saturation -------------------------------------------------------------------

for(donor_sd in c(0, 0.05, 0.2, 1)){
  .probe(paste0("SAT-1 donor_sd ", donor_sd),
         .run(.lfc_cohort(num_genes = 300, donor_sd = donor_sd)),
         .summarize_lfc)
}
.probe("SAT-2 very deep (base 6 to 8)",
       .run(.lfc_cohort(num_genes = 300, base_range = c(6, 8))),
       .summarize_lfc)
.probe("SAT-3 very sparse (base -7 to -5)",
       .run(.lfc_cohort(num_genes = 300, base_range = c(-7, -5))),
       .summarize_lfc)

# Scale ------------------------------------------------------------------------

scale_cohort <- base_cohort
scale_cohort$covariates[, "Log_UMI"] <- base_cohort$covariates[, "Log_UMI"] +
  log(1e6)
res <- .probe("SCALE-1 library 1e6 times larger", .run(scale_cohort))
cat("    max |diff centred lfc| ",
    max(abs(res$log2fc_vec - base_res$log2fc_vec)), ", max rel diff se ",
    max(abs(res$log2fc_se_vec / base_res$log2fc_se_vec - 1)), "\n")
scale_cohort <- base_cohort
scale_cohort$covariates[, "Age"] <- 1e8 * base_cohort$covariates[, "Age"]
scale_cohort$z_mat[, "Age"] <- base_cohort$z_mat[, "Age"] / 1e8
res <- .probe("SCALE-2 Age in units 1e8 times smaller", .run(scale_cohort))
if(!inherits(res, "error")){
  cat("    max |diff lfc| ", max(abs(res$log2fc_uncentered_vec -
                                       base_res$log2fc_uncentered_vec)), "\n")
}
scale_cohort <- base_cohort
scale_cohort$z_mat[3, "Log_UMI"] <- 800
.probe("SCALE-3 one gene's Log_UMI coefficient 800", .run(scale_cohort),
       .summarize_lfc)
scale_cohort$z_mat[3, "Log_UMI"] <- -3000
.probe("SCALE-4 one gene's Log_UMI coefficient -3000", .run(scale_cohort),
       .summarize_lfc)

# Perturbation -----------------------------------------------------------------

set.seed(10)
pert_cohort <- base_cohort
pert_cohort$z_mat <- base_cohort$z_mat +
  1e-9 * stats::rnorm(length(base_cohort$z_mat))
res <- .probe("PERT-1 z_mat moved by 1e-9", .run(pert_cohort))
cat("    max |diff uncentred lfc| ",
    max(abs(res$log2fc_uncentered_vec - base_res$log2fc_uncentered_vec)),
    ", max rel diff se ",
    max(abs(res$log2fc_se_vec / base_res$log2fc_se_vec - 1)),
    ", diff shift ", abs(res$shift - base_res$shift), "\n")

# Degenerate sizes -------------------------------------------------------------

.probe("DEG-1 2 + 2 donors, no covariate (df 2)",
       .run(.lfc_cohort(num_donors = 4, bool_age = FALSE)), .summarize_lfc)
.probe("DEG-2 2 + 2 donors with Age (df 1)",
       .run(.lfc_cohort(num_donors = 4)), .summarize_lfc)
.probe("DEG-3 one cell per donor, min_cells 0",
       .run(.lfc_cohort(num_cells = 1), min_cells_per_individual = 0),
       .summarize_lfc)
.probe("DEG-4 exactly 10 genes", .run(.lfc_cohort(num_genes = 10)),
       .summarize_lfc)
dup_cohort <- .lfc_cohort(num_genes = 60)
dup_cohort$dat[] <- dup_cohort$dat[, 1]
dup_cohort$z_mat[] <- rep(dup_cohort$z_mat[1, ], each = 60)
.probe("DEG-5 every gene a copy of the first", .run(dup_cohort),
       .summarize_lfc)
zero_cohort <- base_cohort
zero_cohort$dat[zero_cohort$case_control_vec == 1, 20] <- 0
res <- .probe("DEG-6 a gene with no count in any case", .run(zero_cohort))
cat("    lfc ", signif(res$log2fc_vec[20], 3), ", se ",
    signif(res$log2fc_se_vec[20], 3), ", median se ",
    signif(stats::median(res$log2fc_se_vec), 3), "\n", sep = "")
one_cohort <- base_cohort
one_cohort$dat[, 21:200] <- 0
.probe("DEG-7 190 of 200 genes all zero (10 left)", .run(one_cohort),
       .summarize_lfc)

# The object level: eSVD(), eSVD_helper(), serialization, a stale object -------

seurat_obj <- .wide_seurat()
esvd_obj <- .wide_esvd_obj(bool_diet = FALSE)
diet_obj <- .wide_esvd_obj(bool_diet = TRUE)

## eSVD() under options(warn = 2): the warning of decision V3 is then an
## error raised inside the handler.
.probe("OBJ-1 eSVD() with a failing fold change under options(warn = 2)", {
  old_opt <- options(warn = 2)
  on.exit(options(old_opt))
  testthat::with_mocked_bindings(
    eSVD(batch_var_prefix = NULL, case_control_levels = c("0", "1"),
         case_control_var = "CC", categorical_vars = "Sex",
         id_var = "Individual", numerical_vars = "Age",
         seurat_obj = seurat_obj, k = 2, max_iter = 2),
    compute_log_fold_change = function(...) stop("planted"),
    .package = "eSVD2"
  )
})

## eSVD_helper() with all-zero genes and a failing fold change.
dat <- .wide_data()$dat
dat[, c(3, 17)] <- 0
zero_seurat <- .tiny_seurat(dat = dat,
                            covariate_df = .wide_data()$covariate_df,
                            individual_vec = .wide_data()$individual_vec)
res <- .probe("OBJ-2 eSVD_helper() with 2 all-zero genes, failing fold change",
              testthat::with_mocked_bindings(
                eSVD_helper(batch_var_prefix = NULL,
                            case_control_levels = c("0", "1"),
                            case_control_var = "CC", categorical_vars = "Sex",
                            id_var = "Individual", numerical_vars = "Age",
                            seurat_obj = zero_seurat, k = 2, max_iter = 2),
                compute_log_fold_change = function(...) stop("planted"),
                .package = "eSVD2"
              ))
if(!inherits(res, "error")){
  cat("    pair length ", length(res$log2fc_vec), " of ",
      length(res$teststat_vec), " genes; names match: ",
      identical(names(res$log2fc_vec), names(res$teststat_vec)), "\n",
      sep = "")
  .probe("OBJ-3 recompute_pvalue() on that object",
         recompute_pvalue(res, seurat_obj = zero_seurat, cap_multiplier = 5))
  .probe("OBJ-4 compute_log_fold_change() on that object, afterwards",
         compute_log_fold_change(res, seurat_obj = zero_seurat),
         function(obj) paste0("NA ", sum(is.na(obj$log2fc_vec))))
}

## A diet object with a Seurat object whose cells and genes are reordered,
## and one with a cell's covariate changed.
set.seed(10)
shuffled_seurat <- seurat_obj[sample(nrow(seurat_obj)),
                              sample(ncol(seurat_obj))]
res <- .probe("OBJ-5 diet object, Seurat cells and genes reordered",
              compute_log_fold_change(diet_obj, seurat_obj = shuffled_seurat))
if(!inherits(res, "error")){
  cat("    max |diff| from the stored pair ",
      max(abs(res$log2fc_vec - diet_obj$log2fc_vec)), "\n")
}
edited_seurat <- seurat_obj
edited_seurat$Age[1] <- edited_seurat$Age[1] + 1
.probe("OBJ-6 diet object, one cell's Age edited in the Seurat object",
       compute_log_fold_change(diet_obj, seurat_obj = edited_seurat))

## Serialization.
tmp_file <- tempfile(fileext = ".rds")
saveRDS(esvd_obj, tmp_file)
res <- .probe("OBJ-7 saveRDS / readRDS, then the fold change",
              compute_log_fold_change(readRDS(tmp_file)))
cat("    identical pair: ", identical(res$log2fc_vec, esvd_obj$log2fc_vec),
    "\n", sep = "")

## Duplicated gene names at the object level.
dup_obj <- esvd_obj
colnames(dup_obj$dat)[2] <- colnames(dup_obj$dat)[1]
.probe("OBJ-8 object whose `dat` has a duplicated gene name",
       compute_log_fold_change(dup_obj),
       function(obj) paste0("NA ", sum(is.na(obj$log2fc_vec))))
dup_dat <- .wide_data()$dat
colnames(dup_dat)[2] <- colnames(dup_dat)[1]
.probe("OBJ-9 initialize_esvd() on duplicated gene names",
       initialize_esvd(dat = dup_dat, covariates = esvd_obj$covariates,
                       case_control_variable = "CC_1", bool_intercept = TRUE,
                       k = 2, lambda = 0.1,
                       metadata_case_control = esvd_obj$covariates[, "CC_1"],
                       metadata_individual = esvd_obj$individual),
       function(obj) "no error")

## `seurat_obj` passed where the object has its own counts: documented as
## ignored. A wrong Seurat object must then change nothing.
res <- .probe("OBJ-10 full object with an unrelated `seurat_obj`",
              compute_log_fold_change(esvd_obj, seurat_obj = zero_seurat))
if(!inherits(res, "error")){
  cat("    identical pair: ", identical(res$log2fc_vec, esvd_obj$log2fc_vec),
      "\n", sep = "")
}
.probe("OBJ-11 `seurat_obj` that is not a Seurat object, full object",
       compute_log_fold_change(esvd_obj, seurat_obj = "a string"),
       function(obj) "no error")

## The method's extra arguments: `...` is unused, so a misspelled argument
## is swallowed.
.probe("OBJ-12 misspelled argument `seurat_object`",
       compute_log_fold_change(diet_obj, seurat_object = seurat_obj),
       function(obj) "no error")
.probe("OBJ-13 verbose = 1 and 2 on the method", {
  utils::capture.output(compute_log_fold_change(esvd_obj, verbose = 1))
  utils::capture.output(compute_log_fold_change(esvd_obj, verbose = 2))
})

## The fold change after the arms were recorded with another
## `min_cells_per_individual`, and an object from the stepwise pipeline that
## never ran the test step.
no_test_obj <- esvd_obj
no_test_obj$param$test_case_individuals <- NULL
.probe("OBJ-14 no test step recorded", compute_log_fold_change(no_test_obj))

## report_results() on a pair of the wrong length or without names.
bad_obj <- esvd_obj
bad_obj$log2fc_vec <- unname(bad_obj$log2fc_vec)
.probe("OBJ-15 report_results() with an unnamed log2fc_vec",
       report_results(bad_obj),
       function(df) paste0("NA logFC ", sum(is.na(df$logFC)), "/", nrow(df)))

# Second look at four results above --------------------------------------------

## OBJ-1 again without `.probe()`, whose handler muffles a warning before
## `options(warn = 2)` can turn it into an error.
old_opt <- options(warn = 2)
res <- tryCatch(
  testthat::with_mocked_bindings(
    eSVD(batch_var_prefix = NULL, case_control_levels = c("0", "1"),
         case_control_var = "CC", categorical_vars = "Sex",
         id_var = "Individual", numerical_vars = "Age",
         seurat_obj = seurat_obj, k = 2, max_iter = 100),
    compute_log_fold_change = function(...) stop("planted"),
    .package = "eSVD2"
  ),
  error = function(e) e
)
options(old_opt)
cat("\n[OBJ-1b eSVD(), failing fold change, options(warn = 2)] ",
    if(inherits(res, "error")){
      paste0("ERROR, no object: ", conditionMessage(res))
    } else "an object is returned", "\n", sep = "")

## SCALE-3 at plausible sizes: one gene, or 5% of the genes, whose fitted
## Log_UMI coefficient is off, and what that does to the OTHER genes.
for(setting in list(c(1, 3), c(1, 5), c(10, 3), c(10, 0))){
  scale_cohort <- base_cohort
  off_idx <- seq(21, length.out = setting[1])
  scale_cohort$z_mat[off_idx, "Log_UMI"] <- setting[2]
  res <- .probe(paste0("SCALE-5 ", setting[1], " gene(s) of 200 with Log_UMI ",
                       "coefficient ", setting[2]),
                .run(scale_cohort), .summarize_lfc)
  if(!inherits(res, "error")){
    other_idx <- setdiff(seq_len(200), off_idx)
    cat("    other genes: max |diff uncentred lfc| ",
        signif(max(abs(res$log2fc_uncentered_vec[other_idx] -
                         base_res$log2fc_uncentered_vec[other_idx])), 3),
        ", SE ratio to BASE: median ",
        signif(stats::median(res$log2fc_se_vec[other_idx] /
                               base_res$log2fc_se_vec[other_idx]), 3),
        ", range ",
        paste0(signif(range(res$log2fc_se_vec[other_idx] /
                              base_res$log2fc_se_vec[other_idx]), 3),
               collapse = " to "),
        "; off genes: lfc ",
        paste0(signif(utils::head(res$log2fc_vec[off_idx], 3), 3),
               collapse = " "), "\n", sep = "")
  }
}

## NAME-1 at the object level: the stage-by-stage pipeline on a count
## matrix with a duplicated gene name (eSVD() cannot get one from Seurat).
dup_dat <- .wide_data()$dat
colnames(dup_dat)[2] <- colnames(dup_dat)[1]
res <- .probe("OBJ-9b stage-by-stage pipeline, duplicated gene name", {
  obj <- initialize_esvd(dat = dup_dat, covariates = esvd_obj$covariates,
                         case_control_variable = "CC_1",
                         bool_intercept = TRUE, k = 2, lambda = 0.1,
                         metadata_case_control = esvd_obj$covariates[, "CC_1"],
                         metadata_individual = esvd_obj$individual)
  obj <- reparameterization_esvd_covariates(obj, fit_name = "fit_Init",
                                            omitted_variables = "Log_UMI")
  obj <- opt_esvd(obj, max_iter = 5, fit_name = "fit_First",
                  fit_previous = "fit_Init")
  obj <- estimate_nuisance(obj)
  obj <- compute_posterior(obj)
  obj <- compute_test_statistic(obj)
  obj <- compute_pvalue(obj)
  compute_log_fold_change(obj)
})
if(!inherits(res, "error")){
  cat("    pair: length ", length(res$log2fc_vec), ", NA ",
      sum(is.na(res$log2fc_vec)), ", duplicated names ",
      sum(duplicated(names(res$log2fc_vec))), "; first three: ",
      paste0(names(res$log2fc_vec)[1:3], " ",
             signif(res$log2fc_vec[1:3], 3), collapse = ", "), "\n", sep = "")
}

## The centring at 50 to 100 genes when the genes are NOT all null: 20% of
## the genes carry an effect of one sign. Is the shift then a bias?
for(num_genes in c(60, 200, 2000)){
  bias_vec <- numeric(0)
  for(seed_number in seq_len(20)){
    cohort <- .lfc_cohort(num_genes = num_genes, effect = 1,
                          num_effect = round(0.2 * num_genes),
                          seed_number = seed_number)
    res <- suppressWarnings(.run(cohort))
    null_idx <- which(cohort$truth_vec == 0)
    bias_vec <- c(bias_vec, stats::median(res$log2fc_vec[null_idx]) /
                    stats::median(res$log2fc_se_vec, na.rm = TRUE))
  }
  cat("\n[RANGE-2 ", num_genes, " genes, 20% with effect +1 nat, 20 seeds] ",
      "median centred lfc of the null genes, in median-SE units: mean ",
      signif(mean(bias_vec), 3), ", SD ", signif(stats::sd(bias_vec), 3),
      "\n", sep = "")
}
