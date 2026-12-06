context("Test initialize_esvd, negative counts")

# D1a of additional_context/test-plan_2026-12-04_donor-wls.md. Drafted by
# Claude; not yet reviewed. Beside test_initialization.R, which is left as
# it is.

## D1 (decision D1). The reported log fold change takes log(y + 1/2) of a
## donor's summed count, which is `NaN` for a sum below -1/2, and no
## function in `R/` asserts that counts are non-negative. Kevin's decision:
## the most upstream function asserts it once and nothing downstream checks
## again. That function is `initialize_esvd()`, the first step of the
## stepwise pipeline and the step `eSVD()` (and so `eSVD_helper()`) calls
## before any fitting. The message gives the number of negative entries;
## on a `dgCMatrix` the check reads `dat@x` and does not densify.
test_that("D1a: initialize_esvd() refuses negative counts, dense and sparse", {
  dat_list <- .tiny_data()
  covariates <- .tiny_covariates()
  run_init <- function(dat){
    initialize_esvd(dat = dat,
                    covariates = covariates,
                    metadata_individual = dat_list$individual_vec,
                    bool_intercept = TRUE,
                    case_control_variable = "CC_1",
                    k = 2,
                    lambda = 0.1,
                    metadata_case_control = covariates[, "CC_1"],
                    verbose = 0)
  }

  grid <- expand.grid(storage = c("dense", "sparse"),
                      num_negative = c(1, 3),
                      stringsAsFactors = FALSE)
  for(i in seq_len(nrow(grid))){
    label <- paste0(grid$storage[i], ", ", grid$num_negative[i],
                    " negative")
    dat <- .tiny_counts() * 1.0
    dat[cbind(c(4, 50, 97)[seq_len(grid$num_negative[i])],
              c(2, 9, 15)[seq_len(grid$num_negative[i])])] <- -1
    if(grid$storage[i] == "sparse"){
      dat <- methods::as(methods::as(dat, "dMatrix"), "CsparseMatrix")
    }

    expect_error(suppressWarnings(run_init(dat)), regexp = "negative",
                 info = label)
    expect_error(suppressWarnings(run_init(dat)),
                 regexp = paste0("\\b", grid$num_negative[i], "\\b"),
                 info = label)
  }
})
