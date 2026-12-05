suppressMessages(devtools::load_all(".", quiet = TRUE))
rule_env <- new.env(parent = globalenv())
sys.source("autoresearch_lfcse/notes/RULE_nov11_claude.R", envir = rule_env)
rule <- rule_env$report_lfc_se
try_it <- function(label, expr){
  res <- tryCatch(withCallingHandlers(expr, warning = function(w){
    cat("  [warning] ", conditionMessage(w), "\n"); invokeRestart("muffleWarning")}),
    error = function(e){cat("  [error] ", conditionMessage(e), "\n"); NULL})
  cat(label, ": ", if(is.null(res)) "ERROR" else paste0(
    "n=", nrow(res), " NA lfc=", sum(is.na(res$log2fc)), " NaN=", sum(is.nan(res$log2fc)),
    " nonfinite se=", sum(!is.finite(res$se)), " range se=",
    paste(signif(range(res$se, na.rm = TRUE), 3), collapse = ",")), "\n")
  invisible(res)
}
make_view <- function(num_donors = 12, cells = 30, p = 200, seed = 1, effect = 0){
  set.seed(seed)
  n <- num_donors * cells
  indiv <- rep(paste0("d", seq_len(num_donors)), each = cells)
  cc_d <- rep(c(0, 1), length.out = num_donors)
  cc <- rep(cc_d, each = cells)
  age_d <- stats::rnorm(num_donors); age <- rep(age_d, each = cells)
  depth <- stats::rnorm(n, sd = 0.3)
  base <- stats::runif(p, -2, 2)
  donor_eff <- matrix(stats::rnorm(num_donors * p, sd = 0.2), num_donors, p)
  lfc <- c(rep(effect, min(10, p)), rep(0, max(p - 10, 0)))
  eta <- outer(depth, rep(1, p)) + rep(1, n) %o% base + donor_eff[rep(seq_len(num_donors), each = cells), ] + outer(cc, lfc)
  dat <- matrix(stats::rpois(n * p, exp(eta)), n, p)
  colnames(dat) <- paste0("g", seq_len(p)); rownames(dat) <- paste0("c", seq_len(n))
  covariates <- cbind(Intercept = 1, CC_1 = cc, Age = age, Log_UMI = depth)
  rownames(covariates) <- rownames(dat)
  library_mat <- matrix(exp(depth), n, p, dimnames = dimnames(dat))
  list(dat = dat, library_mat = library_mat, covariates = covariates,
       individual_vec = factor(indiv), case_control_vec = cc, truth = lfc)
}
v <- make_view()
r0 <- try_it("baseline 12 donors x 200 genes", rule(v))

# A: permuted cells
set.seed(2); idx <- sample(nrow(v$dat)); vp <- v
vp$dat <- v$dat[idx, ]; vp$library_mat <- v$library_mat[idx, ]; vp$covariates <- v$covariates[idx, ]
vp$individual_vec <- v$individual_vec[idx]; vp$case_control_vec <- v$case_control_vec[idx]
rp <- try_it("A permuted cells", rule(vp)); cat("  max diff lfc:", max(abs(rp$log2fc - r0$log2fc)), " se:", max(abs(rp$se - r0$se)), "\n")

# B: factor with an unused level / donors named so sort order differs from appearance
vb <- v; vb$individual_vec <- factor(as.character(v$individual_vec), levels = c("zz_unused", rev(levels(v$individual_vec))))
rb <- try_it("B factor with unused level, reversed levels", rule(vb)); if(!is.null(rb)) cat("  max diff lfc:", max(abs(rb$log2fc - r0$log2fc)), "\n")

# C: arm swap
vc <- v; vc$case_control_vec <- 1 - v$case_control_vec; vc$covariates[, "CC_1"] <- 1 - v$covariates[, "CC_1"]
rc <- try_it("C arm swap", rule(vc)); cat("  max |lfc + lfc0|:", max(abs(rc$log2fc + r0$log2fc)), " max |se - se0|:", max(abs(rc$se - r0$se)), "\n")

# D: library rescaled by a constant
vd <- v; vd$library_mat <- 7 * v$library_mat
rd <- try_it("D library x 7", rule(vd)); cat("  max diff lfc:", max(abs(rd$log2fc - r0$log2fc)), " se:", max(abs(rd$se - r0$se)), "\n")

# E: all-zero gene
ve <- v; ve$dat[, 3] <- 0
re <- try_it("E one all-zero gene", rule(ve)); if(!is.null(re)) print(re[3, ])

cat("  E: genes other than g3, max rel change in se:", max(abs(re$se[-3] / r0$se[-3] - 1)), " in lfc:", max(abs(re$log2fc[-3] - r0$log2fc[-3])), "
")
# E2: nearly-all-zero gene (one count)
ve2 <- v; ve2$dat[, 3] <- 0; ve2$dat[5, 3] <- 1
re2 <- try_it("E2 gene with a single count", rule(ve2)); print(re2[3, ])
# F: few genes
for(p in c(3, 10, 30)){ vf <- make_view(p = p); try_it(paste0("F p=", p), rule(vf)) }

# G: saturated design: 4 donors, intercept + arm + age + (sex) -> residual_df small / zero
vg <- make_view(num_donors = 4); try_it("G 4 donors (df = 1)", rule(vg))
vg2 <- make_view(num_donors = 4); vg2$covariates <- cbind(vg2$covariates, Sex = rep(c(0, 0, 1, 1), each = 30)); try_it("G2 4 donors, df = 0", rule(vg2))

# H: one donor in an arm
vh <- make_view(num_donors = 6); vh$case_control_vec <- as.numeric(vh$individual_vec == "d1"); vh$covariates[, "CC_1"] <- vh$case_control_vec
try_it("H one case donor", rule(vh))

# I: numeric covariate constant within donor up to rounding
vi <- v; vi$covariates[, "Age"] <- v$covariates[, "Age"] + 1e-12 * stats::rnorm(nrow(v$dat))
ri <- try_it("I Age constant up to 1e-12", rule(vi)); cat("  max diff lfc vs baseline:", max(abs(ri$log2fc - r0$log2fc)), "\n")

# J: arm not constant within a donor
vj <- v; vj$case_control_vec[1] <- 1 - vj$case_control_vec[1]
rj <- try_it("J arm varies within donor d1 (cell 1 flipped)", rule(vj)); cat("  max diff lfc vs baseline:", max(abs(rj$log2fc - r0$log2fc)), "\n")

# K: sparse counts
vk <- v; vk$dat <- Matrix::Matrix(v$dat, sparse = TRUE)
try_it("K dgCMatrix dat", rule(vk))

# L: NA in individual / zero library
vl <- v; vl$library_mat[1:30, 5] <- 0
try_it("L a donor with zero summed library for one gene", rule(vl))

# M: donor with a single cell
keep <- c(1, 31:nrow(v$dat)); vm <- lapply(v[c("dat","library_mat","covariates")], function(m) m[keep, ])
vm$individual_vec <- v$individual_vec[keep]; vm$case_control_vec <- v$case_control_vec[keep]
try_it("M donor d1 with one cell", rule(vm))

# N: unnamed genes
vn <- v; colnames(vn$dat) <- NULL
rn <- try_it("N dat without colnames", rule(vn)); if(!is.null(rn)) print(dim(rn))

# O: effect recovery and z calibration, null and planted
vo <- make_view(num_donors = 20, p = 500, effect = 1, seed = 5)
ro <- try_it("O planted effect 1 nat on 10 genes", rule(vo))
cat("  mean log2fc planted:", mean(ro$log2fc[1:10]), " target:", 1 / log(2), " null z sd:", stats::sd(ro$log2fc[-(1:10)] / ro$se[-(1:10)]), "\n")

# P: a second call gives the same answer (no RNG) and leaves .Random.seed alone
set.seed(99); s1 <- .Random.seed; r1 <- rule(v); cat("P RNG untouched:", identical(s1, .Random.seed), " identical rerun:", identical(r1, r0), "\n")
