# Unit-test gap assessment — porting `donor_wls@esvd_nofloor` into `R/` (2026-12-04)

**Scope.** The reported log2 fold change and its standard error, as the rule
`donor_wls` of the first autoresearch loop
(`autoresearch_lfcse/notes/RULE_nov11_claude.R`, called "the rule file"
below) run on the fitted library without the posterior's floor (the variant
`esvd_nofloor`, built in
`additional_context/2026-11-16_green/03_apply-rules_claude.R`,
`.make_library()`). Covered: the function to be written, its helpers, and its
wiring into `eSVD()`, `eSVD_helper()`, `recompute_pvalue()` and
`report_results()`. Excluded: the p-value pipeline (unchanged; its tests
stand), the rules that were not chosen (`raw`, `state_adjusted`,
`embed_prior`, `gap_trend`), and the rule's statistical merit, which the
autoresearch reports settle and no unit test re-opens.

**The function does not exist in `R/` yet.** This plan is therefore written
ahead of the code: each section states the *proposed contract* and then the
tests against it. Every `[verified]` tag below is a run against the rule
file, sourced unedited into its own environment, on 2026-12-04; the script is
`additional_context/test-plan_2026-12-04_donor-wls_probe_claude.R`. Names of
functions to be written are proposals (A1); they are spelled as proposed so
the bullets can be read.

**Governing principle.** These tests verify that the code faithfully
implements the estimator the maintainer intends. They never change the
estimator's statistical goal. A bullet that would require deciding new
behaviour is tagged [DECISION]; one whose intent cannot be read from this repo
or any repo that calls it is tagged [?].

**How to use this file.** Every bullet has an ID. Delete or edit freely, then
say which IDs to implement. Answer a [DECISION] or [?] in place as
`[[kevin: ...]]`. Bullets tagged [verified: ...] were run on 2026-12-04;
everything else is read from source.

**Baseline:** before the deletion of the old logFC/SE code (commit `8838937`):
28 test files, 298 tests / 2110 expectations passing, 0 failing, 0 skipped.
After the deletion (working tree of `kevin`, uncommitted): 27 test files,
278 tests / 1672 expectations passing, 0 failing, 0 skipped
(`NOT_CRAN=true`, `devtools::test()`). `R CMD check --as-cran` after the
deletion: 0 errors, 0 warnings, 3 NOTEs (new submission; the top-level
folder `figure` and `README.md` / `NEWS.md` not checkable without pandoc on
the path; HTML Tidy too old), none from the deletion. R 4.5.1.

**Review passes.** Pass 1, 2026-12-05: Kevin's answers are in
`additional_context/2026-12-05_test-plan-donor-wls_decisions_round1.txt` and
are folded in below, each quoted verbatim as `[[kevin: ...]]` beside a
`✅ RESOLVED` line that states what the answer costs elsewhere. Four of the
answers asked for an explanation (L7, G4, W4, M2); those bullets are
rewritten in full, with formulas. The numbers tagged
`[verified, 2026-12-05]` come from a second probe of the rule file,
`additional_context/test-plan_2026-12-04_donor-wls_probe2_claude.R`. After
this pass 36 items are resolved (A5 and C3 in part) and the open ones are
listed with a recommended answer each in § Open questions. A follow-up in
conversation the same day settled Q1 (the vectors keep the names
`log2fc_vec` and `log2fc_se_vec`; objects saved by 1.2.0 are of no
concern) and asked for concrete recommendations on Q2, Q3 (which is C3's
count) and Q4, now written out there; it also surfaced Q11. Open after pass 1:
Q2 to Q11, ten questions.

Pass 2, 2026-12-05: Kevin's answers to Q2 to Q11 are in
`additional_context/2026-12-05_test-plan-donor-wls_decisions_round2.txt`
and are folded in below, each quoted verbatim under its question in
§ Open questions and resolved again, with its costs, at the bullet it
unblocks. Eight take the recommendation (Q2 to Q8, Q11). Two do not: Q9
(R1 is skipped under `R CMD check`; no copy of the rule file ships) and
Q10 (a tested donor whose cells disagree with its recorded arm is an
error naming the donor, which supersedes the pass-1 answer to P4). One
test is new, X12 (from Q11). **No question is open.** The plan waits
only for Kevin to say which IDs to implement; Phase 3 starts in a fresh
session. Three readings made while folding pass 2 in were confirmed by
Kevin in conversation the same day: Q3's table is the contract in full,
its last row included (`[[kevin: Q3: Yes, you are correct.]]`); Q10's
error also covers a donor in both recorded vectors (`[[kevin: Q10: yes,
this is good.]]`); G4's warning is raised once, by the port, and not by
the up-front check of `eSVD()` (`[[kevin: Q11: Yes, this is good.]]`).
Kevin also asked what R1 is meant to test; the explanation is under R1,
and after reading it he kept Q9(b) (`[[kevin: Let's keep (b).]]`).

**A standing instruction from pass 1.** `[[kevin: Please make sure the new
version of the eSVD package will not store the Wald p-value anywhere. We
only want the posterior-based p-value.]]` No Wald p-value, Wald statistic
or moderated t is stored on the object, returned by any exported function,
or printed by `report_results()`. Today `grep -i wald R/` returns nothing;
X11 keeps it so.

---

## The estimator in formulas, as decided after pass 1

This section restates the whole rule with the decisions of pass 1 applied,
so that every bullet below can be read against one notation. Where a step
departs from the rule file the decision's ID is given; everything else is
the rule file unchanged.

**Inputs.** Cells $i = 1, \dots, n$; genes $g = 1, \dots, p$. Counts
$A_{ig} \ge 0$. The covariate matrix $C$ (cells by covariates) and the
fitted coefficients $Z$ (genes by covariates) of the eSVD fit. The donor
$d(i)$ of each cell. The tested donors are the two recorded vectors
`param$test_case_individuals` and `param$test_control_individuals` (A8);
there are $N$ of them, donor $d$ has arm $a_d = 1$ (case) or $0$
(control) according to the vector it is in, and its cells are $I_d$. Cells
of any other donor are not used.

**Step 1, the unfloored library.** Let $\mathcal{L}$ be the set of library
columns chosen by the package's one existing rule,
`.nuisance_library_idx()`, read at the settings recorded on the object
(L1): the library-size column always; the intercept when
`nuisance_bool_library_includes_interept` is `TRUE`; every other column
except the case-control one when `posterior_bool_covariates_as_library` is
`TRUE`. Then

$$L_{ig} = \exp\Big(\sum_{c \in \mathcal{L}} C_{ic} Z_{gc}\Big),$$

with no floor (the posterior floors this at `library_min = 0.1`; the port
does not).

**Step 2, donor summaries.**

$$y_{dg} = \sum_{i \in I_d} A_{ig}, \qquad
  L_{dg} = \sum_{i \in I_d} L_{ig}, \qquad
  \ell_{dg} = \log\frac{y_{dg} + 1/2}{L_{dg}}.$$

The half count keeps $\ell_{dg}$ finite for a donor with no count (D2).

**The analysed genes (P1, P2, C4).** $\mathcal{G} = \{g : \sum_d y_{dg} >
0\}$, with $G = |\mathcal{G}|$. A gene outside $\mathcal{G}$ enters no
formula below; its two outputs are written as `NA` after everything else
is computed. The function stops when $G < 10$ (P6).

**Step 3, the donor-level design.** $D$ is $N \times q$ with columns: the
constant, the arm $a_d$, then every column of $C$ that is constant within
each tested donor up to a relative tolerance (P3), less the columns
dropped as dependent (G4). $q$ is the number of columns kept, and
$\nu = N - q$ are the residual degrees of freedom; the function stops when
$\nu < 1$ (P7). Write $H = D (D^\top D)^{-1} D^\top$ for the projection on
the columns of $D$.

**Step 4, donor offsets.** With $R = (I - H)\,\ell$ the least-squares
residuals (donors by genes),

$$m_d = \mathrm{median}_{g \in \mathcal{G}} \, R_{dg}, \qquad
  \tilde\ell_{dg} = \ell_{dg} - m_d, \qquad
  F = H \tilde\ell, \qquad \tilde R = \tilde\ell - F.$$

$m_d$ is one number per donor, an offset common to all its genes (depth
that the library missed). W4 explains what this step does to the fold
change.

**Step 5, the variance model.** The fitted expected count of donor $d$ for
gene $g$ is $\mu_{dg} = \exp(F_{dg})\, L_{dg}$. A log donor mean is
modelled as varying by a donor term plus a sampling term:

$$\mathrm{Var}(\tilde\ell_{dg}) = \tau^2 + \frac{\phi}{\mu_{dg}}.$$

$(\tau^2, \phi)$ are fitted by one simple linear regression, over all
donors and all $g \in \mathcal{G}$ (P2), of the rescaled squared residuals
$s_{dg} = \tilde R_{dg}^2 \cdot N / \nu$ on $u_{dg} = 1/\mu_{dg}$:

$$\hat\phi = \frac{\mathrm{cov}(s, u)}{\mathrm{var}(u)},
  \qquad \hat\tau^2 = \bar s - \hat\phi\, \bar u,$$

each then replaced by $\max(\cdot, 0)$. The factor $N/\nu$ makes $s$
unbiased for the variance on average over donors, because a least-squares
residual has variance $\sigma^2 (1 - H_{dd})$ and the $H_{dd}$ average to
$q/N$ (W7). The function stops when both constants are zero (W6). The
weights are $w_{dg} = 1 / (\hat\tau^2 + \hat\phi\, u_{dg})$.

**Step 6, weighted least squares, gene by gene.** With
$W_g = \mathrm{diag}(w_{1g}, \dots, w_{Ng})$,

$$\hat\beta_g = (D^\top W_g D)^{-1} D^\top W_g\, \tilde\ell_{\cdot g},
  \qquad b_g = \hat\beta_{g,\text{arm}},
  \qquad a_g = \big[(D^\top W_g D)^{-1}\big]_{\text{arm},\text{arm}},$$

$$S_g = \frac{1}{\nu} \sum_d w_{dg}
        \big(\tilde\ell_{dg} - D_{d\cdot}\, \hat\beta_g\big)^2 .$$

If the weights were exactly the inverse variances, $S_g$ would have mean 1
and $a_g$ would be the variance of $b_g$; $S_g$ measures how far gene $g$
departs from the pooled variance model, and $a_g S_g$ is the usual
weighted-regression variance of $b_g$.

**Step 7, moderation of $S_g$** (Smyth 2004). Let
$x_g = \frac{1}{N} \sum_d F_{dg}$ be the gene's level, $t(\cdot)$ the
smoothing spline of $\log S_g$ on $x_g$ over the genes of $\mathcal{G}$
with $0 < S_g < \infty$, $\psi$ the digamma and $\psi'$ the trigamma
function. If $S_g = \sigma_g^2 \chi^2_\nu / \nu$, then $\log S_g$ has mean
$\log \sigma_g^2 + \psi(\nu/2) - \log(\nu/2)$ and variance $\psi'(\nu/2)$.
The spread of $\log S_g$ around the trend beyond that sampling variance is

$$e = \frac{1}{G'} \sum_g \big(\log S_g - t(x_g)\big)^2 - \psi'(\nu/2).$$

If $e \le 0$ every gene takes the trend:
$\tilde S_g = \exp\{t(x_g) - \psi(\nu/2) + \log(\nu/2)\}$. Otherwise the
prior degrees of freedom $d_0$ solve $\psi'(d_0/2) = e$ (M1, M2), the prior
variance is
$s_{0g}^2 = \exp\{t(x_g) - \psi(\nu/2) + \log(\nu/2) + \psi(d_0/2) -
\log(d_0/2)\}$, and

$$\tilde S_g = \frac{d_0\, s_{0g}^2 + \nu\, S_g}{d_0 + \nu}.$$

**Step 8, the uncentred pair, in log2 units.**

$$\widehat{\mathrm{lfc}}_g = \frac{b_g}{\ln 2}, \qquad
  \mathrm{se}_g = \frac{\sqrt{a_g\, \tilde S_g}}{\ln 2}.$$

A gene whose $\mathrm{se}_g$ is not finite leaves $\mathcal{G}$ here (M6).

**Step 9, centring.** $z_g = \widehat{\mathrm{lfc}}_g / \mathrm{se}_g$
for $g \in \mathcal{G}$; $\delta_0$ is the mean of the empirical null that
`multtest()` fits to these $z_g$; and the reported pair is

$$\mathrm{log2fc}_g = \widehat{\mathrm{lfc}}_g - \delta_0 \cdot
  \mathrm{median}_{g \in \mathcal{G}} \, \mathrm{se}_g, \qquad
  \mathrm{se}_g \text{ unchanged}.$$

The median is over the same genes the null was fitted to (C4). Below a
count of 50 analysed genes there is no centring and the shift is 0 (C3,
Q3; the behaviour at every gene count is tabulated under Q3).
`multtest()`'s warning is not suppressed (P11).

**What is stored.** Two named numeric vectors, `log2fc_vec` and
`log2fc_se_vec` (A5, Q1), one entry per gene in the order of
`teststat_vec`, `NA_real_` for every gene outside $\mathcal{G}$ (Q4).
Four entries in `param` accompany them (Q2): `log2fc_shift`,
`log2fc_null_method`, `log2fc_design_kept` and `log2fc_design_dropped`.
Nothing else is stored, and no p-value of any kind is derived from the
pair (A6).

**What the pair estimates (R4).** $b_g$ is the arm coefficient of a
regression of *log* donor expression, so it estimates the difference
between arms of the mean log donor expression, adjusted for the
donor-level covariates. This is not the log ratio of the arms' mean
expression. If the log expression of a donor in arm $a$ is
$N(m_a, s_a^2)$, the port estimates $m_1 - m_0$, while

$$\log \frac{E[\text{expression} \mid \text{case}]}
            {E[\text{expression} \mid \text{control}]}
  = (m_1 - m_0) + \frac{s_1^2 - s_0^2}{2},$$

and the two agree only when the arms have the same donor-to-donor variance
on the log scale. The package's p-value is a different object again: it
comes from the Gamma-Poisson posterior and a Welch statistic on posterior
means, so `log2fc / se` is not the statistic behind `pvalue`, and the
documentation says so (A6).

---

## §0 — Blocking prerequisites and defects found

What the deletion left behind, then what the rule file does on inputs the
banks never gave it. None of the P items is a fault of the autoresearch
result; each is a place where research code met only friendly input.

### What was removed on 2026-12-04, and what it took with it

- **P0.** Removed: `compute_log_fold_change()`, `.compute_log2_fold_change()`,
  the stored `log2fc_vec`, `log2fc_se_vec`, `case_var`, `control_var`, and
  `tests/testthat/test_compute_log_fold_change.R` (T-LFC-01 to -19).
  `report_results()` keeps `logFC` and `logFC_se` as `NA` placeholders.
  Coverage that went with the file and was **not** about the fold change:
  - T-LFC-19, a rerun of the test step on a changed cohort refreshes
    `param$test_case_individuals` / `test_control_individuals`. Nothing else
    asserts it. Re-covered by X6.
  - T-LFC-13, both `eSVD()` paths and `eSVD_helper()` carry the same per-gene
    vectors. Re-covered for the new vectors by X1 to X3.
  - T-LFC-10, the matrix path and the per-gene path agree: still covered for
    `teststat_vec`, `case_mean`, `control_mean` by
    `test_compute_test_per_gene.R`.
  - **Blast radius.** `autoresearch_lfcse*/harness/generator_claude.R`
    (`.slim_cohort()`), the three `03_apply-rules_claude.R` scripts and the
    `stored` / `null_rescaled` / `deshrunk` candidate rules read
    `esvd_obj$log2fc_vec` and `log2fc_se_vec`. They are studies of 1.2.0 fits
    and still run on saved 1.2.0 objects; a bank rebuilt with the new package
    would give `NA` for the `stored` rule. `vignettes/articles/asd.Rmd` lost
    its standard-error section and two figures; its volcano chunks
    (`eval = FALSE`) read `result_df$logFC`, now `NA`.
    `vignettes/articles/asd.html` and `vignettes/eSVD2.html` are stale
    renders (both `.Rbuildignore`d).

### Defects of the rule file as package code

- **P1. [DECISION]** A gene with no count in any donor gets a finite fold
  change and the smallest standard error of the cohort. The half count makes
  every donor's `l = log(0.5 / L)`, the regression fits those, and the
  moderated variance is small. Current behaviour: no `NA`, no warning.
  Options: (a) `NA` in both columns for a gene with no count, and leave it
  out of the variance model, the moderation and the centring; (b) leave it.
  Recommend (a): `eSVD_helper()` already removes all-zero genes before the
  fit, but `eSVD()` and the stepwise pipeline do not.
  - **[verified: fails]** 12 donors, 200 genes, gene 3 set to zero: gene 3
    returns `log2fc = -0.072`, `se = 0.052` (the other genes' SE range from
    0.19 to 0.41).
  - `[[kevin: Let's go with the recommendation: "(a) NA in both columns for
    a gene with no count, and leave it out of the variance model, the
    moderation and the centring"]]`
  - ✅ RESOLVED (P1): (a). "No count" means $\sum_d y_{dg} = 0$ over the
    *tested* donors, the set $\mathcal{G}$ of the formulas above; a gene
    with counts only in cells of untested donors is also `NA`. Cost: the
    gene must also be left out of the donor offsets $m_d$ of step 4, which
    the quoted sentence does not list, or P2's test cannot pass (the
    median over genes would still see it). Cost: `log2fc` and `se` are
    `NA` for the same genes, which R8 asserts. The predicate is the
    existing `.which_all_zero()` applied to the donor sums.
- **P2. [DECISION]** One all-zero gene moves every other gene's answer,
  because the variance model `tau^2 + phi / mu` is fitted to all donors and
  genes together and the centring uses every gene's `z`. Current behaviour:
  silent. This is the pitfall *removing a degenerate feature changes the fit
  of the others*; it follows from P1(a) that the gene leaves the pooled
  steps, and the test is that the other genes' output does not depend on its
  presence.
  - **[verified: fails]** same input as P1: the other 199 genes' SE change by
    up to 13% and their `log2fc` by up to 0.069.
  - `[[kevin: When we fit the variance model tau^2 + phi / mu, please do
    not use any gene that's all-zero]]`
  - ✅ RESOLVED (P2): the regression of $s_{dg}$ on $1/\mu_{dg}$ that gives
    $(\hat\tau^2, \hat\phi)$ runs over $g \in \mathcal{G}$ only. With P1
    the same holds for the offsets, the spline, the prior degrees of
    freedom, the null fit and the median SE. The test: the output for the
    other genes is identical (1e-10) with and without an all-zero gene
    appended, at any column position.
- **P3. [DECISION]** A numeric covariate that is constant within donors only
  up to rounding is dropped from the donor-level design without a word.
  `.donor_design()` keeps a column when `all(col == col[first cell of the
  donor])`, an exact comparison of doubles. Current behaviour: the column
  stays in the library and leaves the design. Options: (a) compare with a
  relative tolerance; (b) decide "donor-level" from the donor-level range
  being zero within `sqrt(.Machine$double.eps)` of the column's scale;
  (c) take the donor-level covariates as an argument. Recommend (a), and
  record which columns entered the design in `param`.
  - **[verified: fails]** adding `1e-12 * rnorm` to `Age` changes `log2fc` by
    up to 0.096.
  - `[[kevin: Let's go with the recommendation: "(a) compare with a
    relative tolerance"]]`
  - ✅ RESOLVED (P3): (a). The rule I will implement, stated so it can be
    corrected: column $c$ is donor-level when
    $\max_i |C_{ic} - \bar C_{d(i),c}| \le \epsilon \cdot \max_i |C_{ic}|$,
    with $\bar C_{d,c}$ the mean of the column over the cells of donor $d$,
    $\epsilon$ = `sqrt(.Machine$double.eps)` (about 1.5e-8), and the
    maxima over the cells of tested donors. The donor's value in $D$ is
    that mean, not the first cell's. Cost: the second half of the
    recommendation, recording which columns entered the design in
    `param`, depends on A5, which stores no list; see Q2.
  - ✅ RESOLVED (Q2, pass 2): the columns are recorded, as
    `param$log2fc_design_kept`.
- **P4. [DECISION]** The arm of a donor is read from the donor's first cell
  (`case_control_vec[match(donor, individual)]`). A donor whose cells
  disagree is assigned silently. Current behaviour: no check. The package
  already records `param$test_case_individuals` and
  `test_control_individuals`. Recommend: the port takes the arm from those
  (so the fold change and the test use one cohort) and stops if a tested
  donor's cells disagree with them.
  - **[verified: fails]** flipping the arm of one cell (the first of donor
    `d1`) moves the donor to the other arm; `log2fc` changes by up to 2.36,
    no warning.
  - `[[kevin: We can stick with "Current behaviour: no check. "]]`
  - ✅ RESOLVED (P4), read together with A8: no check that a donor's cells
    agree on the arm. A8 still takes each donor's arm from the two
    recorded vectors, so the first cell no longer decides it and the
    reproduction above cannot occur in the port: a cell whose
    `case_control` entry disagrees with its donor's recorded arm is
    summed into that donor without a message. Cost: G6 (the error naming
    the donor) is withdrawn. The two answers pull slightly apart (A8's
    quoted recommendation names P4's check), so the reading is Q10.
  - **Superseded in pass 2 by Q10.** `[[kevin: Actually, let's go with
    "The alternative is P4's original recommendation, an error naming the
    donor.". I think this is safer, and the check shouldn't take too much
    time.]]`
  - ✅ RESOLVED (P4, through Q10): the check is made, and the "no check"
    of pass 1 no longer holds. The port takes each donor's arm from the
    two recorded vectors (A8, unchanged) and stops when any cell of a
    tested donor has a `case_control` entry that disagrees with that
    donor's recorded arm, or when a donor is in both recorded vectors.
    The message names the donors (the first five, and their count). G6
    is the error again. What the check can catch, read from source on
    2026-12-05: `eSVD()` (`R/eSVD.R`, an error naming the donors) and
    `compute_test_statistic.eSVD()` (a bare `stopifnot()`) both derive
    the two vectors from the cells and already refuse a donor whose
    cells are in both arms. So a disagreement reaches the port only when
    `case_control` or `individual` on the object was changed after the
    test step recorded the vectors: the check guards against a stale
    record, and the remedy the message gives is to rerun the test step
    (X6). Cost: one comparison of two vectors of length $n$, no pass
    over the counts.
- **P5. [DECISION]** Sparse counts are refused with `'x' must be numeric`
  (`rowsum()` has no method for a `dgCMatrix`). An `eSVD` object stores `dat`
  as a `dgCMatrix`, so the rule as written cannot be called on one; the
  studies called `as.matrix()` first. Options: (a) donor sums by a sparse
  indicator product (`Matrix::crossprod` with a donors x cells indicator),
  never densifying `dat`; (b) `as.matrix()`. Recommend (a): the counts are
  the one cells x genes object the diet path was written to avoid copying.
  The library matrix `exp(C Z')` is dense cells x genes in the rule file;
  the port should sum it donor by donor in blocks (see L3).
  - **[verified: fails]** `Matrix::Matrix(dat, sparse = TRUE)` gives the
    error above.
  - `[[kevin: Let's go with the recommendation: "(a) donor sums by a sparse
    indicator product (Matrix::crossprod with a donors x cells indicator),
    never densifying dat"]]`
  - ✅ RESOLVED (P5): (a). With $M$ the cells by donors indicator
    ($M_{id} = 1$ when cell $i$ belongs to tested donor $d$),
    $y = M^\top A$ is computed sparse and only the donors by genes result
    is dense. Cells of untested donors have an all-zero row of $M$, which
    is how A8 leaves them out. The library is summed the same way in
    blocks of cells (L3). Tests: S1, S2, L3.
- **P6. [DECISION]** Fewer than four genes with distinct mean fitted values
  stops inside `stats::smooth.spline()` with "need at least four unique 'x'
  values". Options: (a) below a stated number of genes skip the trend and
  moderate toward a constant; (b) stop with a message that names the gene
  count. Recommend (b) at fewer than 10 genes, since `multtest()` is not
  usable there either (C3).
  - **[verified: fails]** 3 genes: the error above. 10 and 30 genes run.
  - `[[kevin: Let's go with the recommendation: "(b) stop with a message
    that names the gene count"]]`
  - ✅ RESOLVED (P6): (b), at $G < 10$, where $G$ counts the analysed genes
    $\mathcal{G}$ and not the columns of `dat` (a 12-gene object with
    three all-zero genes stops). Cost: with C3 there are now three
    regimes by gene count, and the test of each boundary is needed:
    $G < 10$ stops; $10 \le G <$ the centring count runs without
    centring and warns; above it the full rule runs.
- **P7. [DECISION]** No residual degrees of freedom (donors equal to the
  rank of the design) stops with "'tol' must be strictly positive and
  finite", raised from the spline on `NaN` variances. One degree of freedom
  runs and returns SEs up to 3.0. Recommend: stop before any fitting when
  `num_donors - rank(D) < 1`, naming both numbers; `[?]` whether a minimum
  above 1 is wanted (the test statistic asks for two donors per arm, which
  with covariates in `D` does not guarantee it).
  - **[verified: fails]** 4 donors with intercept, arm, age, sex: the error
    above.
  - `[[kevin: Let's go with the recommendation: "Recommend: stop before any
    fitting when num_donors - rank(D) < 1, naming both numbers"]]`
  - ✅ RESOLVED (P7): stop when $\nu = N - q < 1$. The quoted text settles
    the `[?]` too: the minimum is 1 and no larger. Cost: at $\nu = 1$ or
    $2$ the function returns numbers that are valid and very noisy
    (probe: SE up to 3.0 at one degree of freedom), with no warning;
    $q$ is counted after G4 has dropped dependent columns, so a dropped
    column can be what lets a small cohort through.
- **P8. [DECISION]** One donor in an arm returns finite numbers with no
  warning, where `.check_cohort_is_testable()` stops the test statistic.
  Recommend: the port calls the same check, so the cohort that is refused a
  p-value is refused a fold change (pitfall *one predicate per definition*).
  - **[verified: fails]** one case donor against five controls: 200 finite
    rows, SE from 0.29 to 2.26.
  - `[[kevin: Let's go with the recommendation: "Recommend: the port calls
    the same check, so the cohort that is refused a p-value is refused a
    fold change"]]`
  - ✅ RESOLVED (P8): the port calls `.check_cohort_is_testable()` with the
    recorded `test_min_cells_per_individual`. Cost: a donor under the
    cell minimum stops the fold change as it stops the test, and
    `min_cells_per_individual = 0` remains the way through for both.
- **P9. [DECISION]** Counts without column names stop in `data.frame()` with
  "arguments imply differing number of rows: 0, 200". An `eSVD` object
  always has gene names (`.check_fit_is_named()`), so this is reachable only
  through a matrix method. Recommend: no matrix method is exported (A2), and
  the internal function asserts named columns.
  - **[verified: fails]** `colnames(dat) <- NULL`: the error above.
  - `[[kevin: Let's go with the the recommendation: "Recommend: no matrix
    method is exported (A2), and the internal function asserts named
    columns."]]`
  - ✅ RESOLVED (P9): as quoted.
- **P10. [DECISION]** A donor whose summed library is zero for a gene stops
  in the spline with the same "'tol'" message as P7. The unfloored library
  is `exp()` of a finite number and cannot be zero unless it underflows
  (linear predictor below about -745). Recommend: assert `all(library_sum >
  0)` and finite, with a message naming the gene and donor.
  - **[verified: fails]** library set to 0 for one donor and gene.
  - `[[kevin: Let's go with the recommendation: "Recommend: assert
    all(library_sum > 0) and finite, with a message naming the gene and
    donor."]]`
  - ✅ RESOLVED (P10): as quoted; the message names the first offending
    gene and donor and the count of offending entries. The assertion is
    over all genes, the all-zero ones included, since a zero or infinite
    library is a fault of the fit and not of the gene's counts.
- **P11. [DECISION]** `suppressWarnings(eSVD2::multtest(...))` swallows every
  warning of the null fit, including the one that says `locfdr` failed and a
  cruder estimator was used. The logFC of every gene is shifted by that
  estimate. Recommend: no `suppressWarnings()`; record `multtest()`'s
  `method` beside the shift in the output (C2), and let the warning through
  once, as `compute_pvalue()` does.
  - `[[kevin: Let's go with the recommendation: "Recommend: no
    suppressWarnings(); record multtest()'s method beside the shift in the
    output (C2), and let the warning through once, as compute_pvalue()
    does."]]`
  - ✅ RESOLVED (P11) for the warning: no `suppressWarnings()`. Cost: on
    standard normal statistics `locfdr` gives way to the fallback in 14%
    of draws at 200 genes and 26% at 100 (table under C3), so a user with
    a few hundred genes will often see this warning from the fold change
    and again from `compute_pvalue()`. The other half, recording the
    method and the shift, conflicts with A5, which stores two vectors and
    no list: Q2.
  - ✅ RESOLVED (Q2, pass 2): both are recorded, as
    `param$log2fc_null_method` and `param$log2fc_shift`, so a saved
    object says whether its shift came from a fallback null after the
    warning is gone.
- **P12.** The two variance constants are clamped at zero separately
  (`pmax(c(intercept, slope), 0)`). When the slope is clamped to zero the
  intercept is not refitted (it stays `mean(sq) - slope * mean(1 / mu)` with
  the negative slope), and when both are zero every weight is `1 / 0`. Read
  from source; neither occurred in the probe. Covered by W5 and W6.
  - `[[kevin: See W6]]`
  - ✅ RESOLVED (P12): both constants zero stops (W6). The other half
    needs no fix, and the reason is worth having on the page. When
    $\hat\phi$ is clamped to 0 every weight is $1/\hat\tau^2$, and the
    value of $\hat\tau^2$ cancels out of the output: $\hat\beta_g$ does
    not depend on a constant weight, $a_g = \hat\tau^2 [(D^\top
    D)^{-1}]_{\text{arm,arm}}$, $S_g = \mathrm{RSS}_g / (\hat\tau^2 \nu)$,
    the spline and the prior follow $\log S_g$ shifted by a constant, and
    so $a_g \tilde S_g$ is the same for any $\hat\tau^2 > 0$. The
    intercept that was not refitted is therefore harmless, and W5 asserts
    exactly this (the result equals the unweighted fit).
- **P13.** `.donor_design()` relies on `qr()`'s pivoting to drop the
  intercept and arm columns of `covariates` and any other dependent column.
  LINPACK pivoting moves a column only when it is numerically dependent, so
  the kept columns depend on `qr()`'s default `tol = 1e-07`. A nearly
  collinear donor covariate is kept and gives a large `[(D'WD)^-1]_arm`.
  Read from source. Covered by G4.
  - `[[kevin: See G4]]`
  - Answered at G4, where the tolerance is measured: a copy of the arm
    with noise of 1e-8 is dropped and one with noise of 1e-7 is kept with
    every SE multiplied by 6.7 million. Open as Q5 (the tolerance).
  - ✅ RESOLVED (P13, through Q5, pass 2): the tolerance is 1e-2 on the
    centred columns; see G4.

---

## §1 — The interface (decisions before any test can be written)

- **A1. [DECISION]** The name. Options: (a) `compute_log_fold_change()`,
  the name just deleted, with new behaviour; (b) a new name such as
  `compute_logfc()` or `compute_donor_log_fold_change()`. Recommend (a): the
  package has not been released with the old one, and `NEWS.md` already
  explains the removal.
  - `[[kevin: Let's go with the recommendation: "(a)
    compute_log_fold_change()"]]`
  - ✅ RESOLVED (A1): `compute_log_fold_change()`, in
    `R/compute_log_fold_change.R`.
- **A2. [DECISION]** The method set. The rule needs counts, covariates,
  `z_mat`, the donor of each cell and the arm of each donor. Options:
  (a) one method on an `eSVD` object, with an unexported worker on matrices
  that the tests call directly; (b) an exported `.default` method on a
  matrix, as `compute_test_statistic()` has. Recommend (a).
  - `[[kevin: Let's go with the recommendation: "(a) one method on an eSVD
    object, with an unexported worker on matrices that the tests call
    directly]]`
  - ✅ RESOLVED (A2): one exported method for class `eSVD`; the worker is
    unexported and takes matrices. The worker returns a list (the two
    vectors plus its intermediate quantities: $\hat\tau^2$, $\hat\phi$,
    $\nu$, $d_0$, the shift, `multtest()`'s method, the kept design
    columns) so the tests of §5 to §7 can read them; the method keeps
    only the two vectors (A5) and, after Q2, the four `param` entries.
- **A3. [DECISION]** Where it runs. Options: (a) inside `eSVD()` on both
  paths, after the final fit and **before** `bool_diet` drops `dat` and
  `covariates`, so every object carries the pair; (b) only when the user
  calls it. Recommend (a). It needs no posterior, so it costs one pass over
  the counts.
  - `[[kevin: Let's go with the recommendation: "(a) inside eSVD() on both
    paths, after the final fit and before bool_diet drops dat and
    covariates, so every object carries the pair"]]`
  - ✅ RESOLVED (A3): (a). Cost, from L1(b) and A8: the port reads the
    recorded library settings and the recorded test individuals, so
    inside `eSVD()` it must run *after* the posterior and test step have
    written them to `param` and before the diet removes `dat` and
    `covariates`. Whether the diet path (`compute_test_per_gene()`)
    records `posterior_bool_covariates_as_library` is not yet traced; if
    it does not, the port needs it recorded there. X1 is the test.
  - Traced on 2026-12-05 (pass 2): it does. `compute_test_per_gene()`
    writes `.format_param_posterior()`'s entries, the boolean among them,
    and the two test-individual vectors to `param`, so the diet path
    needs no change for L1 or A8.
  - Added by Q11 (pass 2): the two input-only stops of the port (P6, P7)
    are also checked at the top of `eSVD()`, before any fitting (X12).
- **A4. [DECISION]** A diet object made earlier has no counts. Recommend the
  convention of `recompute_pvalue()`: `seurat_obj = NULL` as an argument,
  required when `input_obj$dat` is absent, with the rebuild checked by
  `.get_counts_and_covariates()`.
  - `[[kevin: Let's go with the recommendation: "Recommend the convention
    of recompute_pvalue()"]]`
  - ✅ RESOLVED (A4): as quoted. `seurat_obj` is ignored when the object
    still has its counts, and the test asserts that.
- **A5. [DECISION]** What is stored and under which names. Proposal:
  `log2fc_vec`, `log2fc_se_vec` (named, one per gene, in the order of
  `teststat_vec`), and a list `log2fc_list` with `df` (residual degrees of
  freedom), `prior_df`, `variance_coef` (`tau^2`, `phi`), `null_mean`,
  `null_method`, `shift` (what was subtracted from every logFC, in log2
  units) and `design_variables` (the columns that entered `D`).
  `report_results()` fills `logFC` and `logFC_se` from the two vectors.
  Reusing `log2fc_vec` means an object saved by 1.2.0 carries old numbers
  under the same name: see A9.
  - `[[kevin: I like "report_results() fills logFC and logFC_se from the
    two vectors.". Also, we can use also "Proposal: log2fc_vec,
    log2fc_se_vec", but we don't need: "a list log2fc_list with df
    (residual degrees of freedom), prior_df, variance_coef (tau^2, phi),
    null_mean, null_method, shift (what was subtracted from every logFC,
    in log2 units) and design_variables (the columns that entered D)"]]`
  - ✅ RESOLVED (A5) in part: two named vectors on the object, no
    `log2fc_list`, and `report_results()` fills `logFC` and `logFC_se`
    from them. Costs: (i) the shift is not stored, so a user cannot undo
    the centring from the object, and C2 becomes a test of the worker's
    return value only; (ii) the design columns that were kept and the
    estimator of the null are not on the object, so the warnings (G4,
    P11, C3) are the only record a user has of a dropped covariate or a
    fallback null. The vectors' *names* were open because this answer
    keeps `log2fc_vec` / `log2fc_se_vec` and A9 says to rename them;
    settled the same day in favour of these names (Q1). Still open:
    whether the scalars that P3 and P11 asked to record go anywhere
    (Q2, with a concrete four-entry proposal).
  - ✅ RESOLVED (A5 in full, through Q2, pass 2): `[[kevin: Yes, let's
    use the recommendation: recording log2fc_shift, log2fc_null_method,
    log2fc_design_kept, and log2fc_design_dropped.]]` The object gains
    the two vectors and those four entries of `param`, and nothing else.
    Costs (i) and (ii) above no longer apply: the centring can be undone
    from the object (`log2fc_vec + param$log2fc_shift`), and a dropped
    covariate or a fallback null is on the saved object. New costs are
    listed under Q2.
- **A6. [DECISION]** A p-value for the pair. The final recommendation of the
  2026-11-16 report takes the p-value "from the same pair". Options:
  (a) store only the fold change and the SE; the p-value stays the
  posterior-based one; (b) also store a Wald p-value (`z = log2fc / se`
  against the fitted empirical null, or a moderated t on `df + prior_df`)
  as a separate column of `report_results()`, e.g. `logFC_pvalue`;
  (c) replace `pvalue`. Recommend (b) in a later step and (a) for this
  port: the centred `log2fc` divided by the SE is not the statistic the
  null was fitted to, so the definition of the Wald p-value is itself a
  `[?]` (C4).
  - `[[kevin: Let's go with: "(a) store only the fold change and the SE;
    the p-value stays the posterior-based one". We do not the need
    Wald-like p-value in the eSVD package. Please make sure the
    documentation makes it clear that the p-value is based on posterior,
    but the logfold and standard error are Wald-like.]]`
  - ✅ RESOLVED (A6): (a), and (b) is withdrawn for good, not postponed
    (the standing instruction in the header). Costs:
    - The roxygen of `compute_log_fold_change()`, `report_results()` and
      `eSVD()` (`@returns`), `README.md`, `NEWS.md` and both vignettes
      state, in these terms: `pvalue`, `pvalue_adj` and `log10pvalue`
      come from the Gamma-Poisson posterior (a Welch statistic on
      per-donor posterior means, Gaussianized, against the empirical
      null); `logFC` and `logFC_se` come from a separate donor-level
      weighted regression of log donor expression and are Wald-like, in
      that `logFC / logFC_se` is approximately standard normal for a null
      gene; the package computes no p-value from that ratio; and the two
      can disagree for a gene (a small `pvalue` beside a `logFC` within
      two SE of zero, or the reverse), because they are different
      estimators reading the same counts. Listed as D5.
    - X11 asserts that nothing of the kind is stored or reported.
    - The pitfall row *Tail probabilities composed outside log space* no
      longer applies to this port.
- **A7. [DECISION]** The fall-back on `raw@esvd_nofloor` when the share of
  outlying donors is at Green's level. The threshold of about 1.5% lies
  between two cohorts only. Options: (a) not ported; (b) the share is
  computed and stored as a diagnostic, with no switch; (c) the switch is
  ported. Recommend (b), and I need the definition of the share: `[?]`
  which script computes it (I read
  `additional_context/2026-11-16_green/05_diagnose-donor-wls_claude.R` as
  the source but have not traced the exact statistic).
  - `[[kevin: Let's go with "(a) not ported". We only need
    donor_wls@esvd_nofloor]]`
  - ✅ RESOLVED (A7): (a). No share of outlying donors is computed or
    stored, no switch to `raw@esvd_nofloor`, and the `[?]` about the
    share's definition is moot. Cost: on a cohort like Green, where
    `donor_wls` trailed `raw` (2026-11-16 report), the package reports
    `donor_wls` with nothing that tells the user so; the roxygen carries
    one sentence on it, alongside D2's.
- **A8. [DECISION]** Which donors enter. The test statistic uses
  `param$test_case_individuals` and `test_control_individuals` and stops on
  a donor under `min_cells_per_individual`. Recommend: the same two vectors
  and the same check (P4, P8), so cells of a donor outside both vectors are
  left out of the sums.
  - `[[kevin: Let's go with the recommendation: "Recommend: the same two
    vectors and the same check "]]`
  - ✅ RESOLVED (A8): the donors and their arms are
    `param$test_case_individuals` and `param$test_control_individuals`;
    the check is `.check_cohort_is_testable()` (P8). Read with P4, "the
    same check" is the cohort check only, not a check of cell-level
    agreement (Q10). Cost: the port cannot run before the test step has
    recorded the two vectors (X8, still unanswered: Q8).
  - Changed in pass 2. Q10: "the same check" now *does* include the
    cell-level agreement of P4, as A8's quoted recommendation had named
    it; the reading in the lines above is withdrawn. Q8: called before
    the test step, the port stops with a message naming
    `compute_test_statistic()` (X8).
- **A9. [DECISION]** An object saved by 1.2.0 carries `log2fc_vec`,
  `log2fc_se_vec`, `case_var`, `control_var` from the deleted code.
  `report_results()` currently ignores them. After the port it would read
  `log2fc_vec` and report the old delta-method pair as if it were the new
  one. Options: (a) the port stamps `param$log2fc_method = "donor_wls"` and
  `report_results()` reports `NA` with a warning when the stamp is absent;
  (b) rename the stored vectors. Recommend (a).
  - `[[kevin: Let's go with: "(b) rename the stored vectors". You don't
    need to implement the new functions in a way that acknowledges the
    previous log-fold-change calculations.]]`
  - ✅ RESOLVED (A9) in part: no method stamp, no warning for an old
    object, and no code that looks for the deleted fields. Under (b) an
    object saved by 1.2.0 simply has no vector under the new names, so
    `report_results()` gives `NA` in both columns for it, silently, and
    its old `log2fc_vec` is never read. Cost: X4's second half (the
    warning when the stamp is absent) is withdrawn and replaced by "an
    object without the two vectors gives `NA` and no warning".
  - Superseded in part by Q1 (same day): `[[kevin: For Q1, you can
    ignore any concerns about the old 1.2.0 version.]]` With the 1.2.0
    objects of no concern there is nothing left for a rename to protect,
    so the vectors are **not** renamed and keep `log2fc_vec` /
    `log2fc_se_vec`. What survives of A9 is its second sentence: no
    stamp, no warning, no code that knows about earlier versions. A
    1.2.0 object passed to the new `report_results()` shows its old
    pair; that is accepted.
- **A10. [DECISION]** The version. `DESCRIPTION` says 1.2.0, and the removal
  and the port both change `report_results()`'s numbers. Recommend 1.3.0
  when the port lands; the removal alone stays under 1.2.0's `NEWS.md`
  heading as it is now.
  - `[[kevin: Let's go with the recommendation: "Recommend 1.3.0 when the
    port lands"]]`
  - ✅ RESOLVED (A10): 1.3.0, set in `DESCRIPTION` and `NEWS.md` in
    Phase 4 and not before.
- **A11. [DECISION]** `limma` as a test oracle (`limma::squeezeVar()` for M3,
  `limma::lmFit()` with weights for W2). It would go in `Suggests:` and the
  tests would `skip_if_not_installed("limma")`. It is a Bioconductor
  package, which CRAN accepts in `Suggests`. Recommend yes; without it M3
  falls back on a closed-form check that I write, which is weaker.
  - `[[kevin: Let's go with the recommendation: "Recommend yes"]]`
  - ✅ RESOLVED (A11): `limma` goes in `Suggests:`; M3 and the `limma`
    half of W2 `skip_if_not_installed("limma")`. Cost: on a machine
    without `limma` those two are skips, and the skip count is reported
    with the suite's result.

---

## §2 — The unfloored library (`.compute_unfloored_library()`)

**Proposed contract (revised after L1).** For cells `i` and genes `j`,
`L_ij = exp(sum over c of covariates[i, c] * z_mat[j, c])`, the sum over
the library columns that `.nuisance_library_idx()` returns at the settings
recorded on the object (step 1 of the formulas); no floor; returned summed
within donors (donors x genes) and never as a cells x genes matrix.

- **L1. [DECISION]** Which columns form the library. The studies always used
  every column but the arm. `compute_posterior()` instead follows
  `bool_covariates_as_library` and `bool_library_includes_interept` (both
  `TRUE` by default in `eSVD()`, when the two coincide). Options: (a) always
  every column but the arm; (b) follow `param`'s recorded posterior
  settings. Recommend (a): it is the only library the evidence covers. With
  `bool_covariates_as_library = FALSE` the two differ, and the docs say so.
  - `[[kevin: Let's go with "(b) follow param's recorded posterior
    settings". In general, most of the time bool_covariates_as_library and
    bool_library_includes_interept will be set to be TRUE by the user (by
    default), so I'm not worried about the evidence not covering this
    setting.]]`
  - ✅ RESOLVED (L1): (b), against my recommendation. The library columns
    are those of the package's one existing rule,
    `.nuisance_library_idx()` (`R/nuisance_cap.R`), which the nuisance
    step, the posterior and `compute_test_per_gene()` already share:

    | Setting recorded in `param` | Library columns $\mathcal{L}$ |
    |---|---|
    | both `TRUE` (the default) | every column but the case-control one: the library the studies used |
    | `posterior_bool_covariates_as_library = FALSE` | intercept and the library-size column (`Log_UMI`) only |
    | `nuisance_bool_library_includes_interept = FALSE` | whichever of the two sets above applies, with the intercept removed |

    Costs and consequences:
    - L2 becomes a stronger test: the port's library equals the
      posterior's `library_mat` before its floor at *every* combination
      of the two booleans, not only the default.
    - With `bool_covariates_as_library = FALSE` the donor covariates
      (age, sex) are in neither the library nor, for the cell-level
      ones, the design; the donor-level ones are still adjusted for in
      $D$ (step 3). No simulation or cohort study covers this setting;
      the roxygen says so in one sentence.
    - With the intercept out of the library, every $\ell_{dg}$ moves by
      the gene's intercept coefficient, which the constant column of $D$
      absorbs: the fold change is unchanged and the gene's level $x_g$,
      hence its place on the spline, moves. I5 and I6 already describe
      this; a test at `bool_library_includes_interept = FALSE` is added
      to R2's grid.
    - The port cannot run before the nuisance and posterior settings are
      recorded (A3, X8).
    - R1 is unaffected: the rule file takes the library as an input, so
      the comparison holds at any setting.
- **L2.** With the default booleans the library equals the posterior's
  denominator less the nuisance rate when the posterior is called with
  `library_min = NULL`.
  **Oracle:** `[oracle]` `compute_posterior.default(...,
  bool_return_components = TRUE, library_min = NULL)$denominator_mat` minus
  the rate, summed by donor with `rowsum()`.
- **L3.** The donor sums computed in blocks of cells equal the sums of the
  full matrix, for block sizes 1, 7 and `n`.
  **Oracle:** `[oracle]` `rowsum(exp(tcrossprod(C, Z)), group)`.
- **L4.** The floor is absent: on a fixture where some `L_ij < 0.1`
  (a strong negative depth coefficient), the donor sums differ from those of
  the floored library and equal the unfloored oracle of L3. Teeth: the test
  first asserts that at least one entry is below 0.1.
  **Oracle:** `[oracle]` as L3.
- **L5.** The case-control column is excluded by name, not by position:
  moving the column to the first or last position of `covariates` and
  `z_mat` leaves the sums unchanged.
  **Oracle:** `[invariant]` column order.
- **L6.** `covariates` and `z_mat` are matched by column name: permuting the
  columns of `z_mat` alone leaves the result unchanged, and a column present
  in one and not the other is an error naming it.
  **Oracle:** `[invariant]`; the error by `expect_error(regexp = )`.
- **L7.** (Was tagged `[DECISION]`; it is a test, and the tag was my
  error.) A case-control name that is a substring of another
  column (`CC` and `CC_batch`) must exclude one column. The rule file uses
  `setdiff()` on names, which is exact; the test pins that the port does not
  introduce `grep()`.
  **Oracle:** `[invariant]` the result equals the one with the other column
  renamed.
  - `[[kevin: Can you explain L7 to me? I'm not sure what this means.]]`
  - **Explanation.** The library is a product over covariate columns,
    $L_{ig} = \exp(\sum_{c \in \mathcal{L}} C_{ic} Z_{gc})$, and the one
    column that must stay out of $\mathcal{L}$ is the case-control
    column: if it were in, the fold change would be divided out of the
    data before it is estimated. So the code has to find that column
    among the column names, and there are two ways to look for a name.
    Suppose the columns are `Intercept`, `CC`, `CC_batch`, `Log_UMI`,
    with `CC` the case-control variable and `CC_batch` an unrelated
    batch indicator:

    | How the column is found | Columns removed from the library | Result |
    |---|---|---|
    | exact name: `setdiff(colnames(covariates), "CC")` or `%in%` | `CC` | right |
    | pattern: `grep("CC", colnames(covariates))` | `CC` and `CC_batch` | wrong, silently: the batch effect $\exp(C_{i,b} Z_{g,b})$, with $b$ the column `CC_batch`, is no longer divided out, and every gene with a batch coefficient gets a different fold change |

    Nothing is wrong today. The rule file and `.nuisance_library_idx()`
    both match the exact name. L7 is a guard for the future: a test that
    fails if someone later rewrites the selection with `grep()`,
    `startsWith()` or partial matching. It exists because this bug class
    (pitfall *a user string used as a pattern*) passes every test whose
    fixture has no column name containing another, which is every
    fixture in the suite so far.
  - **The test, concretely.** Fit-free: build `covariates` and `z_mat`
    with the four columns above and compute the donor-summed library;
    rename `CC_batch` to `Batch` in both and compute it again; the two
    results are identical. A pattern match would drop `CC_batch` in the
    first call and keep `Batch` in the second, so the results would
    differ. No decision is needed from you; say so if you would rather
    not carry the test.

## §3 — Donor summaries (`.summarize_donors()`)

**Proposed contract.** Returns donors x genes matrices `count_sum` and
`library_sum`, and `log_mat = log((count_sum + 0.5) / library_sum)`, with
rows named by donor in a documented order and columns by gene.

- **S1.** `count_sum` and `library_sum` equal an explicit loop over donors.
  **Oracle:** `[oracle]` `for` loop with `colSums()` on each donor's rows.
- **S2.** Dense and sparse `dat` give identical summaries (P5).
  **Oracle:** `[invariant]` storage.
- **S3.** The half count: a donor with no count for a gene has
  `log_mat = log(0.5 / L)`; a donor with one has `log(1.5 / L)`.
  **Oracle:** `[oracle]` closed form on a 2 x 2 hand-built input.
- **S4.** `individual_vec` as factor, as character, and as a factor with an
  unused level gives the same rows; no row is created for the unused level.
  **Oracle:** `[invariant]`. **[verified: holds]** in the rule file for a
  factor with an unused level and reversed levels.
- **S5.** Cells of a donor that is in neither arm vector are left out (A8),
  and the result equals that of the object subset to the tested donors.
  **Oracle:** `[invariant]` subsetting.
- **S6.** `NA` in `individual_vec` is an error, not a silently dropped cell
  (`rowsum()` makes an `NA` group).
  **Oracle:** `expect_error(regexp = )`.
- **S7.** A donor with one cell is summarized like any other (the rule
  weights by expected count, so there is no reason to refuse it; the cohort
  check of A8 decides whether it is allowed at all).
  **Oracle:** `[oracle]` as S1. **[verified: holds]** the rule file runs.

## §4 — The donor-level design (`.donor_design()`)

**Proposed contract.** A donors x q matrix: intercept, arm (1 for case),
then every covariate that is constant within each tested donor, with
dependent columns removed and the kept names recorded.

- **G1.** A covariate constant within donors enters; one that varies within
  a donor (a cell-level covariate such as `Log_UMI` or percent
  mitochondrial) does not.
  **Oracle:** `[oracle]` hand-built 6-donor input with one of each.
- **G2.** The tolerance of P3: a column constant up to `1e-12` relative
  noise enters; one that varies by 1% within a donor does not.
  **Oracle:** `[oracle]` hand-built.
- **G3.** The intercept and arm columns of `covariates` itself do not appear
  twice, whatever their position or name (`Intercept`, the case-control
  column), and whether or not `covariates` has an intercept
  (`bool_intercept = FALSE` fits exist).
  **Oracle:** `[invariant]` `qr(D)$rank == ncol(D)`, and the first two
  columns are the constant and the arm.
- **G4. [DECISION]** Dependent or nearly dependent donor covariates (P13):
  two one-hot columns of a factor that sum to the intercept, and a covariate
  equal to the arm plus `1e-9` noise. Current behaviour: exact dependence is
  dropped by pivoting; near dependence is kept and inflates the arm's
  variance factor. Options: (a) keep that; (b) stop when the arm is within
  `tol` of the span of the other columns, since then the fold change is not
  identified. Recommend (b), with the dropped names recorded for exact
  dependence.
  **Oracle:** `[oracle]` the fit on the full design equals the fit on the
  design with the redundant column removed by hand.
  - `[[kevin: Is there a way to have a tolerance, where columns that cause
    the near-dependence are dropped and a warning is fired?]]`
  - **Answer: yes.** My option (b), stopping, is withdrawn in favour of
    yours: drop the offending column and warn. What follows is why near
    dependence matters, what the rule file does today, the proposed rule,
    and the one number still to choose (Q5).
  - **Why it matters.** For a gene with equal weights the variance factor
    of the arm coefficient is

    $$a_g \;\propto\; \frac{1}{\sum_d (a_d - \bar a)^2 \,
      (1 - R^2_{\text{arm}})},$$

    where $R^2_{\text{arm}}$ is the $R^2$ of regressing the arm indicator
    on the other columns of $D$. The reported SE is therefore multiplied
    by $1 / \sqrt{1 - R^2_{\text{arm}}}$ relative to a design in which
    the arm is uncorrelated with the covariates. A covariate that is the
    arm plus a little noise of relative size $\epsilon$ gives
    $\sqrt{1 - R^2_{\text{arm}}} \approx \epsilon$, and an SE about
    $1/\epsilon$ times too large: the adjusted fold change is then not
    identified by the data, and the number printed is noise.
  - **What the rule file does today** `[verified, 2026-12-05]`. `qr()`
    drops a column when its residual on the earlier columns is below
    `tol = 1e-07` times the column's own norm, and says nothing. On 16
    donors, adding a covariate equal to the arm plus `noise * rnorm`:

    | Noise | Columns kept (of intercept, arm, age, near-copy) | Median SE relative to the design without the near-copy |
    |---|---|---|
    | 1e-9 | 3 (dropped, silently) | 1 |
    | 1e-8 | 3 (dropped, silently) | 1 |
    | 1e-7 | 4 (kept) | 6,670,000 |
    | 1e-6 | 4 (kept) | 660,200 |
    | 1e-4 | 4 (kept) | 6,603 |
    | 1e-2 | 4 (kept) | 66.5 |

    The SE ratio follows $0.66 / \text{noise}$, as the formula above
    says it should. So a tolerance already exists; it is silent, it is
    measured against the uncentred column (a covariate with a large mean,
    such as age in years, is judged more leniently than a centred one),
    and between 1e-7 and 1e-2 it lets through SEs that are thousands to
    millions of times too large.
  - **Proposed rule.** Build $D$ one column at a time, in this order: the
    constant; the arm; then the donor-level covariates in the column
    order of `covariates`. The `Intercept` and case-control columns of
    `covariates` are removed by name beforehand, with no warning, since
    they are expected to be there (G3). For each remaining candidate
    column $c_j$, with $Q_j$ the columns kept so far, compute

    $$\rho_j = \frac{\lVert (I - P_{Q_j})\, c_j \rVert}
                    {\lVert (I - P_{1})\, c_j \rVert}
             = \sqrt{1 - R_j^2},$$

    where $P_{Q_j}$ projects on the kept columns, $P_1$ on the constant
    (so the denominator is the centred norm of the column), and $R_j^2$
    is the ordinary $R^2$ of the covariate regressed on the kept columns.
    Keep $c_j$ when $\rho_j \ge$ `tol`; drop it otherwise. A column with
    no donor-to-donor variation at all (denominator zero) is dropped as a
    copy of the constant. After the loop, if anything was dropped, one
    warning names every dropped column with its $\rho_j$ and says that
    the fold change is not adjusted for it.
  - **What the rule guarantees.**
    - The arm is never the column dropped: it is second in the order, so
      when a covariate nearly duplicates the arm it is the covariate
      that goes. (An arm that duplicates the constant means one arm is
      empty, which the cohort check of P8 has already refused.)
    - When several covariates together reproduce the arm (two batch
      indicators that sum to it), the one that completes the dependence,
      the last in column order, is dropped.
    - $\rho_j$ does not change when a covariate is rescaled or shifted
      (age in years or in decades, centred or not), because of the
      centred denominator. This is the departure from `qr()`'s own test.
    - Dropping a column with $\rho_j <$ `tol` changes the span of $D$ by
      a direction carrying a share below `tol`$^2$ of that covariate's
      variance, so for a covariate that duplicates *another covariate*
      (not the arm) the fold change is unaffected to that order.
    - Every column kept contributes at most a factor $1/$`tol` to the SE.
  - **What it costs.** When the dropped column duplicates the arm, the
    reported fold change is the one *unadjusted* for that covariate. That
    is the right number to report only because the adjusted one does not
    exist; the warning has to say so. After Q2 the dropped names are
    also kept on the object, in `param$log2fc_design_dropped`.
  - **The number to choose: Q5.** (a) `tol = 1e-7`, `lm()`'s convention:
    only numerical duplicates are dropped, and the table above still
    applies above 1e-7 (kept, SE up to ten million times too large).
    (b) `tol = 1e-2`: a covariate is dropped when the columns before it
    explain more than 99.99% of its donor-to-donor variance, and no kept
    column can inflate the SE by more than 100. Recommend (b). A real
    covariate does not come that close to the arm by accident: a binary
    covariate that differs from the arm in a single donor out of 400 has
    $\rho \approx 0.1$, ten times above the threshold, and with fewer
    donors one flipped donor moves $\rho$ further still. Between
    $\rho = 0.01$ and $\rho = 1$ the column is kept and the SE is
    honestly larger, which is ordinary regression and needs no warning.
  - `[[kevin: Let's go with your recommendation: "(b) 1e-2, a covariate is
    dropped when the earlier columns explain more than 99.99% of its
    variance"]]`
  - ✅ RESOLVED (G4 and P13, through Q5, pass 2): `tol = 1e-2`, one
    internal constant, not an argument. Costs: (i) between
    $\rho = 0.01$ and $\rho = 1$ a column is kept without a word, so a
    covariate that is nearly the arm can still multiply the SE by up to
    100; (ii) $q$, and so the residual degrees of freedom of P7, is
    counted after the drop, at this tolerance, in the port and in the
    up-front check of `eSVD()` alike (Q11, X12); (iii) the kept and
    dropped names go to `param` (Q2), and G4a, G4c and G4f assert the
    two entries as well as the warning.
  - **Tests (replace the bullet's oracle line).** G4a: the arm plus 1e-9
    noise is dropped, the warning names it, and the pair equals the fit
    with that column removed by hand (`[oracle]`). G4b: the arm plus
    noise of 0.5 is kept with no warning, against `stats::lm.wfit()`
    (W2). G4c: two indicator columns that sum to the constant: the later
    one is dropped and named. G4d: with the near-copy placed first among
    the covariates and again last, the arm is kept both times. G4e:
    multiplying a covariate by 1e6, or adding 1e6 to it, changes neither
    which columns are kept nor the pair (`[invariant]`). G4f: a
    covariate constant across the tested donors is dropped and named.
- **G5.** A factor covariate with a level carried by one donor only gives a
  column that fits that donor exactly; the donor then contributes nothing
  to the arm coefficient, and the residual df drop by one. The test asserts
  the df and that the arm coefficient equals the fit without that donor.
  **Oracle:** `[invariant]`.
- **G6.** (Rewritten after P4 in pass 1, and back to its original form
  after Q10 in pass 2.) The arm comes from the recorded individuals (A8),
  and a tested donor whose cells disagree with its recorded arm is an
  error naming the donor. On an object that has been through the test
  step: G6a, flipping the `case_control` entry of one cell of donor `d1`
  stops with a message containing `d1`; G6b, flipping every cell of `d1`
  stops the same way (the record is stale, not the cell); G6c, putting
  `d1` in both recorded vectors stops; G6d, flipping a cell of a donor
  that is in neither recorded vector changes nothing (its cells are not
  used, A8); G6e, after the test step is rerun on the flipped object the
  port runs (X6). The pass-1 version of this bullet, "the flip leaves
  the pair identical", is withdrawn.
  **Oracle:** `expect_error(regexp = )` for a to c; `[invariant]` for d.
  - **G6f.** (Added 2026-12-05, finding F8 of the red set.) A recorded
    donor with no cell left in the object is an error of the method
    naming the donor, raised beside the check of the recorded arms; the
    worker refuses an arm naming a donor without cells. It cannot occur
    inside `eSVD()`, where the arms are computed from the cells.
    **Oracle:** `expect_error(regexp = )`.
- **G7.** The row order of `D` matches the row order of the donor summaries
  when donors are named so that sort order differs from appearance order
  (`d10` before `d2`).
  **Oracle:** `[invariant]` the fold change is unchanged under renaming the
  donors.

## §5 — The variance model and the weighted regression (`.donor_wls()`)

**Proposed contract.** Ordinary least squares of `log_mat` on `D`; each
donor's median residual over genes removed from its row; least squares
again; `(tau^2, phi)` by least squares of the rescaled squared residuals on
`1 / mu` over all donors and genes, each clamped at zero; weights
`1 / (tau^2 + phi / mu)`; per gene the weighted least squares arm
coefficient, `a_g = [(D' W_g D)^-1]_arm` and the weighted residual variance
on `n - q` degrees of freedom.

- **W1.** Stage by stage against the rule file's intermediate values: the
  port's worker returns the same `variance_coef`, weights, arm coefficients,
  `a_g` and residual variances as the rule file's body, re-run line by line
  in the test up to that stage.
  **Oracle:** `[oracle]` second implementation (the rule file). After Q9
  it reads the rule file in place and skips under `R CMD check`, as R1
  does.
- **W2.** Given the weights, the arm coefficient, its variance factor and
  the residual variance of each gene equal `stats::lm.wfit()`'s.
  **Oracle:** `[oracle]` `stats::lm.wfit(x = D, y = log_mat[, j], w = W[, j])`
  with `chol2inv(qr.R())` for the variance factor.
- **W3.** The degenerate case with an external oracle: two arms, no
  covariates, `phi` forced to zero (equal expected counts across donors), so
  the weights are constant. Then the arm coefficient is the difference of
  the arms' mean log donor means and `sqrt(a_g * S_g)` is the pooled
  two-sample standard error.
  **Oracle:** `[oracle]` `stats::t.test(var.equal = TRUE)$stderr` and
  `diff(tapply())`.
- **W4.** The median offset: adding a constant `c_d` to every gene of donor
  `d` in `log_mat` leaves the weights' inputs (the residuals after the
  median is removed) unchanged.
  **Oracle:** `[invariant]`. `[?]` Whether the *arm coefficient* is meant to
  be invariant too: the median is removed before the second least squares,
  so a donor-wide shift is taken out of the logFC as well, not only out of
  the variance. I read that as intended (the centring comment says the
  arm's share of such offsets "does not belong in the SE either"), but it
  means a global depth difference between arms that the library missed is
  removed twice, here and in the centring. Confirm.
  - `[[kevin: Can you expand upon this (with formulas and equations), and
    give a recommendation?]]`
  - **Short answer.** Keep the step exactly as the rule file has it. My
    worry in the bullet above, that a depth difference between the arms
    is removed twice, was wrong: the median step and the centring remove
    two *different* parts of a donor-wide shift, and nothing is removed
    twice. The derivation and the measurements follow.
  - **Setting.** Take the log donor means $\ell$ (donors by genes) and
    add to every gene of donor $d$ the same number $c_d$: $\ell'_{dg} =
    \ell_{dg} + c_d$. This is what unmodelled depth does: if donor $d$
    was sequenced $e^{c_d}$ times deeper than its fitted library says,
    all its counts are larger by that factor. Split the vector
    $c = (c_1, \dots, c_N)$ with the projection $H$ on the columns of
    $D$:

    $$c = \underbrace{Hc}_{\text{explained by intercept, arm, covariates}}
        \;+\; \underbrace{(I - H)c}_{\text{orthogonal to the design}} .$$

  - **What step 4 does to each part.** The first least squares gives
    residuals $R' = (I - H)\ell' = R + (I - H)c\,\mathbf{1}^\top$: every
    gene's residual for donor $d$ moves by the same number
    $[(I-H)c]_d$. A median over genes moves by exactly what all its
    arguments move by, so $m'_d = m_d + [(I-H)c]_d$, and

    $$\tilde\ell' = \ell' - m'\mathbf{1}^\top
       = \ell + c\,\mathbf{1}^\top - m\,\mathbf{1}^\top
         - (I-H)c\,\mathbf{1}^\top
       = \tilde\ell + (Hc)\,\mathbf{1}^\top .$$

    So the orthogonal part $(I-H)c$ is removed *exactly and completely*,
    and the part in the design's span, $Hc$, is left in untouched.
  - **Consequence for the orthogonal part.** If $c$ is orthogonal to the
    design ($Hc = 0$), then $\tilde\ell' = \tilde\ell$ and every later
    quantity, the weights, the fold change, the SE and the centring, is
    unchanged. `[verified: holds, 2026-12-05]` 16 donors, 300 genes, a
    shift with SD 0.5 nats orthogonal to (intercept, arm, age): `log2fc`
    changes by at most 3e-14 and the SE by 6e-10 relative.
  - **So is the fold change meant to change? Yes, and it should.** This
    answers the `[?]`. Without step 4, the orthogonal part would not
    cancel in the weighted fit. The weighted coefficient is
    $\hat\beta_g = (D^\top W_g D)^{-1} D^\top W_g \tilde\ell_{\cdot g}$,
    so a shift $c$ left in the data moves gene $g$'s arm coefficient by

    $$\Delta_g = \big[(D^\top W_g D)^{-1} D^\top W_g\, c\big]_{\text{arm}} .$$

    With equal weights $D^\top c = 0$ makes this zero. With unequal
    weights it is not zero: "orthogonal to the design" and "orthogonal
    under gene $g$'s weights" are different conditions, and the weights
    differ by gene because $\mu_{dg}$ does. $\Delta_g$ is an error in the
    fold change that comes from one donor's depth, differs from gene to
    gene, and is correlated across genes; the per-gene SE does not
    describe it. Removing $(I-H)c$ before the weights are applied
    removes that error from the fold change and from the residuals the
    SE is built on, which is what the rule file's comment ("does not
    belong in the SE either") is saying.
  - **Consequence for the part in the span.** Take $c = \gamma\, a$, a
    shift of $\gamma$ nats on every case donor (a depth difference
    between the arms). Then $Hc = c$, step 4 removes nothing of it,
    $\tilde\ell' = \tilde\ell + \gamma\, a\,\mathbf{1}^\top$, and every
    gene's uncentred arm coefficient moves by $\gamma$. A shift along a
    covariate column is absorbed the same way by that covariate's
    coefficient. Only the centring (step 9) then acts on the arm part:
    it subtracts $\delta_0 \cdot \mathrm{median}(\mathrm{se})$
    from every gene, which is $\gamma / \ln 2$ to the extent that the
    null genes' $z$ all moved by a common amount.
    `[verified, 2026-12-05]` same cohort, $\gamma = 0.3$ nats (0.433 in
    log2): the *centred* `log2fc` changes by a median of 0.003 and at
    most 0.034, so the centring removes more than 90% of the shift for
    every gene and more than 99% at the median; the SE changes by at
    most 3%.
  - **Why the arm shift is not removed exactly.** Two reasons, both
    small. (i) The centring subtracts one number in log2 units, while a
    common shift in the coefficient moves $z_g$ by $\gamma /
    (\ln 2 \cdot \mathrm{se}_g)$, which is not common across genes when
    the SEs differ; the product $\delta_0 \cdot
    \mathrm{median}(\mathrm{se})$ is the rule's approximation.
    (ii) In this probe the shift was put into the counts, so the fitted
    expected counts $\mu_{dg} = \exp(F_{dg}) L_{dg}$ of the case donors
    rose by $e^{\gamma}$ and the weights changed. When the same shift is
    put into the library instead (invariance I7), $F$ and $L$ move in
    opposite directions, $\mu$ is unchanged, the SE is exactly unchanged
    and only (i) remains.
  - **Summary of who removes what.**

    | Part of a donor-wide shift $c$ | Removed by | How exactly |
    |---|---|---|
    | orthogonal to the design, $(I-H)c$ | step 4, the median | exactly (to 1e-10) |
    | along a donor covariate | that covariate's coefficient | exactly |
    | along the arm, $\gamma\, a$ | step 9, the centring | approximately (over 90% per gene in the probe) |
    | along the constant | the intercept | exactly |

  - **Two side effects, noted and not changed.** (1) The offsets $m_d$
    are estimated from the $G$ analysed genes and then treated as known;
    the residual variance is not corrected for it. The effect on $S_g$
    is of relative order $1/G$, negligible at hundreds of genes and
    visible at the minimum of 10 (P6); this order is my estimate, not a
    measurement. (2) $\mu_{dg}$ is computed from
    $F$, after the offset is taken out, so for a donor whose true depth
    is $e^{c_d}$ times its library the expected count is understated by
    that factor and its sampling variance $\phi/\mu_{dg}$ overstated.
    This moves weights at second order; the rule was scored this way on
    all four banks, and changing it would be a new rule. Say so if you
    want either looked at; neither is part of this port.
  - **Recommendation and tests (Q6 to confirm).** Port step 4 unchanged.
    W4 becomes two tests on the worker, with the shift applied to the
    log donor means: **W4a**, a shift orthogonal to the design leaves
    both vectors unchanged to 1e-8 (`[invariant]`, verified above);
    **W4b**, the offsets returned by the worker satisfy
    $m'_d - m_d = [(I-H)c]_d$ to 1e-10 for an arbitrary shift $c$
    (`[oracle]` the projection computed in the test with `stats::lm.fit()`).
    The arm part is tested by C5 and I7, which exist. Teeth for W4a: the
    same test fails when step 4 is skipped, because $\Delta_g \ne 0$.
  - `[[kevin: Let's go with your recommendation for W4: "Recommend
    yes."]]`
  - ✅ RESOLVED (W4, through Q6, pass 2): step 4 is ported unchanged,
    with W4a and W4b. The two side effects are left alone and stay out
    of scope: the offsets are treated as known (an effect on $S_g$ of
    relative order $1/G$, my estimate, largest at the 10-gene minimum),
    and $\mu_{dg}$ is computed after the offset is removed.
- **W5.** The clamp (P12): on an input built so that the fitted slope is
  negative (squared residuals larger at high counts), `phi` is 0, the
  weights are constant and finite.
  **Oracle:** `[invariant]` weights constant; result equals unweighted
  least squares.
- **W6. [DECISION]** Both constants zero (every residual zero, as when
  donors equal the design's rank plus exact fit, or constant data): the
  weights are `Inf`. Recommend: stop with a message; it cannot be a real
  cohort.
  **Oracle:** `expect_error(regexp = )`.
  - `[[kevin: Let's go with the recommendation: "Recommend: stop with a
    message"]]`
  - ✅ RESOLVED (W6, and P12 through it): stop when
    $\hat\tau^2 = \hat\phi = 0$, with a message that gives both fitted
    values before the clamp. One constant at zero is not an error (W5).
- **W7.** The squared residuals are rescaled by `n / (n - q)` and the
  residual variance divides by `n - q`, not `n` (pitfall *population versus
  sample variance*): on W3's input `S_g` equals `stats::var()` pooled, to
  1e-10.
  **Oracle:** `[oracle]` as W3.
- **W8.** The weights are indexed donor by gene, not recycled: a test with
  a non-square donors x genes shape (7 x 5) where
  transposing the weight matrix would change the answer, against W2.
  **Oracle:** `[oracle]` `stats::lm.wfit()`.

## §6 — Variance moderation (`.trigamma_inverse()`, `.moderate_variance()`)

- **M1.** `.trigamma_inverse(x)` satisfies `trigamma(.) == x` to 1e-8
  relative for `x` in `10^(-6:4)`.
  **Oracle:** `[oracle]` `stats::uniroot()` on `trigamma(y) - x`.
- **M2.** `.trigamma_inverse()` at the ends: `x` of `1e-12` and `1e8`
  return finite positive values; `[?]` what it should do for `x <= 0`
  (unreachable from `.moderate_variance()`, which branches on `excess <= 0`
  first; assert, or leave undocumented).
  **Oracle:** `[oracle]` asymptotes `1 / x` and `1 / sqrt(x)`.
  - `[[kevin: What is your suggestion for this setting?]]`
  - **What the function is for.** Step 7 needs the prior degrees of
    freedom $d_0$, defined by $\psi'(d_0 / 2) = e$, where $\psi'$ is the
    trigamma function and $e$ is the spread of $\log S_g$ around its
    trend beyond sampling noise. `.trigamma_inverse(x)` returns the $y$
    with $\psi'(y) = x$, and $d_0 = 2y$. On $y > 0$ the trigamma function
    falls strictly from $+\infty$ to $0$, so for every $x > 0$ there is
    exactly one such $y$, and for $x \le 0$ there is none: the question
    "what should it return at $x \le 0$" has no mathematical answer.
  - **What it does today** `[verified, 2026-12-05]`.

    | `x` | Returned | `trigamma()` of it | Verdict |
    |---|---|---|---|
    | 1e-12 | 1e+12 | 1e-12 | right; matches $\psi'(y) \approx 1/y$ for large $y$ |
    | 1e-6 | 1e+06 | 1e-06 | right |
    | 1 | 1.426255 | 1 | right |
    | 1e4 | 0.01000081 | 1e4 | right |
    | 1e8 | 1e-04 | 1e8 | right; matches $\psi'(y) \approx 1/y^2$ for small $y$ |
    | 0 | error "missing value where TRUE/FALSE needed" | | an error that names nothing |
    | -1 | -107.6 | 10.94 | **a wrong number, returned silently** |

  - **Can $x \le 0$ happen?** Not through `.moderate_variance()` as
    written: it computes $e$ and returns early when $e \le 0$ (every
    gene takes the trend), so the inverse is only ever called with
    $e > 0$. The risk is a later edit that calls it from somewhere else,
    or reorders the branch, and receives -107.6 as a degrees of freedom.
  - **Suggestion (Q7 to confirm).** Three lines in the helper and nothing
    for the user to see:
    1. It asserts its domain: one finite number, strictly positive;
       otherwise an error that says the trigamma function has no inverse
       there. The silent -107.6 becomes an error.
    2. It checks its own convergence: if the 50 Newton steps end without
       the relative step falling under 1e-8, it stops instead of
       returning the last iterate. Across the nine decades above it
       converges, so this never fires on a real input; it turns an
       invisible failure into a visible one.
    3. Its roxygen (`@noRd`) states the domain and both asymptotes.
    The style guide's rule that helpers do not re-check their caller's
    inputs is set aside here on purpose: the check costs nothing and the
    unchecked failure is a silent wrong number, the failure this effort
    is meant to remove.
  - **Tests.** M2a: at `x = 1e-12` and `1e8` the result is finite,
    positive, and within 1e-6 relative of $1/x$ and $1/\sqrt{x}$
    (`[oracle]` the asymptotes). M2b: `x` of `0`, `-1`, `NA`, `Inf` and
    a length-2 vector are each an error (`expect_error(regexp = )`).
    M2c, continuity at the branch: as $e \to 0^+$, $d_0 \to \infty$ and
    $\psi(d_0/2) - \log(d_0/2) \to 0$, so the moderated variance tends
    to the trend-only value of the $e \le 0$ branch; the test builds
    variances whose $e$ is just above and just below zero and asserts
    the two outputs agree to 1e-4 relative (`[invariant]`). M2c is new,
    and it is the test that would catch a sign error in either branch.
  - `[[kevin: Let's go with your recommendation: " It asserts x>0 and its
    own convergence."]]`
  - ✅ RESOLVED (M2, through Q7, pass 2): the helper asserts one finite,
    strictly positive number and stops if its Newton steps do not
    converge; M2a to M2c stand. Cost: neither error is reachable from
    `.moderate_variance()` as written, so M2b tests the helper directly
    and no test reaches them through the exported function.
- **M3.** With a flat trend (every gene the same level, the spline forced to
  a constant), the moderated variances equal `limma::squeezeVar()`'s
  (`var.post`) and the prior degrees of freedom agree (A11).
  **Oracle:** `[oracle]` `limma::squeezeVar(var, df)`. `[?]` The two differ
  by design in how the trend is fitted (`limma` uses `fitFDist` on a spline
  of its own), so the comparison is exact only for the flat case; I plan to
  assert agreement to 5% there and not at all with a trend.
  - `[[kevin: I agree with "I plan to assert agreement to 5% there and not
    at all with a trend"]]`
  - ✅ RESOLVED (M3): 5% on the flat case, for the moderated variances
    and for $d_0$; no comparison with `limma` when there is a trend.
    Cost: the trended case has no external oracle, only W1 and R1 (the
    rule file) and the invariants M5, M7, M8.
  - After finding F6 of the red set (Kevin, 2026-12-05, option (c)):
    "5%" is on average and for at least 95% of the genes one by one, and
    every gene is within 15%. The port has no switch that forces the
    spline flat, so on trendless data the fitted curve wanders at its
    ends and the largest single difference is 10.5%.
- **M4.** The branch `excess <= 0` (no spread beyond sampling noise): every
  gene gets the trend, the result does not depend on the gene's own
  variance. Built by handing in variances that are all equal.
  **Oracle:** `[invariant]` output constant when the input is constant.
  Pitfall *a branch that has never executed*.
- **M5.** Shrinkage is between the gene's variance and the prior: for every
  gene `min(s_g^2, s0_g^2) <= moderated <= max(...)`.
  **Oracle:** `[invariant]`.
- **M6. [DECISION]** A gene with a zero or non-finite residual variance is
  left out of the trend fit (`idx`) and then given
  `(d0 * s0^2 + df * var) / (d0 + df)` with its own `var`, so a non-finite
  `var` gives a non-finite SE and a zero `var` gives the prior scaled by
  `d0 / (d0 + df)`. Current behaviour: as described, no warning. Recommend:
  zero is kept as is (it is a legitimate, if unlikely, value); non-finite
  becomes `NA` in both outputs with a warning that counts the genes.
  **Oracle:** `[oracle]` closed form for the zero case.
  - `[[kevin: Let's go with the recommendation: "Recommend: zero is kept as
    is (it is a legitimate, if unlikely, value); non-finite becomes NA in
    both outputs with a warning that counts the genes". I think this
    decision does not conflict with other decisions.]]`
  - ✅ RESOLVED (M6). I agree that it does not conflict; it combines with
    C4's principle as follows. A gene with $S_g = 0$ stays in
    $\mathcal{G}$: it is left out of the spline fit only (its logarithm
    is $-\infty$), receives $\tilde S_g = d_0 s_{0g}^2 / (d_0 + \nu)$,
    and enters the null fit and the median SE like any other gene. A
    gene with a non-finite $S_g$ or $\mathrm{se}_g$ leaves $\mathcal{G}$
    at step 8: it is in neither the spline, the estimate of $d_0$, the
    null fit nor the median SE, and gets `NA` in both outputs. Cost: in
    the $e \le 0$ branch a zero-variance gene takes the trend like every
    other gene, which is the closed form the test uses there. With P10
    and W6 in place I know of no input that produces a non-finite $S_g$,
    so this branch is tested by handing the moderation helper a vector
    containing `NaN` directly.
- **M7.** `smooth.spline()`'s smoothing parameter is chosen by generalized
  cross-validation, which is deterministic but can sit on a flat criterion.
  The test measures amplification: `covariate_vec` perturbed by `1e-9`
  changes the moderated variances by less than `1e-6` relative on the
  fixture.
  **Oracle:** `[invariant]` continuity. Pitfall *the fixture sits on a
  numerical coin flip*. **[verified: holds]** in the rule file, permuting
  the cells changes `log2fc` by 2e-11 and the SE by 2e-10, which is the size
  this test would see.
- **M8.** Ties in `covariate_vec` (genes with identical mean fitted value,
  as two all-equal genes have): `smooth.spline()` collapses ties with
  weights; the output has one value per gene, in gene order.
  **Oracle:** `[invariant]` length and names; two identical genes get
  identical output.
- **M9.** (Added 2026-12-05, finding F8 of the red set.) Too few distinct
  gene levels for the trend is an error of `.moderate_variance()` that
  says so and gives the count, raised ahead of `stats::smooth.spline()`.
  Levels are counted as the spline counts them (two closer than 1e-6 of
  the interquartile range are one) and over the genes that enter the
  trend; an interquartile range of zero is the same error. Four levels
  return. The guard cannot sit at the top of `eSVD()`: a gene's level
  divides by the fitted library.
  **Oracle:** `expect_error(regexp = )`.

## §7 — Centring

**Proposed contract (revised after C3, C4).** `z_g = lfc_g / se_g` over the
analysed genes; `d0` is the mean of the empirical null fitted by
`multtest()` to those `z`; every analysed gene's reported logFC is
`lfc_g - d0 * median(se)`, the median over the same genes; the SE is not
changed; below a stated gene count there is no centring.

- **C1.** The shift is one number, equal to `null_mean * median(se)` with
  the median over the genes that entered the null fit, and the SEs equal the
  uncentred ones.
  **Oracle:** `[oracle]` `multtest()` called in the test on the uncentred
  `z` returned by the worker.
- **C2.** The shift and `multtest()`'s `method` are stored (A5), so a user
  can undo the centring: `log2fc_vec + shift` equals the uncentred
  coefficient over `log(2)`.
  **Oracle:** `[invariant]`.
  - Changed by A5 (no list on the object): the shift and the method are
    in the *worker's* return value only, and C2 is asserted there. Whether
    they also go on the object is Q2.
  - ✅ RESOLVED (C2, through Q2, pass 2): they go on the object, and C2
    is asserted there too: `log2fc_vec + param$log2fc_shift` equals the
    worker's uncentred coefficient over `log(2)` for every analysed
    gene, and `param$log2fc_null_method` equals the worker's. With no
    centring (C3) the shift is exactly `0` and the method is `"none"`.
- **C3. [DECISION]** Fewer genes than `multtest()` can fit a null to (it
  falls back with a warning under about 40). Options: (a) centre with the
  fallback's estimate and let the warning through; (b) no centring below a
  stated gene count, `shift = 0`, with a warning. Recommend (b); `[?]`
  the gene count, which should be the one `multtest()`'s own fallback uses.
  - `[[kevin: Let's go with the recommendation: "(b) no centring below a
    stated gene count, shift = 0, with a warning.". If there's a fallback
    that multtest uses, please just use that one directly.]]`
  - ✅ RESOLVED (C3) for the behaviour: (b). Still open, the count (Q3),
    because my bullet promised something that does not exist: **`multtest()`
    has no gene count.** Read from `R/multtest.R`: it tries `locfdr`; if
    `locfdr` errors *or warns*, it uses a truncated-Gaussian maximum
    likelihood fit to the central 90% of the statistics; if that fails,
    a moment estimator on the same window; it warns whenever it left
    `locfdr`, and stops only if no estimator returns a finite null. The
    fallback is triggered by `locfdr` failing, at whatever gene count
    that happens.
  - **Measured** `[verified, 2026-12-05]`: `multtest()` on standard
    normal statistics, 200 draws at each gene count.

    | Genes | `locfdr` used | truncated MLE used | error | SD of the null mean | SD times $\sqrt{\text{genes}}$ |
    |---|---|---|---|---|---|
    | 10 | 30% | 70% | 0 | 0.354 | 1.12 |
    | 20 | 39% | 61% | 0 | 0.225 | 1.01 |
    | 30 | 50% | 50% | 0 | 0.213 | 1.17 |
    | 40 | 54% | 46% | 0 | 0.168 | 1.06 |
    | 50 | 58% | 42% | 0 | 0.161 | 1.14 |
    | 75 | 67% | 33% | 0 | 0.128 | 1.10 |
    | 100 | 74% | 26% | 0 | 0.104 | 1.04 |
    | 200 | 86% | 14% | 0 | 0.079 | 1.12 |
    | 500 | 98% | 1% | 0 | 0.052 | 1.16 |
    | 1000 | 100% | 0% | 0 | 0.038 | 1.20 |

    Three things follow. (i) There is no sharp gene count: the share of
    fallbacks falls smoothly, and is still 14% at 200 genes. (ii) The
    fallback's null mean is as accurate as `locfdr`'s: the SD of
    $\hat\delta_0$ is about $1.1 / \sqrt{G}$ at every row, whichever
    estimator ran. (iii) Nothing errors down to 10 genes.
  - **What the count trades.** The shift is $\hat\delta_0 \cdot
    \mathrm{median}(\mathrm{se})$, so its own standard deviation
    is about $1.1 \cdot \mathrm{median}(\mathrm{se}) / \sqrt{G}$:
    centring adds to every gene the same random error of that size.
    At $G = 10$ it is 0.35 of a typical SE, at 50 it is 0.16, at 100 it
    is 0.10. Against that, centring removes a real common shift when
    there is one (W4, C5). Below some $G$ the added error outweighs the
    benefit; that $G$ is a judgment and not a property of `multtest()`.
  - **The two readings of your second sentence, and what I propose.**
    If it meant "use `multtest()`'s gene count": there is none, so a
    number has to be chosen (Q3; I recommend 50). If it meant "when
    `multtest()` falls back, use its fallback estimate rather than
    inventing another": that is what the port does at or above the
    count, by P11: the truncated-MLE null mean is used for the shift and
    the warning passes through. I am *not* proposing to tie "no
    centring" to the fallback being triggered, because that would leave
    14% of 200-gene cohorts uncentred while their neighbours are
    centred, on the strength of a `locfdr` spline warning that says
    nothing about the mean.
  - `[[kevin: Let's use the recommendation, having different behaviors at
    number of genes 10 and 50 as you've stated.]]`
  - ✅ RESOLVED (C3 in full, through Q3, pass 2): the count is 50
    analysed genes, one internal constant, and the function behaves as
    the five rows of the table under Q3 say. I have read "as you've
    stated" as the whole table, its last row included (at 50 genes or
    more, a null fit that returns no finite estimate gives no centring
    and a warning, in place of `multtest()`'s error). Costs: (i) three
    regimes and two boundaries, each with a test (9 and 10 genes for P6;
    49 and 50 here); (ii) a cohort of 10 to 49 analysed genes gets an
    uncentred fold change, so a depth difference between its arms that
    the library missed stays in every gene's logFC (W4's table, the arm
    row), and the warning is the user's notice of it, with
    `param$log2fc_null_method = "none"` the record (Q2); (iii) 50 is a
    judgment and is written in one place, so changing it is one line.
  - **Tests.** C3a: at 49 analysed genes the shift is exactly 0,
    `multtest()` is not called, the warning names the gene count and the
    threshold of 50, and the pair equals the worker's uncentred pair.
    C3b: at 50 the shift equals `multtest()`'s `null_mean` times the
    median SE (C1). C3c: the count is of analysed genes: a cohort of 55
    columns of which 10 are all-zero is not centred. C3d (new, the last
    row): with `multtest()` mocked to stop
    (`testthat::local_mocked_bindings()`), 60 genes give shift 0, method
    `"none"`, one warning, and the uncentred pair.
- **C4. [?]** The median of the SE over which genes: the rule file takes
  `stats::median(se_vec)` over all genes, the non-finite included (so one
  `NaN` SE makes the shift `NA` for every gene), while the null is fitted to
  the finite `z` only. With P1(a) there are `NA` genes by design, so the
  port must choose; I propose the median over the same finite set and will
  test that an `NA` gene does not turn the shift into `NA`.
  - `[[kevin: Can we go with "I propose the median over the same finite
    set and will test that an NA gene does not turn the shift into NA."? I
    think this does not conflict with other tests. Overall, I would want:
    NA should not be involved in any modeling, and there should be a
    fallback value for any NA applied after the modeling.]]`
  - ✅ RESOLVED (C4): yes, and it conflicts with nothing. The median of
    the SE and the null fit are over one set, the analysed genes
    $\mathcal{G}$ after step 8. Your general principle is adopted as the
    rule for the whole function and is written into the formulas above
    as the definition of $\mathcal{G}$:
    1. *No `NA` gene takes part in any pooled computation.* The genes
       outside $\mathcal{G}$ (no count among the tested donors, P1; a
       non-finite variance, M6) are set aside before the step that
       would use them, and are absent from the donor offsets (step 4),
       the variance model (step 5, P2), the spline and $d_0$ (step 7),
       the null fit and the median SE (step 9).
    2. *Their value is written after the modelling.* Once the analysed
       genes have their final pair, the genes set aside are filled in.
    The one thing I am not sure I read correctly is what the "fallback
    value" is. I have taken it to be `NA` in both vectors, which is what
    P1 and M6 say in the answers you gave; if you meant a number (for
    example `logFC = 0` with a large SE), that is a different contract
    and P1's test changes. Q4.
  - `[[kevin: Let's go with your recommendation: "NA_real_ in both
    vectors, and so NA in the logFC and logFC_se columns of
    report_results()"]]`
  - ✅ RESOLVED (C4's reading, through Q4, pass 2): the value written
    after the modelling is `NA_real_` in both vectors. Costs: a user's
    `mean()` or `median()` over either column needs `na.rm = TRUE`, and
    the roxygen of `report_results()` says which genes are `NA` and why
    (no count among the tested donors; a non-finite variance); R8
    already asserts that the two vectors are `NA` for the same genes.
  - **Test.** C4a: appending an all-zero gene, and separately handing
    the centring helper one gene with `se = NaN`, leaves the shift
    finite and identical to the shift without that gene, and the other
    genes' output unchanged.
- **C5.** A cohort where every gene is null and a constant `c` is added to
  the log donor means of the case donors (a depth error between arms): the
  centred logFC has median within `0.5 * median(se)` of zero while the
  uncentred one is near `c / log(2)`.
  **Oracle:** `[invariant]` of the model (a shift common to all genes is
  not a fold change). Seeds: five, all must pass.
- **C6.** With a planted effect on 10% of the genes, the centring does not
  remove it: the mean centred logFC of the planted genes is within 3 SE of
  the truth. Teeth: the same test fails if the shift is replaced by the
  mean of all `z`.
  **Oracle:** `[oracle]` the generating truth, on the log scale the rule
  estimates (R4). **[verified: holds]** 20 donors, 500 genes, 10 with an
  effect of 1 nat: mean reported `log2fc` 1.431 against 1.443.

## §8 — The whole rule

- **R1.** The port's worker on a fitted `eSVD` object equals the rule file,
  sourced unedited from `autoresearch_lfcse/notes/` into its own
  environment and called on a view built from the same object with the
  unfloored library, gene by gene, to 1e-8 relative, on every input the
  rule file accepts (dense counts, at least 10 genes, no all-zero gene).
  **Oracle:** `[oracle]` second implementation. Note the path: the rule
  file is outside the tarball (`.Rbuildignore`d), so under `R CMD check`
  this test cannot find it. `[DECISION]`: (a) copy the rule file to
  `tests/testthat/assets/`-style location inside `tests/` as a frozen
  reference (about 190 lines of R, no binary); (b) skip under
  `R CMD check` and run under `devtools::test()` only. Recommend (a); a
  skip that CRAN's machines always take is a test that is not run.
  - Not answered in pass 1 (the decision sits inside a test bullet and
    was easy to miss): Q9. Two consequences of pass 1 for this test,
    whichever way Q9 goes. The inputs the rule file accepts are a strict
    subset of the port's, so R1 is run on dense counts, at least the
    centring count of genes, no all-zero gene, no dropped design column
    and exactly donor-constant covariates; on every other input the two
    are *meant* to differ (P1 to P3, G4, C3, C4). And the library handed
    to the rule file is the port's own (L1), so R1 holds at any library
    setting.
  - `[[kevin: Let's actually use "(b) skip R1 under R CMD check" because
    there's no guarantee that the implementation in autoresearch_lfcse is
    correct.]]`
  - ✅ RESOLVED (R1, through Q9, pass 2): (b), against my recommendation.
    No copy of the rule file goes under `tests/`. R1 reads it where it
    is, `autoresearch_lfcse/notes/RULE_nov11_claude.R`, found from the
    test directory with `testthat::test_path("..", "..", ...)`, and
    skips when the file is absent. Costs and consequences:
    - Under `R CMD check`, on CRAN and on this machine alike, the
      tarball has no `autoresearch_lfcse/`, so R1, R2 and W1 (which
      re-runs the rule file's body line by line) are skips there. They
      run under `devtools::test()` from a clone. The skip count of each
      mode is reported with the suite's result; in a clone with `limma`
      installed it stays 0.
    - Your reason changes what R1 *is*. The rule file is the
      implementation the four banks and the two split-half studies
      scored, so R1 shows that the port is the rule that was studied; it
      is not evidence that either is correct. The correctness of the
      port rests on the oracles that do not read the rule file: S1 and
      L2, L3 (donor sums against a loop and against the posterior's
      library), W2 (`stats::lm.wfit()`), W3 and W7 (`stats::t.test()`,
      `stats::var()`), M1 (`stats::uniroot()`), M3 (`limma`), C1
      (`multtest()` called in the test), R3, R5 and C6 (the generating
      truth). All of those run under `R CMD check` except M3 without
      `limma`.
    - If R1 or W1 fails while those pass, the disagreement is a finding
      about the rule file, and so about the studies; it is reported to
      you, and the port is not changed to match the rule file.
    - The trended moderation (step 7 with a non-flat trend) has no
      oracle other than the rule file (M3's cost in pass 1), so under
      `R CMD check` it is covered by the invariants M5, M7 and M8 and
      the continuity test M2c only.
  - **What R1 is for, asked by Kevin after pass 2.** There are two
    implementations of one estimator: the rule file (`report_lfc_se()`,
    190 lines of research code, whose numbers are what the four banks
    and the two split-half studies scored) and the port in `R/`
    (rewritten: sparse donor sums, a library summed in blocks, helpers,
    guards). R1 asks one question, *is the port the same function as
    the rule file on the inputs the rule file accepts*: fit a small
    cohort, call the port's worker, call `report_lfc_se()` on a view of
    the same object carrying the port's unfloored library, and require
    the two `log2fc` and the two `se` vectors to agree gene by gene to
    1e-8. It catches a transcription error (weights transposed, `n`
    for `n - q`, natural log for log2, a spline argument dropped, the
    median SE taken over the wrong genes). It cannot catch an error the
    two share, and it says nothing on the inputs where they are meant
    to differ. R2 is R1 over a grid of cohorts; W1 is R1 on the
    intermediate values, to say at which step a disagreement starts.
    Q9 decided only where the reference file is read from, and so
    whether these three run on CRAN's machines.
  - ✅ CONFIRMED (Q9), after the explanation: `[[kevin: Let's keep
    (b).]]` Kept knowing that (a) and (b) compare against the same rule
    file and differ only in whether R1, R2 and W1 run on CRAN's
    machines.
- **R2.** R1 over a grid, not at one setting: `k` in {2, 5}, with and
  without donor covariates, with a cell-level covariate, balanced and 3:9
  arms, 6 and 20 donors (pitfall *equivalence at the defaults only*).
  **Oracle:** as R1.
- **R3.** Null calibration: on five simulated null cohorts (20 donors, 300
  genes, donor-level log-normal variation), the SD of `log2fc / se` over
  genes lies in [0.85, 1.15].
  **Oracle:** `[oracle]` the generating model. **[verified: holds]** one
  cohort: 0.978. The interval is the estimator's, not a tight tolerance
  (pitfall *recovery tolerance that belongs to the estimator*); the five
  seeds are fixed and listed.
- **R4. [?]** The estimand. The rule regresses the *log* of donor means, so
  it estimates the difference between arms of the mean log donor
  expression, which equals the log ratio of arm means only when the arms
  have the same donor-to-donor variance on the log scale. The deleted
  function documented a ratio of arithmetic means. Which one does the
  documentation of the port promise? I recommend documenting it as the
  difference of mean log donor expression (as `dreamlet` and `limma-voom`
  report) and saying so in `report_results()`; R3, C6 and R5 generate their
  truth on that scale.
  - `[[kevin: Let's go with the recommendation: "I recommend documenting it
    as the difference of mean log donor expression"]]`
  - ✅ RESOLVED (R4): the documentation promises the difference between
    arms of the mean log2 donor expression, adjusted for the donor-level
    covariates, and not a ratio of arithmetic means; the formula for the
    gap between the two, $(s_1^2 - s_0^2)/2$ nats, is in *What the pair
    estimates* above and goes into the roxygen. Cost: the deleted
    function promised a ratio of means, so `NEWS.md` for 1.3.0 states the
    change of estimand, and D4's rewrite of the article uses the new
    wording. R5 is the test that the port recovers this estimand and not
    the other.
- **R5.** A fixture with unequal donor variance between arms, where the two
  estimands differ by a known amount (`(s1^2 - s0^2) / 2` nats): the port
  recovers the difference of mean logs and not the log ratio of means.
  **Oracle:** `[oracle]` closed form of the log-normal mean. Pitfall *the
  truth is on the wrong parameterization*.
- **R6.** More cells per donor does not shrink the SE at the cell rate:
  quadrupling the cells of every donor (same donor effects) lowers the
  median SE by less than a factor of 1.3, where `1 / sqrt(4)` would be 2.
  **Oracle:** `[invariant]` of the model (the donor term `tau^2` does not
  depend on depth). Replaces the intent of the deleted T-LFC-07.
- **R7.** The function draws no random numbers: `.Random.seed` is unchanged
  by a call and two calls are identical.
  **Oracle:** `[invariant]`. **[verified: holds]** in the rule file
  (`multtest()` and `locfdr` included).
- **R8.** The output never contains `NaN` or `Inf`: over the grid of R2 plus
  the degenerate inputs of §0 that are not errors, every entry is finite or
  `NA_real_`, and `log2fc` and `se` are `NA` for the same genes.
  **Oracle:** `[invariant]`.
- **R9.** Names and order: both vectors carry the gene names in the order of
  `colnames(dat)`, and equal the result on gene-permuted input permuted
  back.
  **Oracle:** `[invariant]`. Note: this is an invariance the *model does
  not exactly have* for the pooled steps only through floating point; the
  tolerance is 1e-8, not identity.

## §9 — Wiring

- **X1.** `eSVD(bool_diet = FALSE)` and `eSVD(bool_diet = TRUE)` return the
  same `log2fc_vec` and `log2fc_se_vec` (A3; there is no `log2fc_list`
  after A5), and the port adds exactly those two elements to the object
  and exactly four entries to `param` (`log2fc_shift`,
  `log2fc_null_method`, `log2fc_design_kept`, `log2fc_design_dropped`;
  Q2, taken in pass 2), identical on the two paths, and nothing else.
  `log2fc_design_dropped` is `character(0)`, not `NULL`, when nothing was
  dropped, so the entry exists on every object.
  **Oracle:** `[invariant]` two paths, to 1e-8; `setdiff(names())` on the
  object and on `param`.
- **X2.** `eSVD()`'s stored pair equals the exported function called on the
  non-diet object afterwards, and equals it called on the diet object with
  `seurat_obj` (A4).
  **Oracle:** `[invariant]`.
- **X3.** `eSVD_helper()` with all-zero genes: the reinserted genes are
  `NA` in both vectors, the others equal the fit without padding, and the
  vectors have the original gene order. Requires `pad_vector()` and
  `.remove_reinserted_genes()` to list the new names (both lists were
  emptied of the old ones on 2026-12-04).
  **Oracle:** `[invariant]`.
- **X4.** `report_results()`: `logFC` and `logFC_se` equal the stored
  vectors, by name and not by position (the test permutes the stored
  vector and expects an error or a correct join, per the port's contract);
  an object with neither vector (the stepwise pipeline before the port is
  called) gives `NA` in both columns and no warning (A9, Q1: no stamp,
  nothing that asks which version made the object).
  **Oracle:** `[invariant]`; `expect_silent()` for the object without the
  vectors.
- **X5. [DECISION]** `recompute_pvalue()` at another cap changes the
  nuisance rate and the posterior. The fold change of the port reads
  neither, so it does not change. Options: (a) `recompute_pvalue()` leaves
  the pair untouched; (b) recomputes it anyway. Recommend (a), and the test
  asserts the pair is identical before and after.
  **Oracle:** `[invariant]`.
  - `[[kevin: Let's go with the recommendation: "(a) recompute_pvalue()
    leaves the pair untouched"]]`
  - ✅ RESOLVED (X5): (a). Cost, from L1(b): this is safe only while
    `recompute_pvalue()` cannot change the two library booleans. If it
    can, a recomputed posterior and the stored fold change would use
    different libraries; Phase 3 reads its arguments and, if they
    include either boolean, that becomes a finding.
  - Added by Q2 (pass 2): `recompute_pvalue()` replays `param`, so the
    test also asserts that the four `log2fc_` entries are identical
    before and after, and that their presence does not change what
    `recompute_pvalue()` returns (the replay must not read them as
    arguments of a step).
- **X6.** A rerun of the test step on a changed cohort refreshes
  `param$test_case_individuals` and `test_control_individuals` (the part of
  the deleted T-LFC-19 that was not about the fold change), and the port
  called afterwards uses the new cohort.
  **Oracle:** `[invariant]`; the fold change equals that of the worker
  `.compute_log_fold_change()` called on the edited object's own counts,
  covariates and fitted coefficients with the new arms. (Corrected
  2026-12-05, finding F4 of the red set, confirmed by Kevin: the first
  version said "an object built on the changed cohort from the start",
  which is a refit; the case-control column is a covariate of the fit, so
  a refit gives another fitted library and a correct port would fail.)
  After Q2: a second call of the
  port overwrites its four `param` entries (a rerun that drops a
  different covariate leaves no stale name in `log2fc_design_dropped`).
- **X7.** The stepwise pipeline of the vignette (`initialize_esvd()` to
  `compute_pvalue()`, then the port) gives the same pair as `eSVD()` on the
  same input and settings.
  **Oracle:** `[invariant]`.
- **X8.** The port called before `compute_test_statistic()` (no recorded
  arm individuals): `[DECISION]` stop with a message naming the step to
  run, or derive the arms from `case_control` and `individual`. Recommend
  stop.
  **Oracle:** `expect_error(regexp = )`.
  - `[[kevin: (X8) Let's go with your recommendation: "Stop with a message
    naming compute_test_statistic()"]]`
  - ✅ RESOLVED (X8, through Q8, pass 2): when either
    `param$test_case_individuals` or `param$test_control_individuals` is
    absent, the port stops and the message names
    `compute_test_statistic()` as the step to run first. The arms are
    never derived from `case_control` and `individual`. Costs: the
    recorded vectors are the one definition of the cohort (A8), which is
    what gives Q10's check something to compare the cells against;
    inside `eSVD()` the error is unreachable, since the port runs after
    the test step on both paths (A3), so the test builds the object
    stepwise and stops before the test step.
- **X9.** Every level of `verbose` (0, 1, 2) runs and prints through
  `print()` only at levels above 0.
  **Oracle:** `expect_silent()` at 0; `expect_output()` at 1.
- **X10.** Save and reload: the pair and the four `param` entries (Q2)
  survive `saveRDS()` / `readRDS()` and
  the port gives the same answer on the reloaded non-diet object.
  **Oracle:** `[invariant]`.
- **X11.** (New, from the standing instruction and A6.) No Wald quantity
  is stored or reported. After `eSVD()` on both paths and after
  `compute_log_fold_change()`: the object's new elements are the two
  vectors only and `param`'s new entries are the four of Q2 only (X1),
  none of them a test statistic, a degrees of freedom or a p-value;
  `report_results()` returns exactly the columns it
  returns today; `pvalue`, `pvalue_adj` and `log10pvalue` are identical
  before and after the port is called on an object; and no element name
  of the object or of `param`, and no column of the report, matches
  `wald` or `logFC_p` (case-insensitive).
  **Oracle:** `[invariant]`. Teeth: the test fails if a `logFC_pvalue`
  column is added.
- **X12.** (New, from Q11, pass 2.) `[[kevin: Let's go with your
  recommendation: "Recommend: the two conditions that depend only on the
  input, fewer than 10 non-zero genes (P6) and no residual degrees of
  freedom in the donor design (P7), are checked at the top of eSVD(),
  beside the existing cohort check, so they fail in the first second"]]`
  - ✅ RESOLVED (Q11): `eSVD()` checks P6 and P7 before any fitting; the
    two stops that depend on the fit (P10, W6) stay errors raised by the
    port, and `eSVD()` wraps the port in no `tryCatch()`. What it costs
    and how it is built:
    - *One predicate per definition.* The up-front check and the port
      call the same two unexported helpers (the count of analysed genes
      of P1; the donor design of §4 with G4's tolerance), so the cohort
      refused in the first second is exactly the cohort the port would
      refuse after the fit. P7 needs the covariate matrix, so the check
      sits after `.prepare_esvd_covariates()`, which is still before
      `initialize_esvd()`.
    - The port keeps both checks: the stepwise pipeline and a direct
      call of `compute_log_fold_change()` do not pass through `eSVD()`.
    - G4's warning (a dropped covariate) is raised once, by the port,
      where the `param` entries are written; the up-front call builds
      the design without warning. Confirmed: `[[kevin: Q11: Yes, this
      is good.]]`
    - `eSVD()` now refuses, up front, a cohort it fits today: fewer
      than 10 non-zero genes, or as many design columns as donors. Such
      a cohort used to get a p-value and no fold change; from 1.3.0 it
      gets an error. `NEWS.md` says so.
    - The other input-only stops are already up front and need nothing
      new: the cohort check (P8), and a donor whose cells are in both
      arms, which `eSVD()` refuses by name before the fit (so Q10's
      error cannot be the one that discards a fit).
  - **Tests.** X12a: `eSVD()` on a 9-gene cohort stops with the P6
    message; X12b: `eSVD()` on 4 donors with two donor covariates stops
    with the P7 message, naming the donors and the rank. Both with
    `initialize_esvd()` mocked to stop with another message
    (`testthat::local_mocked_bindings()`), so the test fails if the
    check runs after the fit has started. X12c: the worker on the same
    two inputs raises the same two messages.
    **Oracle:** `expect_error(regexp = )`.

## §10 — Invariances

- **I1.** Permuting the cells (all of `dat`, `covariates`, `individual`,
  `case_control`, `x_mat` together) leaves the pair unchanged to 1e-8.
  **Oracle:** `[invariant]`. **[verified: holds]** rule file, 2e-11.
- **I2.** Renaming the donors, including names whose sort order reverses
  (`d1..d12` to `z12..z1`), leaves the pair unchanged.
  **Oracle:** `[invariant]`.
- **I3.** `individual` as factor, character, integer; a factor with an
  unused level.
  **Oracle:** `[invariant]`. **[verified: holds]** rule file, factor with an
  unused level and reversed levels: difference 0.
- **I4.** Swapping the arms negates `log2fc_vec` (the centring included,
  since the null of `-z` has mean `-d0`) and leaves the SE unchanged, to
  1e-8.
  **Oracle:** `[invariant]`. **[verified: holds]** rule file: 2e-11 and
  3e-10. `[?]` `locfdr` bins `z` on a grid, so exact symmetry is not
  guaranteed in general; if a fixture shows more than 1e-6 the tolerance
  becomes a finding, not a relaxed test.
  - `[[kevin: I agree that "if a fixture shows more than 1e-6 the tolerance
    becomes a finding, not a relaxed test."]]`
  - ✅ RESOLVED (I4): the tolerance stays 1e-8; a larger asymmetry is
    reported to you as a finding about `multtest()` and the test is not
    loosened to pass.
- **I5.** Multiplying the library by a constant (equivalently, adding a
  constant to the intercept's coefficient of every gene) leaves the pair
  unchanged.
  **Oracle:** `[invariant]`. **[verified: holds]** rule file, factor 7.
- **I6.** Multiplying one gene's library by a constant (adding to that
  gene's intercept coefficient) leaves that gene's fold change unchanged;
  its SE may change through the trend (the gene's level moves), so only the
  fold change is asserted.
  **Oracle:** `[invariant]`.
- **I7.** Adding a constant to the log library of every cell of the *case*
  donors changes the uncentred coefficient by that constant for every gene
  and leaves the centred fold change unchanged up to the null fit (C5).
  **Oracle:** `[invariant]`.
- **I8.** Case-control coded as 0/1 numeric, as a two-level factor with
  either level first, and as character labels: the sign of `log2fc_vec`
  follows `case_control_levels` (case over control), as documented for
  `eSVD()`.
  **Oracle:** `[invariant]` plus one hand-built gene whose case donors have
  ten times the counts, asserting `log2fc > 0`.
- **I9.** Named versus unnamed `individual` and `case_control` vectors on
  the object; rownames of `covariates` in a different order from `dat`'s
  are an error, not a silent positional match.
  **Oracle:** `expect_error(regexp = )`.

---

## § Pitfalls coverage

One row per entry of `references/pitfalls.md`, in file order (99 bullets and
17 regime rows).

| Pitfall | Covered by, or why it cannot apply |
|---|---|
| The fixture may not generate from the model | R3, C6: the fixture is a new generator written for these tests (donor-level log-normal means, Poisson counts, known library), checked by R3 before any recovery test is trusted |
| The fixture generates from a neighbouring model | R4, R5: the truth is generated on the log-donor-mean scale the rule estimates |
| The truth is on the wrong parameterization | R4, R5 |
| Generation and estimation disagree on a fixed quantity | L1, L2: the library columns of generation and of the port are stated and compared |
| A stored fitted object is a test reading its own answer back | No stored object: fixtures are built in `helper-fixtures.R` and cached per run; R1's reference is code, not numbers |
| The fixture is aligned | I1, I2, G7, L5, L6 |
| The fixture is small in the wrong dimension | P6, C3, R2 (10 to 300 genes; 6 and 20 donors) |
| The fixture is below a dependency's working range | P6 (`smooth.spline()` needs 4 distinct x), C3 (`locfdr` under about 40 genes) |
| The fixture sits on a numerical coin flip | M7 |
| The fixture is benign | P1, P2, S3, S7, M6, R8 |
| A degenerate column by chance under the seed | L4 and M4 assert their precondition (an entry below 0.1; equal variances) before the test proper |
| A dependency rewrites names | X2: Seurat rewrites `gene_1` to `gene-1` (open item 11 of `CLAUDE_kevin.md`); the diet rebuild is compared by `.get_counts_and_covariates()` |
| Positional indexing of `levels()` | I8, S4 |
| Characterization numbers computed against a fixture later found wrong are wrong | No characterization numbers are planned; every expected value is recomputed in the test |
| Never calls the package | Phase 3 re-read of each body; W2, W3, M1 call the port's helper and an external function |
| The name promises what the body does not check | Phase 3 re-read |
| A branch that asserts nothing | S6, G6, W6, X8, X12 assert the message with `regexp =` |
| A tautology | Phase 3 re-read; R1 compares two implementations, not one with itself |
| A local helper shadowing the package function | R1 sources the rule file into `new.env()`, never the test's global environment (the rule file defines `.donor_design()` and `.moderate_variance()` under the names the port may use) |
| Pinning the bug | No `[snapshot]` bullets in this plan; P1 to P11 are decided before a test is written |
| An impossible assertion | I4, I1, R9 use 1e-8, the measured size being 2e-11 |
| A skip counted as a pass | R1, R2 and W1 skip under `R CMD check` by decision (Q9: the rule file is not in the tarball), and M3 and half of W2 without `limma` (A11); the suite is run with `NOT_CRAN=true` from a clone, where all of them run, and the skip count of each mode is reported |
| Signed cancellation | Every comparison is `expect_equal()` element-wise; C5 asserts the median and also the per-gene SE equality |
| An absolute tolerance on a small quantity | Relative tolerances throughout (SEs are 0.05 to 3) |
| Equivalence at the defaults only | R2, X1 over `bool_diet` and `k` |
| An invariance the model does not have | I6 (SE not invariant), R9 (pooled steps), I4 (`locfdr` grid): each stated at the bullet |
| A warning that escapes a test | P11, C3, G4, M6: every intended warning asserted with `regexp =`; the suite's warning count stays 0 (X4's warning was withdrawn by A9) |
| A saturating heuristic | W5, W6 (the clamp at zero); M4 (the `excess <= 0` branch) |
| `all()` of an empty comparison | G1: the test asserts the number of kept columns, not only `all()` over them |
| Distinctness where width is the property | Does not apply: no restarts or grids in the rule |
| Per-fold agreement on benign data | Does not apply: no folds |
| `%in%` hides `NA` | S6 (`NA` donors), S5 |
| The seed that happens to pass | R3, C5: five listed seeds, all must pass |
| A fallback chain that swallows its own trigger | P11, C3: `multtest()`'s three-stage fallback under `suppressWarnings()` |
| `tryCatch()` on warnings | P11 |
| An argument accepted and never read | X9 (`verbose`), A4 (`seurat_obj` ignored when counts are present: asserted) |
| A wrapper default that overrides the disabling value | A3, X1: `eSVD()` passes nothing to the port that the port's own default would not |
| A user string used as a pattern | L7 |
| The design built from everything in the metadata | G1, G4, G5: the design takes every donor-constant column of `covariates`, including a one-hot batch column carried by one donor |
| A dependency's default slot | X2: the diet rebuild names the assay and layer through `.get_counts_and_covariates()` (existing tests) |
| A formula interface on a design matrix | Does not apply: no formula interface; W2 uses `lm.wfit()` on the matrix |
| Rank deficiency warned about and then used | G4, P13: the dependent column is dropped and named, and the fit is on the reduced design (G4a asserts equality with the hand-reduced fit) |
| A type that depends on the data | R8, P9: the return is two named numeric vectors whatever the input; one gene, or all genes `NA`, included |
| A dependency's return object indexed by position | C1: `multtest()`'s list is read by name; M-series: `stats::predict(spline)$y` by name |
| A failed step that looks converged | M2: `.trigamma_inverse()` runs 50 Newton steps and returns its last value with no signal if it did not converge, and returns -107.6 for an input of -1; M2's suggestion, taken in pass 2 (Q7), makes both an error |
| A warning raised from inside compiled code | Does not apply: the port is R only |
| Two implementations with different defaults | X1, X7 |
| A branch that has never executed | M4, W5, X9, the diet branch of A4 |
| A method assumed on the input | P5, S2 (`rowsum()` on a `dgCMatrix`) |
| Indexing a named vector by a factor | I3, S4: the donor's arm and library sums are looked up by `as.character()` |
| Positional matching with no check | I9, X4, G7 |
| Silent intersection | S5, L6, I9 |
| An unvalidated response | P1, P10; negative counts: D1 (asserted once, in `initialize_esvd()`) |
| `x[-integer(0)]` is `x[integer(0)]` | L5, G3: the excluded columns are selected by name (`setdiff()`), never by negative index; a design with no case-control column among `covariates` is tested |
| `pmin()` clamps out-of-range indices | Does not apply: no index arithmetic |
| Small mechanical traps of the language | Phase 3 grep of the new file for `1:`, missing `drop = FALSE` (one donor covariate, one gene), `T`/`F`, scalar `&`; R8 with a single donor-level covariate |
| Tail probabilities composed outside log space | Does not apply: A6(a), the port computes no p-value (X11) |
| A reported quantity that underflows what was computed | L3, P10: `exp()` of the linear predictor underflowing to 0 or overflowing to `Inf` |
| An arbitrary-precision dependency on plain doubles | Does not apply |
| A bracket whose bound is a data quantity | M1 (the oracle's `uniroot()` bracket is fixed, wide, and asserted to contain the root) |
| A commented-out equivalence test is a finding | None found in the remaining test files for this scope |
| An optimizer free on a bounded parameter | W5: `tau^2`, `phi` clamped at zero |
| A fallback estimator with no measured bias | M4 (trend only), C3 (no centring): each fallback's output is compared with the main path on an input where both are valid |
| Population versus sample variance | W7 |
| Non-determinism from a dependency's RNG | R7 |
| Catastrophic cancellation in a one-pass variance | W1: `mean(sq) - slope * mean(1/mu)` on a fixture with large counts, against a two-pass least squares (`stats::lm.fit()`) |
| Recovery tolerance that belongs to the estimator | R3, C6 |
| A `NaN` gradient is invisible to BFGS | Does not apply: no `optim()` |
| A two-tiered objective guard is deliberate | Does not apply |
| A heuristic derived at one `p` and used at another | P6, C3, R2 across gene counts; the 3-SE and spline defaults were tuned on banks of 200 to 2000 genes |
| Ties and endpoints | M8 |
| Effective sample size | R6, W7: the unit is the donor |
| Two floors on the cohort | P7, P8, A8 |
| A guard that counts the wrong thing | P7: residual df count donors less the design's rank, not donors per arm |
| Power thresholds versus correctness thresholds | P6, P7, C3: each minimum is stated as the point below which the number is wrong or undefined |
| Filter order | S5, X3 |
| Removing a degenerate feature changes the fit of the others | P2 |
| Multiple testing on the analyzed set only | C4, X3: the null and the median SE are over analyzed genes; padded genes are `NA` |
| One predicate per definition | P8, A8 (`.check_cohort_is_testable()`), P1 (all-zero, `.which_all_zero()`) |
| The wrapper filters, the pipeline refuses | P1, X3, X7: `eSVD_helper()` removes all-zero genes, `eSVD()` and the port must agree on what happens without it |
| The degenerate case that makes an external oracle | W3, M3 |
| A fix that removes a cap exposes what the cap was hiding | L4: removing the floor at 0.1 exposes very small libraries; P10 and the sweep of Phase 4 look for the genes whose SE the floor was holding down |
| Aggregation by position | S1, G7 |
| Scales | R4, C2, A5: natural log inside, log2 reported, the shift stored in log2 |
| Seeding policy | R7: no seed argument is needed because nothing is drawn; asserted |
| the opposite convention | I8 (case over control) |
| a scope the code narrows | L1, G1: "adjusts for the covariates" where cell-level covariates enter the library only |
| a guard stated in one parameterization and coded in another | P3 (constant within donor), P7 |
| the wrong verb for a real property | R4: the roxygen must not say "ratio of means" |
| a default that cannot run | X9, A4: every default argument of the port is exercised by X1 |
| Every rename and every new guard has call sites elsewhere | P0 blast radius; A9 |
| `tryCatch(error = function(e) NULL)` in a caller turns a new guard into an empty result | The study scripts' `.run_rule()` wraps rules in `tryCatch()`; the package has no such caller of the port. Phase 4 greps for one |
| A new guard can kill an existing caller's escape hatch | P8: `min_cells_per_individual = 0` is the existing escape hatch of the cohort check and must keep working for the port |
| Documentation that recommends the broken input | P1: the vignette `eSVD2.Rmd` and `?eSVD` examples are run through the port in Phase 5 |
| An existing weak assertion is a finding | `test_report_results.R` l.26 and `test_nuisance_cap.R` l.687 assert the column names only; after the port X4 asserts the values |
| Two byte-identical copies of a helper | The rule file's `.trigamma_inverse()`, `.moderate_variance()`, `.donor_design()` exist in six rule files outside `R/`; one copy goes in `R/` |
| Dead helpers called only from tests | `.compute_mixture_gaussian_variance()` is still used by the statistic; nothing was orphaned by the deletion (grep on 2026-12-04) |
| Dead branches | M4, W5 |
| Zero coverage on a whole file | The new file is covered by §2 to §8 |
| Regime: Dimension | R2, P6 |
| Regime: Dependency range | P6, C3 |
| Regime: Imbalance | Phase 5: one donor carrying half the cells; one donor with a tenth of the depth (the Green outlying-donor case; reported as measured, since A7(a) ports no diagnostic) |
| Regime: Alignment | I1, I2, G7 |
| Regime: Missingness | S6, S5, P1 |
| Regime: Naming | I3, I9, L7 |
| Regime: Storage | P5, S2 |
| Regime: Options | X9, X1 |
| Regime: Defaults | X1, X7 |
| Regime: Saturation | W5, M4 |
| Regime: Scale | I5, L4, P10 |
| Regime: Perturbation | M7 |
| Regime: Degenerate sizes | P6, P7, P8, S7 |
| Regime: Serialization | X10 |
| Regime: The documented input | Phase 5 |
| Regime: The long-form docs | Phase 5: `eSVD2.Rmd` rebuilt and read; `asd.Rmd` needs its section rewritten |
| Regime: A second machine | Phase 5: R1's path to the rule file; Windows and Linux checks are open item 17 |

## Further decisions that belong to no one function

- **D1. [?]** Non-integer or negative counts. The rule adds half a count and
  takes a logarithm; a negative donor sum below -0.5 gives `NaN`. Does the
  port assert non-negative counts, as `initialize_esvd()` may already do
  upstream? I did not trace that check.
  - `[[kevin: eSVD should assert non-negative counts in the most upstream
    function, and other downstream functions do not need to explicitly
    test for it.]]`
  - ✅ RESOLVED (D1). Traced on 2026-12-05: **no function in `R/` asserts
    it today.** `initialize_esvd()` sets `NA` counts to zero and checks
    the covariates; nothing checks the sign (a negative count is caught,
    if at all, by `glmnet`'s Poisson family complaining about the
    response). So this answer is a change to existing code, outside the
    new file: `initialize_esvd()`, the first step of the stepwise
    pipeline and the step `eSVD()` calls before any fitting (and so
    `eSVD_helper()` too), stops when any count is negative, with a message
    that gives the number of negative entries; on a `dgCMatrix` the
    check is on `dat@x` and does not densify. The port has no check of
    its own. Costs: (i) the half-count logarithm of step 2 is therefore
    never reached with $y_{dg} < 0$ through the package's own routes;
    (ii) one route does not pass through `initialize_esvd()` again, a
    diet object whose counts are rebuilt from `seurat_obj` (A4), and
    there `.get_counts_and_covariates()` checks the rebuild against the
    fit, which had passed the assertion; (iii) non-integer counts are
    not refused, since your answer names the sign only.
  - **Test D1a.** `initialize_esvd()` with one count set to -1, dense
    and sparse: an error whose message gives the count of negative
    entries (`expect_error(regexp = )`). An existing-function test, so it
    goes in a `_claude` test file beside the existing initialization
    tests.
- **D2. [DECISION]** The half count attenuates genes with more than 95%
  zeros (slope against the truth measured in the 2026-11-12 report). Ported
  as measured, with a sentence in the roxygen; no change. Confirm.
  - `[[kevin: Yes, I agree with "Ported as measured, with a sentence in the
    roxygen"]]`
  - ✅ RESOLVED (D2).
- **D3. [DECISION]** The old tests' three slow statistical tests
  (T-LFC-15 to -17: bootstrap over donors, planted effect, refitted
  cohorts) are not rewritten. R3, C6 and R6 replace them on a direct
  generator with no eSVD fit, so they run in seconds. Confirm that no
  test of the port needs a refit across cohorts.
  - `[[kevin: Yes, no test of the port needs a refit across cohorts]]`
  - ✅ RESOLVED (D3). Cost: nothing in the suite checks the port on a
    *fitted* library across replicate cohorts; that evidence stays in
    the four banks and the two split-half studies, outside the package.
- **D4. [?]** `vignettes/articles/asd.Rmd`: rewrite the fold-change section
  for the new pair in Phase 4, which needs the 2024 ASD fit rerun, or leave
  the article without one?
  - `[[kevin: Yes, rewrite the fold-change section for the new pair in
    Phase 4. This will require an ASD rerun]]`
  - ✅ RESOLVED (D4): rewritten in Phase 4, with the ASD cohort refitted
    under 1.3.0 from `PAPER_DATA` (Velmeshev). Cost: the refit is the
    slow step of Phase 4 and cannot run under `R CMD check`; the
    article's chunks stay `eval = FALSE` with the rendered figures
    committed, as now. The section uses R4's wording for the estimand
    and A6's for the p-value.
- **D5.** (New, from A6.) The documentation states that the p-value is
  posterior-based and the fold change and its SE are Wald-like, in the
  terms listed under A6, in every place a user meets the three columns:
  the roxygen of `compute_log_fold_change()`, `report_results()` and
  `eSVD()`, `README.md`, `NEWS.md` (1.3.0), `vignettes/eSVD2.Rmd` and the
  ASD article. Not a unit test. Checked in Phase 4 by reading each
  rendered page, and by `R CMD check` for the `.Rd` files.

## Out of declared scope

- The p-value pipeline, the posterior and the nuisance rate (unchanged).
- A Wald p-value from the pair (A6) and the outlying-donor switch and its
  diagnostic (A7): decided out in pass 1, and not to be added later
  without a new decision.
- Any acknowledgement of objects saved by 1.2.0 (A9, Q1): no code asks
  which version made an object, and no test covers such an object.
- Non-integer counts (D1 covers the sign only).
- The rules not chosen, and the autoresearch harnesses.
- Windows and Linux checks (open item 17 of `CLAUDE_kevin.md`).

## § Implementation status

- **Phase 3, 2026-12-05: tests written, red set reported.** 100 tests in
  four `_claude` files under `tests/testthat/` and one helper. On the
  working tree: D1a fails (as intended), 98 skip until the port exists, 1
  passes as written. Against a trial port in a scratch copy: 375 of 378
  tests of the whole suite pass. The report, with nine findings (F1 to F9)
  of which four need an answer, is
  `additional_context/red-set_2026-12-05_donor-wls.md`. Nothing in `R/` was
  changed.
- **Phase 3 closed, 2026-12-05.** Kevin answered every finding (F1 to
  F8) over two passes; the edits they call for are made. 104 tests in
  the four `_claude` files (M9, G6f twice and R10 added; R10 pins the
  worker's assembly of the SE from its helpers). Two existing files were
  edited on his answers: `test_cohort_filter.R` (T-COH-11b keeps `Sex`,
  loses `Age`) and `helper-fixtures.R` (the "uncentred" warning is
  muffled in `.esvd_run()` and `.helper_run()`). Working tree: 382
  tests, 278 existing pass, D1a fails as intended, 102 skip, 1 passes.
  Trial port in a scratch copy: 382 of 382 pass, 0 skipped, 1 warning
  (T-ESVD-12 calls `eSVD()` directly on 20 genes).
- Phase 4 has not started. It is built to the `_claude` tests without
  editing them, in a fresh session.

## Suggested sequencing

1. Done in pass 1: §1 (A1 to A11), the P decisions, R4 and C4.
2. Done in pass 2: Q2 to Q11. No question is open. Next: Kevin says
   which IDs to implement.
3. Phase 3, in a fresh session, cheap first: §2 and §3 (oracles by loop), §6 (`uniroot`,
   `limma`), §5 (`lm.wfit`, `t.test`), then R1 and R2, then §10, then §9.
4. Phase 4 builds the function to the red set; Phase 5 runs the regime rows.

## § Open questions

Resolved before this file was written (asked on 2026-12-04):

- `report_results()` until the port lands: `[[kevin: Keep both columns as
  NA]]`. Done; cost: `asd.Rmd`'s volcano chunks draw nothing until the port.
- `case_var` / `control_var`: `[[kevin: If these are needed to compute the
  original eSVD's p-value, then keep them. However, if they don't impact the
  p-value calculation, then please remove them.]]` Removed: nothing read the
  stored vectors (`.compute_df()` and `compute_test_per_gene()` recompute the
  arm variances). Cost: open item 20 of `CLAUDE_kevin.md` (`.compute_df()`
  could read the stored variances) no longer applies.

### Resolved in pass 1 (2026-12-05)

Each is folded into its bullet with the verbatim annotation and its costs.
The one-line version:

| ID | Decision | Main consequence |
|---|---|---|
| header | No Wald p-value stored anywhere | X11 |
| P1 | `NA` pair for a gene with no count; out of every pooled step | also out of the donor offsets |
| P2 | All-zero genes not in the variance model | other genes' output independent of them |
| P3 | Donor-level decided with a relative tolerance | tolerance `sqrt(.Machine$double.eps)`, donor value is the mean |
| P4 | No check of cell-level arm agreement (**superseded in pass 2 by Q10: the check is made**) | G6 rewritten; reading in Q10 |
| P5 | Sparse donor sums, counts never densified | S2, L3 |
| P6 | Stop under 10 analysed genes | three regimes by gene count with C3 |
| P7 | Stop when residual df under 1 | 1 and 2 df run, noisy, no warning |
| P8 | Same cohort check as the test | `min_cells_per_individual = 0` still the way through |
| P9 | No exported matrix method; named columns asserted | |
| P10 | Library sums asserted positive and finite | |
| P11 | `multtest()`'s warning not suppressed | frequent at a few hundred genes; recording is Q2 |
| P12 | See W6 | clamped slope needs no fix ($\hat\tau^2$ cancels) |
| A1 | `compute_log_fold_change()` | |
| A2 | One `eSVD` method, unexported worker | worker returns the intermediates |
| A3 | Runs inside `eSVD()` on both paths, before the diet | after the test step has written `param` |
| A4 | `seurat_obj` for a diet object | |
| A5 | Two vectors, no list | shift not recoverable from the object unless Q2 is taken |
| Q1 | The vectors are `log2fc_vec` and `log2fc_se_vec`; 1.2.0 objects of no concern | a 1.2.0 object shows its old pair in the new report |
| A6 | No Wald p-value; docs say posterior p-value, Wald-like logFC and SE | D5, X11 |
| A7 | Fall-back not ported, no diagnostic | Green-like cohorts unflagged |
| A8 | Recorded individuals and the cohort check | port cannot run before the test step (Q8) |
| A9 | No acknowledgement of 1.2.0 objects | the rename it chose was undone by Q1 |
| A10 | Version 1.3.0 at the port | |
| A11 | `limma` in `Suggests` | two tests skip without it |
| L1 | Library follows the recorded settings | L2 stronger; non-default setting unstudied |
| W6 | Stop when both variance constants are zero | |
| M3 | 5% agreement with `limma` on the flat case only | no external oracle with a trend |
| M6 | Zero variance kept; non-finite to `NA` with a warning | |
| C3 | No centring below a gene count | the count is Q3 |
| C4 | Median SE over the analysed genes; `NA` out of all modelling | "fallback value" reading is Q4 |
| R4 | Estimand: difference of mean log donor expression | `NEWS.md` states the change |
| X5 | `recompute_pvalue()` leaves the pair alone | safe only if it cannot change the library |
| I4 | Tolerance stays 1e-8; a larger asymmetry is a finding | |
| D1 | Non-negative counts asserted once, upstream | new check in `initialize_esvd()`; none exists today |
| D2 | Half count ported as measured | |
| D3 | No refit across cohorts in the suite | |
| D4 | ASD article rewritten in Phase 4 | needs the ASD refit |

### Resolved in pass 2 (2026-12-05)

Kevin's answers are in
`additional_context/2026-12-05_test-plan-donor-wls_decisions_round2.txt`.
Each is quoted verbatim under its question below and resolved, with its
costs, at the bullet named in the last column.

| ID | Decision | Took the recommendation? | Main consequence | Folded in at |
|---|---|---|---|---|
| Q2 | Four `param` entries: `log2fc_shift`, `log2fc_null_method`, `log2fc_design_kept`, `log2fc_design_dropped` | yes | the centring can be undone from the object; a rerun must overwrite all four | A5, C2, X1, X5, X6, X10 |
| Q3 | Stop under 10 analysed genes; no centring from 10 to 49; centre from 50 | yes | 10 to 49 genes: uncentred fold change, with a warning | C3 |
| Q4 | `NA_real_` in both vectors for a gene outside the analysed set | yes | `NA` in both columns of `report_results()` | C4 |
| Q5 | Dependence tolerance 1e-2 on centred columns | yes | a kept column can still multiply the SE by up to 100, silently | G4, P13 |
| Q6 | Donor-offset step ported unchanged | yes | two side effects left alone | W4 |
| Q7 | `.trigamma_inverse()` asserts $x > 0$ and its convergence | yes | tested on the helper only | M2 |
| Q8 | Called before the test step, the port stops naming `compute_test_statistic()` | yes | the recorded vectors are the one definition of the cohort | X8, A8 |
| Q9 | R1 skipped under `R CMD check`; no copy of the rule file ships | **no** (I recommended the copy) | R1, R2 and W1 run from a clone only; R1 shows agreement with the studied rule, not correctness | R1, W1 |
| Q10 | A tested donor whose cells disagree with its recorded arm is an error naming the donor | **no** (I recommended no check); supersedes P4 of pass 1 | G6 is an error again; fires only on a stale record | P4, A8, G6 |
| Q11 | P6 and P7 are checked at the top of `eSVD()` | yes | `eSVD()` refuses up front two cohorts it fits today; new test X12 | X12, A3 |

### Still open after pass 2

None. The plan is ready for Phase 3 once Kevin says which IDs to
implement.

### The questions of pass 1, with their answers

Q1 was settled in conversation on 2026-12-05; Q2 to Q11 were answered in
pass 2. Each question is kept as it was asked, with its recommendation,
and the answer follows it.

- **Q1. The names of the two stored vectors (A5 against A9).** The two
  answers conflict. A5: `[[kevin: ... we can use also "Proposal:
  log2fc_vec, log2fc_se_vec" ...]]`. A9: `[[kevin: Let's go with: "(b)
  rename the stored vectors". You don't need to implement the new
  functions in a way that acknowledges the previous log-fold-change
  calculations.]]` They cannot both hold, and the choice has a cost
  either way:
  - (a) New names. An object saved by 1.2.0 has nothing under them, so
    `report_results()` prints `NA` for it. Nothing reads the old fields.
    This is what makes "no acknowledgement" safe.
  - (b) Keep `log2fc_vec` / `log2fc_se_vec`, with no stamp. Then
    `report_results()` of 1.3.0, given an object saved by 1.2.0 (Tati's
    four cohort fits in `TATI_ESVD_OUT`, every fit in the banks, the
    split-half fits), prints the *old* delta-method pair under `logFC`
    and `logFC_se` with nothing to tell it from the new one.
  - Recommend (a), with the names `donor_log2fc_vec` and
    `donor_log2fc_se_vec`. Any other pair of names is as good; I need
    the spelling.
  - `[[kevin, 2026-12-05, in conversation: For Q1, you can ignore any
    concerns about the old 1.2.0 version.]]`
  - ✅ RESOLVED (Q1): the only reason to rename was the 1.2.0 objects,
    so with that concern set aside the vectors keep A5's names,
    **`log2fc_vec` and `log2fc_se_vec`**. Nothing in the port reads,
    checks or warns about where an object came from. Accepted cost, on
    the record: `report_results()` of 1.3.0 given an object saved by
    1.2.0 prints that object's old delta-method pair under `logFC` and
    `logFC_se`. X4's last clause changes accordingly: an object with
    *neither* vector gives `NA` in both columns and no warning.
- **Q2. What else the port records on the object (A5 against P3 and
  P11).** `[[kevin, 2026-12-05: For Q2, please make a concrete
  recommendation and I'll take a look. I'm not opposed to having many
  stored objects, but I don't want to be excessive.]]`
  **Concrete recommendation: four entries in `param`, and nothing else.**
  `param` is where every step already records what it did
  (`test_case_individuals`, `posterior_library_min`, and so on), each
  entry prefixed by its step; these follow that convention.

  | Entry in `param` | Type | What it holds | Why it earns its place |
  |---|---|---|---|
  | `log2fc_shift` | one number, log2 units | what step 9 subtracted from every gene; `0` when there was no centring | the only way to recover the uncentred fold change: `log2fc_vec + log2fc_shift` |
  | `log2fc_null_method` | one string | `"locfdr"`, `"truncated_mle"` or `"simple"` as `multtest()` reports it; `"none"` when there was no centring | says on a saved object whether the shift came from a degraded null (P11); a warning is gone once the session ends |
  | `log2fc_design_kept` | character vector | the columns of $D$ after the constant and the arm, in order | says what the fold change is adjusted for (P3) |
  | `log2fc_design_dropped` | character vector, usually empty | covariates dropped as dependent (G4) | the one case where the reported number is *not* adjusted for something the user supplied |

  Deliberately left out, so the list stays short: $\hat\tau^2$ and
  $\hat\phi$, the residual and prior degrees of freedom $\nu$ and $d_0$,
  the null's standard deviation, the donor offsets $m_d$, and the
  per-gene $a_g$ and $S_g$. None is needed to read or to undo the
  reported pair, and the degrees of freedom in particular would mostly
  serve a t-test on the pair, which the package does not offer (A6). The
  worker still returns all of them for the tests (A2). If you would
  rather have nothing, the alternative is the two vectors alone, with
  the warnings as the only record.
  Tests if taken: C2 on the object (`log2fc_vec + param$log2fc_shift`
  equals the worker's uncentred value); the four entries are identical
  on both `eSVD()` paths (X1) and survive `saveRDS()` (X10);
  `log2fc_design_dropped` is `character(0)`, not `NULL`, when nothing
  was dropped.
  - `[[kevin: Yes, let's use the recommendation: recording log2fc_shift,
    log2fc_null_method, log2fc_design_kept, and log2fc_design_dropped.]]`
  - ✅ RESOLVED (Q2): the four entries, and none of the quantities listed
    as left out. Costs:
    - A second call of the port must overwrite all four (X6);
      `recompute_pvalue()` replays `param` and must neither change them
      nor read them as arguments of a step (X5).
    - `log2fc_null_method` has a fourth value, `"none"`, which
      `multtest()` never returns: it marks no centring, whether from
      fewer than 50 analysed genes or from a null fit with no finite
      estimate (Q3's table, rows 2 and 5). The warning tells the two
      apart; the object does not.
    - `log2fc_design_kept` lists the covariate columns only (the
      constant and the arm are always there), so it is `character(0)`
      for a cohort with no donor-level covariate.
    - X11 still holds: none of the four is a statistic, a degrees of
      freedom or a p-value.
- **Q3. The gene count for centring, which is C3's count: one number,
  not two.** `[[kevin, 2026-12-05: For C3, can you propose a concrete
  recommendation? ... For Q3 -- can this threshold also be used for
  C3?]]` Yes: Q3 is not a separate threshold, it *is* the "stated gene
  count" of C3(b), and I should have said so. `multtest()` supplies no
  number (table under C3), so one is chosen here.
  **Concrete recommendation for C3 in full**, with $G$ the number of
  analysed genes and one internal constant, 50:

  | Analysed genes $G$ | What the function does | Message |
  |---|---|---|
  | $G < 10$ | stops (P6) | error naming $G$ and the minimum of 10 |
  | $10 \le G < 50$ | runs steps 1 to 8; **no centring**: shift 0, `multtest()` not called | one warning: $G$ analysed genes, fewer than the 50 needed to centre, fold changes reported uncentred |
  | $G \ge 50$, `locfdr` fits | centres with `locfdr`'s null mean | none |
  | $G \ge 50$, `locfdr` fails | centres with the null mean of `multtest()`'s own fallback (truncated MLE, then the moment estimator) | `multtest()`'s warning, passed through once (P11) |
  | $G \ge 50$, no estimator returns a finite null | no centring, shift 0 | one warning saying so, in place of `multtest()`'s error |

  Why 50 and not another number: the shift's own standard deviation is
  about $1.1 \cdot \mathrm{median}(\mathrm{se}) / \sqrt{G}$, an
  error added identically to every gene. At 50 genes that is 0.16 of a
  typical SE, which raises a gene's total error variance by about 2.5%;
  at 10 genes it is 0.35 of an SE and 12%. The rule was tuned and scored
  on banks of 200 to 2000 genes, so anything under 200 is extrapolation,
  and 50 is roughly where the extrapolated cost stops being negligible.
  It is a judgment: 30 or 100 would be defensible and I would not argue
  with either. The last row is new and is there because the port runs
  inside `eSVD()` (A3): an error from the null fit at that point would
  discard a finished fit over a centring constant (see Q11). It did not
  occur in 2,000 probe draws at 10 to 1000 genes.
  - `[[kevin: Let's use the recommendation, having different behaviors at
    number of genes 10 and 50 as you've stated.]]`
  - ✅ RESOLVED (Q3): the table above is the contract, all five rows.
    Costs and tests at C3.
- **Q4. The "fallback value" for an `NA` gene (C4).** `[[kevin,
  2026-12-05: For Q4, what is your recommendation?]]`
  **Recommendation: `NA_real_` in both vectors**, and so `NA` in the
  `logFC` and `logFC_se` columns of `report_results()`. Three reasons.
  1. *The package already draws this line, and this follows it.* When
     `eSVD_helper()` reinserts the genes it removed, `.reinsert_genes()`
     fills **estimates** with `NA` (`teststat_vec`, `case_mean`,
     `control_mean`, the degrees of freedom) and **decision quantities**
     with a neutral number (`log10pvalue = 0`, `fdr = 1`), the second so
     that `which(fdr < 0.05)` never meets a missing value. A fold change
     and its SE are estimates. The same gene would then read `NA` for
     its test statistic, its two means, its fold change and its SE, and
     `p = 1`, `fdr = 1`: one consistent row.
  2. *Any number would be read as an estimate.* `logFC = 0` says "no
     change was measured", and a gene with no counts measured nothing.
     A number also needs an SE: a small one claims precision, and a
     large one (or `Inf`) puts a point at zero on every volcano plot and
     enters any `mean()` or `median()` a user takes over the column.
     `NA` is dropped by plotting functions and forces `na.rm = TRUE`
     elsewhere, which is the correct prompt.
  3. *It keeps your principle whole.* A filled-in number that later
     found its way into a pooled step (a re-centring, a meta-analysis
     across cohorts) would be an `NA` gene taking part in modelling
     after all.
  The alternative, if you want a number: `logFC = 0` with
  `logFC_se = NA`, which at least cannot be mistaken for a measured
  null. I would still choose `NA` for both.
  - `[[kevin: Let's go with your recommendation: "NA_real_ in both
    vectors, and so NA in the logFC and logFC_se columns of
    report_results()"]]`
  - ✅ RESOLVED (Q4). Costs at C4.
- **Q11. (New, a consequence of A3.) An error raised by the port inside
  `eSVD()` discards the fit.** The port runs after the factorization,
  the nuisance step and the test, which take 40 to 80 minutes on the
  real cohorts; P6, P7, P10 and W6 are all `stop()`s. Recommend: the
  two conditions that depend only on the input, fewer than 10 non-zero
  genes (P6) and no residual degrees of freedom in the donor design
  (P7), are checked at the top of `eSVD()`, beside the existing cohort
  check, so they fail in the first second; the two that depend on the
  fit (P10, W6) stay as errors, since they mean the fit itself is
  broken. The alternative is for `eSVD()` to catch any error of the
  port, warn, and return the fit with `NA` in both vectors; I recommend
  against it, because a `tryCatch()` that turns an error into `NA` is
  how a real bug gets shipped as missing data.
  - `[[kevin: Let's go with your recommendation: "Recommend: the two
    conditions that depend only on the input, fewer than 10 non-zero
    genes (P6) and no residual degrees of freedom in the donor design
    (P7), are checked at the top of eSVD(), beside the existing cohort
    check, so they fail in the first second"]]`
  - ✅ RESOLVED (Q11): as quoted; no `tryCatch()` around the port. Costs
    and tests at X12.
- **Q5. The tolerance of the design's dependence check (G4).**
  (a) 1e-7, numerical duplicates only; (b) 1e-2, a covariate is dropped
  when the earlier columns explain more than 99.99% of its variance.
  Recommend (b).
  - `[[kevin: Let's go with your recommendation: "(b) 1e-2, a covariate is
    dropped when the earlier columns explain more than 99.99% of its
    variance"]]`
  - ✅ RESOLVED (Q5): (b). Costs at G4.
- **Q6. The donor-offset step (W4).** Port it unchanged, with tests W4a
  and W4b; the two side effects noted there are left alone. Recommend
  yes.
  - `[[kevin: Let's go with your recommendation for W4: "Recommend
    yes."]]`
  - ✅ RESOLVED (Q6). At W4.
- **Q7. `.trigamma_inverse()` outside its domain (M2).** It asserts
  $x > 0$ and its own convergence. Recommend yes.
  - `[[kevin: Let's go with your recommendation: " It asserts x>0 and its
    own convergence."]]`
  - ✅ RESOLVED (Q7). At M2.
- **Q8. The port called before the test step (X8, not answered in
  pass 1).** Stop with a message naming `compute_test_statistic()`, or
  derive the arms from `case_control` and `individual`. Recommend stop;
  A8 makes the recorded vectors the only source of the arms, and
  deriving them would be a second definition of the cohort.
  - `[[kevin: (X8) Let's go with your recommendation: "Stop with a message
    naming compute_test_statistic()"]]`
  - ✅ RESOLVED (Q8). At X8.
- **Q9. Where R1's reference lives (R1, not answered in pass 1).**
  (a) a frozen copy of the rule file under `tests/testthat/`, shipped in
  the tarball (about 190 lines of R); (b) skip R1 under `R CMD check`.
  Recommend (a).
  - `[[kevin: Let's actually use "(b) skip R1 under R CMD check" because
    there's no guarantee that the implementation in autoresearch_lfcse is
    correct.]]`
  - ✅ RESOLVED (Q9): (b), against the recommendation. Costs at R1; the
    main one is that R1, R2 and W1 run from a clone only, and that R1 is
    read as agreement with the studied rule and not as proof of
    correctness.
- **Q10. P4 read with A8.** Each donor's arm is the recorded vector it
  is in; no check that its cells' `case_control` entries agree; a
  disagreeing cell is summed into its donor silently. Recommend yes
  (this is my reading of the two answers together). The alternative is
  P4's original recommendation, an error naming the donor.
  - `[[kevin: Actually, let's go with "The alternative is P4's original
    recommendation, an error naming the donor.". I think this is safer,
    and the check shouldn't take too much time.]]`
  - ✅ RESOLVED (Q10): the alternative, against the recommendation, and in
    place of the pass-1 answer to P4 (`[[kevin: We can stick with
    "Current behaviour: no check. "]]`). This is not left as a conflict
    between passes: Q10 put both answers side by side and this one
    chooses between them. Costs at P4 and G6.
