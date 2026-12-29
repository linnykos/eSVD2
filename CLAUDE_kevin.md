# CLAUDE_kevin.md — Kevin’s Context

> **Current state only.** Every narrative section below is updated *in
> place* each session — overwrite, don’t append. The External Locations
> table is keyed by (location, machine): replace the matching row when a
> path changes, add a row only for a new pair, and delete rows that no
> longer exist. The append-only dated log lives in `HISTORY_kevin.md`.
>
> **Owned by Kevin.** Only Kevin’s session writes this file and
> `HISTORY_kevin.md`. Other collaborators may read it for context but
> must not edit it.

## About Kevin

- Role in project: package author and maintainer (`aut`, `cre`); first
  author of the eSVD-DE paper
- Background: statistics / biostatistics, single-cell methods;
  Department of Biostatistics, University of Washington
- Email: <kzlin@uw.edu>

## External Locations (per-machine paths)

Resolves the location names declared in the master `CLAUDE.md` →
*External Locations* to real paths **on Kevin’s machines**. One row per
(location, machine) pair.

| Location name | Machine | Path | Notes |
|----|----|----|----|
| `EXAMPLES_REPO` | — | *(not recorded)* | Clone of `linnykos/eSVD2_examples`; add a row when it is checked out somewhere |
| `PAPER_DATA` | personal laptop (macOS) | `~/Downloads/rawMatrix/` (Velmeshev only) | Unzipped from `~/Downloads/rawMatrix.zip` (from cells.ucsc.edu/autism) on 2026-09-30; `~/Downloads/esvd_asd_tmp/` (the 1.2.0 fits of session 22) no longer exists as of 2026-11-11; the 2024 fit (`asd_esvd.RData`, eSVD2 1.0.x, `k = 30`, 1.4 GB, three minutes to load) and `asd_seurat.RData` are in the parent folder of the repository clone. All of it can be regenerated from the articles. The other data sets are not downloaded |
| `OVERDISPERSION_WIKI` | personal laptop (macOS), Dropbox | `~/Library/CloudStorage/Dropbox/Collaboration-and-People/amywatt/git/overdispersion_wiki` | Read only from this project. Start at `wiki/index.md`; pages are `wiki/pages/<slug>.md` |
| `WAS2CODE_REPO` | personal laptop (macOS), Dropbox | `~/Library/CloudStorage/Dropbox/Collaboration-and-People/archive/tati/git/Was2CODE` | Under `archive/`, so treat as frozen. `R/esvd_helper.R` (60 lines) is the file being imported into `eSVD2`; copy it in rather than depending on this path |
| `WAS2CODE_ANALYSIS_REPO` | personal laptop (macOS), Dropbox | `~/Library/CloudStorage/Dropbox/Collaboration-and-People/archive/tati/git/Was2CoDE_analysis` | Writeup50 lives under `code/kevin/Writeup50_processing-tati-results/`; its CSVs under `csv/kevin/Writeup50/`; its figures under `figures/kevin/Writeup50/`. Read only from this project |
| `LFCSE_BANK` | personal laptop (macOS) | `~/Library/Caches/org.R-project.R/R/eSVD2/` (root; `lfcse-bank-1`, `lfcse-bank-2`, `lfcse-bank-3`, `lfcse-bank-4`, `lfcse-beyond-score`) | The default of `ESVD2_BANK_DIR` (unset on this machine). 682 MB, 628 MB, 427 MB and the per-gene results of the beyond-score study |
| `GABITTO_COUNTS` | personal laptop (macOS), Dropbox | `~/Library/CloudStorage/Dropbox/Collaboration-and-People/archive/tati/data/primary_datasets/gabitto_2024/Writeup43_gabitto_cleaned_only-counts.RData` | Under `archive/`; read only. The other three cohorts are in sibling folders of `primary_datasets/` |
| `GABITTO_SPLIT_OUT` | personal laptop (macOS), Dropbox | `~/Library/CloudStorage/Dropbox/Collaboration-and-People/Kathryn Roeder - private/eSVD2/out/2026-11-15_gabitto` | 0.5 GB, of which 0.4 GB is the four `*_esvd_tmp.RData` intermediate saves, which can be deleted |
| `GREEN_COUNTS` | personal laptop (macOS), Dropbox | `~/Library/CloudStorage/Dropbox/Collaboration-and-People/archive/tati/data/primary_datasets/green_2024/Writeup43_green_cleaned_only-counts.RData` | Under `archive/`; read only |
| `GREEN_SPLIT_OUT` | personal laptop (macOS), Dropbox | `~/Library/CloudStorage/Dropbox/Collaboration-and-People/Kathryn Roeder - private/eSVD2/out/2026-11-16_green` | 0.66 GB, of which about 0.5 GB is the four `*_esvd_tmp.RData` intermediate saves, which can be deleted |
| `TATI_ESVD_OUT` | personal laptop (macOS), Dropbox | `~/Library/CloudStorage/Dropbox/Collaboration-and-People/archive/tati/out/tati` | `Writeup44` to `Writeup47` hold `<Writeup>_<cohort>_esvd.RData` (Prater, Gabitto, Sun, Green), diet `eSVD` objects of 1.2.0 at `$original`. Read only from this project |

Name the machine specifically enough that another collaborator can tell
whether it is reachable to them. **A missing row means unknown; only an
explicit *(not present)* row means known-absent.**

## Project Status (as of 2026-12-29)

**`master` holds the package only, and two skills are in the repository
(session 53, uncommitted on `master`).** `additional_context/`,
`autoresearch_lfcse/`, `autoresearch_lfcse2/`, `oldcode/` and
`brainstorming_kevin.md` are removed from `master`; they are on branch
`kevin` and in commit `a13a1e1`, and every path under them named below
is a path there. The git-ignored caches and outputs (about 420 MB) are
still in the working folder. The skills are `.claude/skills/fit-esvd/`
and `.claude/skills/plot-esvd-diagnostics/`. The rule file that tests
R1, R2 and W1 read is now `tests/assets/RULE_nov11_claude.R`,
`.Rbuildignore`d.

**A missing category is an error (session 54, uncommitted on
`master`).**
[`format_covariates()`](https://linnykos.github.io/eSVD2/reference/format_covariates.md)
stops on a missing value in any factor, so
[`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md),
[`eSVD_helper()`](https://linnykos.github.io/eSVD2/reference/eSVD_helper.md)
and the stage-by-stage route all stop before the fit. Current suite: 410
tests, 3045 expectations, 0 failed, 0 skipped; `R CMD check --as-cran`:
`Status: 4 NOTEs`, `[ FAIL 0 | WARN 0 | SKIP 20 | PASS 2600 ]` (the
NOTEs are listed in the history). The laptop’s main R library now has
this 1.3.0 build.

**The port of `donor_wls@esvd_nofloor` is in `R/` with Kevin’s decisions
of rounds 4 to 7 built, and the documents are up to date with it
(sessions 51 and 52, uncommitted on branch `kevin`; rounds 4 and 5 are
`9b8cc19` and `1df0dcd`).** `R/compute_log_fold_change.R` holds the
exported
[`compute_log_fold_change()`](https://linnykos.github.io/eSVD2/reference/compute_log_fold_change.md),
the worker and its helpers. The decisions E1 to E10 and R1 to R4, with
what was built for each, are in
`additional_context/test-plan_2026-12-05_donor-wls-phase5.md`. Round 6:
[`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) gives the
unadjusted-covariate warning before the fit (R1);
[`initialize_esvd()`](https://linnykos.github.io/eSVD2/reference/initialize_esvd.md)
refuses individuals named by reordered cells (R2); the non-integer
message gives the largest distance and suggests
[`round()`](https://rdrr.io/r/base/Round.html) (R3); a failure of the
last `intermediate_save` only warns (R4). Round 7:
[`initialize_esvd()`](https://linnykos.github.io/eSVD2/reference/initialize_esvd.md)
makes R2’s comparison for `covariates` and `metadata_case_control` too
(S1); the two functions that store a test statistic remove the fold
change, and
[`recompute_pvalue()`](https://linnykos.github.io/eSVD2/reference/recompute_pvalue.md)
puts it back only when the arms are those of the last test, and
otherwise warns (S2). No decision on the port is open. Suite: 36 files,
408 tests, 3037 expectations, 0 failed, 0 skipped, 0 warnings.
`R CMD check --as-cran` on `eSVD2_1.3.0.tar.gz`, built after the last
package edit: `Status: 3 NOTEs` (new submission; unable to verify
current time, which is the time server; HTML Tidy), with
`[ FAIL 0 | WARN 0 | SKIP 20 | PASS 2592 ]` inside. The top-level
`figure/` folder is deleted, and its NOTE with it.

**The ASD article was rerun under 1.3.0 (session 51, D4 done).** One fit
of 31 minutes on `asd_seurat.RData` in the parent folder of the clone
gave every pasted number and figure: 244 genes at FDR 0.05, shift
-0.105, donor design `age`, `sex_F`, `Capbatch_CB4`. The stage-by-stage
comparison near the end of the article is still the 1.2.0 run and says
so. README, `eSVD2.Rmd` and `asd-preprocess.Rmd` say 1.3.0; the
preprocessing output is still the 1.2.0 run and says so. The public
pkgdown site changes only when `master` is pushed.

**The tests of the port (Phase 3, sessions 44 to 46, committed as
`83a29c0`).** 104 tests in four `_claude` files under `tests/testthat/`
with `helper-log-fold-change_claude.R`; the findings F1 to F8 and
Kevin’s answers are in
`additional_context/red-set_2026-12-05_donor-wls.md`. Two existing test
files were edited on his answers: `test_cohort_filter.R` (T-COH-11b
keeps `Sex`, loses `Age`) and `helper-fixtures.R` (the “uncentred”
muffler). The trial port of that phase is kept in
`additional_context/2026-12-05_donor-wls-trial-port/` and is superseded
by the file in `R/`.

**The test plan of the port has had two review passes and has no open
question (session 43).** Kevin’s answers
(`additional_context/2026-12-05_test-plan-donor-wls_decisions_round1.txt`
and `..._round2.txt`) are folded into
`additional_context/test-plan_2026-12-04_donor-wls.md`. Pass 2 settled
Q2 to Q11: four `param` entries beside the two vectors (`log2fc_shift`,
`log2fc_null_method`, `log2fc_design_kept`, `log2fc_design_dropped`);
stop under 10 analysed genes, no centring from 10 to 49, centring from
50; `NA_real_` for an excluded gene; dependence tolerance 1e-2; the
donor-offset step unchanged; `.trigamma_inverse()` asserts its domain;
the port stops before the test step, naming
[`compute_test_statistic()`](https://linnykos.github.io/eSVD2/reference/compute_test_statistic.md);
the rule-file comparison (R1, R2, W1) is skipped under `R CMD check` and
no copy of the rule file ships; a tested donor whose cells disagree with
its recorded arm is an error (this replaces pass 1’s “no check” on P4);
[`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) checks
the gene count and the residual df before fitting (new test X12). The
plan opens with the whole estimator in formulas as decided. Kevin then
said to implement every ID (see the paragraph above). Its math no longer
uses `\operatorname` (session 41, committed as `d48c9ef`). What pass 1
fixed: the function is
[`compute_log_fold_change()`](https://linnykos.github.io/eSVD2/reference/compute_log_fold_change.md),
one `eSVD` method with an unexported worker, run inside
[`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) on both
paths; it stores two vectors and nothing else; **no Wald p-value is
stored or reported anywhere** (the p-value stays posterior-based, and
the docs must say the logFC and SE are Wald-like); the outlying-donor
fall-back is not ported; the library follows the recorded posterior
settings (`.nuisance_library_idx()`), not “every column but the arm”;
all-zero genes get `NA` and stay out of every pooled step; version
1.3.0.

**What the deletion of session 39 removed is back under the same names
with another estimator.** The delta-method logFC/SE of 1.1.0 (and the
stored `case_var`, `control_var`) was deleted then; `log2fc_vec` and
`log2fc_se_vec` are now written by the port. An object saved by 1.2.0
shows its old pair in
[`report_results()`](https://linnykos.github.io/eSVD2/reference/report_results.md)
until the port is run on it (decision Q1, accepted).

**The Green cohort was split in half twice, a fourth bank was built, and
the beyond-score report has a second version with the final
recommendation (session 38, 2026-11-16, uncommitted, on branch
`autoresearch_lfcse2/nov11-direct`).** Three writeups, none reviewed by
Kevin:
`additional_context/2026-11-16_green/2026-11-16_green-split-half_claude.Rmd`
/ `.html` (fits and figures in `GREEN_SPLIT_OUT`);
`additional_context/2026-11-16_autoresearch_beyond-score_claude.Rmd` /
`.html` (sections 2 to 10 carried over from the 2026-11-12 version,
sections 11 to 20 new; scripts and tables in
`additional_context/2026-11-16_beyond-score/`); and the Gabitto report,
re-knitted with two added variants (`raw@esvd_nofloor`, `raw@total`).
The final recommendation: report from `donor_wls@esvd_nofloor`, take the
p-value from the same pair, measure the share of outlying donors first
and fall back on `raw@esvd_nofloor` at Green’s level, and do not use
`state_adjusted` at rank 30. Nothing in `R/` changed.

**Every rule was compared between two donor-disjoint halves of the
Gabitto cohort, twice (session 37, 2026-11-15, uncommitted, on branch
`autoresearch_lfcse2/nov11-direct`).** The writeup is
`additional_context/2026-11-15_gabitto/2026-11-15_gabitto-split-half_claude.Rmd`
/ `.html`, with its scripts and tables in the same folder and the fits
in `GABITTO_SPLIT_OUT`. Its recommendation confirms the beyond-score
study on real data: report from `donor_wls@esvd_nofloor`.
`state_adjusted` has the lowest replicate score and no replicable signal
at `k = 30` with 40 donors. Nothing in `R/` changed. Kevin has not
reviewed it.

**Every rule of the two autoresearch loops was rerun on a third, harder
bank and assessed beyond the score (session 36, 2026-11-12, uncommitted,
on branch `autoresearch_lfcse2/nov11-direct`).** The writeup is
`additional_context/2026-11-12_autoresearch_beyond-score_claude.Rmd` /
`.html`; scripts and tables are in
`additional_context/2026-11-12_beyond-score/`. The bank `lfcse-bank-3`
(216 examples of two replicate cohorts, 432 fits, 52 minutes on 5 cores)
adds a `confound` factor (strong donor-level or cell-level covariates,
unbalanced between arms), genes from 10% to 99% zeros in every cohort,
5% or 30% true DEGs, and replicates. No new rule was written. Its
recommendation: report from `donor_wls` reading the fitted library
*before* the posterior’s floor at 0.1 (`donor_wls@esvd_nofloor`);
`state_adjusted` stays the rule for the effect at fixed cell state.
Nothing in `R/` changed.

**A second autoresearch loop, `autoresearch_lfcse2/`, was built and run
overnight (session 35, 2026-11-11) on Kevin’s instruction to consider
only rules that use the embedding, on a new bank `lfcse-bank-2` (576
cohorts, rank 5, donor-level cell states, unequal arm variance, a
depth-error block, sparse genes).** Its result is a fork on the target.
Scored against the marginal effect (cell-state differences between arms
included; run A, branch `autoresearch_lfcse2/nov11`, best `40e7e67`), no
embedding-using rule beat `donor_wls` (0.1321 against 0.1319 on test),
and the kept rule does not change when the embedding is scrambled.
Scored against the effect at fixed cell state (run B, branch
`autoresearch_lfcse2/nov11-direct`, best `1cfd07b`, rule
`state_adjusted`), the kept rule scores -0.102 on test against 0.362 for
the baseline `null_rescaled` and 0.345 for `donor_wls`. Reports:
`autoresearch_lfcse2/notes/RUN_nov11_claude.Rmd` / `.html` and `.md`;
rule files `notes/RULE_nov11_direct_claude.R` and
`RULE_nov11_marginal_claude.R`; the design and the ten decisions Claude
made without a round are in `notes/MEMO_claude.md` section 6. All
commits are local (the current branch is
`autoresearch_lfcse2/nov11-direct`); nothing is merged or pushed and
nothing in `R/` changed.

**The first autoresearch run on the logFC/SE reporting rule is finished
and reported (session 33), on branch `autoresearch_lfcse/nov11`** (cut
from `2026-11-07_std` at `89ff8f8`; not merged, not pushed). It ran 38
experiments in about 30 minutes of scoring. The best commit `5df592c`
scores -0.0769 on dev and -0.0712 on test against the baseline
`raw_null`’s 0.0097 and 0.0178 (NLL, nats per gene, lower is better;
every one of the 144 examples improved on both splits; the DESeq2
reference is 0.053 behind). The kept rule is a donor-level weighted
regression of log donor means (summed counts over summed fitted library)
on the arm and the donor-level covariates, with limma-style moderation
of the residual variance and a constant shift by the empirical null’s
mean; it reads only the counts, the design and the fitted library. The
report is `autoresearch_lfcse/notes/RUN_nov11_claude.md`, the
self-contained rule `notes/RULE_nov11_claude.R`. Two commits that had
passed the keep rule were withdrawn as invalid and sit on
`autoresearch_lfcse/nov11-gap-invalid`. Nothing in `R/` changed. A
knitted writeup for collaborators, `notes/RUN_nov11_claude.Rmd` /
`.html` (session 34, uncommitted), names the kept rule `donor_wls` and
the withdrawn one `gap_trend`; it reads tracked tables in
`notes/csv/RUN_nov11/`, which `diagnostics/export_run_nov11_claude.R`
copies out of the untracked `output/`, so it knits from a clone
(RStudio’s pandoc on `PATH`).

**Branch `2026-11-07_std` holds a standard-error exploration for the
Was2CoDE Figure 4 (session 30, uncommitted):**
`additional_context/2026-11-07_std-exploration/` with its knitted
`summary_claude.html`. Its answer: the stored SE is 3.4 to 5 times the
replicate-cohort SD and the between-donor SE of the memo’s option B is
0.65 to 0.73 times it (shrunk by the posterior weight); the SE of the
unshrunk per-donor means, or the between-donor SE divided by the gene’s
shrinkage weight, is calibrated and recovers Figure 4’s k and r; the
logFC should be shifted by the empirical null’s mean, which carries the
depth adjustment’s bias. Kevin’s hypothesis that the sign-agreement gap
is an uncorrected logFC offset was ruled out on Tati’s tables. Nothing
in `R/` changed. The package changes it recommends are listed under Open
Questions.

**Reference-page math now renders on the pkgdown site** (session 29,
uncommitted): `_pkgdown.yml` sets `template: math-rendering: katex`.
Only the reference page `compute_log_fold_change` has been rebuilt
locally; the rest of `docs/` updates on the next full build or on push.

**Every user-facing version string says 1.2.0** (sessions 24 and 25,
uncommitted): README (including a fresh `session_info()` from running
`eSVD2.Rmd` under 1.2.0), `eSVD2.Rmd` (inline `packageVersion`),
`asd-preprocess.Rmd`, NEWS, and `_pkgdown.yml`
(`development: mode: release`). The “before 1.1.0” wording in `R/` and
the tests is deliberate (Kevin). `eSVD2.Rmd`’s YAML date is still
2024-06-15.

**Goal: get `eSVD2` onto CRAN.** Correctness first; efficiency is
explicitly out of scope for now.

**Version 1.2.0 (the cap on the nuisance rate) is vetted and committed
as `1a0a536` on `devel`.** Session 18 brought every document under
`additional_context/` up to 1.2.0, and session 19 corrected about 35
misleading comments, roxygen blocks and two message strings in `R/` and
`src/` (no behaviour change; `man/` regenerated). Session 20 changed
`estimate_nuisance.eSVD`’s default to
`bool_covariates_as_library = TRUE` and made both posterior paths and
[`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) refuse
the same nonsensical settings through `.check_posterior_args()`. All
three are committed as `b0dd8f2`.

The test files of rounds 4 to 7 are reviewed and carry no `_claude`
suffix (session 52). `test_initialization_negative_counts.R` is the
former `test_initialization_claude.R` (the plain name was taken).

**The two ASD articles were rerun under 1.2.0 (session 22,
uncommitted).** `asd.Rmd` now runs the cohort through
[`eSVD_helper()`](https://linnykos.github.io/eSVD2/reference/eSVD_helper.md),
shows the fold change with its SE, the diagnostic plots and the
cap-1/10/Inf comparison, and ends with a section explaining every tuning
parameter; `asd-preprocess.Rmd` was refreshed. The regenerated Seurat
object equals the 2024 Dropbox Public file, which was left alone. This
was the real-data check of the default cap (item 0f), and the answer is
uncomfortable: **the cap acts on 73% of the genes of this cohort** and
on every one of the ten most significant genes. The wrapper reproduces
the hand pipeline on this cohort (Welch r 0.99986).

**`NEWS.md` is one consolidated 1.2.0 section (session 23,
uncommitted).** It is written against 1.0.1.07, the `master` branch of
April 2026, because 1.0.2 and 1.1.0 were never released; the old
per-milestone sections are in git at `f6c26aa`. Facts it fixed on the
way:
[`report_results()`](https://linnykos.github.io/eSVD2/reference/report_results.md)
goes from four columns to seven relative to master (not five to six),
and
[`compute_test_per_gene()`](https://linnykos.github.io/eSVD2/reference/compute_test_per_gene.md)’s
`library_min` default moved from 0.01 to 0.1, which no earlier NEWS
entry recorded. The rendered `vignettes/eSVD2.html` and
`vignettes/articles/{asd,asd-preprocess}.html` are local viewing copies,
ignored by both `.gitignore` and `.Rbuildignore`, built from a scratch
install of the working tree (eSVD2 1.2.0, pandoc 3.6.3).

**`R CMD check --as-cran` after the rename (2026-09-30):
`Status: 3 NOTEs`** (`New submission`, HTML Tidy on this machine, and
“unable to verify current time”, which is the check failing to reach a
time server), tests `[ FAIL 0 | WARN 0 | SKIP 20 | PASS 1608 ]`. The
suite under `NOT_CRAN=true` gives **2110 pass / 0 fail / 0 warnings / 0
skip**: 298 `test_that` blocks in 28 files.

**The full pkgdown site rebuilds locally with no warnings (sessions 26
and 27, uncommitted).** The GitHub Action had failed on `asd.Rmd` for
want of `EnhancedVolcano`, now declared in `Config/Needs/website`; both
ASD articles carry a `\VignetteIndexEntry`, and their closing session
info is labelled as the build machine’s (session 28). The CI fix is
untested until `master` is pushed.

**What stands between the package and a submission**:

- deciding what the real-data result of session 22 means for the default
  cap;
- `Authors@R`;
- the misspelled argument names;
- the rank-deficiency refusal, which now bites the ASD article’s own
  design;
- a Windows/Linux check and one sanitizer run.

`CRAN_READINESS.md` §0.3 is the list.

## Key Methodological Details

- **A warning raised from a
  [`tryCatch()`](https://rdrr.io/r/base/conditions.html) error handler
  is an error under `options(warn = 2)`**, so V3’s guard in
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) cannot
  keep the fit there, wherever the
  [`warning()`](https://rdrr.io/r/base/warning.html) is placed; the fit
  is then in `intermediate_save`, whose last save is after the p-values.

- **`seurat_obj[gene_idx, cell_idx]` does not reorder a Seurat object**;
  it keeps the object’s own order. A reordered object for a test is
  built from reordered inputs (`.tiny_seurat()` on permuted `dat`,
  metadata and individuals), with an assertion that the orders differ.

- **`lookup_vec[as.character(x)]` leaves the lookup’s names on its
  value**, so a vector of individuals built that way is named by donors,
  not cells; this is why E7 refuses only names that are the cells of
  `dat` in another order.

- **testthat writes `tests/testthat/_problems/` on a failing run** (one
  file per failed expectation); delete it before `R CMD build`.

- **The centring is what hides a covariate the fold change does not
  adjust for**: a cell-level covariate left out of the library
  (`bool_covariates_as_library = FALSE`) biased the null genes by 0.63
  log2 before centring and 0.01 after, because its coefficient was
  nearly the same for every gene; under 50 genes nothing is centred.

- **At 50 genes the centring shift has SD 0.20 median SEs** (0.09 at
  100, 0.03 at 2,000), and `locfdr` falls back in half the runs; with
  20% of genes shifted one way the null genes move by -0.18 median SEs
  at 60 genes and -0.02 at 200.

- **A zsh glob with no match aborts the whole `&&` chain**
  (`rm -rf x_*.tar.gz` in a fresh folder): the build that followed never
  ran and the job still exited 0.

- **The donor-offset step of `donor_wls` and the centring remove
  different parts of a donor-wide shift, not the same part twice.** The
  median over genes of a donor’s residuals removes exactly the component
  orthogonal to the donor design (probe: `log2fc` moves 3e-14); the arm
  component is left in and only the centring acts on it (a 0.3-nat shift
  on case donors moves the centred `log2fc` by 0.003 at the median,
  0.034 at most). Derivation in the plan under W4.

- **[`qr()`](https://rdrr.io/r/base/qr.html)’s default tolerance is what
  decides the donor design today**: a copy of the arm with noise of 1e-8
  is dropped silently, one with noise of 1e-7 is kept and multiplies
  every SE by 6.7 million (SE ratio about 0.66 / noise). The port
  replaces it by a sequential check on centred columns that drops and
  warns, at tolerance 1e-2 (G4).

- **The cohort’s arms are already checked where they are recorded**:
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) (by
  name) and
  [`compute_test_statistic.eSVD()`](https://linnykos.github.io/eSVD2/reference/compute_test_statistic.eSVD.md)
  (a bare [`stopifnot()`](https://rdrr.io/r/base/stopifnot.html)) refuse
  a donor whose cells are in both arms, so the port’s arm-agreement
  error (Q10) can fire only on a record gone stale after the test step.
  [`compute_test_per_gene()`](https://linnykos.github.io/eSVD2/reference/compute_test_per_gene.md)
  records the posterior settings and the test individuals in `param`, so
  the diet path needs no change for the port.

- **After Q9 the rule file is not treated as a correctness oracle**
  (Kevin: no guarantee it is correct). R1 shows the port is the rule the
  studies scored; a disagreement while the independent oracles pass
  ([`lm.wfit()`](https://rdrr.io/r/stats/lmfit.html),
  [`t.test()`](https://rdrr.io/r/stats/t.test.html),
  [`uniroot()`](https://rdrr.io/r/stats/uniroot.html), `limma`) is
  reported as a finding about the rule file, and the port is not bent to
  match.

- **[`multtest()`](https://linnykos.github.io/eSVD2/reference/multtest.md)
  has no gene-count threshold.** Its fallback fires when `locfdr` errors
  or warns: on standard normal statistics in 70% of draws at 10 genes,
  26% at 100, 14% at 200, 1% at 500. The null mean has SD about 1.1 /
  sqrt(genes) whichever estimator ran, and nothing errors down to 10
  genes.

- **`.trigamma_inverse(-1)` returns -107.6 silently** (and 0 gives an
  unnamed error); unreachable today because the caller branches first.

- **No function in `R/` asserts non-negative counts**;
  [`initialize_esvd()`](https://linnykos.github.io/eSVD2/reference/initialize_esvd.md)
  only zeroes `NA`. Kevin’s D1 answer makes this a new check there.

- **With the slope of the variance model clamped to zero, the
  intercept’s value cancels out of the SE**, so the unrefitted intercept
  of the rule file is harmless.

- **The rule file fails on inputs the banks never gave it** (probe of
  2026-12-04,
  `additional_context/test-plan_2026-12-04_donor-wls_probe_claude.R`):
  an all-zero gene gets a finite logFC and the cohort’s smallest SE and
  moves the other genes’ SE by up to 13%; a donor covariate constant
  only up to 1e-12 is dropped from the design (exact `==`); the donor’s
  arm is its first cell’s; a `dgCMatrix` is refused by
  [`rowsum()`](https://rdrr.io/r/base/rowsum.html); fewer than 4 genes,
  zero residual df and unnamed genes die inside
  [`smooth.spline()`](https://rdrr.io/r/stats/smooth.spline.html) or
  [`data.frame()`](https://rdrr.io/r/base/data.frame.html); one donor in
  an arm runs silently. The invariances hold (cell order, donor names,
  arm swap, library scale, to 1e-10).

- **The stored `case_var` / `control_var` were never read for the
  p-value**; `.compute_df()` and
  [`compute_test_per_gene()`](https://linnykos.github.io/eSVD2/reference/compute_test_per_gene.md)
  recompute the arm variances, which is why they could be deleted with
  the logFC code.

- **A diet object has neither counts nor covariates**, so the port has
  to run inside
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) before
  the diet, or take `seurat_obj` as
  [`recompute_pvalue()`](https://linnykos.github.io/eSVD2/reference/recompute_pvalue.md)
  does.

- **`devtools::document()` under roxygen2 8.1.1 rewrites `DESCRIPTION`**
  (`RoxygenNote: 7.3.3` becomes `Config/roxygen2/version: 8.1.1`); the
  rewrite is put back by hand after every `document()`. `R CMD build`
  needs `RSTUDIO_PANDOC` set to RStudio’s `quarto/bin/tools` folder.

- **`donor_wls` breaks on donors that are outliers on the log scale, and
  the share is measurable without a fit.** Over genes with under 80%
  zeros, 2.3% of Green’s log donor means lie more than 3 MADs below the
  gene’s median (mean deficit 2.1 natural-log units, in the 12% of
  donors of lowest depth per nucleus) against 0.8% on Gabitto.
  Winsorizing each gene’s log donor means at 3 MADs raises the
  correlation between Green’s halves over those genes from 0.16 and
  -0.21 to 0.32 and 0.34 (0.50 and 0.48 without the donor-level
  covariates; `raw` 0.48 and 0.41) and changes nothing on Gabitto. With
  outliers drawn at Green’s rate, bank 4 puts `donor_wls@esvd_nofloor`
  0.04 to 0.11 nats behind `raw` and DESeq2, with coverage (95%) and
  Wald FDP (2%) intact.

- **On the Green halves (214 donors, 75 to 77 controls, 43% of genes
  capped)**: replicate score `raw@esvd_nofloor` -0.64 and -0.65, DESeq2
  -0.65 and -0.67, `donor_wls@esvd_nofloor` -0.61 and -0.58, floored
  `donor_wls` -0.37 and -0.18, `stored` -0.26; `z_rms` 0.50 for
  `stored`, 1.04 to 1.08 for the three calibrated rules. eSVD-DE’s calls
  keep their sign 79% and 88% of the time, and neither the cap nor the
  `donor_wls` p-value separates the failures (unlike Gabitto split 2).

- **`state_adjusted` fails at rank 30 whatever the donor count**:
  correlation between Green’s halves 0.13 and 0.11 at 214 donors;
  `slope_deg` 0.20 to 0.23 at 40, 80 and 200 donors on bank 4, against
  0.99 at rank 5, where it is the best rule of the bank (-0.550 against
  -0.425 for `donor_wls@esvd_nofloor`). At 40 donors and rank 30 its
  score against the truth is still better than `donor_wls` (shrinkage
  wins the NLL when effects are weak), so only the slope gates catch it.

- **On bank 4’s first block `donor_wls` and DESeq2 are level** (-0.420
  both), and `raw` is behind with every library: floored 0.053 nats,
  coverage 91.8% (90.4% Gabitto-like), Wald FDP 8 to 11%. The package’s
  test has FDP 15.8% (18.8% Gabitto-like); `donor_wls@esvd_nofloor`’s
  Wald test 4.5% (6.3%).

- **`raw` on the unfloored library is unstable when a fitted `Log_UMI`
  coefficient is far from 1**: it averages per-cell `A / library`. Bank
  4 at rank 30 (600 genes) has 7% of genes with the coefficient more
  than 1 from 1 (RMSE 1.30 there against 0.27 for `donor_wls`); the real
  fits have 0.02% (Gabitto, range 0.3 to 1.5) and 0.2% (Green, 0.5 to
  2.2), so the real `raw@esvd_nofloor` results are not affected.

- **The posterior’s floor costs `donor_wls` 0.25 and 0.40 nats on
  Green** (0.05 and 0.01 on Gabitto). Bank 4 at a 44 to 48% capped share
  does not reproduce it (cost 0), so the capped share is not the cause.

- **Four Green fits at once need about 50 GB** during the nuisance step
  (11 to 14 GB each); the laptop (32 GB) swapped until two were paused
  with `kill -STOP`. A Green half takes 66 to 83 minutes; a bank-4
  example (two cohorts of 10,000 cells at ranks 5 and 30) about 17
  minutes of one core alone and 27 with 9 workers.

- **The harness refuses `rm` on a path built from a shell variable**;
  use a literal path. In zsh an unquoted `$a` is not split into words
  (`${=a}`).

- **A truth-free replicate score cannot rank rules alone.** With the
  other half in place of the truth (NLL of lfc1 - lfc2 under N(0,
  se1^2 + se2^2)), `state_adjusted` scores -0.58 and -0.65 on Gabitto
  against -0.22 and -0.26 for `donor_wls@esvd_nofloor`, while its halves
  correlate at 0.00 and nominated genes keep their sign 50% of the time:
  logFC SD 0.13 against 0.26, with a matching SE. The score of a rule’s
  pair against the other half’s DESeq2 estimate separates the two (-0.06
  and -0.13 against -0.17 and -0.24).

- **On Gabitto halves (40 donors, 13 or 14 controls, `k = 30`)**:
  `z_rms` of the difference between halves is 0.38 to 0.43 for `stored`
  (SE 2.3 to 2.6 times too large), 1.09 to 1.18 for `null_rescaled` (1.3
  to 1.6 for capped genes), 1.0 for `raw`, 0.85 to 0.89 for
  `donor_wls@esvd_nofloor`, 0.89 to 0.97 for DESeq2. Correlation between
  halves over eSVD-DE’s nominated genes: `donor_wls` 0.55 and 0.64,
  `raw` 0.61 and 0.51, `stored` 0.51 and 0.46, DESeq2 0.47 and 0.54. The
  unfloored library gains 0.05 and 0.01 nats; summed counts are as good
  (all covariates are donor-level).

- **eSVD-DE’s calls keep their sign in the other half 81% and 66% of the
  time** (167 to 280 calls per half; DESeq2 calls 4 to 29), under any
  rule’s logFC, with replication slope 0.44 and 0.32. In the second
  split calls at the nuisance cap keep it 45% and calls without
  `donor_wls` p \< 0.05 keep it 48%; calls with `donor_wls` p \< 0.01
  keep it 87% and 92% (its own logFC). Capped genes replicating worse is
  the opposite of the Prater comparison below. 17% of genes are capped
  on these halves.

- **A Gabitto half fits in about 37 minutes on the laptop** (one core,
  about 15 iterations per phase, peak under 2 GB with the diet path),
  four at once without slowdown; the full cohort took 4.2 hours on the
  server.

- **A diet object’s view for the rules is rebuilt with
  `eSVD2:::.get_counts_and_covariates()`** and the loops’
  `.build_view()` after renaming the case-control column to `CC_1`; the
  rebuilt posterior reproduces the stored arm means to 1e-15
  (`2026-11-15_gabitto/03_apply-rules_claude.R`).

- **In an Rmd, backticked text that starts with `r` and a space is run
  as inline R** (a column label such as `r all` fails the knit), and a
  backtick cannot be typed inside an inline chunk (use `intToUtf8(96)`).

- **The fitted library a rule reads is constant for sparse genes.** It
  contains the gene intercept, so it falls below `library_min = 0.1` and
  [`compute_posterior()`](https://linnykos.github.io/eSVD2/reference/compute_posterior.md)
  floors it: 49% of the cells of a gene with 80 to 95% zeros and 97%
  above 95% (`lfcse-bank-3`; 44% and 98% in `lfcse-bank-2`).
  `.build_view()` of both loops hands rules the floored library. Without
  the floor `donor_wls` gains 0.032 nats on bank 3 and 0.007 on bank 2,
  and the replicate correlation of null genes at cell-level confounding
  falls from 0.10 to -0.01.

- **The fitted library beats summed counts only when a confounder varies
  within donors.** `donor_wls` with summed counts loses 0.004 (bank 1),
  0.016 (bank 2) and 0.00 (bank 3, `confound` mild or donor); with
  cell-level confounders it loses 0.60 with donor-mean covariates in the
  design (RMSE 1.06 against 0.48) and 1.03 without (coverage 0.75). The
  fitted intercept-and-depth part alone is as bad as summed counts, and
  DESeq2 size factors and TMM equal summed counts to 0.001. So the first
  loop’s margin over DESeq2 (0.054) was the regression and its
  moderation, not the library.

- **Against pseudobulk DESeq2**, `donor_wls` wins by 0.054, 0.062 and
  0.252 nats (99%, 90%, 87% of cohorts) on banks 1 to 3; `stored`,
  `null_rescaled`, `deshrunk` and `raw` lose on all three.

- **The package’s own test is miscalibrated on the harder banks**: BH at
  5% on the 1.2.0 p-value has a false discovery proportion of 7.9%,
  18.4% and 19.1% on banks 1 to 3 (49% with 5% DEGs on bank 3); the Wald
  test of `donor_wls@esvd_nofloor` has 3.2%, 3.9% and 4.8% (9.5%),
  DESeq2 7.8%, 5.6% and 5.4% (15.8%).

- **`donor_wls` attenuates genes with over 95% zeros** (slope on the
  truth 0.87; 1.00 at 80 to 95%; DESeq2 1.02), the half count’s doing.
  Its coverage on bank 3 is 0.92 (0.90 at cell-level confounding).

- **Replicates**: true DEGs correlate at 0.80 between replicate cohorts
  under `donor_wls` (DESeq2 0.72; 0.79 against 0.43 at cell-level
  confounding), null genes at 0.00; a positive null correlation marks
  confounding left in (`raw_null` 0.36 at donor-level confounding) or,
  at `state = donor_arm`, the real marginal effect of the state shift
  (0.25 to 0.33 for every rule but `state_adjusted`, 0.06).

- **`gap_trend` fails `se_strong` on every bank** (1.13, 1.20, 1.15).

- **The NLL score rewards an SE that grows with the estimated logFC**,
  the SE’s counterpart of thresholding: a moderation covariate that
  contained the between-arm sum of squares gained 0.025 nats on dev
  while making the SE of strong-effect genes 10% larger (Spearman 0.21
  with \|logFC\|). The gate on `slope_weak` does not see it. Any
  SE-changing keep in `autoresearch_lfcse/` needs the check “SE ratio of
  strong to other genes near 1, rank correlation of SE with \|logFC\|
  near 0” until the scorer has such a gate.

- **Where the run’s gain came from** (dev, of 0.087 in total):
  moderating the between-donor variance across genes 0.045; replacing
  the null-SD rescaling by the design’s variance factor for donor-level
  covariates 0.015; the logFC from mean log donor means 0.015 (the only
  large gain in RMSE, 0.294 to 0.286). The empirical null’s SD had been
  compensating for the df that sex and age cost (coverage 0.86 at 10
  donors without it) and was inflated by weak true effects in `dense`.

- **Everything taken from the fit at cell level lost**: the fit’s own
  case-control coefficient as the logFC (+0.073), `exp(x'y)` in the
  donor offset (+0.023, it absorbs donor effects), the nuisance rate as
  a variance covariate (+0.006) and cell-count weights for donors
  (+0.056). The null-mean shift is needed (+0.036 without it) and
  median, central matching and biweight centres did not beat locfdr’s
  MLE mean.

- **The kept logFC is a contrast of geometric means over donors**; it
  equals the log ratio of mean expression only when the arms share a
  donor variance, which the bank imposes.

- **The scorer’s sandbox has no formula interface**
  ([`stats::lm`](https://rdrr.io/r/stats/lm.html) fails on
  `model.frame`) and the tripwire refuses the string `"/"`, so
  `sweep(..., FUN = "/")` must be written `t(t(x) / v)`.

- **`Rscript` reads its script incrementally**: editing a `.R` file
  while a long `Rscript` run of it is in progress corrupts the
  statements not yet read (the bank build ended in a parse error after
  its manifests were written; a `--resume` pass confirmed the manifests
  byte for byte). Leave a running script’s file alone; files it
  [`source()`](https://rdrr.io/r/base/source.html)d are safe.

- **The donor SD on real data is 0.2 to 0.5, not the exploration’s
  0.1.** On the 2024 ASD fit the log-scale SD across donors of the donor
  mean of `A / library`, less its sampling part, has quartiles 0.21,
  0.34, 0.52 across genes (0.16, 0.24, 0.36 in the top tercile of
  expression). At these levels the bank’s scores are dominated by donors
  and donor SD (0.75 to 0.8 nats each); every other factor moves the
  baseline by under 0.07, and the stored SE costs 0.21 nats against
  `raw_null`, not 0.82.

- **In `lfcse-bank-1` the cap binds on 13% of genes at the wide rate
  range**, not the half the memo expected (and 73% in real cohorts),
  because the cohorts have 500 to 9,000 cells. Directions that rest on
  capped genes are weakly tested by this bank.

- **Figure 4’s `k` and `r` are undefined for 20% of the bank’s pairs**
  (estimated signal not positive, nearly all at donor SD 0.5), so the
  block’s `k_err` and `r_err` are means over the rest and are noisy.

- **A token scan cannot sandbox R code**: a name built at run time
  (`lapply(x, paste0("read", "RDS"))`) or
  [`dynGet()`](https://rdrr.io/r/base/get.html) passes it. The scorer
  loads the trial file into an environment whose only ancestor is a
  curated copy of base R rooted at
  [`emptyenv()`](https://rdrr.io/r/base/environment.html), with its own
  `::`. Arguments to a function that forks and empties the global
  environment must be [`force()`](https://rdrr.io/r/base/force.html)d
  first.

- **A proper score on the truth rewards shrinking the logFC.** On the
  cached exploration fits, thresholding non-significant genes to 0 gains
  2 to 2.6 nats per gene where the non-DE genes are exactly null and
  loses 1.5 to 4.5 where effects are Gaussian. Any bank for scoring a
  Wald pair needs genes with weak nonzero effects, an uncapped score,
  and an attenuation check.

- **With 10 donors the stored within term is worth keeping as a
  stabilizer**: `null_rescaled` scores 0.08 nats per gene better than
  `raw_null` there, and DESeq2 0.09 better.

- **Posterior shrinkage shrinks donors toward each other, not arms
  toward each other.** The per-cell posterior mean is
  `w * A/library + (1 - w) * fit`, `w = library / (library + rate)`; the
  between-donor spread of the donor means is about `w` times the
  unshrunk spread (regression slope 0.88 across genes), while the stored
  logFC’s slope on the truth is 1.00 in every simulated scenario. So a
  between-donor SE is `w` times too small, worst for capped genes (`w`
  about 0.1 at the cap), and the SE of the unshrunk donor means
  `A / library`, or between-donor SE / `w`, is the calibrated one
  (median 0.98 to 1.12 of the replicate SD).

- **The empirical null’s mean is a logFC bias detector.** Fitted to the
  unshrunk Wald statistics it has SD 1.03 to 1.11; its mean is -0.3 to
  -0.9 in symmetric scenarios and -1.75 when all DE genes go one way,
  where the depth adjustment puts the null genes at logFC -0.17 and
  `logFC - null_mean * SE` restores them to 0. On Tati’s cohorts the
  shift is about 0.02 log2.

- **`locfdr` overstates the null SD when true effects are weak**, which
  makes option A (and any rescaled SE) overshoot Figure 4’s r (0.97
  against 0.83 in simulation; the memo’s r \> 1 for Gabitto-Green). The
  unrescaled per-gene SE recovers r within 0.02.

- **eSVD-DE’s non-replicating real DEGs are its smallest effects**
  (Gabitto/Sun estimated-rate DEGs, median \|logFC\| 0.23 to 0.36, sign
  kept in Prater 55 to 65% under any method); its capped-rate DEGs
  replicate at 93%. In simulation its empirical-null test makes 2 to 3
  false discoveries per 270 null genes against DESeq2’s 1 to 4.

- **The exploration loads 1.2.0 from `version_comparison/lib/devel`**
  (the system library had 1.0.1.2 until 2026-12-29 and has 1.3.0 since);
  one 1000-cell x 300-gene fit takes about 4 s, so replicate-cohort
  oracles are cheap.

- **On the Velmeshev L2/3 cohort (13,302 cells, 6,599 genes, 15 vs 16
  donors, `k = 30`) the default cap binds on 73% of genes**: 4,576
  capped, 256 boundary, 1,767 estimated. The share falls with expression
  (80% of the lowest tercile by mean count, 60% of the highest); the
  boundary genes are the rarest. 164 of the 243 FDR-0.05 genes are
  capped or boundary. Cap 1 gives 516 discoveries, cap 10 gives 243, no
  cap 307 (143 in common with cap 10; Welch r 0.97 and 0.88 with the
  default). The simulations behind the default had about 11% capped.

- **The 2024 ASD design is rank deficient**: `Seqbatch` and `region` are
  both determined by `Capbatch` (ACC is exactly CB3, CB4, CB8, CB9).
  1.0.x fit it anyway (ridge start, batch columns omitted from the
  reparameterization); 1.2.0 refuses it by name. The article adjusts for
  `sex` and `Capbatch`, the same column space.

- **[`eSVD_helper()`](https://linnykos.github.io/eSVD2/reference/eSVD_helper.md)
  reproduces the stage-by-stage pipeline on real data** (Welch r
  0.99986, 243 of 245 FDR genes shared) even though `z_mat` entries
  differ by up to 2.4.

- **[`plot_fitted_vs_observed()`](https://linnykos.github.io/eSVD2/reference/plot_fitted_vs_observed.md)
  on real data gives 1.6% of pairs beyond 3 SD**, inside the 1 to 2%
  expected under the model.

- **The +/- 2 SE interval of the log2FC covers zero for 87% of the
  significant genes** on this cohort; the empirical null there has mean
  -0.15 and SD 0.42, so the calibration drives significance.

- **The pkgdown site builds with
  `pkgdown::build_site(preview = FALSE, install = TRUE, new_process = TRUE)`**
  with RStudio’s pandoc on `PATH`; `install = TRUE` sidesteps the stale
  eSVD2 in the system library. A single article is
  `pkgdown::build_article("articles/<name>")` (prefix required). `docs/`
  is `.gitignore`d; `gh-pages` is deployed by the GitHub Action.

- **GitHub’s Markdown math refuses `\operatorname`** (“The following
  macros are not allowed”). In a `.md` read on GitHub write named
  operators as `\mathrm{}`, with `\,` after a subscripted one. The rule
  is now in the `writing-style` skill (*In Markdown read on GitHub*),
  and `unit-testing`’s plan template points to it.

- **GitHub’s Markdown consumes the backslash of `\_` inside `$...$`**
  before the math is typeset, so `\texttt{CC\_batch}` reaches MathJax
  with a bare `_` in text mode (“’\_’ allowed only in math mode”). Keep
  names with underscores out of the math: index by a letter and give the
  name in backticks beside it. The rule is in the `writing-style` skill
  beside the `\operatorname` one.

- **Roxygen math is written as `\eqn{}` / `\deqn{}`, and the site
  renders it only because `_pkgdown.yml` sets `math-rendering: katex`.**
  Without that setting, pkgdown 2.2.1 prints the raw `\(...\)` /
  `$$...$$` delimiters. Keep the macros within what KaTeX supports. R’s
  local HTML help renders math only if the `katex` R package is
  installed, and it is not on this machine.

- **Packages only the website needs go in `Config/Needs/website`**
  (`bioc::` prefix for Bioconductor), never `Suggests`. The CI runner
  has only `Suggests` plus that field; any package an evaluated article
  chunk attaches must be in one of them.

- **The cap is applied in R, in one place, `.apply_nuisance_cap()`**,
  used by
  [`estimate_nuisance()`](https://linnykos.github.io/eSVD2/reference/estimate_nuisance.md)
  and by
  [`recompute_pvalue()`](https://linnykos.github.io/eSVD2/reference/recompute_pvalue.md);
  `gamma_rate` stays a maximum-likelihood estimator. Status precedence:
  `failed`, then `boundary` (`D_j <= 0`), then `capped`, then
  `estimated`. `nuisance_num_capped` counts every gene the cap replaced,
  boundary genes included.

- **The rule for which covariate columns form the library size lives in
  one place, `.nuisance_library_idx()`** (in `R/nuisance_cap.R`), used
  by
  [`estimate_nuisance.eSVD()`](https://linnykos.github.io/eSVD2/reference/estimate_nuisance.eSVD.md),
  [`compute_posterior.default()`](https://linnykos.github.io/eSVD2/reference/compute_posterior.default.md),
  [`compute_test_per_gene()`](https://linnykos.github.io/eSVD2/reference/compute_test_per_gene.md)
  and
  [`plot_fitted_vs_observed()`](https://linnykos.github.io/eSVD2/reference/plot_fitted_vs_observed.md)
  since session

  17. The eight column sets it must give on F-TINY are written out by
      hand in `.library_column_oracle()` (`helper-fixtures.R`), which
      T-CAP-10 and T-POST-13 check against.

- **`.estimate_nuisance_matrix()` walks the genes once**: the per-gene
  `vapply` returns the rate and the boundary statistic `D_j` together,
  and `.compute_boundary_statistic()` is a per-gene helper
  (`x_vec, mu_vec, s_vec`). T-CAP-11 pins dense against sparse counts
  through that loop.

- **A boundary gene is set to the cap, not to
  `min(optimizer's value, cap)` (Kevin confirmed, 2026-09-29).** The
  optimizer’s value is arbitrary (about 1e7 on one route, exactly
  `exp(10)` on the log route) and is below the cap once the median
  library size is above about 2200, as with
  `bool_library_includes_interept = FALSE`. `nuisance_mle_vec` keeps the
  optimizer’s value.

- **`min_val` is in the units of the cap (Kevin, 2026-09-29): the floor
  is `min_val * median_i s_ji`, so no gene is above its cap** and on the
  unit-free scale of
  [`plot_nuisance()`](https://linnykos.github.io/eSVD2/reference/plot_nuisance.md)
  every rate lies in `[min_val, c]`. `.check_min_val()` refuses
  `min_val >= cap_multiplier` in both
  [`estimate_nuisance()`](https://linnykos.github.io/eSVD2/reference/estimate_nuisance.md)
  methods and in
  [`recompute_pvalue()`](https://linnykos.github.io/eSVD2/reference/recompute_pvalue.md)
  (which reads the recorded `nuisance_min_val`). A failed gene gets the
  floor. The earlier absolute floor held a gene with a degenerate fit
  (median library size about 1e-8) thousands of times above its cap;
  [`plot_nuisance()`](https://linnykos.github.io/eSVD2/reference/plot_nuisance.md)
  no longer needs to count such genes.

- **`bool_diet = TRUE` drops `covariates` (Kevin, 2026-09-29: the diet
  is to be as small as possible)**, so
  [`recompute_pvalue()`](https://linnykos.github.io/eSVD2/reference/recompute_pvalue.md)
  and
  [`plot_fitted_vs_observed()`](https://linnykos.github.io/eSVD2/reference/plot_fitted_vs_observed.md)
  keep rebuilding the design from the Seurat object and checking it
  against the stored summaries.

- **The posterior’s settings are validated in one place,
  `.check_posterior_args()` (`R/posterior.R`)**, called by
  `compute_posterior.default`, `compute_test_per_gene` and, on entry,
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md).
  `nuisance_lower_quantile = NULL` means no floor on both paths.
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) has no
  `nuisance_lower_quantile` argument and passes `NULL` to the check.

- **The cap is tighter than `c` in the posterior for any gene whose
  library is below `library_min = 0.1`**, because
  [`compute_posterior()`](https://linnykos.github.io/eSVD2/reference/compute_posterior.md)
  floors the library there.

- **[`recompute_pvalue()`](https://linnykos.github.io/eSVD2/reference/recompute_pvalue.md)
  replays `param`**, so every stage it repeats must overwrite its own
  `param` entries on a rerun.
  [`estimate_nuisance()`](https://linnykos.github.io/eSVD2/reference/estimate_nuisance.md),
  [`compute_posterior()`](https://linnykos.github.io/eSVD2/reference/compute_posterior.md),
  [`compute_test_statistic()`](https://linnykos.github.io/eSVD2/reference/compute_test_statistic.md)
  and
  [`compute_test_per_gene()`](https://linnykos.github.io/eSVD2/reference/compute_test_per_gene.md)
  now do;
  [`initialize_esvd()`](https://linnykos.github.io/eSVD2/reference/initialize_esvd.md),
  [`opt_esvd()`](https://linnykos.github.io/eSVD2/reference/opt_esvd.md)
  and the reparameterization still go through
  `.combine_two_named_lists()` alone and go stale.

- **A diet object is redone from the Seurat object**, subset to the
  fitted cells and analyzed genes *before* the covariates are built
  (`Log_UMI` and the rescaled numeric covariates depend on which cells
  and genes are present), through `.prepare_esvd_covariates()`, the
  block [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md)
  itself calls. The rebuilt matrices are recognized by summaries stored
  at the fit (gene means, column sums, and sums weighted by
  `cos(sqrt(2) * i)` so that an exchange between cells is noticed). Only
  an object built by
  [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md) or
  [`eSVD_helper()`](https://linnykos.github.io/eSVD2/reference/eSVD_helper.md)
  of 1.2.0 can be rebuilt; a stage-by-stage object must still carry its
  `dat` and `covariates`.

- **The SD in
  [`plot_fitted_vs_observed()`](https://linnykos.github.io/eSVD2/reference/plot_fitted_vs_observed.md)
  is the model’s marginal one**, `sqrt(m * (1 + s / beta))` with the
  capped `nuisance_vec` and the library of
  [`estimate_nuisance()`](https://linnykos.github.io/eSVD2/reference/estimate_nuisance.md),
  not the posterior’s rescaled rate. On counts drawn from the model at
  their true rates 1 to 2% of pairs are beyond 3 SD (a count is
  right-skewed); a rate ten times too large gives about 5%, ten times
  too small under 0.1%.

- **Counts below the fit are almost never marked**, because the fit
  minus 3 SD is negative for most pairs; the red points of the plot are
  counts above the fit.

- **`alpha_max` changed no statistic on F-TINY** at 1, 5, 86 or 1000,
  and `library_min = 2` none either (every library size is above 2.4). A
  test of the posterior’s settings on that fixture must use
  `library_min >= 20` or `pseudocount`.

- **Master vs 1.2.0 (version comparison rerun, session 18).**

  - With the cap, false discoveries are back at master’s level, within
    the noise of the counts (SE about 0.5): null 0.2 vs 0.2 per 300
    genes, and `near_poisson` 1.8 vs 2.6 (type-I 0.065 vs 0.067).
  - Welch r with master is at least 0.986, and `devel_swap` still
    reproduces master.
  - 95% of genes are within twofold of the true rate, against master’s
    59%.
  - The one visible cost:
    [`generate_null()`](https://linnykos.github.io/eSVD2/reference/generate_null.md)
    finds 8.1 of 10 DE genes, against master’s 8.8. The uncapped 1.1.0
    finds 8.2, so the loss comes from estimating the rate, not from the
    cap.
  - Under the cap, ±2 SE covers the true log2FC for at least 99% of
    genes of every status in five of six regimes; `strong_de` is at 0.72
    to 0.85, from the `Log_UMI` depth bias.

- **1.2.0 run end to end equals the brainstorm’s prototype `cap_10s`**:
  the same FDR calls in all 100 data sets, and rates within 1% except
  two `generate_null` genes that the old absolute floor had lifted
  (`09_run_v120_claude.R`).

- **`cap_multiplier = Inf` reproduces 1.1.0’s statistics to every stored
  digit**, so `devel_nocap` in the comparison stands in for 1.1.0.

- **Master is not bit-reproducible on
  [`generate_null()`](https://linnykos.github.io/eSVD2/reference/generate_null.md)**:
  two runs on identical data differ by up to 0.006 in the Welch
  statistic, from its random SVD start.

- **Libraries under `version_comparison/lib/`**:

  - `master` (3d5f7bf);
  - `devel_1.1.0` (d49e402), which the brainstorm’s scripts 01 to 07
    load so that their cached 1.1.0 fits stay valid;
  - `devel` (the working tree, 1.2.0).

- **In the bullets below that compare “master” and “devel”, “devel” is
  version 1.1.0, the uncapped estimate.** They are the evidence for the
  cap.

- **Master (3d5f7bf) vs devel differ on ordinary data only through the
  nuisance estimate.** logFC agrees at r \>= 0.998 in all six simulated
  regimes. Overwriting devel’s `nuisance_vec` with master’s right after
  [`estimate_nuisance()`](https://linnykos.github.io/eSVD2/reference/estimate_nuisance.md)
  reproduces master’s Welch statistics to within 0.006 on every data
  set; no other change (QR reparameterization, GLM-fallback offset, SVD
  start, new empirical-null estimators) reaches the statistic.

- **Master’s rate is `min(MLE, max library size of the gene)`**, and 78%
  to 100% of genes sit at that cap in the model-generated regimes (39%
  under
  [`generate_null()`](https://linnykos.github.io/eSVD2/reference/generate_null.md)),
  which is why its rates have Spearman about 0 with the truth.
  `pmin(devel rate, max_i s_ji)` reproduces master’s rates to a median
  of 0.1% and its Welch statistics to within 0.025.

- **Devel’s MLE is accurate away from the boundary; the “two- to
  threefold overestimate” was a units mismatch.** The rate shares units
  with the fitted library size, which contains the gene intercept; the
  generator’s library size averages 1. Divided by the gene’s median
  fitted library size, the estimate is 4% to 16% above the truth (39% at
  low counts), Spearman 0.77. The comparison report now makes the
  comparison in the fit’s units.

- **A rate of about 1e7 is the boundary of the likelihood, not a solver
  failure.** Around the Poisson limit the log-likelihood is
  `l_Poisson + D / (2 * beta)` with
  `D = sum_i [(A_i - m_i)^2 - A_i] / mu_i`, `m = mu * s`; a gene is at
  the boundary when `D <= 0` (agrees with devel’s output for 11,997 of
  12,000 genes). Fractions: 0.5% ordinary, 2.5% at mean counts of 0.1 to
  0.6, 12% with a trend, 16% when true rates span 0.5 to 200, 48%
  near-Poisson.

- **The true rates miscalibrate the test only for genes that are nearly
  Poisson in truth.** With true rates of 0.5 to 200 the oracle gives 5.7
  false discoveries per 300 genes, 55 of 57 from genes whose true rate
  is above 30 times the library size. With true rates below about 50
  (the `trend` regime) the oracle is the best choice (1.5 false, 24.3 of
  30 true). The null SD of the Gaussianized statistic is about 0.3 and
  grows with the rate (0.69 in the top fifth of devel’s rates).

- **`bool_stabilize_underdispersion` discards the absolute scale of the
  rates whenever their geometric mean exceeds 1**: every eSVD-model
  regime under devel, but not
  [`generate_null()`](https://linnykos.github.io/eSVD2/reference/generate_null.md)
  (0.7), nor `low_count` (0.5) and
  [`generate_null()`](https://linnykos.github.io/eSVD2/reference/generate_null.md)
  (0.4) under master.

- **When the rate follows expression, the cap beats master on the test
  as well as on the estimate.** In the `trend` regime (DESeq2’s
  `alpha0 + alpha1 / m`, alpha0 0.1, alpha1 0.02): cap 1.0 false and
  21.7 true discoveries, master 2.3 and 20.7; paired differences -1.3
  (SE 0.6) and +1.0 (SE 0.45). Master’s rate is flat in expression where
  the truth falls twentyfold. The cap’s cost is on lowly expressed genes
  whose true rate is near 20: 3.0 true discoveries of 10.7 against the
  oracle’s 5.9.

- **Shrinkage toward a fitted trend gives the best rates when a trend
  exists** (97% within twofold, 24.3 true discoveries, 1.6 false), run
  at 600 cells only.

- **A cap `rate <= c * median_i s_ji` is flat in false discoveries for c
  from 1 to 10 and rises from c = 20.** At c = 10 about 11% of genes are
  capped in ordinary data. A cap at the technical-noise level of the
  literature (c of 50 to 500 here) is too loose: 1.2 to 2.9 false
  discoveries under the null.

- **Bounds built from the gene’s likelihood weaken as cells are added; a
  cap does not.** At 600 cells the empirical-Bayes MAP rate acts as a
  soft cap near 10 times the library size and matches the hard cap. At
  3000 cells with true rates spanning 0.5 to 200 it leaves 6.2 false
  discoveries per 300 genes against the cap’s 3.0 (profile lower bound
  5.7, oracle 10.1).

- **As an estimate, both the cap at 10 and the shrinkage beat master
  wherever the rate is identifiable**: 95% and 99% of genes within
  twofold of the truth against master’s 60%, Spearman 0.77 against 0.05.
  In near-Poisson data no candidate is within a factor of 8 or ranks the
  genes. Shrinkage followed by the cap equals the cap at 3000 cells.

- **DESeq2’s trend centre and `trigamma((m - p)/2)` sampling variance
  change nothing in these simulations**, which have no trend by
  construction. The trigamma value is 0.003 at 600 cells against a
  measured 0.10 to 2.1.

- **With 3000 cells and true rates of 2 to 8 no gene is at the
  boundary** and the uncapped MLE is calibrated; the ordinary-regime
  inflation is a small-sample effect, the wide-rate inflation is not.

- **A diverged rate is almost always a false discovery**: 74-100% of
  null genes with a diverged rate reach FDR \< 0.05, against under 1% of
  the others. Per 300 null genes, devel gives 2.7 false discoveries
  under the global null against master’s 0.2. In the near-Poisson regime
  devel gives 63 against 2.6, with type-I error at p \< 0.05 of 0.28
  against 0.07.

- **The t-to-z log-scale fix matters only because of the `gamma_rate`
  change**: master’s largest Welch statistic in simulation was 26;
  devel’s is 53, and 10 of devel’s statistics would be `Inf` under
  master’s `qnorm(pt())`.

- **Master called all 30 of 30 genes significant, silently**, on a
  30-gene cohort (its unconstrained fallback null estimator). Devel
  called none.

- **NEWS’s “zeroes NA counts in sparse matrices” never takes effect via
  [`format_covariates()`](https://linnykos.github.io/eSVD2/reference/format_covariates.md)**:
  `Log_UMI = log(rowSums(dat))` is already `NA`, and
  [`initialize_esvd()`](https://linnykos.github.io/eSVD2/reference/initialize_esvd.md)
  stops on the covariates first.

- **The log2 SE is
  `(1/ln 2) * sqrt(case_var/(n1*case_mean^2) + control_var/(n0*control_mean^2))`**,
  `n` counting individuals, the variances being the mixture variances
  the Welch statistic divides by (no Bessel).
  `.compute_log2_fold_change()` is the only place the formula lives.

- **The within term is most of that SE** (median 98% of `log2fc_se^2` on
  F-SMALL, 95% on
  [`generate_null()`](https://linnykos.github.io/eSVD2/reference/generate_null.md)),
  so the SE is 4 to 8 times the SD of a fit-fixed bootstrap over
  individuals. Against cohorts that are *refitted* it is about right:
  calibration ratio 0.77, coverage of +/- 2 SE 0.96, on genes with an
  ordinary nuisance estimate. Refitting moves the fold change far more
  than resampling individuals does.

- **Where the nuisance estimate diverges the SE is anti-conservative**
  (measured without a cap). About 12% of genes on the toy cohorts get a
  rate near 1e7 (true rates 0.1 to 10); the posterior collapses onto the
  fit, the within term vanishes, coverage falls to 0.36, and the Welch
  statistic is in the tens. The diverged genes also inflate the
  geometric mean that `bool_stabilize_underdispersion` divides every
  gene’s rate by. Under the cap the coverage is restored (see the master
  vs 1.2.0 bullet).

- **The depth adjustment shifts every fold change.** `Log_UMI` is the
  log of the observed total, which moves with the DE genes: on F-SMALL
  five planted genes raise a case cell’s total by 2^0.23 and the 35 null
  genes come out at a median of -0.21. A test’s truth must be the
  generator’s `nat_mat` ratio, and a 3-SE tolerance hides this bias.

- **[`generate_null()`](https://linnykos.github.io/eSVD2/reference/generate_null.md)’s
  “null_large_var” genes are not null for a ratio of means.** The arms
  share a log-scale mean but differ in within-individual SD (0.1 vs
  0.75), so the ratio of arithmetic means is exp(0.276), log2FC 0.40.
  Only the “null_interleaved” genes (even positions from 12) have
  truth 0. The Welch statistic is a contrast of arithmetic means too, so
  T-PROP-06, which treats genes 11 onward as null, is counting non-null
  genes as null (not yet investigated).

- **Against DESeq2 / dreamlet / NEBULA** on one simulated cohort (10 vs
  10 individuals, 100 genes): fold changes agree at Spearman 0.97 to
  0.98; the eSVD2 SE is a median 1.8 to 2.1 times theirs and its rank
  correlation with theirs is 0.69 to 0.71 (theirs with each other: 0.97
  to 0.99).

- **[`compute_test_statistic.default()`](https://linnykos.github.io/eSVD2/reference/compute_test_statistic.default.md)
  warns on a non-positive arm mean** (fold change `NA`). Mean-zero
  Gaussian matrices, which several older tests use, trigger it;
  T-TSTAT-06 now asserts it.

- **`expect_equal(NULL, NULL)` passes**, so a test of a field that does
  not exist yet is green. The new test file guards every section-A call
  with a length check for this reason.

- **`.combine_two_named_lists()` never overwrites an existing entry**
  (T-UTIL-03 pins it), so `param` goes stale when any stage is rerun
  with different settings. The two test functions now overwrite their
  own two entries (`test_case_individuals`, `test_control_individuals`),
  because the SE divides by their lengths.

- **[`report_results()`](https://linnykos.github.io/eSVD2/reference/report_results.md)
  reads `logFC` from `log2fc_vec`** and recomputes it from the arm means
  only for an object built before 1.1.0.

- **`nuisance_vec` is the Gamma *rate* `β = 1/γ`**, the reciprocal of
  the paper’s overdispersion `γ_j`. Larger `nuisance_vec` = *less*
  overdispersion. Stated in
  [`?eSVD`](https://linnykos.github.io/eSVD2/reference/eSVD.md), both
  [`?estimate_nuisance`](https://linnykos.github.io/eSVD2/reference/estimate_nuisance.md)
  methods and
  [`?compute_posterior`](https://linnykos.github.io/eSVD2/reference/compute_posterior.md).

- **The pipeline is numerically chaotic, and this matters for tests.** A
  4e-16 change in `z_mat` (switching the reparameterization from
  [`lm()`](https://rdrr.io/r/stats/lm.html) to an algebraically
  identical QR solve) flipped whether `locfdr` converges on the 18-gene
  `F-TINY` fixture, turning eleven silent gene-status tests into warning
  tests. `.svd_start_vector()` makes identical inputs give identical
  output; it does not make nearby inputs give nearby output. Any test
  that compares two runs must go through the same code path or use a
  tolerance set with this in mind. The tests muffle the `locfdr`
  fallback warning via `.muffle_locfdr_fallback()` in
  `helper-fixtures.R`.

- **`locfdr` needs roughly 40+ genes.** It converges on the 40-gene
  example chain and fails on 18;
  [`multtest()`](https://linnykos.github.io/eSVD2/reference/multtest.md)
  warns whenever it falls back.

- **Collinear covariates are now refused twice**, by name: at
  [`initialize_esvd()`](https://linnykos.github.io/eSVD2/reference/initialize_esvd.md)
  (QR rank of `covariates`) and at
  [`reparameterization_esvd_covariates()`](https://linnykos.github.io/eSVD2/reference/reparameterization_esvd_covariates.md).
  Before, [`lm()`](https://rdrr.io/r/stats/lm.html) returned `NA`
  coefficients that silently entered `z_mat` and killed the second
  `opt_esvd` with “missing value where TRUE/FALSE needed”. Consequence:
  `format_covariates(variables_enumerate_all = ...)` output can no
  longer be fed to `initialize_esvd(bool_intercept = TRUE)`.

- **The reparameterization is plain least squares on the design matrix**
  (`qr.coef` / `qr.fitted`), so covariate names with spaces or
  parentheses survive;
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) used to
  [`make.names()`](https://rdrr.io/r/base/make.names.html) them.

- **`.initialize_coefficient()`’s GLM fallback** (zero or one covariate
  left after intercept and offsets) now carries the library-size offset.
  With `Intercept + Log_UMI + CC_1` only, it used to fit intercepts
  without depth adjustment.

- **Line-search failures are counted in C++ and warned about once in
  R.** `constr_newton` returns `linesearch_failed`; `opt_x`/`opt_yz`
  attach `num_linesearch_failed` as an attribute; `opt_esvd.default`
  sums and warns. No `Rcpp::warning()` remains in a C++ frame. Never
  fires on the fixtures.

- **`gamma_rate`’s bracket fix has a large downstream consequence**
  (session 8): Poisson-like genes get enormous rates, so
  `bool_stabilize_underdispersion` rescales every gene by
  `10^-mean(log10)`. The cap of 1.2.0 is Kevin’s answer to it (Q10 in
  the readiness doc).

- **Efron’s truncated MLE** is `(delta0, log sigma0, p0)` under
  `L-BFGS-B` with `p0 ∈ [1e-4, 1]`; `.multtest_simple` is
  moment-corrected for truncation. `.multtest_locfdr` still catches
  warnings (Q7).

- **Bessel: no correction** (Kevin, 2026-08-29).

- **`.t_to_gaussian()`** is the one place `Ẑ = Φ⁻¹(F_df(T̂))` is
  computed.

- **`bool_diet = TRUE` keeps the final fit** (Q5 of session 9;
  unchanged).

- **Three levels share `.which_all_zero()`**; `.reinsert_genes()` pads
  by name. Seurat rewrites `gene_1` to `gene-1`; the examples rename
  first.

- **[`print()`](https://rdrr.io/r/base/print.html) behind `verbose`
  stays** (readiness §5.3 resolved as no change): CRAN’s reviewer
  boilerplate explicitly accepts `if(verbose) cat()`, and Kevin’s style
  guide mandates `print(paste0())`.

- The public API is the 21 `export()` lines in `NAMESPACE`; `opt_x`,
  `opt_yz`, `data_loader`, `esvd_family` are documented
  `@keywords internal`.

- `devtools::document()` (roxygen2 8.1.0 here) rewrites
  `RoxygenNote: 7.3.3` to `Config/roxygen2/version: 8.1.0`; reverted in
  sessions 9 and 10 (Q11 in the readiness doc).

- A scratch copy of the package must not carry `src/*.o` from
  `load_all()`: they are compiled at `-O0`, `R CMD INSTALL` reuses them,
  and a fit then takes about 15 times as long.

- `R CMD build` with the vignette needs pandoc; RStudio’s copy at
  `/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools/aarch64`
  prepended to `PATH` works. Run with `_R_CHECK_FORCE_SUGGESTS_=false`
  no longer needed.

## Open Questions / Next Steps

**From the port of `donor_wls`:** - `CRAN_READINESS.md` still describes
1.2.0. - Whether
[`initialize_esvd()`](https://linnykos.github.io/eSVD2/reference/initialize_esvd.md)
itself should refuse `case_control_variable = NULL` (V4 was built as
option (a) only; the second sentence of Kevin’s answer may ask for
more). - How `kevin` and `master` are kept apart: merging `master` into
`kevin` deletes the research material there too. - Review of the two
skills; commit and push of the clean-up of `master`. - Tolerance rule
for any new comparison of two runs of the port (F1): 1e-8 on the
uncentred fold change and everything upstream of the variance trend,
1e-4 relative on the SE, the shift and the centred fold change;
`.expect_same_lfc_result()` does both.

**From the port (session 39):**

00000D. A bank rebuilt with the current package gives `NA` for the
`stored`, `null_rescaled` and `deshrunk` rules (they read the deleted
vectors); saved 1.2.0 fits are unaffected.

**From the Green study and the second beyond-score report (session
38):**

0000A. **Review the three writeups and the final recommendation**
(`donor_wls@esvd_nofloor`; Wald p-value from the same pair; the
outlying-donor share as the trigger for `raw@esvd_nofloor`; the
threshold of about 1.5% lies between two cohorts only). 0000B. Whether
to try the rule the evidence points at, `donor_wls` on winsorized log
donor means (a new rule, which the note of 2026-11-16 did not ask for);
bank 4’s outlier block and the gates of the report’s section 16 are
ready for it. 0000C. Whether to fit a real cohort at a low rank to test
`state_adjusted` there (valid and best at rank 5 on bank 4). 0000D. Why
Green’s shallow donors are outlying (technical or a microglial state),
and why the floor costs so much on Green. 0000E. Files that can be
deleted by hand: the four `*_esvd_tmp.RData` in `GREEN_SPLIT_OUT` (about
0.5 GB); the superseded outlier examples `ex_0065` to `ex_0080` in
`lfcse-bank-4/examples` and their results under
`lfcse-beyond-score/bank4`; `manifest_block2*.csv` in `lfcse-bank-4`.
0000F. The Gabitto report’s step 4 (treat a capped or unsupported call
as provisional) is not supported by Green or bank 4; item 000D should be
read with that.

**From the Gabitto split-half study (session 37):**

000A. **Review `2026-11-15_gabitto-split-half_claude.Rmd`**, in
particular the replicate score as the stand-in for the autoresearch
score and the two-split design (the splits share all donors, 46 with the
same half label). 000B. Whether to run more splits (40 minutes per fit)
and a refit at a lower rank to test that the rank is why
`state_adjusted` loses the signal. 000C. Whether the next bank adds what
the report lists: a factor for the fitted rank near the donor count, a
scorer gate on retained signal (replicate correlation of true DEGs),
unbalanced arms, and weak dense effects with 15 to 20% capped genes so
that each rule’s calls can be scored. 000D. Whether
[`report_results()`](https://linnykos.github.io/eSVD2/reference/report_results.md)
should flag a call by the `donor_wls` Wald p-value and the nuisance
status (the report’s step 4); this joins item 00A. 000E. The four
`*_esvd_tmp.RData` files in `GABITTO_SPLIT_OUT` (0.4 GB) can be deleted
by hand.

**From the beyond-score study (session 36):**

00A. **Review `2026-11-12_autoresearch_beyond-score_claude.Rmd` and
decide on its recommendation**: `donor_wls` on the unfloored fitted
library as the reported pair, and whether the p-value should then be the
Wald test of that pair instead of the posterior-based test. 00B. Whether
a rule’s library should be exposed without the floor (the floor is in
[`compute_posterior()`](https://linnykos.github.io/eSVD2/reference/compute_posterior.md);
the rule only needs `exp(covariates %*% t(z))` over the non-arm
columns). 00C. The half count in `donor_wls` (attenuation above 95%
zeros) and its slightly small SE at cell-level confounding were
measured, not changed (Kevin asked for no new method). 00D. Stale test
file to delete by hand:
`additional_context/2026-11-12_beyond-score/csv/cohort_scores.csv`,
`replicates.csv`, `replicate_genes.csv` (superseded by the `.gz` files;
`.gitignore`d).

**Autoresearch (session 32):**

0A. **Choose the target of the reported logFC**: the marginal effect
(eSVD-DE’s current convention; `donor_wls` is then the best rule known
and the embedding adds nothing) or the effect at fixed cell state
(`state_adjusted`, 0.45 nats ahead of `donor_wls` on the second bank,
and confidently wrong for the marginal effect when the arms differ in
cell state). Everything else about the second loop follows from this.
0B. **Confirm or reverse the second loop’s decisions** (its memo,
section 6): the truth, the `state` factor, rank 5, single cohorts, the
`expression` factor, the second gate `se_strong` in \[0.92, 1.08\], the
baseline, the scramble check in place of a scorer gate, the disjoint
design fractions, and the second run under `ESVD2_TRUTH=direct`. Also
the two local commits made on `autoresearch_lfcse/nov11` to give the
runs a base (the session-34 writeup, and the loop folder). 0C. Before
`state_adjusted` is used: a real-cohort check that the loadings carry
the arm contrast; a bank factor for the fit’s rank (real ranks are near
or above the donor count); a bank factor for effects aligned with the
loadings (`slope_weak` is already 0.958). 0D. The first loop’s scorer
seeds the trial function with the stream that drew the true effects
(found by the second loop’s review; fixed there only). No rule of either
loop draws random numbers. 0z. **How much of eSVD-DE does the kept rule
need?** `donor_wls` uses only the fitted library (no embedding,
case-control coefficient, nuisance rate or posterior), which makes it
close to limma-voom on donor pseudobulk with eSVD-DE’s library as the
offset. Two things are unmeasured: (i) the run never scored it with a
plain library size, so the fitted library’s share of the 0.054 nats over
DESeq2 is unknown; (ii) `generator_claude.R` draws each cell’s embedding
independently of donor and arm, so the bank cannot reward the embedding.
Also, the package’s p-value (posterior-based, not on trial) and the
rule’s Wald statistic are now two analyses that can disagree; whether
the p-value should follow the rule is undecided. 0x. **Review
`RUN_nov11_claude.md` and decide what to do with the kept rule**: merge
`autoresearch_lfcse/nov11`, and whether the rule becomes the proposal
for
[`compute_log_fold_change()`](https://linnykos.github.io/eSVD2/reference/compute_log_fold_change.md)
(it would replace item 0a’s recommendation). 0w. **Confirm the
withdrawal of `da743dc` and `b3fc556`** (Claude’s decision during the
run, outside the keep rule) and whether to add an SE-versus-\|logFC\|
gate to the scorer before a second run. 0v. A second bank, if a second
run is wanted: unequal donor SD between the arms (the estimand check of
the log-scale logFC), a donor-level depth error, and a larger capped
share (section 10 of the run report). 0u. The trial file’s header
comment at `5df592c` is stale (left as scored); `RULE_nov11_claude.R`
has the accurate one.

**From the SE exploration (session 30), newest first:**

0b. **Server job for Was2CoDE**: recompute the posterior stage from
Tati’s stored fits (minutes per cohort) to get the unshrunk-donor-mean
SE for the four cohorts, then redo Figure 4b/4d with eSVD-DE included;
check the fitted null SD on the new Wald statistic is near 1 as in
simulation. 0c. Whether to run the exploration with covariates (sex,
age, batch) in the library, with k = 30, and with a split-half refit as
a second oracle. 0d. The 0.01 to 0.03 of leftover overshoot in r under
the rescaled SEs: live with it, or fit the null on a narrower central
window.

**Decisions for Kevin, newest first.** The full list is
`CRAN_READINESS.md` §0.3; `UNIT_TEST_PLAN.md` §2.18 (T-LFC) describes
code and tests that no longer exist.

0.  **Review and commit the rename of session 21.** Also decide whether
    the 26 `*_claude.*` files under `additional_context/` lose the
    suffix too (their scripts call each other by name, and `.gitignore`
    names `01_cache_fits_claude.R`), and whether the `_claude`
    convention in the master `CLAUDE.md` still holds for new files. 0f.
    **Decide what to make of the real-data cap result** (session 22):
    with `k = 30` on the ASD cohort the cap binds on 73% of genes and on
    all of the top ten. Candidates: accept and document (the article
    already says so), sweep `k` to see whether a smaller rank leaves
    more over-dispersion in the residual, or revisit the default `c`.
    The fitted objects are in `~/Downloads/esvd_asd_tmp/` for further
    experiments. 0g. Whether `region` should be adjusted for as biology
    in the ASD article rather than absorbed by `Capbatch` (they are
    collinear, so it is either `region + Seqbatch` or `Capbatch`, not
    both). 0e.
    [`plot_fitted_vs_observed()`](https://linnykos.github.io/eSVD2/reference/plot_fitted_vs_observed.md)
    resets the caller’s random stream (`seed_number = 10`). Keep it,
    default to `NULL`, or restore the stream on exit?
1.  `Authors@R`: add Yixuan Qiu and Kathryn Roeder as `aut`? Also use
    one spelling of Kevin’s name.
2.  Rename `bool_library_includes_interept` / `library_multipler` now or
    later? The recommendation is later, with a deprecation shim.
3.  Review the rewritten ASD articles (session 22), in particular the
    tuning-parameter section, which was written from the roxygen and the
    code without Kevin’s review.
4.  Confirm refusing rank-deficient covariates at
    [`initialize_esvd()`](https://linnykos.github.io/eSVD2/reference/initialize_esvd.md);
    it now refuses the 2024 article’s own design (see Key details).
5.  Keep the aggregated line-search warning, or downgrade it to
    `verbose`?
6.  [`multtest()`](https://linnykos.github.io/eSVD2/reference/multtest.md)’s
    fallback warning on fewer than about 40 genes: keep it as is?
7.  [`generate_null()`](https://linnykos.github.io/eSVD2/reference/generate_null.md)
    gene names: `gene_1` vs Seurat’s `gene-1`.
8.  The regenerated 400 x 60 legacy fixture, or port the legacy tests to
    the built fixtures?
9.  `param` still goes stale on a rerun of `initialize_esvd`, `opt_esvd`
    or the reparameterization. Fix it in `.combine_two_named_lists()`?
10. T-PROP-06 counts
    [`generate_null()`](https://linnykos.github.io/eSVD2/reference/generate_null.md)’s
    “null_large_var” genes as null; they are not.
11. Carried over: `.multtest_locfdr` catching warnings; `bool_diet`
    keeping the fit; the amplification of non-determinism.

**Ready to start, blocked on nothing:**

16b. Make `sparse_na` work as NEWS says, or reword the NEWS item. 16c.
Review the consolidated `NEWS.md` (session 23): whether to keep one
1.2.0 section or restore the 1.1.0 / 1.0.2 milestones. 17. Windows /
Linux checks (`devtools::check_win_devel()`, `rhub::rhub_check()`) and
one ASan/UBSan run. 18. The suggested tests in `CRAN_READINESS.md` §0.4,
including T-LFC-20 and T-POST-14 (whether `alpha_max` ever binds). 19.
Commit and push `master` so the GitHub Action redeploys the public
pkgdown site; confirm the `EnhancedVolcano` fix there. 20. Optional: the
`.split_individuals_by_arm()` refactor.
