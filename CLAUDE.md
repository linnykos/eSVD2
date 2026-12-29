# CLAUDE.md — eSVD2 (CRAN submission)

## Workflow Instructions

1.  **Always enter plan mode** before starting any non-trivial task.
2.  **Use superpower skills** where relevant: `/code-review` for code
    changes.
3.  **Always invoke `/r-style-guide`** before writing or editing any
    `.R` / `.Rmd` file in this repo.
4.  **After every prompt**, run `/project-state`: refresh the
    current-state sections of the individual contributor’s
    `CLAUDE_[name].md` in place, and append a dated entry to their
    `HISTORY_[name].md`. Write only non-obvious things; skip anything
    already in the code or git history.

## Project Context (High Level)

**Paper/Project**: `eSVD2` is the R package implementing eSVD-DE, a
cohort-wide differential-expression method for single-cell RNA-seq. The
package is published (Lin, Qiu & Roeder, *BMC Bioinformatics* 2024,
25:113,
[doi:10.1186/s12859-024-05724-7](https://doi.org/10.1186/s12859-024-05724-7))
and currently installs from GitHub only.

**Authors**: Kevin Z. Lin (aut, cre — method, R/C++ code, analyses),
Yixuan Qiu (R/C++ code, especially the `src/` optimization backend),
Kathryn Roeder (method).

**Current goal (as of 2026-08-27)**: convert this repository into a
*formal R package suitable for CRAN submission*. The emphasis is
**correctness first** (hidden failure modes, silent `NaN`/`Inf`,
untested code paths, dependency policy), not performance. The working
document driving this effort is `additional_context/CRAN_READINESS.md` —
read it before touching package structure, `DESCRIPTION`, `NAMESPACE`,
`src/`, or `tests/`. Its companion is
`additional_context/UNIT_TEST_PLAN.md`, the proposed test suite (~200
tests, each with an ID and an explicit oracle); read it before writing
any test or regenerating anything in `tests/assets/`. It is a proposal
awaiting review, not an agreed plan.

**Method in one paragraph** (so a session need not re-read the paper):
eSVD-DE models a cells × genes count matrix `A` hierarchically as
`A_ji | λ_ji ~ Poisson(ℓ_ji · λ_ji)` with
`λ_ji ~ Gamma(mean = μ_ji, var = γ_j·μ_ji)`, where
`μ_ji = exp(Y_j·ᵀ X_i· + Z_j,(cc)·C_i,(cc))` is a low-rank “predictable”
expression and `ℓ_ji = exp(Z_j,-(cc)ᵀ C_i,-(cc))` is the
covariate-adjusted sequencing depth. The pipeline is:
`format_covariates` → `initialize_esvd` (glmnet Poisson ridge per gene,
then SVD of `log1p(A) − ZᵀC`) → `opt_esvd` (alternating constrained
Newton in C++, two phases: case–control coefficient held fixed, then
freed) → `reparameterization_esvd_covariates` (orthogonalize `X` against
`C`, then against itself, for identifiability) → `estimate_nuisance`
(per-gene overdispersion via `gamma_rate` / `log_gamma_rate` in C++) →
`compute_posterior` (Gamma–Poisson posterior mean and variance per cell
× gene) → `compute_test_statistic` (average posteriors within
individual, summarize case and control groups as Gaussian mixtures,
Welch two-sample statistic) → `compute_pvalue` (Welch df → t-to-z
transform → `locfdr` empirical null → BH). `compute_test_per_gene` is a
memory-lean alternative that fuses the last three steps in a per-gene
loop. Since 1.3.0 `compute_log_fold_change` runs after the p-values and
adds a Wald-like log2 fold change and SE from a donor-level weighted
regression; the p-value stays the posterior-based one.

## Repository Layout

Paths below are relative to this file’s directory and are the same for
everyone.

| Path | What it is |
|----|----|
| `R/` | Package R source (development branch: `kevin`). Pipeline order: `format_covariates.R` → `initialization.R` → `optimization.R`(+`optimization_helper.R`) → `reparameterization.R` → `nuisance.R` → `posterior.R` → `compute_test_statistic.R` → `compute_pvalue.R`(+`multtest.R`). `eSVD.R` is the end-to-end wrapper; `compute_test_per_gene.R` is the low-memory fused path. `compute_log_fold_change.R` is the reported log2 fold change and its SE (the port of `donor_wls@esvd_nofloor`, run last by [`eSVD()`](https://linnykos.github.io/eSVD2/reference/eSVD.md), which turns an error of that step into a warning and an `NA` pair). |
| `src/` | C++ backend (Rcpp + RcppEigen + BH). `data_loader.*` (dense/sparse iteration), `distribution.h`/`family*.cpp` (7 exponential families), `constrained_newton.cpp` (line-searched Newton), `optimization.cpp` (`opt_x`/`opt_yz`), `gamma_rate.cpp` (overdispersion MLE via Boost Newton–Raphson). |
| `inst/include/` | `eSVD2.h`, exposed for `LinkingTo`. |
| `man/`, `NAMESPACE` | roxygen2-generated — never hand-edit. |
| `data/` | Shipped reference gene lists (`gandal_df`, `housekeeping_df`, `sfari_df`, `velmeshev_gene_df`). |
| `tests/testthat/` | testthat suite. Fixtures live in `tests/assets/` and are loaded with `load("../assets/...")`. |
| `vignettes/` | `eSVD2.Rmd` (self-contained toy runs), `asd.Rmd` / `asd-preprocess.Rmd` (need external downloads; heavy chunks are `eval = FALSE`). |
| `additional_context/` | Reference PDFs + `summary.md` index + `CRAN_READINESS.md` (audit) + `UNIT_TEST_PLAN.md` (proposed test suite) + `OVERDISPERSION_BRAINSTORM.md` (options for bounding the nuisance rate) + `version_comparison/` and `overdispersion_brainstorm/` (simulation scripts and their summary tables) + `2026-11-07_std-exploration/` (the Wald-usable logFC/SE study for Was2CoDE’s Figure 4; its `README.md` is the design memo, `summary_claude.html` the result) + `2026-11-12_beyond-score/` with its writeup `2026-11-12_autoresearch_beyond-score_claude.Rmd` / `.html` (every rule of the two autoresearch loops rerun on a third bank with strong confounders, sparse genes and replicate cohorts, with DESeq2 and library-size comparisons) + `2026-11-15_gabitto/` (the Gabitto cohort split into two donor-disjoint halves, twice, each half fitted and every rule compared between the halves; its writeup is `2026-11-15_gabitto-split-half_claude.Rmd` / `.html` inside the folder) + `2026-11-16_green/` (the same study on the Green cohort, 428 donors, with a diagnosis of why `donor_wls` trails `raw` there; its writeup is `2026-11-16_green-split-half_claude.Rmd` / `.html` inside the folder) + `2026-11-16_beyond-score/` with its writeup `2026-11-16_autoresearch_beyond-score_claude.Rmd` / `.html` (the second version of the beyond-score report: every rule on a fourth bank shaped like the two real cohorts and fitted at rank 5 and rank 30, the two real cohorts beside the four banks, and the final recommendation on the reported logFC and SE) + `test-plan_2026-12-04_donor-wls.md` with its probe scripts `test-plan_2026-12-04_donor-wls_probe_claude.R` and `..._probe2_claude.R` (the unit-test plan for porting `donor_wls@esvd_nofloor` into `R/`, written before the code; it states the estimator in formulas and holds the decisions of the port, resolved and open; Kevin’s answers to each review pass are kept beside it as `2026-12-05_test-plan-donor-wls_decisions_round1.txt` and `..._round2.txt`; after round 2 no question is open) + `red-set_2026-12-05_donor-wls.md` (Phase 3 of that plan: the tests written before the port, the interface they fix, what fails, the findings with Kevin’s answers folded in, and the test edits those answers call for; his answers are kept as `2026-12-05_test-plan-donor-wls_decisions_round3.txt`) with `2026-12-05_donor-wls-trial-port/` (an unreviewed trial port used only to check the tests; not sourced by the package, and superseded by `R/compute_log_fold_change.R`) + `phase4_2026-12-05_donor-wls.md` (Phase 4 of that plan: what was written in `R/`, the suite and check results, the revert checks, the code review, the decisions V3 to V8 with Kevin’s answers folded in, kept as `2026-12-05_test-plan-donor-wls_decisions_round4.txt`, and the round-4 status) + `test-plan_2026-12-05_donor-wls-phase5.md` with its probe script `test-plan_2026-12-05_donor-wls-phase5_probe_claude.R` (Phase 5 of that plan: the adversarial pass on the port, filed as a new plan with decisions E1 to E10; Kevin’s answers are folded in and kept as `2026-12-05_test-plan-donor-wls_decisions_round5.txt`; its last sections give what was built, the review decisions R1 to R4 with the answers kept as `2026-12-29_test-plan-donor-wls_decisions_round6.txt`, and the decisions S1 and S2 with the answers kept as `2026-12-29_test-plan-donor-wls_decisions_round7.txt`; no question is open) + `AUTORESEARCH_LFC-SE_MEMO_claude.md` (round-1 alignment memo for the autoresearch loop on the reported logFC and SE; the agreed version is `autoresearch_lfcse/notes/MEMO_claude.md`). **Excluded from the CRAN tarball** via `.Rbuildignore`. |
| `oldcode/` | Superseded code, kept for reference; `.Rbuildignore`d. |
| `autoresearch_lfcse/` | Autoresearch loop on the reported logFC and SE: one trial file (`report_rule_claude.R`), a fixed scorer and bank builder under `harness/`, and `notes/` (`MEMO_claude.md` is the agreed design, `BANK.md` the bank as built). Read its `README.md` first. Tracked in git, `.Rbuildignore`d; `output/` is `.gitignore`d. |
| `autoresearch_lfcse2/` | Second autoresearch loop on the reported logFC and SE, restricted to rules that use the fitted embedding (explicitly or through the posterior), on a bank with donor-level cell states (`lfcse-bank-2`). Same layout as `autoresearch_lfcse/`; read its `README.md` first, then `notes/MEMO_claude.md` (design, with the decisions Claude made for Kevin to confirm) and `notes/BANK.md`. Tracked in git, `.Rbuildignore`d; `output/` is `.gitignore`d. |

**`.gitignore` vs `.Rbuildignore`.** These are deliberately different.
`.gitignore` keeps build artifacts and session state out of *git
history*. `.Rbuildignore` keeps collaboration material out of the *CRAN
tarball* — `additional_context/`, `CLAUDE*.md`, `HISTORY_*.md`,
`brainstorming_*.md`, `.claude/`, `.githooks/`, `oldcode/`,
`autoresearch_lfcse/`, `autoresearch_lfcse2/` are all tracked on GitHub
but must never ship to CRAN. `docs/` (the rendered pkgdown site) is in
both: it is `.gitignore`d here and rebuilt from the sources. **When you
add a new top-level file or folder, decide explicitly which of the two
it belongs in.**

## External Locations

Folders this project depends on that live **outside** the project root.
A path is external unless it can be written relative to this file’s
directory without `..`.

**No per-machine filesystem path appears in this file**, because such a
path is only meaningful on one person’s one machine. This file names
each location and says what it is for; the path — and which machine it
is on — is recorded per person in `CLAUDE_[name].md` under *External
Locations (per-machine paths)*. Hostnames and URIs that are the same for
everyone are fine here.

| Location name | Purpose | Copy semantics |
|----|----|----|
| `EXAMPLES_REPO` | Clone of <https://github.com/linnykos/eSVD2_examples> — all analyses reported in the paper. Not required to develop the package. | per-person copy |
| `PAPER_DATA` | Downloaded public datasets used by the vignettes and the paper (Adams GSE136831, Habermann GSE135893, Smillie, Velmeshev). Large; never tracked in git. | per-person copy |
| `OVERDISPERSION_WIKI` | Wiki on estimating overdispersion from single-cell data (estimators, count models, packages; about 100 pages with cited sources). Consulted for `additional_context/OVERDISPERSION_BRAINSTORM.md`. Belongs to another collaboration: **read only from this project.** | shared storage |
| `WAS2CODE_REPO` | Clone of the Was2CODE project (Tati collaboration). Source of `R/esvd_helper.R`, the cohort-filtering wrapper being imported into `eSVD2` as §2.17 of `UNIT_TEST_PLAN.md`. Not required to develop the package once the file is imported. | per-person copy |
| `WAS2CODE_ANALYSIS_REPO` | Clone of the Was2CoDE *analysis* repository (Tati collaboration): Kevin’s Writeup50 (Figure 4 from summary statistics, the Wald-SE memo) and the per-cohort DE tables it reads. Consulted by `additional_context/2026-11-07_std-exploration/`. **Read only from this project.** | per-person copy |
| `LFCSE_BANK` | The banks of the two autoresearch loops, one folder each under the same root: `lfcse-bank-1` of `autoresearch_lfcse/` (288 simulated cohort pairs, about 1 GB) and `lfcse-bank-2` of `autoresearch_lfcse2/` (576 simulated cohorts), every cohort fitted by eSVD2 1.2.0. The same root holds `lfcse-bank-3` (216 examples of two replicate cohorts, built by `additional_context/2026-11-12_beyond-score/01_build-bank_claude.R`), `lfcse-bank-4` (88 examples of two replicate cohorts, each fitted at rank 5 and at rank 30, built by `additional_context/2026-11-16_beyond-score/01_build-bank_claude.R`) and `lfcse-beyond-score/` (per-gene results of every rule on the four banks). Root is the environment variable `ESVD2_BANK_DIR`, default `tools::R_user_dir("eSVD2", "cache")`. Regenerable with each loop’s `harness/prepare_claude.R`; never tracked in git and never kept in a cloud-synced folder. | per-person copy |
| `GABITTO_COUNTS` | The cleaned Gabitto (SEA-AD) microglia counts of the Was2CoDE analysis, `Writeup43_gabitto_cleaned_only-counts.RData` (41,187 nuclei, 80 donors, 5,256 genes). Read by `additional_context/2026-11-15_gabitto/`. **Read only from this project.** | per-person copy |
| `GABITTO_SPLIT_OUT` | Output of the Gabitto split-half study: the two donor splits, the four diet eSVD fits of 1.2.0, each fit’s rule results, the evaluation and its figures. Regenerable with the numbered scripts of `additional_context/2026-11-15_gabitto/` (about 40 minutes per fit). Never tracked in git. | per-person copy |
| `GREEN_COUNTS` | The cleaned Green (ROSMAP) microglia counts of the Was2CoDE analysis, `Writeup43_green_cleaned_only-counts.RData` (81,625 nuclei, 428 donors, 5,256 genes). Read by `additional_context/2026-11-16_green/`. **Read only from this project.** | per-person copy |
| `GREEN_SPLIT_OUT` | Output of the Green split-half study: the two donor splits, the four diet eSVD fits of 1.2.0, each fit’s rule results, the evaluation and its figures. Regenerable with the numbered scripts of `additional_context/2026-11-16_green/` (66 to 83 minutes per fit; no more than two fits at once on a 32 GB machine). Never tracked in git. | per-person copy |
| `TATI_ESVD_OUT` | Tati’s fitted eSVD-DE objects for the four microglia cohorts (Prater, Gabitto, Sun, Green; Writeups 44 to 47), diet objects of 1.2.0. Read by `01_real-data-checks_claude.R` of the SE exploration. **Read only from this project.** | per-person copy |

Git remote (same for everyone): `https://github.com/linnykos/eSVD2.git`.
pkgdown site (same for everyone): <https://linnykos.github.io/eSVD2/>.

Refer to these locations by name in prose, code comments, and session
notes. **Copy semantics matter before you write:** a write to shared
storage lands in every collaborator’s view immediately; a write to a
per-person copy does not, and the copies drift.

To resolve a name to a real path, read the current user’s
`CLAUDE_[name].md`. If that person has no row for the location, ask them
— do not guess, and do not reuse another collaborator’s path.

## Who Is Using This Session?

**Detect the current user** by running: `echo $USER`. This table maps
each login to that person’s **first-name** context file; it is the
source of truth that `/brainstorm` and `/project-state` use to resolve
`$USER` to the right filename (so the login `kevinlin` maps to
`CLAUDE_kevin.md`, never `CLAUDE_kevinlin.md`).

| Username (login) | Current-state file (first name) | History archive    |
|------------------|---------------------------------|--------------------|
| `kevinlin`       | `CLAUDE_kevin.md`               | `HISTORY_kevin.md` |

**File ownership.** Each row above names one person’s files, and **only
that person’s session writes them.** Once `$USER` resolves to a first
name, that is the only suffix you may create, edit, append to, rename,
or delete — every other collaborator’s `CLAUDE_[name].md`,
`HISTORY_[name].md`, and `brainstorming_[name].md` is read-only. Read
them for context when useful; never modify them, not even to fix a typo.
This repository is shared, so an edit lands in the owner’s working copy
immediately and can overwrite state they wrote from their own machine.
If a collaborator’s file looks wrong or stale, say so instead of editing
it. This master `CLAUDE.md` is the exception: it is shared and any
collaborator may update it. The single override is the user, in the
current turn, *directing you to write* that exact file — confirm once,
then write it.

**Session startup — run this before any other work.** All four cases
below are normal; none is an error to report back to the user.

1.  Run `echo $USER` and look for a matching row.
2.  **Row exists and the file exists** → read that person’s
    `CLAUDE_[name].md` immediately. Do **not** read `HISTORY_[name].md`
    at startup; it is the append-only session log, consulted only on
    demand.
3.  **Row exists but `CLAUDE_[name].md` does not** → this is a
    collaborator’s first session. Initialize `CLAUDE_[name].md` and
    `HISTORY_[name].md` from their templates via `/project-state`, then
    continue.
4.  **No matching row** → ask the user their first name, add a row for
    them to the table above, then initialize their files as in case 3.
    Never guess a first name from the login.

Adding a row is a project-level change, so record it the same way as any
other (`/project-state`).

## Reference Papers

`additional_context/summary.md` indexes the PDFs in
`additional_context/`. Read it before opening any PDF. Open a PDF only
when you need exact equations or verbatim quotes that the summary does
not carry.

## CRAN Conventions for This Repo

- New R files drafted by Claude are named with a `_claude` suffix so the
  human can review before integrating.
- `man/` and `NAMESPACE` are generated by roxygen2
  (`devtools::document()`). Edit the roxygen comments, never the `.Rd`.
- Before claiming any packaging change works, run `R CMD build` +
  `R CMD check --as-cran` and quote the output. `/project-state` entries
  about check status must cite the actual result, not an expectation.

## Post-Prompt Update Instructions

After completing each user prompt, run `/project-state`. It will: -
**Refresh in place** the current-state sections of `CLAUDE_[name].md`
(Project Status, Key Methodological Details, Open Questions / Next
Steps). - **Append a dated entry at the bottom** of `HISTORY_[name].md`
recording new decisions, resolved/open questions, non-obvious code
rationale, and empirical findings.

Do NOT record: things already in the code, git history, or reproducible
from code.
