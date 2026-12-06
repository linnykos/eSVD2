# Trial port of `donor_wls@esvd_nofloor` (2026-12-05)

Written by Claude in Phase 3 of the unit-testing workflow, in a scratch copy
of the package, only to check that the tests of
`additional_context/test-plan_2026-12-04_donor-wls.md` can pass and have
teeth. **Unreviewed, without roxygen, and not the implementation**: Phase 4
writes `R/compute_log_fold_change.R` to the tests. Nothing here is sourced
by the package.

- `compute_log_fold_change_trial_claude.R`: the new file.
- `wiring_claude.diff`: what the trial changed in `R/eSVD.R`,
  `R/eSVD_helper.R`, `R/initialization.R`, `R/recompute_pvalue.R` and
  `R/report_results.R`. `NAMESPACE` also gained
  `export(compute_log_fold_change)` and
  `S3method(compute_log_fold_change,eSVD)`.

Updated when the red set was closed (same day): the file gained the two
guards of finding F8 (a recorded donor with no cell, in
`.check_recorded_arms()`; too few distinct gene levels, in
`.check_log2fc_gene_levels()` called by `.moderate_variance()`). With them
the whole suite passes against the trial port, 382 of 382.

Results are in `additional_context/red-set_2026-12-05_donor-wls.md`.
