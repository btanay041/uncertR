# uncertR 0.1.4

## Bug fixes and statistical corrections

* `uncertainty_drivers()` now uses a Freedman-Lane permutation test. Previously
  the response was permuted outright, which tests the global null and could
  report a covariate as significant merely because it is correlated with a true
  driver. Each covariate is now tested conditionally on the others. Results
  (`p_perm`, `fdr`) can differ from 0.1.3, particularly with correlated
  covariates.
* `boot_uncertainty(lambda_mode = "global")` now fits the glmnet lambda path down
  to the selected lambda and predicts at it, instead of fitting a single lambda
  (which glmnet advises against).
* `boot_uncertainty(lambda_mode = "per_boot")` now assigns inner CV folds by
  original sample, so duplicated bootstrap rows can no longer appear in both
  the training and validation parts of a fold.
* Added `utils` to `Imports` (it was used but not declared).

## Improvements

* `boot_uncertainty()` validates its inputs: non-numeric or non-finite `expr`,
  infinite `y`, duplicated sample IDs, and invalid `B` or `nfolds` now give
  clear errors.
* Documentation clarifies that the uncertainty score measures model instability
  (not a prediction interval) and that scores depend on the number of
  out-of-bag predictions (`n_oob`).
* The vignette now contains its code chunks, which were missing from the 0.1.3
  source, so examples run when the vignette is built.
* Many more tests: `per_boot` mode, input validation, `SummarizedExperiment`
  input, print/summary/plot methods, factor covariates, and a regression test
  for the conditional permutation test.
* Source files use consistent LF line endings.
