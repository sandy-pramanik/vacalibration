# vacalibration 2.3.1

* `va_data` in `vacalibration()` now also accepts, for each algorithm, a
  character vector (or factor) of individual-level causes, one per death.
  Causes recognized by `cause_map()` are mapped to broad causes; otherwise,
  with `studycause_map`, they are tabulated into death counts and mapped
  through it. Vectors may differ in length across algorithms.
* `cause_map()` accepts a character vector (or factor) of causes, matches
  cause labels case-insensitively, drops missing (`NA`, `""`),
  `"Unspecified"` and `"Undetermined"` causes with a message, and stops
  with an informative error naming any cause it cannot map (previously
  "non-conformable arguments").
* `seed` now also controls the random draws used in path correction, so
  repeated calls with the same inputs give identical results. The R
  session's random-number state is restored on exit.
* With `saveoutput = TRUE`, the output is saved as an `.rds` file (default
  `tempdir()/vacalibration_out.rds`) and is also returned.
* Summary tables printed when `verbose = TRUE` no longer require `knitr`.
* The package no longer sets `options(mc.cores)` when loaded; the number of
  cores is set only through `nCore` and the previous option is restored on exit.
* Documentation: input formats, `path_correction`, `pshrink_strength`,
  `refresh_stan`, `seed`, `saveoutput` and `lambda_calibpath` described
  correctly; added `inst/CITATION`; README section on input data.

* `cause_map()` now tests input class with `any(class(df) %in% ...)` and does
  so before inspecting the number of columns. The previous check could raise
  "the condition has length > 1" for inputs carrying more than one class,
  such as a tibble of `getIndivProb()` output.
* Columns named `cause` or `cause1` are standardised to `cause`. Output is
  unchanged for all algorithms and age groups.
  
# vacalibration 2.3

## Bug fixes

* Stan models updated to the array declaration syntax required from
  Stan 2.33 onward. Version 2.2 failed at model compile time for users
  with StanHeaders >= 2.33, which reached CRAN in September 2026, making
  the package unusable for them. Requires rstan (>= 2.26).
* Removed `get_stan_seqcalib_q()`, which referenced a model file that
  does not exist in the package.

## Changes in behaviour

* With `donotcalib_type = "learn"` (the default), causes whose
  uncalibrated CSMF is below 1% or above 99% are now also excluded from
  calibration, in addition to causes whose misclassification rates vary
  by less than `nocalib.threshold`. Calibrated estimates may therefore
  differ from those produced by version 2.2.

## Testing

* Added regression tests that parse the bundled Stan models, so a future
  Stan syntax change is caught by R CMD check rather than by users.


# vacalibration 2.2

* Separate `plot_vacalib()` function for plotting.
* Clean and informative progress output.
* Documentation moved into the `.R` sources.
