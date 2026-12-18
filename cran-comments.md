## Submission

This is an update of vacalibration from version 2.2 to 2.3.1.

It fixes the ERROR in 'checking examples with --run-donttest' reported by the
CRAN team on 2026-12-02 (deadline 2027-01-11): the Stan models used the old
array declaration syntax, which current Stan no longer parses. Both models now
use the new syntax, and a test parses them during R CMD check.

* Fixes a model compilation failure with StanHeaders >= 2.33 (Stan array
  syntax), which made version 2.2 unusable for users with current rstan.
* Adds a character-vector input format and clearer error messages, makes
  results reproducible through the `seed` argument, and no longer sets
  global options when the package is loaded.
* Documentation updates and a CITATION file.

See NEWS.md for details.

## Test environments

* macOS Sonoma 14.1 (local), R 4.6.0: R CMD check --as-cran --run-donttest, 0 errors, 0 warnings, 0 notes
* win-builder (R-devel and R-release): uploaded on 2026-12-18; results had not
  been returned when this update was submitted.
* Ubuntu 24.04, R 4.3.3: R CMD check --as-cran --run-donttest, 0 errors, 0 warnings

## R CMD check results

0 errors | 0 warnings | 0 notes (local macOS check above)

A NOTE on possibly misspelled words in DESCRIPTION may appear. These words are
correct: CCVA (computer-coded verbal autopsy), CSMFs (cause-specific mortality
fractions), EAVA, InSilicoVA and InterVA (names of CCVA algorithms),
misclassification, Pramanik et al. (author name), Sierra Leone, Shriver and
BMGF (funder names), and HD and INV (parts of grant numbers).

## Reverse dependencies

There are currently no reverse dependencies on CRAN.
