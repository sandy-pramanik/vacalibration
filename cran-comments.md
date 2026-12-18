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

* macOS (local), R [version]
* win-builder (devel and release)
* mac-builder (release)
* Ubuntu 24.04, R 4.3.3: R CMD check --as-cran --run-donttest, 0 errors, 0 warnings

## R CMD check results

0 errors | 0 warnings | [n] notes

## Reverse dependencies

There are currently no reverse dependencies on CRAN.
