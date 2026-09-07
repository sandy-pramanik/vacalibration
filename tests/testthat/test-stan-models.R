## tests/testthat/test-stan-models.R
##
## Regression test for the failure that shipped in vacalibration 2.2:
## the bundled Stan models used the array declaration syntax that Stan
## removed in 2.33, so every vacalibration() call died at model compile
## time once users' StanHeaders reached 2.33+.
##
## stanc() parses without invoking the C++ compiler, so this runs in well
## under a second and is safe to leave enabled on CRAN. It fails the moment
## the models stop being valid for the installed Stan version -- which is
## exactly the check that was missing.

test_that("bundled Stan models parse under the installed Stan version", {
  for (f in c("seqcalib.stan", "seqcalib_mmat.stan")) {
    path <- system.file("stan", f, package = "vacalibration")
    expect_true(nzchar(path), info = paste(f, "is missing from inst/stan"))
    expect_no_error(rstan::stanc(file = path, model_name = f))
  }
})

test_that("no Stan file uses the pre-2.33 array declaration syntax", {
  dir <- system.file("stan", package = "vacalibration")
  for (path in list.files(dir, pattern = "\\.stan$", full.names = TRUE)) {
    decl <- grep("^\\s*(int|real|vector|row_vector|matrix|simplex)\\b.*\\w+\\s*\\[[^]]*\\]\\s*;",
                 readLines(path), value = TRUE)
    expect_length(decl, 0)
  }
})

## End-to-end sampling. Skipped on CRAN: the first call compiles the model,
## which takes minutes and exceeds CRAN's time budget.
test_that("calibration runs end to end", {
  skip_on_cran()
  fit <- vacalibration(va_data   = comsamoz_CCVAoutput$neonate["eava"],
                       age_group = "neonate", country = "Mozambique",
                       verbose   = FALSE)
  expect_true(is.list(fit))
})
