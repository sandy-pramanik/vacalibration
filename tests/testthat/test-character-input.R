test_that("cause_map() gives the same result for a character vector and the ID/cause data frame", {
  for (ag in c("neonate", "child")) {
    for (a in c("eava", "insilicova", "interva")) {
      d <- comsamoz_CCVAoutput[[ag]][[a]]
      v <- as.data.frame(d)[[2]]
      expect_identical(suppressMessages(colSums(cause_map(v, ag))),
                       suppressMessages(colSums(cause_map(d, ag))))
    }
  }
})

test_that("cause_map() accepts factors, ignores case and drops missing causes", {
  v <- as.data.frame(comsamoz_CCVAoutput$neonate$insilicova)[[2]]
  ref <- suppressMessages(colSums(cause_map(v, "neonate")))
  expect_identical(suppressMessages(colSums(cause_map(factor(v), "neonate"))), ref)
  expect_identical(suppressMessages(colSums(cause_map(toupper(v), "neonate"))), ref)
  v[1:3] <- NA
  expect_equal(sum(suppressMessages(cause_map(v, "neonate"))), length(v) - 3)
})

test_that("cause_map() reports causes it cannot map", {
  expect_error(cause_map(c("Birth asphyxia", "Fever of unknown origin"), "neonate"), "fever of unknown origin")
  expect_error(cause_map(c("Birth asphyxia"), NULL), "age_group")
})

test_that("cause_map() drops Unspecified and Undetermined causes", {
  d <- data.frame(ID = 1:5, cause1 = c("Birth asphyxia", "Undetermined", "Prematurity",
                                       "unspecified", "Neonatal sepsis"))
  expect_equal(sum(suppressMessages(cause_map(d, "neonate"))), 3)
  expect_message(cause_map(d, "neonate"), "2 death")
})
