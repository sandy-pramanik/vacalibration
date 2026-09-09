test_that("cause_map returns a binary matrix, one cause per death", {
  m <- cause_map(comsamoz_CCVAoutput$neonate$eava, "neonate")
  expect_true(all(m %in% c(0, 1)))
  expect_true(all(rowSums(m) == 1))
  expect_equal(ncol(m), 6)
})

test_that("extra classes on the input do not change the result", {
  # The pre-2.3.1 class test was `if (class(df) %in% c("interVA5","insilico"))`,
  # which errors with "the condition has length > 1" for any input carrying
  # more than one class. Inputs are now tested with any().
  plain <- as.data.frame(comsamoz_CCVAoutput$neonate$eava)
  fancy <- plain
  class(fancy) <- c("tbl_df", "tbl", "data.frame")
  expect_identical(cause_map(fancy, "neonate"), cause_map(plain, "neonate"))
})

test_that("cause_map gives one cause per death for every algorithm and age group", {
  for (ag in c("neonate", "child"))
    for (a in c("eava", "insilicova", "interva")) {
      m <- cause_map(comsamoz_CCVAoutput[[ag]][[a]], ag)
      expect_true(all(rowSums(m) == 1), info = paste(ag, a))
    }
})
