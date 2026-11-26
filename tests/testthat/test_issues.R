small.setting <- function(population = "10,10") {
  f <- tempfile(fileext = ".txt")
  writeLines(c("--setting=issue004", paste0("--population=", population),
               "--fst=0.01,0.01", "--case=0,0", "--outlier=0,0", "--marker=50",
               "--replicate=1", "--riskratio=1", "--no.case.snp=0", "--pc=FALSE",
               "--missing=0", "--fulloutput=TRUE"), f)
  f
}

run.once <- function(setting) {
  out <- tempfile()
  capture.output(filest(setting = setting, out = out))
  readLines(file.path(out, "issue004", "simSNP_rep1_data_numMark_rowInd_colVar.txt"))
}

test_that("ISSUE-004: filest() restores options and follows the user's seed", {
  setting <- small.setting()
  before <- options("scipen", "digits")
  set.seed(1)
  a <- run.once(setting)
  set.seed(1)
  b <- run.once(setting)
  expect_identical(a, b)
  expect_identical(options("scipen", "digits"), before)
})

test_that("ISSUE-004: invalid settings raise an error instead of quitting R", {
  setting <- small.setting(population = "10,10,10")
  expect_error(capture.output(filest(setting = setting, out = tempfile())),
               "Parameters are not correct")
})
