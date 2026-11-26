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

# ISSUE-012 to ISSUE-015 -------------------------------------------------------

write.setting <- function(name, lines) {
  f <- tempfile(fileext = ".txt")
  writeLines(c(paste0("--setting=", name), lines), f)
  f
}

base.lines <- c("--population=20,20", "--fst=0.01,0.01", "--case=0,0",
                "--outlier=0,0", "--marker=50", "--replicate=1")

test_that("ISSUE-012: cases with --pc=TRUE produce projected PCs", {
  setting <- write.setting("issue012", c(
    "--population=20,20", "--fst=0.01,0.01", "--case=0.5,0.5",
    "--outlier=0,0", "--marker=50", "--replicate=1", "--riskratio=2",
    "--no.case.snp=5", "--pc=TRUE", "--missing=0", "--fulloutput=FALSE"))
  out <- tempfile()
  expect_error(capture.output(filest(setting = setting, out = out)), NA)
  projected <- file.path(out, "issue012", "simSNP_rep1_PC.projected.txt")
  expect_true(file.exists(projected))
  pc <- read.table(projected)
  expect_equal(nrow(pc), 40)
  expect_setequal(pc$V1, 1:40)
  expect_setequal(unique(pc$V4), c("control", "case"))
})

test_that("ISSUE-013: optional parameters can be left out", {
  setting <- write.setting("issue013", base.lines)
  out <- tempfile()
  expect_error(capture.output(filest(setting = setting, out = out)), NA)
  expect_true(file.exists(file.path(out, "issue013", "simSNP_rep1.bed")))
  expect_false(file.exists(file.path(out, "issue013", "simSNP_rep1_PC10.txt")))
})

test_that("ISSUE-013: a missing required parameter gives a clear error", {
  setting <- write.setting("issue013b", base.lines[-5])
  expect_error(capture.output(filest(setting = setting, out = tempfile())),
               "missing required parameters: --marker")
})

test_that("ISSUE-014: TRUE/FALSE values are not case-sensitive", {
  setting <- write.setting("issue014", c(base.lines, "--pc=true", "--fulloutput=True"))
  out <- tempfile()
  capture.output(filest(setting = setting, out = out))
  expect_true(file.exists(file.path(out, "issue014", "simSNP_rep1_PC10.txt")))
  expect_true(file.exists(file.path(out, "issue014", "simSNP_rep1_individuals_with_header.txt")))
})

test_that("ISSUE-015: nested output directories are created, reruns do not warn", {
  setting <- write.setting("issue015", base.lines)
  out <- file.path(tempfile(), "a", "b")
  expect_warning(capture.output(res <- filest(setting = setting, out = out)), NA)
  expect_null(res)
  expect_warning(capture.output(filest(setting = setting, out = out)), NA)
  expect_true(file.exists(file.path(out, "issue015", "simSNP_rep1.bed")))
})
