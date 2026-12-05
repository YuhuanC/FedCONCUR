test_that(".getFBMFiles collects unique backing file paths", {

  fbm1 <- bigstatsr::FBM(3, 3, init = 1)
  fbm2 <- bigstatsr::FBM(3, 3, init = 2)

  expected <- normalizePath(
    c(fbm1$backingfile, fbm2$backingfile),
    winslash = "/"
  )

  x <- list(
    DEL = list(
      HAHA = fbm1,
      HAHB = fbm2
    ),
    DUP = list(
      HAHA = fbm1
    ),
    other = matrix(0, 3, 3)
  )

  expect_setequal(.getFBMFiles(x), expected)
  expect_length(.getFBMFiles(x), 2L)

  expect_identical(
    .getFBMFiles(matrix(0, 3, 3)),
    character(0)
  )

  expect_identical(
    .getFBMFiles(list(a = 1, b = NULL)),
    character(0)
  )

  expect_identical(
    .getFBMFiles(list()),
    character(0)
  )

  rm(x, fbm1, fbm2)
  gc()

  unlink(expected)
})

test_that(".removeTempFBMFiles preserves required files", {

  protected <- tempfile(fileext = ".bk")
  retained <- tempfile(fileext = ".bk")
  unused <- tempfile(fileext = ".bk")

  files <- c(protected, retained, unused)

  file.create(files)

  withr::defer(unlink(files))

  .removeTempFBMFiles(
    files,
    protected_files = protected,
    retained_files = retained
  )

  expect_true(file.exists(protected))
  expect_true(file.exists(retained))
  expect_false(file.exists(unused))
})

test_that(".removeTempFBMFiles handles missing files", {

  nonexistent <- tempfile(fileext = ".bk")

  expect_no_error(
    .removeTempFBMFiles(character(0))
  )

  expect_no_error(
    .removeTempFBMFiles(nonexistent)
  )

  expect_false(file.exists(nonexistent))
})

test_that(".removeTempFBMFiles preserves non-FBM files", {

  other_file <- tempfile(fileext = ".txt")

  file.create(other_file)

  withr::defer(unlink(other_file))

  .removeTempFBMFiles(other_file)

  expect_true(file.exists(other_file))
})

test_that("worker FBM p-value calculation leaves no temporary backing files", {

  data(study1)

  save_dir <- withr::local_tempdir()

  # chromosome with the most events, which carries both DEL and DUP
  chr <- as.integer(names(which.max(table(study1$cnv$CHR))))

  bk_files <- function() {
    list.files(tempdir(), pattern = "\\.bk$", full.names = TRUE)
  }

  before <- bk_files()

  res <- suppressMessages(get_SS(
    cnvData = study1$cnv,
    phenoData = study1$pheno,
    cutoff.dup = 2,
    cutoff.del = 2,
    formula = PHEB ~ SEX + X,
    covData = study1$cov,
    phenoType = "bin",
    chr = chr,
    use.big.memory = TRUE,
    save_dir = save_dir
  ))

  gc()

  leaked <- setdiff(
    normalizePath(bk_files(), mustWork = FALSE),
    normalizePath(before, mustWork = FALSE)
  )

  expect_identical(leaked, character(0))

  # the study's own backing files are untouched
  own <- .getFBMFiles(res)
  expect_true(length(own) > 0L)
  expect_true(all(file.exists(own)))

  # and the p-values are still produced
  tests <- attr(res, "SS_info")$chr_tests
  expect_true(is.finite(tests$p_value_davies))

  rm(res)
  gc()
})

test_that("worker FBM p-value calculation cleans up when a stage fails", {

  data(study1)

  save_dir <- withr::local_tempdir()
  chr <- as.integer(names(which.max(table(study1$cnv$CHR))))

  ss <- suppressMessages(get_SS(
    cnvData = study1$cnv,
    phenoData = study1$pheno,
    cutoff.dup = 2,
    cutoff.del = 2,
    formula = PHEB ~ SEX + X,
    covData = study1$cov,
    phenoType = "bin",
    chr = chr,
    use.big.memory = TRUE,
    save_dir = save_dir
  ))[[1L]]

  bk_files <- function() {
    list.files(tempdir(), pattern = "\\.bk$", full.names = TRUE)
  }

  before <- bk_files()

  # force a failure after the combined blocks have been written: the
  # mismatched HAX breaks the rbind() that follows .phiDELDUP()
  bad <- ss
  bad$DEL$HAX <- bigstatsr::FBM(2, 2, init = 0)
  bad_file <- normalizePath(bad$DEL$HAX$backingfile, mustWork = FALSE)
  withr::defer(unlink(bad_file))

  expect_error(.calc_pvalue(1, bad))

  gc()

  leaked <- setdiff(
    normalizePath(bk_files(), mustWork = FALSE),
    normalizePath(c(before, bad_file), mustWork = FALSE)
  )
  expect_identical(leaked, character(0))
})
