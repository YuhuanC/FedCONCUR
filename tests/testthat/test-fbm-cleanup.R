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

test_that(".dotHH.FBM preserves the original backing file", {

  grid.study <- c(100, 200, 300)
  grid.meta <- c(50, 100, 150, 200, 300, 400)

  HH <- matrix(c(2, 1, 1, 3), 2, 2)

  input <- bigstatsr::as_FBM(HH)
  input_file <- input$backingfile

  output <- .dotHH.FBM(
    input,
    grid.study,
    grid.meta
  )

  output_file <- output$backingfile

  expected <- .dotHH.Matrix(
    Matrix::Matrix(HH, sparse = TRUE),
    grid.study,
    grid.meta
  )

  expect_true(file.exists(input_file))
  expect_true(file.exists(output_file))

  expect_false(identical(input_file, output_file))

  expect_equal(input[, ], HH)
  expect_equal(output[, ], as.matrix(expected))

  rm(input, output)
  gc()

  unlink(c(input_file, output_file))
})

test_that(".dotHX.FBM preserves the original backing file", {

  grid.study <- c(100, 200, 300)
  grid.meta <- c(50, 100, 150, 200, 300, 400)

  HX <- matrix(c(1, 2, 3, 4), 2, 2)

  input <- bigstatsr::as_FBM(HX)
  input_file <- input$backingfile

  output <- .dotHX.FBM(
    input,
    grid.study,
    grid.meta
  )

  output_file <- output$backingfile

  expected <- .dotHX.Matrix(
    Matrix::Matrix(HX, sparse = TRUE),
    grid.study,
    grid.meta
  )

  expect_true(file.exists(input_file))
  expect_true(file.exists(output_file))

  expect_false(identical(input_file, output_file))

  expect_equal(input[, ], HX)
  expect_equal(output[, ], as.matrix(expected))

  rm(input, output)
  gc()

  unlink(c(input_file, output_file))
})

.makeAggregationStats <- function() {

  make_study <- function(scale) {

    hx <- matrix(c(1, 2, 3, 2, 1, 2), 3, 2) * scale
    hy <- matrix(c(2, 1, 2, 1, 3, 1), 3, 2) * scale

    list(
      HAHA = Matrix::Matrix(
        tcrossprod(hx) + diag(3),
        sparse = TRUE
      ),
      HAHB = Matrix::Matrix(
        tcrossprod(hx, hy) + diag(3),
        sparse = TRUE
      ),
      HBHB = Matrix::Matrix(
        tcrossprod(hy) + diag(3),
        sparse = TRUE
      ),
      HAX = Matrix::Matrix(hx, sparse = TRUE),
      HBX = Matrix::Matrix(hy, sparse = TRUE)
    )
  }

  list(
    make_study(1),
    make_study(2),
    meta = list()
  )
}

test_that("Blockwise FBM aggregation agrees with Matrix aggregation", {

  stats <- .makeAggregationStats()

  stats_fbm <- lapply(stats, function(study) {
    lapply(study, .as_FBM_if_needed)
  })

  input_files <- .getFBMFiles(stats_fbm)

  withr::defer({
    gc()
    unlink(input_files)
  })

  expected_A <- .sumHxHx.Matrix(stats, "A")
  expected_B <- .sumHxHx.Matrix(stats, "B")
  expected_AB <- .sumHxHy.Matrix(stats)

  result_A <- .sumHxHx.FBM(
    stats_fbm, "A", block.size = 2L
  )

  result_B <- .sumHxHx.FBM(
    stats_fbm, "B", block.size = 2L
  )

  result_AB <- .sumHxHy.FBM(
    stats_fbm, block.size = 2L
  )

  output_files <- c(
    result_A$meta$HAHA$backingfile,
    result_B$meta$HBHB$backingfile,
    result_AB$meta$HAHB$backingfile
  )

  withr::defer({
    gc()
    unlink(output_files)
  })

  expect_equal(
    result_A$meta$HAHA[, ],
    as.matrix(expected_A$meta$HAHA)
  )

  expect_equal(
    result_B$meta$HBHB[, ],
    as.matrix(expected_B$meta$HBHB)
  )

  expect_equal(
    result_AB$meta$HAHB[, ],
    as.matrix(expected_AB$meta$HAHB)
  )

  expect_true(all(file.exists(input_files)))

  expect_null(result_A[[1L]]$HAHA)
  expect_null(result_B[[1L]]$HBHB)
  expect_null(result_AB[[1L]]$HAHB)

  expect_equal(
    stats_fbm[[1L]]$HAHA[, ],
    as.matrix(stats[[1L]]$HAHA)
  )

  expect_equal(
    stats_fbm[[1L]]$HAHB[, ],
    as.matrix(stats[[1L]]$HAHB)
  )

  expect_equal(
    stats_fbm[[1L]]$HBHB[, ],
    as.matrix(stats[[1L]]$HBHB)
  )

  rm(stats_fbm, result_A, result_B, result_AB)
  gc()
})
