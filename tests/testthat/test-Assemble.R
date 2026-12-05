# Alignment helpers for the coordinator assembly

test_that(".gridMap maps every common fragment to its parent", {

  grid.study <- c(100, 200, 400)
  grid.meta <- c(50, 100, 150, 200, 300, 400, 500)

  # [50,100) outside, [100,150) and [150,200) in study fragment 1,
  # [200,300) and [300,400) in study fragment 2, [400,500) outside
  expect_identical(
    .gridMap(grid.study, grid.meta),
    c(NA, 1L, 1L, 2L, 2L, NA)
  )

  expect_identical(.gridMap(c(10, 20, 30, 40), c(10, 20, 30, 40)), 1:3)

  expect_identical(
    .gridMap(c(200, 300), c(100, 200, 250, 300, 400)),
    c(NA, 1L, 1L, NA)
  )
})


test_that(".gridMap validates its inputs", {

  expect_error(
    .gridMap(NULL, c(1, 2)),
    "`grid.study` must be a numeric vector"
  )
  expect_error(
    .gridMap(c(1, 2), NULL),
    "`grid.meta` must be a numeric vector"
  )
  expect_error(
    .gridMap(c(50, 200), c(100, 200, 300)),
    "`grid.meta` must contain `grid.study`"
  )
})


test_that(".studyBlock orients cross-event blocks with DUP rows and DEL columns", {

  cross <- list(
    HAHA = matrix(1:6, 2L, 3L),
    HAHB = matrix(7:12, 2L, 3L),
    HBHA = matrix(13:18, 2L, 3L),
    HBHB = matrix(19:24, 2L, 3L)
  )

  study <- list(DEL = list(HAHB = "del-HAHB"), DUP = list(), DUPDEL = cross)

  A_del <- list(group = "A", type = "DEL")
  A_dup <- list(group = "A", type = "DUP")
  B_del <- list(group = "B", type = "DEL")
  B_dup <- list(group = "B", type = "DUP")

  expect_identical(
    .studyBlock(study, A_del, B_del),
    list(x = "del-HAHB", transpose = FALSE)
  )

  expect_identical(
    .studyBlock(study, A_dup, B_del),
    list(x = cross$HAHB, transpose = FALSE)
  )

  expect_identical(
    .studyBlock(study, A_del, A_dup),
    list(x = cross$HAHA, transpose = TRUE)
  )

  expect_identical(
    .studyBlock(study, A_del, B_dup),
    list(x = cross$HBHA, transpose = TRUE)
  )

  expect_identical(
    .studyBlock(study, B_del, B_dup),
    list(x = cross$HBHB, transpose = TRUE)
  )

  expect_null(.studyBlock(list(DEL = list()), A_del, A_dup))
})


test_that(".gatherBlock gathers with repeats from every backend", {

  skip_if_not_installed("bigstatsr")

  withr::with_seed(2, {
    A <- matrix(rnorm(20), 4L, 5L)
  })
  A[abs(A) < 0.5] <- 0

  rows <- c(2L, 2L, 4L, 1L)
  cols <- c(5L, 1L, 1L)

  backends <- list(
    dense = A,
    sparse = Matrix::Matrix(A, sparse = TRUE),
    fbm = bigstatsr::as_FBM(A)
  )

  for (nm in names(backends)) {

    direct <- .gatherBlock(
      list(x = backends[[nm]], transpose = FALSE), rows, cols
    )

    expect_true(is.matrix(direct), info = nm)
    expect_equal(direct, A[rows, cols], ignore_attr = TRUE, info = nm)

    # transposed: the stored block has the caller's columns as rows
    flipped <- .gatherBlock(
      list(x = backends[[nm]], transpose = TRUE), cols, rows
    )

    expect_equal(flipped, t(A[rows, cols]), ignore_attr = TRUE, info = nm)
  }

  f <- backends$fbm$backingfile
  rm(backends)
  gc()
  unlink(f)
})


test_that(".denseBlock and .diagonal read every backend", {

  skip_if_not_installed("bigstatsr")

  A <- matrix(c(4, 1, 0, 1, 5, 2, 0, 2, 6), 3L, 3L)

  for (x in list(A, Matrix::Matrix(A, sparse = TRUE), bigstatsr::as_FBM(A))) {
    expect_equal(.denseBlock(x), A, ignore_attr = TRUE)
    expect_equal(.diagonal(x), c(4, 5, 6))
  }
})


test_that(".hasFBM detects FBMs in all event types", {

  skip_if_not_installed("bigstatsr")

  d <- make_assembly_studies()
  study <- d$studies[[1L]]

  expect_false(.hasFBM(study))
  expect_false(.hasFBM(study["DEL"]))
  expect_false(.hasFBM(study["DUP"]))
  expect_false(.hasFBM(list()))

  for (type in c("DEL", "DUP", "DUPDEL")) {
    mixed <- study
    mixed[[type]]$HAHA <- bigstatsr::as_FBM(as.matrix(mixed[[type]]$HAHA))
    expect_true(.hasFBM(mixed))
  }

  expect_true(.hasFBM(to_fbm_study(study["DEL"])))
  expect_true(.hasFBM(to_fbm_study(study)))
})
