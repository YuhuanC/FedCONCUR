# Assembly of the federated test statistic and covariance matrix

test_that(".assemblePhi matches the individual-level dense reference", {

  d <- make_assembly_studies()

  expected <- reference_assembly(d$studies, d$meta)

  actual <- .assemblePhi(d$studies, d$meta)

  expect_true(is.matrix(actual$Phi))
  expect_type(actual$Phi, "double")

  expect_equal(actual$TS, expected$TS, tolerance = 1e-10)

  expect_equal(dim(actual$Phi), dim(expected$Phi))

  expect_equal(actual$Phi, expected$Phi, tolerance = 1e-10)

  expect_true(isSymmetric(actual$Phi))

  # Inactive fragments were dropped: fewer rows than 4 x L_meta
  expect_lt(nrow(actual$Phi), 4L * (length(d$meta) - 1L))
})


test_that(".assemblePhi handles studies lacking an event type", {

  scenarios <- list(
    one_study_del_only = list(c("DEL", "DUP"), "DEL"),
    one_study_dup_only = list("DUP", c("DEL", "DUP")),
    dup_everywhere = list("DUP", "DUP"),
    del_everywhere = list("DEL", "DEL")
  )

  for (nm in names(scenarios)) {

    d <- make_assembly_studies(seed = 3, types = scenarios[[nm]])

    expected <- reference_assembly(d$studies, d$meta)

    actual <- .assemblePhi(d$studies, d$meta)

    expect_equal(actual$TS, expected$TS, tolerance = 1e-10, info = nm)

    expect_equal(actual$Phi, expected$Phi, tolerance = 1e-10, info = nm)
  }
})


test_that(".assemblePhi with file-backed studies matches the in-memory result", {

  skip_if_not_installed("bigstatsr")

  for (types in list(list(c("DEL", "DUP"), c("DEL", "DUP")),
                     list(c("DEL", "DUP"), "DEL"),
                     list("DUP", "DUP"))) {

    d <- make_assembly_studies(seed = 5, types = types)

    expected <- .assemblePhi(d$studies, d$meta)

    studies_fbm <- lapply(d$studies, to_fbm_study)

    before <- bk_files()

    actual <- .assemblePhi(studies_fbm, d$meta, use.big.memory = TRUE)

    expect_true(inherits(actual$Phi, "FBM"))

    expect_equal(actual$TS, expected$TS, tolerance = 1e-12)

    expect_equal(
      actual$Phi[, , drop = FALSE],
      expected$Phi,
      tolerance = 1e-12
    )

    # The only new backing file is Phi's, and it lives in tempdir()
    created <- setdiff(bk_files(), before)

    expect_equal(
      normalizePath(created, winslash = "/"),
      normalizePath(actual$Phi$backingfile, winslash = "/")
    )

    # Study FBMs are untouched
    for (s in seq_along(d$studies)) {
      for (type in intersect(c("DEL", "DUP", "DUPDEL"), names(d$studies[[s]]))) {
        for (nm in setdiff(names(d$studies[[s]][[type]]), c("grid", "SSA", "SSB"))) {
          expect_equal(
            studies_fbm[[s]][[type]][[nm]][, , drop = FALSE],
            as.matrix(d$studies[[s]][[type]][[nm]])
          )
        }
      }
    }

    phi_file <- actual$Phi$backingfile
    rm(actual, studies_fbm)
    gc()
    .removeTempFBMFiles(phi_file)
  }
})


test_that(".assemblePhi accepts a mixture of sparse, dense and file-backed studies", {

  skip_if_not_installed("bigstatsr")

  d <- make_assembly_studies(seed = 8)

  expected <- .assemblePhi(d$studies, d$meta)

  densify <- function(study) {
    for (type in intersect(c("DEL", "DUP", "DUPDEL"), names(study))) {
      study[[type]] <- lapply(study[[type]], function(x) {
        if (inherits(x, "Matrix")) as.matrix(x) else x
      })
    }
    study
  }

  mixed <- list(to_fbm_study(d$studies[[1L]]), densify(d$studies[[2L]]))

  # In-memory Phi from mixed inputs
  actual <- .assemblePhi(mixed, d$meta)
  expect_true(is.matrix(actual$Phi))
  expect_equal(actual$Phi, expected$Phi, tolerance = 1e-12)

  # File-backed Phi from mixed inputs
  actual <- .assemblePhi(mixed, d$meta, use.big.memory = TRUE)
  expect_true(inherits(actual$Phi, "FBM"))
  expect_equal(actual$Phi[, , drop = FALSE], expected$Phi, tolerance = 1e-12)

  phi_file <- actual$Phi$backingfile
  rm(actual, mixed)
  gc()
  .removeTempFBMFiles(phi_file)
})


test_that(".assemblePhi applies the zero threshold after weighting", {

  grid <- c(100, 200, 300, 400)
  zero <- Matrix::Matrix(0, 3L, 3L, sparse = TRUE)
  zero_x <- Matrix::Matrix(0, 3L, 2L, sparse = TRUE)

  study <- list(
    DEL = list(
      grid = grid,
      SSA = c(1, 2, 3),
      SSB = c(0, 0, 0),
      HAHA = Matrix::Diagonal(x = c(1, 1e-18, 1e-16)),
      HAHB = zero,
      HBHB = zero,
      HAX = zero_x,
      HBX = zero_x
    )
  )

  actual <- .assemblePhi(list(study, study), grid)

  # weighted variances 2 * c(100, 1e-16, 1e-14): the middle one is dropped
  expect_equal(
    actual$Phi,
    diag(c(200, 2e-14)),
    tolerance = 1e-15
  )

  expect_equal(actual$TS, sum(100 * (2 * c(1, 2, 3))^2))

  # a looser tolerance drops the third coordinate as well
  expect_equal(
    .assemblePhi(list(study, study), grid, tol = 1e-12)$Phi,
    matrix(200, 1L, 1L)
  )
})


test_that(".assemblePhi rejects all-zero covariance components", {

  grid <- c(100, 200, 300)
  zero <- Matrix::Matrix(0, 2L, 2L, sparse = TRUE)
  zero_x <- Matrix::Matrix(0, 2L, 1L, sparse = TRUE)

  study <- list(
    DUP = list(
      grid = grid, SSA = c(0, 0), SSB = c(0, 0),
      HAHA = zero, HAHB = zero, HBHB = zero,
      HAX = zero_x, HBX = zero_x
    )
  )

  expect_error(
    .assemblePhi(list(study, study), grid),
    "All covariance components are numerically zero"
  )

  skip_if_not_installed("bigstatsr")

  before <- bk_files()

  expect_error(
    .assemblePhi(list(study, study), grid, use.big.memory = TRUE),
    "All covariance components are numerically zero"
  )

  expect_setequal(bk_files(), before)
})


test_that(".assemblePhi requires DEL and DUP of a study to share a grid", {

  d <- make_assembly_studies()

  d$studies[[1L]]$DUP$grid[2L] <- d$studies[[1L]]$DUP$grid[2L] + 1

  expect_error(
    .assemblePhi(d$studies, d$meta),
    "DEL and DUP must share the same study-specific grid"
  )
})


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


test_that("FedCONCUR gives the same p-values from in-memory and file-backed studies", {

  skip_if_not_installed("bigstatsr")

  d <- make_assembly_studies(seed = 11)

  expected <- FedCONCUR(d$studies[[1L]], d$studies[[2L]])

  study_fbm <- to_fbm_study(d$studies[[1L]])

  before <- bk_files()

  actual <- FedCONCUR(study_fbm, d$studies[[2L]])

  expect_equal(actual, expected, tolerance = 1e-8)

  # Phi's temporary backing file was removed; the study's own remain
  gc()
  expect_setequal(setdiff(bk_files(), before), character(0))
})
