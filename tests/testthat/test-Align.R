test_that(".dotMatch works", {

  grid.study <- c(150, 200, 300)
  grid.meta <- c(100, 150, 200, 250, 300, 350)

  expect_equal(
    .dotMatch(c(1, 0), grid.study, grid.meta),
    c(0, 1, 0, 0, 0)
  )

  expect_equal(
    .dotMatch(c(0, 2), grid.study, grid.meta),
    c(0, 0, 2, 2, 0)
  )

  # Both study-specific fragments contain nonzero scores
  expect_equal(
    .dotMatch(c(1, 2), grid.study, grid.meta),
    c(0, 1, 2, 2, 0)
  )

  # Identical study and federated grids
  expect_equal(
    .dotMatch(c(1, 2), grid.study, grid.study),
    c(1, 2)
  )

  # Single study-specific fragment
  expect_equal(
    .dotMatch(3, c(150, 300), grid.meta),
    c(0, 3, 3, 3, 0)
  )

  # Negative score statistics
  expect_equal(
    .dotMatch(c(-1, 2), grid.study, grid.meta),
    c(0, -1, 2, 2, 0)
  )

  # Input validation
  expect_error(
    .dotMatch(NULL, grid.study, grid.meta),
    "`SS` must be a numeric vector"
  )

  expect_error(
    .dotMatch(c(1, 2, 3), grid.study, grid.meta),
    "`SS` must be a numeric vector with one entry per fragment"
  )

  expect_error(
    .dotMatch(c(1, 2), grid.study, NULL),
    "`grid.meta` must be a numeric vector"
  )

  expect_error(
    .dotMatch(c(1, 2), c(50, 200, 300), grid.meta),
    "`grid.meta` must contain `grid.study`"
  )

  # Score vector length must match the number of fragments
  expect_error(
    .dotMatch(c(1, 2, 3), grid.study, grid.meta)
  )
})

test_that(".dotHH.Matrix works", {

  grid.study <- c(150, 200, 300)
  grid.meta <- c(100, 150, 200, 250, 300, 350)

  study.HH <- Matrix::Matrix(
    matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE),
    sparse = TRUE
  )

  expected <- matrix(
    c(
      0, 0, 0, 0, 0,
      0, 1, 2, 2, 0,
      0, 3, 4, 4, 0,
      0, 3, 4, 4, 0,
      0, 0, 0, 0, 0
    ),
    nrow = 5,
    byrow = TRUE
  )

  result <- .dotHH.Matrix(
    study.HH, grid.study, grid.meta
  )

  expect_s4_class(result, "sparseMatrix")
  expect_equal(dim(result), c(5L, 5L))
  expect_equal(as.matrix(result), expected)

  # Verify S3 dispatch
  expect_equal(
    as.matrix(.dotHH(study.HH, grid.study, grid.meta)),
    expected
  )

  # Identical grids
  expect_equal(
    as.matrix(.dotHH(study.HH, grid.study, grid.study)),
    as.matrix(study.HH)
  )

  # Symmetric covariance matrix
  symmetric.HH <- Matrix::forceSymmetric(study.HH)

  result.symmetric <- .dotHH(
    symmetric.HH, grid.study, grid.meta
  )

  expect_true(isSymmetric(result.symmetric))

  # All-zero covariance matrix
  zero.HH <- Matrix::Matrix(0, 2, 2, sparse = TRUE)

  expect_equal(
    as.matrix(.dotHH(zero.HH, grid.study, grid.meta)),
    matrix(0, 5, 5)
  )

  # Input validation
  expect_error(
    .dotHH.Matrix(study.HH, NULL, grid.meta),
    "`grid.study` must be a numeric vector"
  )

  expect_error(
    .dotHH.Matrix(study.HH, grid.study, NULL),
    "`grid.meta` must be a numeric vector"
  )

  expect_error(
    .dotHH.Matrix(study.HH, c(50, 200, 300), grid.meta),
    "`grid.meta` must contain `grid.study`"
  )
})

test_that(".dotHH.FBM works", {

  grid.study <- c(150, 200, 300)
  grid.meta <- c(100, 150, 200, 250, 300, 350)

  HH <- matrix(
    c(1, 2, 3, 4),
    nrow = 2,
    byrow = TRUE
  )

  study.HH <- bigstatsr::as_FBM(HH)

  expected <- matrix(
    c(
      0, 0, 0, 0, 0,
      0, 1, 2, 2, 0,
      0, 3, 4, 4, 0,
      0, 3, 4, 4, 0,
      0, 0, 0, 0, 0
    ),
    nrow = 5,
    byrow = TRUE
  )

  result <- .dotHH.FBM(
    study.HH, grid.study, grid.meta
  )

  expect_s4_class(result, "FBM")
  expect_equal(dim(result), c(5L, 5L))
  expect_equal(result[, ], expected)

  # Verify S3 dispatch
  result.dispatch <- .dotHH(
    study.HH, grid.study, grid.meta
  )

  expect_s4_class(result.dispatch, "FBM")
  expect_equal(result.dispatch[, ], expected)

  # Identical grids
  result.same <- .dotHH(
    study.HH, grid.study, grid.study
  )

  expect_equal(result.same[, ], HH)

  # Original FBM remains unchanged
  expect_true(file.exists(study.HH$backingfile))
  expect_equal(study.HH[, ], HH)

  # Input validation
  expect_error(
    .dotHH.FBM(study.HH, NULL, grid.meta),
    "`grid.study` must be a numeric vector"
  )

  expect_error(
    .dotHH.FBM(study.HH, grid.study, NULL),
    "`grid.meta` must be a numeric vector"
  )

  expect_error(
    .dotHH.FBM(study.HH, c(50, 200, 300), grid.meta),
    "`grid.meta` must contain `grid.study`"
  )
})

test_that(".dotHX.Matrix works", {

  grid.study <- c(150, 200, 300)
  grid.meta <- c(100, 150, 200, 250, 300, 350)

  study.HX <- Matrix::Matrix(
    matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE),
    sparse = TRUE
  )

  expected <- matrix(
    c(
      0, 0,
      1, 2,
      3, 4,
      3, 4,
      0, 0
    ),
    nrow = 5,
    byrow = TRUE
  )

  result <- .dotHX.Matrix(
    study.HX, grid.study, grid.meta
  )

  expect_s4_class(result, "sparseMatrix")
  expect_equal(dim(result), c(5L, 2L))
  expect_equal(as.matrix(result), expected)

  # Verify S3 dispatch
  expect_equal(
    as.matrix(.dotHX(study.HX, grid.study, grid.meta)),
    expected
  )

  # Identical grids
  expect_equal(
    as.matrix(.dotHX(study.HX, grid.study, grid.study)),
    as.matrix(study.HX)
  )

  # Single covariate: ensure dimensions are preserved
  HX.single <- study.HX[, 1L, drop = FALSE]

  result.single <- .dotHX(
    HX.single, grid.study, grid.meta
  )

  expect_equal(dim(result.single), c(5L, 1L))

  expect_equal(
    as.matrix(result.single),
    expected[, 1L, drop = FALSE]
  )

  # Input validation
  expect_error(
    .dotHX.Matrix(study.HX, NULL, grid.meta),
    "`grid.study` must be a numeric vector"
  )

  expect_error(
    .dotHX.Matrix(study.HX, grid.study, NULL),
    "`grid.meta` must be a numeric vector"
  )

  expect_error(
    .dotHX.Matrix(study.HX, c(50, 200, 300), grid.meta),
    "`grid.meta` must contain `grid.study`"
  )
})

test_that(".dotHX.FBM works", {

  grid.study <- c(150, 200, 300)
  grid.meta <- c(100, 150, 200, 250, 300, 350)

  HX <- matrix(
    c(1, 2, 3, 4),
    nrow = 2,
    byrow = TRUE
  )

  study.HX <- bigstatsr::as_FBM(HX)

  expected <- matrix(
    c(
      0, 0,
      1, 2,
      3, 4,
      3, 4,
      0, 0
    ),
    nrow = 5,
    byrow = TRUE
  )

  result <- .dotHX.FBM(
    study.HX, grid.study, grid.meta
  )

  expect_s4_class(result, "FBM")
  expect_equal(dim(result), c(5L, 2L))
  expect_equal(result[, ], expected)

  # Verify S3 dispatch
  result.dispatch <- .dotHX(
    study.HX, grid.study, grid.meta
  )

  expect_s4_class(result.dispatch, "FBM")
  expect_equal(result.dispatch[, ], expected)

  # Identical grids
  result.same <- .dotHX(
    study.HX, grid.study, grid.study
  )

  expect_equal(result.same[, ], HX)

  # Single covariate
  HX.single <- bigstatsr::as_FBM(
    HX[, 1L, drop = FALSE]
  )

  result.single <- .dotHX(
    HX.single, grid.study, grid.meta
  )

  expect_equal(dim(result.single), c(5L, 1L))

  expect_equal(
    result.single[, , drop = FALSE],
    expected[, 1L, drop = FALSE]
  )

  # Original FBM remains unchanged
  expect_true(file.exists(study.HX$backingfile))
  expect_equal(study.HX[, ], HX)

  # Input validation
  expect_error(
    .dotHX.FBM(study.HX, NULL, grid.meta),
    "`grid.study` must be a numeric vector"
  )

  expect_error(
    .dotHX.FBM(study.HX, grid.study, NULL),
    "`grid.meta` must be a numeric vector"
  )

  expect_error(
    .dotHX.FBM(study.HX, c(50, 200, 300), grid.meta),
    "`grid.meta` must contain `grid.study`"
  )
})

make_align_study <- function() {

  DEL <- list(
    grid = c(150, 200, 300),

    SSA = c(1, 2),
    SSB = c(3, 4),

    HAHA = Matrix::Matrix(
      matrix(c(1, 2, 2, 4), 2, 2),
      sparse = TRUE
    ),

    HAHB = Matrix::Matrix(
      matrix(c(1, 2, 3, 4), 2, 2),
      sparse = TRUE
    ),

    HBHB = Matrix::Matrix(
      matrix(c(4, 2, 2, 1), 2, 2),
      sparse = TRUE
    ),

    HAX = Matrix::Matrix(
      matrix(c(1, 2, 3, 4), 2, 2),
      sparse = TRUE
    ),

    HBX = Matrix::Matrix(
      matrix(c(5, 6, 7, 8), 2, 2),
      sparse = TRUE
    )
  )

  DUP <- DEL

  # Distinguish DEL and DUP components
  DUP$SSA <- DEL$SSA * 2
  DUP$SSB <- DEL$SSB * 2

  for (field in c("HAHA", "HAHB", "HBHB", "HAX", "HBX")) {
    DUP[[field]] <- DEL[[field]] * 2
  }

  # Distinct asymmetric cross-event components
  DUPDEL <- list(
    HAHA = Matrix::Matrix(
      matrix(1:4, 2, 2), sparse = TRUE
    ),

    HAHB = Matrix::Matrix(
      matrix(5:8, 2, 2), sparse = TRUE
    ),

    HBHA = Matrix::Matrix(
      matrix(9:12, 2, 2), sparse = TRUE
    ),

    HBHB = Matrix::Matrix(
      matrix(13:16, 2, 2), sparse = TRUE
    )
  )

  list(
    DEL = DEL,
    DUP = DUP,
    DUPDEL = DUPDEL
  )
}

test_that(".alignStudyToMeta works", {

  study.data <- make_align_study()$DEL

  grid.meta <- c(100, 150, 200, 250, 300, 350)

  M <- matrix(
    c(
      0, 0,
      1, 0,
      0, 1,
      0, 1,
      0, 0
    ),
    nrow = 5,
    byrow = TRUE
  )

  result <- .alignStudyToMeta(
    study.data, grid.meta
  )

  expect_named(result, names(study.data))

  # The aligned result stores the federated grid
  expect_equal(result$grid, grid.meta)

  # Score vectors
  for (field in c("SSA", "SSB")) {

    expected <- drop(M %*% study.data[[field]])

    expect_equal(result[[field]], expected)
    expect_length(result[[field]], 5L)
  }

  # Covariance components
  for (field in c("HAHA", "HAHB", "HBHB")) {

    expected <- M %*%
      as.matrix(study.data[[field]]) %*%
      t(M)

    expect_equal(
      as.matrix(result[[field]]),
      expected
    )

    expect_equal(dim(result[[field]]), c(5L, 5L))
  }

  # Covariate adjustment components
  for (field in c("HAX", "HBX")) {

    expected <- M %*% as.matrix(study.data[[field]])

    expect_equal(
      as.matrix(result[[field]]),
      expected
    )

    expect_equal(dim(result[[field]]), c(5L, 2L))
  }

  # Input validation
  expect_error(
    .alignStudyToMeta(NULL, grid.meta),
    "`study.data` must be a list of summary statistics in Worker-Output form"
  )

  invalid.study <- study.data
  invalid.study$HAHA <- NULL

  expect_error(
    .alignStudyToMeta(invalid.study, grid.meta),
    "`study.data` must be a list of summary statistics in Worker-Output form"
  )

  expect_error(
    .alignStudyToMeta(study.data, NULL),
    "`meta.grid` must be a numeric vector"
  )

  expect_error(
    .alignStudyToMeta(study.data, c(100, 200)),
    "`meta.grid` must contain `grid.study`"
  )
})

test_that(".alignAllStudyToMeta aligns all covariance components", {

  study.data <- make_align_study()

  grid.meta <- c(100, 150, 200, 250, 300, 350)

  M <- matrix(
    c(
      0, 0,
      1, 0,
      0, 1,
      0, 1,
      0, 0
    ),
    nrow = 5,
    byrow = TRUE
  )

  result <- .alignAllStudyToMeta(
    study.data, grid.meta
  )

  expect_named(result, c("DEL", "DUP", "DUPDEL"))

  # Within-event components
  for (type in c("DEL", "DUP")) {

    expect_equal(result[[type]]$grid, grid.meta)

    for (field in c("SSA", "SSB")) {

      expect_equal(
        result[[type]][[field]],
        drop(M %*% study.data[[type]][[field]])
      )
    }

    for (field in c("HAHA", "HAHB", "HBHB")) {

      expected <- M %*%
        as.matrix(study.data[[type]][[field]]) %*%
        t(M)

      expect_equal(
        as.matrix(result[[type]][[field]]),
        expected
      )
    }

    for (field in c("HAX", "HBX")) {

      expected <- M %*%
        as.matrix(study.data[[type]][[field]])

      expect_equal(
        as.matrix(result[[type]][[field]]),
        expected
      )
    }
  }

  # Cross-event components
  cross.fields <- c("HAHA", "HAHB", "HBHA", "HBHB")

  expect_named(result$DUPDEL, cross.fields)

  for (field in cross.fields) {

    expected <- M %*%
      as.matrix(study.data$DUPDEL[[field]]) %*%
      t(M)

    expect_equal(
      as.matrix(result$DUPDEL[[field]]),
      expected
    )

    expect_equal(
      dim(result$DUPDEL[[field]]),
      c(5L, 5L)
    )
  }
})

test_that(".alignAllStudyToMeta handles missing event types", {

  study.data <- make_align_study()

  grid.meta <- c(100, 150, 200, 250, 300, 350)

  # DEL only
  result.del <- .alignAllStudyToMeta(
    study.data["DEL"], grid.meta
  )

  expect_named(result.del, "DEL")
  expect_null(result.del$DUP)
  expect_null(result.del$DUPDEL)
  expect_equal(result.del$DEL$grid, grid.meta)

  # DUP only
  result.dup <- .alignAllStudyToMeta(
    study.data["DUP"], grid.meta
  )

  expect_named(result.dup, "DUP")
  expect_null(result.dup$DEL)
  expect_null(result.dup$DUPDEL)
  expect_equal(result.dup$DUP$grid, grid.meta)

  # Both event types but missing cross-event statistics
  invalid.study <- study.data
  invalid.study$DUPDEL <- NULL

  expect_error(
    .alignAllStudyToMeta(invalid.study, grid.meta),
    "Cross-event covariance components are required"
  )

  # Incomplete cross-event statistics
  invalid.study <- study.data
  invalid.study$DUPDEL$HBHA <- NULL

  expect_error(
    .alignAllStudyToMeta(invalid.study, grid.meta),
    "Cross-event covariance components are required"
  )

  # Inconsistent study-specific grids
  invalid.study <- study.data
  invalid.study$DUP$grid <- c(150, 250, 300)

  expect_error(
    .alignAllStudyToMeta(invalid.study, grid.meta),
    "DEL and DUP must share the same study-specific grid"
  )
})

test_that(".alignAllStudyToMeta agrees for Matrix and FBM", {

  study.data <- make_align_study()

  grid.meta <- c(100, 150, 200, 250, 300, 350)

  study.fbm <- .convertStudyToFBM(study.data)

  result.matrix <- .alignAllStudyToMeta(
    study.data, grid.meta
  )

  result.fbm <- .alignAllStudyToMeta(
    study.fbm, grid.meta
  )

  expect_named(result.fbm, names(result.matrix))

  for (type in c("DEL", "DUP")) {

    # Numeric vector components
    for (field in c("grid", "SSA", "SSB")) {

      expect_equal(
        result.fbm[[type]][[field]],
        result.matrix[[type]][[field]]
      )
    }

    # Matrix components
    for (field in c("HAHA", "HAHB", "HBHB", "HAX", "HBX")) {

      expect_s4_class(
        result.fbm[[type]][[field]], "FBM"
      )

      expect_equal(
        result.fbm[[type]][[field]][, , drop = FALSE],
        as.matrix(result.matrix[[type]][[field]])
      )

      # Original FBMs must remain available and unchanged
      expect_true(
        file.exists(study.fbm[[type]][[field]]$backingfile)
      )

      expect_equal(
        study.fbm[[type]][[field]][, , drop = FALSE],
        as.matrix(study.data[[type]][[field]])
      )
    }
  }

  # Cross-event components
  for (field in c("HAHA", "HAHB", "HBHA", "HBHB")) {

    expect_s4_class(result.fbm$DUPDEL[[field]], "FBM")

    expect_equal(
      result.fbm$DUPDEL[[field]][, , drop = FALSE],
      as.matrix(result.matrix$DUPDEL[[field]])
    )

    expect_true(
      file.exists(study.fbm$DUPDEL[[field]]$backingfile)
    )

    expect_equal(
      study.fbm$DUPDEL[[field]][, , drop = FALSE],
      as.matrix(study.data$DUPDEL[[field]])
    )
  }
})

test_that("FBM alignment works across multiple blocks", {

  withr::with_seed(12345, {

    grid.study <- seq(100, 1300, by = 10)
    grid.meta <- seq(50, 1350, by = 5)

    L <- length(grid.study) - 1L
    L.meta <- length(grid.meta) - 1L

    HH <- Matrix::rsparsematrix(
      nrow = L,
      ncol = L,
      density = 0.1
    )

    HX <- Matrix::rsparsematrix(
      nrow = L,
      ncol = 3L,
      density = 0.2
    )

    HH.fbm <- bigstatsr::as_FBM(as.matrix(HH))
    HX.fbm <- bigstatsr::as_FBM(as.matrix(HX))

    HH.matrix.aligned <- .dotHH(
      HH, grid.study, grid.meta
    )

    HH.fbm.aligned <- .dotHH(
      HH.fbm, grid.study, grid.meta
    )

    HX.matrix.aligned <- .dotHX(
      HX, grid.study, grid.meta
    )

    HX.fbm.aligned <- .dotHX(
      HX.fbm, grid.study, grid.meta
    )

    expect_equal(
      dim(HH.fbm.aligned),
      c(L.meta, L.meta)
    )

    expect_equal(
      dim(HX.fbm.aligned),
      c(L.meta, 3L)
    )

    expect_equal(
      HH.fbm.aligned[, ],
      as.matrix(HH.matrix.aligned)
    )

    expect_equal(
      HX.fbm.aligned[, ],
      as.matrix(HX.matrix.aligned)
    )
  })
})
