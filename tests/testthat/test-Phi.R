make_phi_blocks <- function(L = 5L, n_events = 1L) {

  withr::with_seed(12345, {

    N <- L * n_events

    A <- matrix(rnorm(N * N), N, N)
    B <- matrix(rnorm(N * N), N, N)

    list(
      HAHA = Matrix::Matrix(
        tcrossprod(A), sparse = TRUE
      ),

      HAHB = Matrix::Matrix(
        matrix(rnorm(N * N), N, N),
        sparse = TRUE
      ),

      HBHB = Matrix::Matrix(
        tcrossprod(B), sparse = TRUE
      )
    )
  })
}


phi_to_matrix <- function(x) {

  if (inherits(x, "FBM")) {
    x[, , drop = FALSE]
  } else {
    as.matrix(x)
  }
}


phi_to_fbm <- function(blocks) {

  lapply(blocks, function(x) {
    bigstatsr::as_FBM(as.matrix(x))
  })
}

reference_meta_phi <- function(blocks, grid,
                               tol = 1e-15) {

  AA <- phi_to_matrix(blocks$HAHA)
  AB <- phi_to_matrix(blocks$HAHB)
  BB <- phi_to_matrix(blocks$HBHB)

  L <- length(grid) - 1L
  n_events <- nrow(AA) / L

  stopifnot(n_events %in% c(1L, 2L))

  Phi <- rbind(
    cbind(AA, AB),
    cbind(t(AB), BB)
  )

  w <- rep(
    sqrt(diff(grid)),
    times = 2L * n_events
  )

  Phi <- Phi * tcrossprod(w)

  active <- rowSums(abs(Phi) > tol) > 0L |
    colSums(abs(Phi) > tol) > 0L

  Phi[active, active, drop = FALSE]
}

make_phi_event_data <- function() {

  to_sparse <- function(x) {
    Matrix::Matrix(x, sparse = TRUE)
  }

  del <- list(
    TS = 10,
    HAHA = to_sparse(matrix(c(1, 2, 2, 4), 2, 2)),
    HAHB = to_sparse(matrix(5:8, 2, 2)),
    HBHB = to_sparse(matrix(c(9, 10, 10, 12), 2, 2))
  )

  dup <- list(
    TS = 20,
    HAHA = to_sparse(matrix(c(21, 22, 22, 24), 2, 2)),
    HAHB = to_sparse(matrix(25:28, 2, 2)),
    HBHB = to_sparse(matrix(c(29, 30, 30, 32), 2, 2))
  )

  cross <- list(
    HAHA = to_sparse(matrix(41:44, 2, 2)),
    HAHB = to_sparse(matrix(51:54, 2, 2)),
    HBHA = to_sparse(matrix(61:64, 2, 2)),
    HBHB = to_sparse(matrix(71:74, 2, 2))
  )

  list(
    del = list(meta = del),
    dup = list(meta = dup),
    cross = cross
  )
}

reference_combine_events <- function(del, dup, cross) {

  del <- lapply(
    del$meta[c("HAHA", "HAHB", "HBHB")],
    phi_to_matrix
  )

  dup <- lapply(
    dup$meta[c("HAHA", "HAHB", "HBHB")],
    phi_to_matrix
  )

  if (is.null(cross)) {

    L <- nrow(del$HAHA)
    zero <- matrix(0, L, L)

    cross <- list(
      HAHA = zero,
      HAHB = zero,
      HBHA = zero,
      HBHB = zero
    )

  } else {

    cross <- lapply(cross, phi_to_matrix)
  }

  list(

    HAHA = rbind(
      cbind(del$HAHA, t(cross$HAHA)),
      cbind(cross$HAHA, dup$HAHA)
    ),

    HAHB = rbind(
      cbind(del$HAHB, t(cross$HBHA)),
      cbind(cross$HAHB, dup$HAHB)
    ),

    HBHB = rbind(
      cbind(del$HBHB, t(cross$HBHB)),
      cbind(cross$HBHB, dup$HBHB)
    )
  )
}

test_that(".combineDELDUP.Matrix works", {

  d <- make_phi_event_data()

  expected <- reference_combine_events(
    d$del, d$dup, d$cross
  )

  actual <- .combineDELDUP.Matrix(
    d$del, d$dup, d$cross
  )

  for (nm in names(expected)) {

    expect_equal(
      dim(actual$meta[[nm]]),
      c(4L, 4L)
    )

    expect_equal(
      as.matrix(actual$meta[[nm]]),
      expected[[nm]]
    )
  }

  expect_true(isSymmetric(actual$meta$HAHA))
  expect_true(isSymmetric(actual$meta$HBHB))

  expect_false(isSymmetric(actual$meta$HAHB))

  # Other aggregated statistics are preserved.
  expect_equal(actual$meta$TS, d$del$meta$TS)
})

test_that(".combineDELDUP.Matrix handles NULL cross_meta", {

  d <- make_phi_event_data()

  expected <- reference_combine_events(
    d$del, d$dup, NULL
  )

  actual <- .combineDELDUP.Matrix(
    d$del, d$dup, NULL
  )

  for (nm in names(expected)) {

    expect_equal(
      as.matrix(actual$meta[[nm]]),
      expected[[nm]]
    )

    expect_true(all(
      actual$meta[[nm]][1:2, 3:4] == 0
    ))

    expect_true(all(
      actual$meta[[nm]][3:4, 1:2] == 0
    ))
  }
})

test_that(".combineDELDUP.FBM works", {

  skip_if_not_installed("bigstatsr")

  d <- make_phi_event_data()

  fields <- c("HAHA", "HAHB", "HBHB")

  del_fbm <- d$del
  dup_fbm <- d$dup

  del_fbm$meta[fields] <- phi_to_fbm(
    d$del$meta[fields]
  )

  dup_fbm$meta[fields] <- phi_to_fbm(
    d$dup$meta[fields]
  )

  cross_fbm <- phi_to_fbm(d$cross)

  expected <- reference_combine_events(
    d$del, d$dup, d$cross
  )

  actual <- .combineDELDUP.FBM(
    del_fbm,
    dup_fbm,
    cross_fbm,
    block.size = 1L
  )

  for (nm in names(expected)) {

    expect_true(
      inherits(actual$meta[[nm]], "FBM")
    )

    expect_equal(
      actual$meta[[nm]][, , drop = FALSE],
      expected[[nm]],
      tolerance = 1e-10
    )

    # Original FBMs remain unchanged.
    expect_equal(
      del_fbm$meta[[nm]][, , drop = FALSE],
      as.matrix(d$del$meta[[nm]])
    )

    expect_equal(
      dup_fbm$meta[[nm]][, , drop = FALSE],
      as.matrix(d$dup$meta[[nm]])
    )
  }

  for (nm in names(cross_fbm)) {

    expect_equal(
      cross_fbm[[nm]][, , drop = FALSE],
      as.matrix(d$cross[[nm]])
    )

    expect_true(file.exists(
      cross_fbm[[nm]]$backingfile
    ))
  }

  expect_equal(actual$meta$TS, d$del$meta$TS)
})

test_that(".combineDELDUP.FBM handles NULL cross_meta", {

  skip_if_not_installed("bigstatsr")

  d <- make_phi_event_data()

  fields <- c("HAHA", "HAHB", "HBHB")

  del_fbm <- d$del
  dup_fbm <- d$dup

  del_fbm$meta[fields] <- phi_to_fbm(
    d$del$meta[fields]
  )

  dup_fbm$meta[fields] <- phi_to_fbm(
    d$dup$meta[fields]
  )

  expected <- reference_combine_events(
    d$del, d$dup, NULL
  )

  actual <- .combineDELDUP.FBM(
    del_fbm,
    dup_fbm,
    NULL,
    block.size = 1L
  )

  for (nm in names(expected)) {

    expect_true(
      inherits(actual$meta[[nm]], "FBM")
    )

    expect_equal(
      actual$meta[[nm]][, , drop = FALSE],
      expected[[nm]]
    )
  }
})

test_that(".combineDELDUP selects Matrix backend", {

  d <- make_phi_event_data()

  actual <- .combineDELDUP(
    d$del,
    d$dup,
    cross_meta = d$cross,
    use.big.memory = FALSE
  )

  expected <- .combineDELDUP.Matrix(
    d$del, d$dup, d$cross
  )

  expect_equal(actual, expected)
})


test_that(".combineDELDUP selects FBM backend", {

  skip_if_not_installed("bigstatsr")

  d <- make_phi_event_data()

  fields <- c("HAHA", "HAHB", "HBHB")

  del_fbm <- d$del
  dup_fbm <- d$dup

  del_fbm$meta[fields] <- phi_to_fbm(
    d$del$meta[fields]
  )

  dup_fbm$meta[fields] <- phi_to_fbm(
    d$dup$meta[fields]
  )

  cross_fbm <- phi_to_fbm(d$cross)

  actual <- .combineDELDUP(
    del_fbm,
    dup_fbm,
    cross_meta = cross_fbm,
    use.big.memory = TRUE
  )

  expected <- reference_combine_events(
    d$del, d$dup, d$cross
  )

  for (nm in names(expected)) {

    expect_true(
      inherits(actual$meta[[nm]], "FBM")
    )

    expect_equal(
      actual$meta[[nm]][, , drop = FALSE],
      expected[[nm]],
      tolerance = 1e-10
    )
  }
})

test_that(".combineBlocksSmall works for one or two event types", {

  # Unequal fragment lengths.
  grid <- c(100, 150, 250, 400, 450, 700)

  L <- length(grid) - 1L

  for (n_events in c(1L, 2L)) {

    blocks <- make_phi_blocks(
      L = L,
      n_events = n_events
    )

    expected <- reference_meta_phi(
      blocks, grid
    )

    actual <- .combineBlocksSmall(
      blocks, grid
    )

    expect_equal(
      as.matrix(actual),
      expected,
      tolerance = 1e-10
    )

    expect_equal(
      dim(actual),
      rep(2L * n_events * L, 2L)
    )

    expect_true(isSymmetric(actual))
  }
})

test_that(".combineBlocksSmall removes zero coordinates correctly", {

  grid <- c(100, 150, 250, 400, 600)

  L <- length(grid) - 1L

  blocks <- list(

    HAHA = Matrix::sparseMatrix(
      i = 2L,
      j = 2L,
      x = 10,
      dims = c(L, L)
    ),

    HAHB = Matrix::sparseMatrix(
      i = 2L,
      j = 4L,
      x = 3,
      dims = c(L, L)
    ),

    HBHB = Matrix::sparseMatrix(
      i = 4L,
      j = 4L,
      x = 5,
      dims = c(L, L)
    )
  )

  actual <- .combineBlocksSmall(
    blocks, grid
  )

  expected <- matrix(
    c(
      10 * 100,
      3 * sqrt(100 * 200),
      3 * sqrt(100 * 200),
      5 * 200
    ),
    nrow = 2L
  )

  expect_equal(
    as.matrix(actual),
    expected,
    tolerance = 1e-10
  )

  expect_equal(dim(actual), c(2L, 2L))
})

test_that(".combineBlocksSmall active set matches the full-support rule on covariance blocks", {

  # coordinates 2 and 4 carry no group-A events, 1 and 3 no group-B events
  grid <- c(100, 150, 250, 400, 600)

  L <- length(grid) - 1L

  withr::with_seed(7, {
    HA <- matrix(rnorm(6L * L), 6L, L)
    HB <- matrix(rnorm(6L * L), 6L, L)
    v <- runif(6L)
  })

  HA[, c(2L, 4L)] <- 0
  HB[, c(1L, 3L)] <- 0

  blocks <- list(
    HAHA = Matrix::Matrix(crossprod(HA, HA * v), sparse = TRUE),
    HAHB = Matrix::Matrix(crossprod(HA, HB * v), sparse = TRUE),
    HBHB = Matrix::Matrix(crossprod(HB, HB * v), sparse = TRUE)
  )

  expected <- reference_meta_phi(
    blocks, grid
  )

  actual <- .combineBlocksSmall(
    blocks, grid
  )

  expect_true(is.matrix(actual))

  expect_equal(
    actual,
    expected,
    tolerance = 1e-10
  )

  expect_equal(dim(actual), c(4L, 4L))
})

test_that(".combineBlocksSmall handles an inactive A or B block", {

  grid <- c(100, 150, 250, 400)

  L <- length(grid) - 1L

  zero <- Matrix::Matrix(
    0, L, L, sparse = TRUE
  )

  active <- Matrix::sparseMatrix(
    i = 2L,
    j = 2L,
    x = 5,
    dims = c(L, L)
  )

  scenarios <- list(

    A_only = list(
      HAHA = active,
      HAHB = zero,
      HBHB = zero
    ),

    B_only = list(
      HAHA = zero,
      HAHB = zero,
      HBHB = active
    )
  )

  for (blocks in scenarios) {

    actual <- .combineBlocksSmall(
      blocks, grid
    )

    expect_equal(
      as.matrix(actual),
      matrix(500, 1L, 1L)
    )

    expect_equal(dim(actual), c(1L, 1L))
  }
})

test_that(".combineBlocksBig works for one or two event types", {

  skip_if_not_installed("bigstatsr")

  L <- 201L

  grid <- cumsum(c(
    100,
    rep(c(50, 100, 150), length.out = L)
  ))

  for (n_events in c(1L, 2L)) {

    blocks <- make_phi_blocks(
      L = L,
      n_events = n_events
    )

    blocks_fbm <- phi_to_fbm(blocks)

    expected <- reference_meta_phi(
      blocks, grid
    )

    actual <- .combineBlocksBig(
      blocks_fbm,
      grid,
      block.size = 100L
    )

    expect_true(inherits(actual, "FBM"))

    expect_equal(
      actual[, , drop = FALSE],
      expected,
      tolerance = 1e-8
    )

    expect_equal(
      dim(actual),
      rep(2L * n_events * L, 2L)
    )

    expect_true(isSymmetric(
      actual[, , drop = FALSE]
    ))

    # Original covariance components must remain unchanged.
    for (nm in names(blocks)) {

      expect_equal(
        blocks_fbm[[nm]][, , drop = FALSE],
        as.matrix(blocks[[nm]]),
        tolerance = 1e-10
      )

      expect_true(file.exists(
        blocks_fbm[[nm]]$backingfile
      ))
    }
  }
})

test_that(".combineBlocksBig removes zero coordinates correctly", {

  skip_if_not_installed("bigstatsr")

  grid <- c(100, 150, 250, 400, 600)

  L <- length(grid) - 1L

  zero <- Matrix::Matrix(
    0, L, L, sparse = TRUE
  )

  AA <- Matrix::sparseMatrix(
    i = 2L,
    j = 2L,
    x = 10,
    dims = c(L, L)
  )

  AB <- Matrix::sparseMatrix(
    i = 2L,
    j = 4L,
    x = 3,
    dims = c(L, L)
  )

  BB <- Matrix::sparseMatrix(
    i = 4L,
    j = 4L,
    x = 5,
    dims = c(L, L)
  )

  scenarios <- list(

    both_active = list(
      HAHA = AA,
      HAHB = AB,
      HBHB = BB
    ),

    A_only = list(
      HAHA = AA,
      HAHB = zero,
      HBHB = zero
    ),

    B_only = list(
      HAHA = zero,
      HAHB = zero,
      HBHB = BB
    )
  )

  for (scenario in names(scenarios)) {

    blocks <- scenarios[[scenario]]

    blocks_fbm <- phi_to_fbm(blocks)

    expected <- reference_meta_phi(
      blocks, grid
    )

    actual <- .combineBlocksBig(
      blocks_fbm,
      grid,
      block.size = 2L
    )

    expect_true(inherits(actual, "FBM"))

    expect_equal(
      actual[, , drop = FALSE],
      expected,
      tolerance = 1e-10,
      info = scenario
    )

    expect_equal(
      dim(actual),
      dim(expected)
    )
  }
})

test_that("zero-coordinate threshold is applied after weighting", {

  grid <- c(100, 200, 300, 400)

  blocks <- list(

    HAHA = Matrix::Diagonal(
      x = c(1, 1e-18, 1e-16)
    ),

    HAHB = Matrix::Matrix(
      0, 3L, 3L, sparse = TRUE
    ),

    HBHB = Matrix::Matrix(
      0, 3L, 3L, sparse = TRUE
    )
  )

  expected <- diag(c(100, 1e-14))

  actual <- .combineBlocksSmall(
    blocks, grid
  )

  expect_equal(
    as.matrix(actual),
    expected,
    tolerance = 1e-15
  )

  expect_equal(dim(actual), c(2L, 2L))
})


test_that("FBM zero-coordinate threshold is applied after weighting", {

  skip_if_not_installed("bigstatsr")

  grid <- c(100, 200, 300, 400)

  blocks <- list(

    HAHA = Matrix::Diagonal(
      x = c(1, 1e-18, 1e-16)
    ),

    HAHB = Matrix::Matrix(
      0, 3L, 3L, sparse = TRUE
    ),

    HBHB = Matrix::Matrix(
      0, 3L, 3L, sparse = TRUE
    )
  )

  actual <- .combineBlocksBig(
    phi_to_fbm(blocks),
    grid,
    block.size = 2L
  )

  expect_equal(
    actual[, , drop = FALSE],
    diag(c(100, 1e-14)),
    tolerance = 1e-15
  )

  expect_equal(dim(actual), c(2L, 2L))
})

test_that(".combineBlocksSmall rejects all-zero covariance components", {

  grid <- c(100, 200, 300)

  zero <- Matrix::Matrix(
    0, 2L, 2L, sparse = TRUE
  )

  blocks <- list(
    HAHA = zero,
    HAHB = zero,
    HBHB = zero
  )

  expect_error(
    .combineBlocksSmall(blocks, grid),
    "All covariance components are numerically zero"
  )
})


test_that(".combineBlocksBig rejects all-zero covariance components", {

  skip_if_not_installed("bigstatsr")

  grid <- c(100, 200, 300)

  zero <- Matrix::Matrix(
    0, 2L, 2L, sparse = TRUE
  )

  blocks <- list(
    HAHA = zero,
    HAHB = zero,
    HBHB = zero
  )

  expect_error(
    .combineBlocksBig(
      phi_to_fbm(blocks), grid
    ),
    "All covariance components are numerically zero"
  )
})

test_that(".combineBlocks selects Matrix backend", {

  grid <- c(100, 150, 250, 400)

  for (n_events in c(1L, 2L)) {

    blocks <- make_phi_blocks(
      L = 3L,
      n_events = n_events
    )

    expected <- reference_meta_phi(
      blocks, grid
    )

    actual <- .combineBlocks(
      blocks, grid
    )

    expect_true(is.matrix(actual))

    expect_equal(
      as.matrix(actual),
      expected,
      tolerance = 1e-10
    )
  }
})


test_that(".combineBlocks selects FBM backend", {

  skip_if_not_installed("bigstatsr")

  grid <- c(100, 150, 250, 400)

  for (n_events in c(1L, 2L)) {

    blocks <- make_phi_blocks(
      L = 3L,
      n_events = n_events
    )

    expected <- reference_meta_phi(
      blocks, grid
    )

    actual <- .combineBlocks(
      phi_to_fbm(blocks),
      grid
    )

    expect_true(inherits(actual, "FBM"))

    expect_equal(
      actual[, , drop = FALSE],
      expected,
      tolerance = 1e-8
    )
  }
})

test_that(".combineBlocks validates its inputs", {

  grid <- c(100, 150, 250, 400)

  blocks <- make_phi_blocks(L = 3L)

  expect_error(
    .combineBlocks(NULL, grid),
    "`blocks` must be a list of lists of covariance matrix components"
  )

  expect_error(
    .combineBlocks(blocks, NULL),
    "`grid` must be a numeric vector"
  )

  expect_error(
    .combineBlocks(blocks, 100),
    "`grid` must be a numeric vector"
  )

  incomplete <- blocks
  incomplete$HAHB <- NULL

  expect_error(
    .combineBlocks(incomplete, grid),
    "`blocks` must be a list of lists of covariance matrix components"
  )

  # Three event types are not supported.
  invalid <- make_phi_blocks(
    L = 3L,
    n_events = 3L
  )

  expect_error(
    .combineBlocks(invalid, grid)
  )
})

test_that("joint Matrix covariance assembly matches dense reference", {

  d <- make_phi_event_data()

  grid <- c(100, 150, 300)

  expected_blocks <- reference_combine_events(
    d$del, d$dup, d$cross
  )

  expected <- reference_meta_phi(
    expected_blocks, grid
  )

  combined <- .combineDELDUP(
    d$del,
    d$dup,
    cross_meta = d$cross,
    use.big.memory = FALSE
  )

  actual <- .combineBlocks(
    combined$meta,
    grid
  )

  expect_equal(
    as.matrix(actual),
    expected,
    tolerance = 1e-10
  )

  expect_equal(dim(actual), c(8L, 8L))

  expect_true(isSymmetric(actual))
})


test_that("joint FBM covariance assembly matches dense reference", {

  skip_if_not_installed("bigstatsr")

  d <- make_phi_event_data()

  grid <- c(100, 150, 300)

  fields <- c("HAHA", "HAHB", "HBHB")

  del_fbm <- d$del
  dup_fbm <- d$dup

  del_fbm$meta[fields] <- phi_to_fbm(
    d$del$meta[fields]
  )

  dup_fbm$meta[fields] <- phi_to_fbm(
    d$dup$meta[fields]
  )

  cross_fbm <- phi_to_fbm(d$cross)

  expected_blocks <- reference_combine_events(
    d$del, d$dup, d$cross
  )

  expected <- reference_meta_phi(
    expected_blocks, grid
  )

  combined <- .combineDELDUP(
    del_fbm,
    dup_fbm,
    cross_meta = cross_fbm,
    use.big.memory = TRUE
  )

  actual <- .combineBlocks(
    combined$meta,
    grid
  )

  expect_true(inherits(actual, "FBM"))

  expect_equal(
    actual[, , drop = FALSE],
    expected,
    tolerance = 1e-8
  )

  expect_equal(dim(actual), c(8L, 8L))
})

