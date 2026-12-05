make_meta_studies <- function() {

  withr::with_seed(12345, {

    make_study <- function(grid, n, p) {

      L <- length(grid) - 1L

      # Event-specific design matrices
      H <- list(
        DEL_A = matrix(rbinom(n * L, 1, 0.3), n, L),
        DUP_A = matrix(rbinom(n * L, 1, 0.3), n, L)
      )

      # B indicators are nested within A indicators
      H$DEL_B <- H$DEL_A *
        matrix(rbinom(n * L, 1, 0.5), n, L)

      H$DUP_B <- H$DUP_A *
        matrix(rbinom(n * L, 1, 0.5), n, L)

      # Study-specific covariates
      X <- cbind(
        1,
        matrix(rnorm(n * (p - 1L)), n, p - 1L)
      )

      # Positive inverse dispersion weights
      omega <- runif(n, 0.5, 1.5)

      # Covariate-adjusted residuals
      XWX <- crossprod(X, omega * X)

      e <- eigen(XWX, symmetric = TRUE)

      xtx_inv_sqrt <- e$vectors %*%
        diag(1 / sqrt(e$values), nrow = p) %*%
        t(e$vectors)

      residuals <- rnorm(n)

      residuals <- residuals -
        X %*% solve(
          XWX,
          crossprod(X, omega * residuals)
        )

      residuals <- drop(residuals)

      to_sparse <- function(x) {
        Matrix::Matrix(x, sparse = TRUE)
      }

      make_event <- function(A, B) {

        list(
          grid = grid,

          SSA = drop(crossprod(A, omega * residuals)),

          SSB = drop(crossprod(B, omega * residuals)),

          HAHA = to_sparse(
            crossprod(A, omega * A)
          ),

          HAHB = to_sparse(
            crossprod(A, omega * B)
          ),

          HBHB = to_sparse(
            crossprod(B, omega * B)
          ),

          HAX = to_sparse(
            crossprod(A, omega * X) %*%
              xtx_inv_sqrt
          ),

          HBX = to_sparse(
            crossprod(B, omega * X) %*%
              xtx_inv_sqrt
          )
        )
      }

      stats <- list(

        DUP = make_event(H$DUP_A, H$DUP_B),

        DEL = make_event(H$DEL_A, H$DEL_B),

        DUPDEL = list(

          HAHA = to_sparse(
            crossprod(H$DUP_A, omega * H$DEL_A)
          ),

          HAHB = to_sparse(
            crossprod(H$DUP_A, omega * H$DEL_B)
          ),

          HBHA = to_sparse(
            crossprod(H$DUP_B, omega * H$DEL_A)
          ),

          HBHB = to_sparse(
            crossprod(H$DUP_B, omega * H$DEL_B)
          )
        )
      )

      list(
        stats = stats,
        grid = grid,
        H = H,
        X = X,
        omega = omega,
        residuals = residuals
      )
    }

    list(
      make_study(
        grid = c(100, 150, 300, 400),
        n = 60L,
        p = 2L
      ),

      make_study(
        grid = c(120, 200, 250, 450),
        n = 80L,
        p = 3L
      )
    )
  })
}

reference_meta_result <- function(studies, event_sets) {

  # Global fragment definitions
  meta_grid <- sort(unique(unlist(
    lapply(studies, `[[`, "grid")
  )))

  L <- length(meta_grid) - 1L

  event_types <- c("DEL", "DUP")

  event_types <- event_types[
    event_types %in% unlist(event_sets)
  ]

  # Ordering:
  # DEL_A, DUP_A, DEL_B, DUP_B
  # or A, B for a single event type
  block_names <- c(
    paste0(event_types, "_A"),
    paste0(event_types, "_B")
  )

  N <- L * length(block_names)

  score <- numeric(N)

  V <- matrix(0, N, N)

  for (k in seq_along(studies)) {

    study <- studies[[k]]

    # Explicitly align the original design matrix
    # to the global fragments.
    align_design <- function(H) {

      out <- matrix(
        0,
        nrow = nrow(H),
        ncol = L
      )

      for (j in seq_len(L)) {

        left <- meta_grid[j]
        right <- meta_grid[j + 1L]

        idx <- which(
          study$grid[-length(study$grid)] <= left &
            study$grid[-1L] >= right
        )

        if (length(idx) == 1L) {
          out[, j] <- H[, idx]
        }
      }

      out
    }

    G <- do.call(cbind, lapply(
      block_names,
      function(nm) {

        event <- sub("_[AB]$", "", nm)

        if (event %in% event_sets[[k]]) {

          align_design(study$H[[nm]])

        } else {

          matrix(
            0,
            nrow = nrow(study$X),
            ncol = L
          )
        }
      }
    ))

    X <- study$X
    omega <- study$omega

    score <- score + drop(
      crossprod(G, omega * study$residuals)
    )

    GG <- crossprod(G, omega * G)

    GX <- crossprod(G, omega * X)

    XX <- crossprod(X, omega * X)

    V <- V + GG -
      GX %*% solve(XX, t(GX))
  }

  # Fragment-length weighting
  w <- rep(
    sqrt(diff(meta_grid)),
    times = length(block_names)
  )

  TS <- sum((w * score)^2)

  Phi <- V * tcrossprod(w)

  lambda <- eigen(
    Phi,
    symmetric = TRUE,
    only.values = TRUE
  )$values

  lambda <- lambda[abs(lambda) >= 1e-8]

  pvalues <- c(

    davies = CompQuadForm::davies(
      TS, lambda = lambda
    )$Qq,

    liu = CompQuadForm::liu(
      TS, lambda = lambda
    )
  )

  list(
    TS = TS,
    Phi = Phi,
    lambda = lambda,
    pvalues = pvalues
  )
}

test_that(".computeTSMeta works", {

  grid <- c(100, 150, 250, 400)

  meta.data <- list(

    list(
      grid = grid,
      SSA = c(1, 2, 3),
      SSB = c(0, 1, 2),
      HAHA = Matrix::Diagonal(3L)
    ),

    list(
      grid = grid,
      SSA = c(2, -1, 1),
      SSB = c(1, 2, -1),
      HAHA = Matrix::Diagonal(3L)
    ),

    meta = list()
  )

  sum_SSA <- c(3, 1, 4)
  sum_SSB <- c(1, 3, 1)

  expected_TS <- sum(
    diff(grid) * (sum_SSA^2 + sum_SSB^2)
  )

  actual <- .computeTSMeta(
    meta.data, grid
  )

  expect_equal(
    actual$meta$TS,
    expected_TS
  )

  for (i in 1:2) {

    expect_null(actual[[i]]$SSA)
    expect_null(actual[[i]]$SSB)

    expect_identical(
      actual[[i]]$grid,
      meta.data[[i]]$grid
    )

    expect_identical(
      actual[[i]]$HAHA,
      meta.data[[i]]$HAHA
    )
  }

  # Original study scores are preserved.
  expect_equal(meta.data[[1L]]$SSA, c(1, 2, 3))
  expect_equal(meta.data[[2L]]$SSA, c(2, -1, 1))
})

test_that(".computeTSMeta handles one contributing study", {

  grid <- c(100, 150, 250)

  meta.data <- list(

    list(
      grid = grid,
      SSA = c(1, 2),
      SSB = c(3, 4)
    ),

    meta = list(existing = 10)
  )

  expected_TS <- sum(
    diff(grid) * (c(1, 2)^2 + c(3, 4)^2)
  )

  actual <- .computeTSMeta(
    meta.data, grid
  )

  expect_equal(
    actual$meta$TS,
    expected_TS
  )

  expect_equal(actual$meta$existing, 10)

  expect_null(actual[[1L]]$SSA)
  expect_null(actual[[1L]]$SSB)
})

test_that(".computeTSMeta sums scores before squaring", {

  grid <- c(100, 200, 300)

  meta.data <- list(

    list(
      SSA = c(1, 2),
      SSB = c(3, 4)
    ),

    list(
      SSA = c(-1, -2),
      SSB = c(-3, -4)
    ),

    meta = list()
  )

  actual <- .computeTSMeta(
    meta.data, grid
  )

  expect_equal(actual$meta$TS, 0)
})

# ---- eigendecomposition -----------------------------------------------------

ref_eigen <- function(m) {
  eigen(as.matrix(m), symmetric = TRUE, only.values = TRUE)$values
}

nonzero_eigen <- function(lambda) {
  lambda[abs(lambda) > .eigenCutoff(lambda)]
}

test_that(".eigen base method returns the full dense spectrum", {

  expected <- c(10, 5, 2, 1, 0)

  actual <- .eigen(diag(expected), .force_method = "base")

  expect_true(is.numeric(actual))
  expect_length(actual, 5L)
  expect_equal(sort(actual, decreasing = TRUE), expected, tolerance = 1e-10)

  # Matrix objects take the same route
  expect_equal(
    sort(.eigen(Matrix::Diagonal(x = expected), .force_method = "base"),
         decreasing = TRUE),
    expected,
    tolerance = 1e-10
  )
})

test_that(".eigen returns exactly the nonzero eigenvalues on every backend", {

  skip_if_not_installed("bigstatsr")

  withr::with_seed(12345, {
    G <- matrix(rnorm(25L * 10L), 25L, 10L)
  })

  Phi <- tcrossprod(G)                    # dimension 25, rank 10
  expected <- nonzero_eigen(ref_eigen(Phi))
  expect_length(expected, 10L)

  for (phi in list(Phi,
                   Matrix::Matrix(Phi, sparse = TRUE),
                   bigstatsr::as_FBM(Phi))) {
    actual <- .eigen(phi)
    expect_length(actual, 10L)
    expect_equal(actual, expected, tolerance = 1e-10)
    expect_true(all(diff(actual) <= 0))
  }
})

test_that(".eigen matches the dense solver on a rank-40 covariance of dimension 1500", {

  skip_if_not_installed("bigstatsr")

  withr::with_seed(2024, {
    G <- matrix(rnorm(1500L * 40L), 1500L, 40L)
  })

  Phi <- tcrossprod(G)
  expected <- nonzero_eigen(ref_eigen(Phi))
  expect_length(expected, 40L)

  actual <- .eigen(Phi)
  expect_length(actual, 40L)
  expect_equal(actual, expected, tolerance = 1e-9)

  actual_fbm <- .eigen(bigstatsr::as_FBM(Phi))
  expect_equal(actual_fbm, actual, tolerance = 1e-12)
})

test_that(".eigen recovers a spectrum spanning nine orders of magnitude", {

  skip_if_not_installed("bigstatsr")

  # base-pair weighted covariances have eigenvalues from 1e7 down to the
  # noise floor; every one above the cutoff must come back
  n <- 400L
  lambda <- 10^seq(7, -2, length.out = 40L)

  withr::with_seed(7, {
    U <- qr.Q(qr(matrix(rnorm(n * 40L), n, 40L)))
  })

  Phi <- U %*% (lambda * t(U))
  Phi <- (Phi + t(Phi)) / 2

  actual <- .eigen(Phi)
  expect_length(actual, 40L)

  # relative accuracy on each eigenvalue, absolute accuracy on the scale
  # of the largest
  expect_lt(max(abs(actual - lambda) / lambda), 1e-4)
  expect_lt(max(abs(actual - lambda)) / max(lambda), 1e-12)

  expect_equal(.eigen(bigstatsr::as_FBM(Phi)), actual, tolerance = 1e-12)
})

test_that(".eigen handles a full-rank covariance", {

  withr::with_seed(31, {
    A <- matrix(rnorm(120L * 120L), 120L, 120L)
  })

  Phi <- tcrossprod(A)

  actual <- .eigen(Phi)
  expect_length(actual, 120L)
  expect_equal(actual, ref_eigen(Phi), tolerance = 1e-8)
})

test_that(".eigen does not depend on the block size", {

  withr::with_seed(5, {
    G <- matrix(rnorm(200L * 30L), 200L, 30L)
  })

  Phi <- tcrossprod(G)
  expected <- .eigen(Phi, block.size = 64L)

  for (b in c(1L, 7L, 30L, 200L)) {
    expect_equal(.eigen(Phi, block.size = b), expected, tolerance = 1e-10)
  }
})

test_that(".eigen handles zero and one-dimensional covariances", {

  skip_if_not_installed("bigstatsr")

  expect_identical(.eigen(matrix(0, 3L, 3L)), numeric(0))
  expect_identical(.eigen(Matrix::Matrix(0, 3L, 3L)), numeric(0))

  expect_error(
    .getPValues(q = 1, lambda = .eigen(matrix(0, 3L, 3L)), method = "meta"),
    "all eigenvalues are 0"
  )

  expect_equal(.eigen(matrix(5, 1L, 1L)), 5)
  expect_equal(.eigen(Matrix::Matrix(5, 1L, 1L)), 5)
  expect_equal(.eigen(bigstatsr::as_FBM(matrix(5, 1L, 1L))), 5, tolerance = 1e-12)
})

test_that(".eigen warns when the covariance is not positive semi-definite", {

  Phi <- diag(c(5, 3, 1))
  Phi[1L, 1L] <- -1

  expect_warning(.eigen(Phi), "Negative diagonal")

  # positive diagonal, eigenvalues 3 and -1
  Phi <- matrix(c(1, 2, 2, 1), 2L, 2L)

  expect_warning(actual <- .eigen(Phi), "Negative eigenvalues")
})

test_that(".eigen rejects unknown methods", {

  expect_error(
    .eigen(diag(3L), .force_method = "invalid"),
    "should be one of"
  )
})

test_that(".eigen selects the appropriate backend", {

  skip_if_not_installed("bigstatsr")

  expected <- c(5, 3, 1)

  expect_equal(.eigen(diag(expected)), expected)
  expect_equal(.eigen(Matrix::Diagonal(x = expected)), expected)
  expect_equal(.eigen(bigstatsr::as_FBM(diag(expected))), expected,
               tolerance = 1e-12)
})

test_that(".getPValues works", {

  lambda <- c(10, 5, 3, 2, 1)

  q <- 30

  expected <- c(

    davies = CompQuadForm::davies(
      q, lambda = lambda
    )$Qq,

    liu = CompQuadForm::liu(
      q, lambda = lambda
    )
  )

  actual <- .getPValues(
    q,
    lambda,
    method = "meta"
  )

  expect_named(
    actual,
    c("davies", "liu")
  )

  expect_equal(
    actual,
    expected,
    tolerance = 1e-10
  )

  expect_true(all(is.finite(actual)))

  expect_true(all(actual >= 0 & actual <= 1))
})

test_that(".getPValues agrees with a chi-square distribution", {

  lambda <- rep(1, 5L)

  q <- 10

  expected <- pchisq(
    q,
    df = 5L,
    lower.tail = FALSE
  )

  actual <- .getPValues(
    q,
    lambda,
    method = "meta"
  )

  expect_equal(
    unname(actual["davies"]),
    expected,
    tolerance = 1e-4
  )

  expect_equal(
    unname(actual["liu"]),
    expected,
    tolerance = 1e-8
  )
})

test_that(".getPValues removes near-zero eigenvalues", {

  q <- 20

  lambda <- c(
    5, 3, 1,
    0, 1e-10, -1e-10
  )

  expected <- .getPValues(
    q,
    c(5, 3, 1),
    method = "meta"
  )

  actual <- .getPValues(
    q,
    lambda,
    method = "meta"
  )

  expect_equal(
    actual,
    expected,
    tolerance = 1e-10
  )
})

test_that(".getPValues validates its inputs", {

  expect_error(
    .getPValues(
      NULL,
      c(1, 2),
      method = "meta"
    ),
    "`q` must be a numeric vector"
  )

  expect_error(
    .getPValues(
      10,
      NULL,
      method = "meta"
    ),
    "`lambda` must be a numeric vector"
  )

  expect_error(
    .getPValues(
      10,
      c(0, 1e-10, -1e-10),
      method = "meta"
    ),
    "all eigenvalues are 0"
  )
})

make_meta_scenarios <- function() {

  list(

    both_events = list(
      c("DEL", "DUP"),
      c("DEL", "DUP")
    ),

    del_only = list(
      "DEL",
      "DEL"
    ),

    dup_only = list(
      "DUP",
      "DUP"
    ),

    missing_dup = list(
      c("DEL", "DUP"),
      "DEL"
    ),

    missing_del = list(
      c("DEL", "DUP"),
      "DUP"
    ),

    separate_events = list(
      "DEL",
      "DUP"
    )
  )
}


select_meta_events <- function(studies, event_sets) {

  lapply(seq_along(studies), function(k) {

    types <- event_sets[[k]]

    if (all(c("DEL", "DUP") %in% types)) {
      types <- c(types, "DUPDEL")
    }

    studies[[k]]$stats[types]
  })
}

test_that("FedCONCUR Matrix results match independent reference", {

  studies <- make_meta_studies()

  scenarios <- make_meta_scenarios()

  for (scenario in names(scenarios)) {

    event_sets <- scenarios[[scenario]]

    input <- select_meta_events(
      studies, event_sets
    )

    expected <- reference_meta_result(
      studies, event_sets
    )$pvalues

    actual <- do.call(
      FedCONCUR, input
    )

    expect_named(
      actual,
      c("davies", "liu")
    )

    expect_true(all(is.finite(actual)))

    expect_true(
      all(actual >= 0 & actual <= 1)
    )

    expect_equal(
      actual,
      expected,
      tolerance = 1e-6,
      info = scenario
    )
  }
})

test_that("FedCONCUR FBM results match independent reference", {

  skip_if_not_installed("bigstatsr")

  studies <- make_meta_studies()

  scenarios <- make_meta_scenarios()

  for (scenario in names(scenarios)) {

    event_sets <- scenarios[[scenario]]

    input <- select_meta_events(
      studies, event_sets
    )

    input_fbm <- lapply(
      input, .convertStudyToFBM
    )

    expected <- reference_meta_result(
      studies, event_sets
    )$pvalues

    actual <- do.call(
      FedCONCUR, input_fbm
    )

    expect_named(
      actual,
      c("davies", "liu")
    )

    expect_equal(
      actual,
      expected,
      tolerance = 1e-6,
      info = scenario
    )
  }
})

test_that("FedCONCUR handles mixed Matrix and FBM studies", {

  skip_if_not_installed("bigstatsr")

  studies <- make_meta_studies()

  scenarios <- make_meta_scenarios()

  for (scenario in names(scenarios)) {

    event_sets <- scenarios[[scenario]]

    input <- select_meta_events(
      studies, event_sets
    )

    expected <- reference_meta_result(
      studies, event_sets
    )$pvalues

    # Convert one study at a time.
    for (k in seq_along(input)) {

      mixed <- input

      mixed[[k]] <- .convertStudyToFBM(
        mixed[[k]]
      )

      actual <- do.call(
        FedCONCUR, mixed
      )

      expect_equal(
        actual,
        expected,
        tolerance = 1e-6,
        info = paste(scenario, "FBM study", k)
      )
    }
  }
})

test_that("FedCONCUR is invariant to study order", {

  studies <- make_meta_studies()

  scenarios <- make_meta_scenarios()

  for (scenario in names(scenarios)) {

    input <- select_meta_events(
      studies,
      scenarios[[scenario]]
    )

    expected <- do.call(
      FedCONCUR, input
    )

    actual <- do.call(
      FedCONCUR, rev(input)
    )

    expect_equal(
      actual,
      expected,
      tolerance = 1e-6,
      info = scenario
    )
  }
})

test_that("FedCONCUR preserves original FBM summary statistics", {

  skip_if_not_installed("bigstatsr")

  studies <- make_meta_studies()

  input <- lapply(studies, `[[`, "stats")

  input_fbm <- lapply(
    input, .convertStudyToFBM
  )

  p1 <- do.call(
    FedCONCUR, input_fbm
  )

  # All original FBMs should remain unchanged.
  for (k in seq_along(input)) {

    for (type in names(input[[k]])) {

      for (nm in names(input[[k]][[type]])) {

        obj <- input_fbm[[k]][[type]][[nm]]

        if (inherits(obj, "FBM")) {

          expect_true(file.exists(
            obj$backingfile
          ))

          expect_equal(
            obj[, , drop = FALSE],
            as.matrix(input[[k]][[type]][[nm]]),
            tolerance = 1e-10
          )
        }
      }
    }
  }

  # Repeated analyses should give identical results.
  p2 <- do.call(
    FedCONCUR, input_fbm
  )

  expect_equal(
    p1, p2,
    tolerance = 1e-6
  )
})

test_that("FedCONCUR validates study-specific summary statistics", {

  studies <- make_meta_studies()

  study1 <- studies[[1L]]$stats
  study2 <- studies[[2L]]$stats

  error_msg <- "Each study must contain valid event-specific"

  expect_error(
    FedCONCUR(),
    "At least two studies"
  )

  expect_error(
    FedCONCUR(study1),
    "At least two studies"
  )

  expect_error(
    FedCONCUR(NULL, study2),
    error_msg
  )

  expect_error(
    FedCONCUR(list(), study2),
    error_msg
  )

  # Missing required within-event component.
  invalid <- study1
  invalid$DEL$HAX <- NULL

  expect_error(
    FedCONCUR(invalid, study2),
    error_msg
  )

  # Missing cross-event covariance.
  invalid <- study1
  invalid$DUPDEL <- NULL

  expect_error(
    FedCONCUR(invalid, study2),
    error_msg
  )

  # Incomplete cross-event covariance.
  invalid <- study1
  invalid$DUPDEL$HBHA <- NULL

  expect_error(
    FedCONCUR(invalid, study2),
    error_msg
  )

  # Inconsistent study-specific grids.
  invalid <- study1

  invalid$DEL$grid[2L] <-
    invalid$DEL$grid[2L] + 1

  expect_error(
    FedCONCUR(invalid, study2),
    "DEL and DUP must share the same study-specific grid"
  )
})

save_meta_test_stats <- function(stats, save_dir,
                                 chr_name = "chr1",
                                 use.big.memory = FALSE) {

  chr_dir <- file.path(save_dir, chr_name)

  dir.create(
    chr_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  for (type in names(stats)) {

    type_dir <- file.path(chr_dir, type)

    dir.create(
      type_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )

    current <- stats[[type]]

    if (use.big.memory) {

      for (nm in names(current)) {

        obj <- current[[nm]]

        if (inherits(obj, "Matrix") ||
            is.matrix(obj)) {

          fbm <- bigstatsr::FBM(
            nrow = nrow(obj),
            ncol = ncol(obj),
            type = "double",
            backingfile = file.path(type_dir, nm)
          )

          fbm[,] <- as.matrix(obj)

          fbm$save()

          current[[nm]] <- fbm
        }
      }
    }

    .save_chr_stats(
      current,
      use.big.memory = use.big.memory,
      save_dir = type_dir,
      cross.event = type == "DUPDEL"
    )
  }

  invisible(NULL)
}

expect_meta_stats_equal <- function(actual, expected,
                                    use.big.memory = FALSE) {

  expect_setequal(
    names(actual),
    names(expected)
  )

  for (type in names(expected)) {

    expect_setequal(
      names(actual[[type]]),
      names(expected[[type]])
    )

    for (nm in names(expected[[type]])) {

      original <- expected[[type]][[nm]]

      loaded <- actual[[type]][[nm]]

      if (inherits(original, "Matrix") ||
          is.matrix(original)) {

        if (use.big.memory) {

          expect_true(inherits(loaded, "FBM"))

          expect_equal(
            loaded[, , drop = FALSE],
            as.matrix(original),
            tolerance = 1e-10
          )

        } else {

          expect_equal(loaded, original)
        }

      } else {

        expect_equal(loaded, original)
      }
    }
  }
}

test_that("load_chr_stats works with in-memory mode", {

  tmp <- withr::local_tempdir()

  studies <- make_meta_studies()

  stats <- studies[[1L]]$stats

  save_meta_test_stats(
    stats,
    save_dir = tmp,
    chr_name = "chr1",
    use.big.memory = FALSE
  )

  actual <- load_chr_stats(
    chr_name = "chr1",
    save_dir = tmp,
    use.big.memory = FALSE
  )

  expect_meta_stats_equal(
    actual,
    stats,
    use.big.memory = FALSE
  )

  expect_named(
    actual$DUPDEL,
    c("HAHA", "HAHB", "HBHA", "HBHB")
  )
})

test_that("load_chr_stats works with big-memory mode", {

  skip_if_not_installed("bigstatsr")

  tmp <- withr::local_tempdir()

  studies <- make_meta_studies()

  stats <- studies[[1L]]$stats

  save_meta_test_stats(
    stats,
    save_dir = tmp,
    chr_name = "chr1",
    use.big.memory = TRUE
  )

  actual <- load_chr_stats(
    chr_name = "chr1",
    save_dir = tmp,
    use.big.memory = TRUE
  )

  expect_meta_stats_equal(
    actual,
    stats,
    use.big.memory = TRUE
  )

  for (type in names(stats)) {

    for (nm in names(actual[[type]])) {

      obj <- actual[[type]][[nm]]

      if (inherits(obj, "FBM")) {

        expect_equal(
          basename(obj$backingfile),
          paste0(nm, ".bk")
        )

        expect_true(file.exists(
          file.path(
            tmp, "chr1", type,
            paste0(nm, ".rds")
          )
        ))
      }
    }
  }

  # No unnecessary intermediate FBM files.
  files <- list.files(
    tmp, recursive = TRUE
  )

  expect_false(any(grepl(
    "(HAX2|HBX2)\\.(bk|rds)$",
    files
  )))

  # Cross-event statistics have no small-statistics bundle.
  expect_false(file.exists(
    file.path(
      tmp, "chr1", "DUPDEL", "wo_FBM.rds"
    )
  ))
})

test_that("load_chr_stats handles missing CNV event types", {

  studies <- make_meta_studies()

  stats <- studies[[1L]]$stats

  for (use.big.memory in c(FALSE, TRUE)) {

    tmp <- withr::local_tempdir()

    for (type in c("DEL", "DUP")) {

      expected <- stats[type]

      chr_name <- if (type == "DEL") {
        "chr1"
      } else {
        "chr2"
      }

      save_meta_test_stats(
        expected,
        save_dir = tmp,
        chr_name = chr_name,
        use.big.memory = use.big.memory
      )

      actual <- load_chr_stats(
        chr_name = chr_name,
        save_dir = tmp,
        use.big.memory = use.big.memory
      )

      expect_named(actual, type)

      expect_meta_stats_equal(
        actual,
        expected,
        use.big.memory = use.big.memory
      )

      expect_null(actual$DUPDEL)
    }
  }
})

test_that("load_chr_stats validates chromosome directories", {

  tmp <- withr::local_tempdir()

  expect_error(
    load_chr_stats("chr1", tmp),
    "Chromosome directory not found"
  )

  dir.create(file.path(tmp, "chr1"))

  expect_error(
    load_chr_stats("chr1", tmp),
    "No DEL or DUP directories"
  )
})

test_that("load_chr_stats requires cross-event covariance when needed", {

  studies <- make_meta_studies()

  stats <- studies[[1L]]$stats

  for (use.big.memory in c(FALSE, TRUE)) {

    tmp <- withr::local_tempdir()

    save_meta_test_stats(
      stats[c("DEL", "DUP")],
      save_dir = tmp,
      use.big.memory = use.big.memory
    )

    expect_error(
      load_chr_stats(
        "chr1",
        tmp,
        use.big.memory = use.big.memory
      ),
      "Missing DUPDEL directory"
    )
  }
})

test_that("load_chr_stats rejects orphan cross-event statistics", {

  tmp <- withr::local_tempdir()

  studies <- make_meta_studies()

  stats <- studies[[1L]]$stats

  save_meta_test_stats(
    stats[c("DEL", "DUPDEL")],
    save_dir = tmp,
    use.big.memory = FALSE
  )

  expect_error(
    load_chr_stats("chr1", tmp),
    "DUPDEL directory found without both DEL and DUP"
  )
})

test_that("load_chr_stats detects missing Matrix files", {

  tmp <- withr::local_tempdir()

  studies <- make_meta_studies()

  stats <- studies[[1L]]$stats["DEL"]

  save_meta_test_stats(
    stats,
    save_dir = tmp,
    use.big.memory = FALSE
  )

  unlink(file.path(
    tmp, "chr1", "DEL", "SS.rds"
  ))

  expect_error(
    load_chr_stats(
      "chr1", tmp,
      use.big.memory = FALSE
    ),
    "Missing Summary Statistics"
  )
})

test_that("load_chr_stats detects missing FBM metadata files", {

  skip_if_not_installed("bigstatsr")

  tmp <- withr::local_tempdir()

  studies <- make_meta_studies()

  stats <- studies[[1L]]$stats["DEL"]

  save_meta_test_stats(
    stats,
    save_dir = tmp,
    use.big.memory = TRUE
  )

  unlink(file.path(
    tmp, "chr1", "DEL", "HAX.rds"
  ))

  expect_error(
    load_chr_stats(
      "chr1", tmp,
      use.big.memory = TRUE
    ),
    "Missing FBM files"
  )
})

test_that("load_chr_stats detects missing small statistics", {

  skip_if_not_installed("bigstatsr")

  tmp <- withr::local_tempdir()

  studies <- make_meta_studies()

  stats <- studies[[1L]]$stats["DEL"]

  save_meta_test_stats(
    stats,
    save_dir = tmp,
    use.big.memory = TRUE
  )

  unlink(file.path(
    tmp, "chr1", "DEL", "wo_FBM.rds"
  ))

  expect_error(
    load_chr_stats(
      "chr1", tmp,
      use.big.memory = TRUE
    ),
    "Missing Small Statistics Bundle"
  )
})

test_that("load_chr_stats detects incomplete cross-event statistics", {

  tmp <- withr::local_tempdir()

  studies <- make_meta_studies()

  stats <- studies[[1L]]$stats

  stats$DUPDEL$HBHA <- NULL

  save_meta_test_stats(
    stats,
    save_dir = tmp,
    use.big.memory = FALSE
  )

  expect_error(
    load_chr_stats(
      "chr1", tmp,
      use.big.memory = FALSE
    ),
    "Incomplete summary statistics"
  )
})

test_that("saved and loaded summary statistics reproduce FedCONCUR results", {

  skip_if_not_installed("bigstatsr")

  tmp <- withr::local_tempdir()

  studies <- make_meta_studies()

  scenarios <- make_meta_scenarios()

  for (scenario in names(scenarios)) {

    event_sets <- scenarios[[scenario]]

    input <- select_meta_events(
      studies, event_sets
    )

    expected <- reference_meta_result(
      studies, event_sets
    )$pvalues

    for (use.big.memory in c(FALSE, TRUE)) {

      backend <- if (use.big.memory) {
        "FBM"
      } else {
        "Matrix"
      }

      loaded <- lapply(
        seq_along(input),
        function(k) {

          study_dir <- file.path(
            tmp,
            scenario,
            backend,
            paste0("study", k)
          )

          save_meta_test_stats(
            input[[k]],
            save_dir = study_dir,
            use.big.memory = use.big.memory
          )

          load_chr_stats(
            chr_name = "chr1",
            save_dir = study_dir,
            use.big.memory = use.big.memory
          )
        }
      )

      actual <- do.call(
        FedCONCUR, loaded
      )

      expect_equal(
        actual,
        expected,
        tolerance = 1e-6,
        info = paste(scenario, backend)
      )
    }
  }
})

test_that(".eigenCutoff scales with the spectrum and has an absolute floor", {

  # base-pair weighted scale: cutoff is relative
  expect_equal(.eigenCutoff(c(6e6, 3e6, 2e-8)), 6e-4)

  # unit scale: the absolute floor applies
  expect_equal(.eigenCutoff(c(10, 5, 1)), 1e-8)

  # all-zero or empty spectra fall back to the floor
  expect_equal(.eigenCutoff(c(0, 0)), 1e-8)
  expect_equal(.eigenCutoff(numeric(0)), 1e-8)
  expect_equal(.eigenCutoff(c(Inf, 1)), 1e-8)
})

test_that(".getPValues ignores solver noise on a base-pair weighted spectrum", {

  q <- 2e6
  lambda <- c(6e6, 3e6, 1e6)

  expected <- .getPValues(q, lambda, method = "meta")

  # plus or minus 2e-8 is what eigen() returns for exact zeros at this
  # scale; it must neither warn nor change the result
  expect_no_warning(
    actual <- .getPValues(
      q,
      c(lambda, 2e-8, -2e-8, 5e-7),
      method = "meta"
    )
  )

  expect_equal(actual, expected, tolerance = 1e-10)
})

test_that(".getPValues still warns on a genuinely negative eigenvalue", {

  expect_warning(
    .getPValues(2e6, c(6e6, 3e6, -1e5), method = "meta"),
    "Negative eigenvalues"
  )
})

test_that(".getPValues names the method when the solver fails", {

  # an NA quantile makes davies() fail inside the C routine
  expect_error(
    .getPValues(NA_real_, c(1, 2), method = "meta"),
    "davies in meta"
  )
})

test_that("FedCONCUR reports its method when the p-value solver fails", {

  data(study1)
  data(study2)

  s1 <- suppressMessages(get_SS(
    study1$cnv, study1$pheno, 2, 2, PHEB ~ SEX + X, study1$cov,
    "bin", 1L, FALSE, NULL
  ))
  s2 <- suppressMessages(get_SS(
    study2$cnv, study2$pheno, 2, 2, PHEB ~ SEX + X, study2$cov,
    "bin", 1L, FALSE, NULL
  ))

  local_mocked_bindings(
    davies = function(...) stop("simulated solver failure"),
    .package = "FedCONCUR"
  )

  expect_error(
    FedCONCUR(s1$chr1, s2$chr1),
    "davies in meta.*simulated solver failure"
  )
})
