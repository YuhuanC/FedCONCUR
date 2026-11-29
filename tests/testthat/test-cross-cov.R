make_cross_cov_data <- function() {

  ids <- paste0("P", 1:12)

  cov <- data.frame(
    ID = ids,
    X = seq_len(12) / 12
  )

  pheno <- data.frame(
    ID = ids,
    Y = c(2.1, 1.2, 3.4, 2.7, 4.2, 2.8,
          5.3, 3.6, 4.7, 6.1, 5.4, 7.2),
    Yb = c(0, 1, 0, 1, 1, 0,
           1, 0, 0, 1, 0, 1)
  )

  cnv <- data.frame(
    ID = c("P1", "P1",
           "P2", "P2",
           "P3", "P3",
           "P4", "P5"),
    CHR = rep(1L, 8),
    BP1 = c(100, 300,
            100, 200,
            200, 300,
            100, 300),
    BP2 = c(200, 400,
            200, 300,
            300, 400,
            300, 400),
    TYPE = c(4L, 0L,
             3L, 0L,
             4L, 1L,
             3L, 1L)
  )

  class(cnv) <- c(class(cnv), "cnvData")

  list(cnv = cnv, cov = cov, pheno = pheno)
}

reference_cross_indicators <- function(M, ids) {

  L <- max(M$upper)

  make_H <- function(qualifies) {

    H <- matrix(
      0,
      nrow = length(ids),
      ncol = L
    )

    for (j in which(qualifies)) {

      i <- match(M$ID[j], ids)

      idx <- M$lower[j]:M$upper[j]

      H[i, idx] <- 1
    }

    H
  }

  list(
    DUP_A = make_H(M$TYPE >= 3),
    DUP_B = make_H(M$TYPE >= 4),
    DEL_A = make_H(M$TYPE <= 1),
    DEL_B = make_H(M$TYPE <= 0)
  )
}

reference_cross_cov <- function(H, phi.hat) {

  list(
    HAHA = crossprod(H$DUP_A, H$DEL_A / phi.hat),

    HAHB = crossprod(H$DUP_A, H$DEL_B / phi.hat),

    HBHA = crossprod(H$DUP_B, H$DEL_A / phi.hat),

    HBHB = crossprod(H$DUP_B, H$DEL_B / phi.hat)
  )
}

test_that(".computeCrossCov.Matrix matches dense reference", {

  d <- make_cross_cov_data()

  grid <- .defineGrid(d$cnv)
  M <- .matchGrid(d$cnv, grid)

  for (phenoType in c("cont", "bin")) {

    formula <- if (phenoType == "cont") {
      Y ~ X
    } else {
      Yb ~ X
    }

    y <- .getYstar(
      d$cov, d$pheno, formula, phenoType
    )

    X <- stats::model.matrix(
      ~ X,
      d$cov[match(y$ID, d$cov$ID), ]
    )

    phi.hat <- if (phenoType == "cont") {

      rep(
        sum(y$Residuals^2) /
          (nrow(y) - qr(X)$rank),
        nrow(y)
      )

    } else {

      1 / (y$Fitted * (1 - y$Fitted))
    }

    H <- reference_cross_indicators(M, y$ID)

    expected <- reference_cross_cov(H, phi.hat)

    actual <- .computeCrossCov.Matrix(
      y, phi.hat, M,
      M$TYPE >= 3,
      M$TYPE >= 4,
      M$TYPE <= 1,
      M$TYPE <= 0
    )

    expect_named(
      actual,
      c("HAHA", "HAHB", "HBHA", "HBHB")
    )

    for (nm in names(expected)) {

      expect_equal(
        dim(actual[[nm]]),
        c(length(grid) - 1L,
          length(grid) - 1L)
      )

      expect_equal(
        as.matrix(actual[[nm]]),
        expected[[nm]],
        tolerance = 1e-10
      )

      expect_true(any(expected[[nm]] != 0))
    }

    # Cross-event blocks are not necessarily symmetric.
    expect_false(isSymmetric(expected$HAHA))

    # HAHB and HBHA represent different components.
    expect_false(isTRUE(all.equal(
      expected$HAHB,
      expected$HBHA
    )))
  }
})

test_that(".computeCrossCov.FBM matches dense reference", {

  skip_if_not_installed("bigstatsr")

  d <- make_cross_cov_data()

  grid <- .defineGrid(d$cnv)
  M <- .matchGrid(d$cnv, grid)

  tmp <- withr::local_tempdir()

  for (phenoType in c("cont", "bin")) {

    formula <- if (phenoType == "cont") {
      Y ~ X
    } else {
      Yb ~ X
    }

    y <- .getYstar(
      d$cov, d$pheno, formula, phenoType
    )

    X <- stats::model.matrix(
      ~ X,
      d$cov[match(y$ID, d$cov$ID), ]
    )

    phi.hat <- if (phenoType == "cont") {

      rep(
        sum(y$Residuals^2) /
          (nrow(y) - qr(X)$rank),
        nrow(y)
      )

    } else {

      1 / (y$Fitted * (1 - y$Fitted))
    }

    H <- reference_cross_indicators(M, y$ID)

    expected <- reference_cross_cov(H, phi.hat)

    save_dir <- file.path(tmp, phenoType)

    dir.create(save_dir)

    actual <- .computeCrossCov.FBM(
      y, phi.hat, M,
      M$TYPE >= 3,
      M$TYPE >= 4,
      M$TYPE <= 1,
      M$TYPE <= 0,
      save_dir = save_dir
    )

    expect_named(
      actual,
      c("HAHA", "HAHB", "HBHA", "HBHB")
    )

    for (nm in names(expected)) {

      expect_true(inherits(actual[[nm]], "FBM"))

      expect_equal(
        actual[[nm]][, , drop = FALSE],
        expected[[nm]],
        tolerance = 1e-10
      )

      expect_true(file.exists(
        file.path(save_dir, paste0(nm, ".bk"))
      ))

      expect_true(file.exists(
        file.path(save_dir, paste0(nm, ".rds"))
      ))

      reloaded <- bigstatsr::big_attach(
        file.path(save_dir, paste0(nm, ".rds"))
      )

      expect_equal(
        reloaded[, , drop = FALSE],
        expected[[nm]],
        tolerance = 1e-10
      )
    }
  }

  rm(actual, reloaded)
  gc()
})

test_that(".computeCrossCov works for both phenotype types", {

  d <- make_cross_cov_data()

  grid <- .defineGrid(d$cnv)
  M <- .matchGrid(d$cnv, grid)

  for (phenoType in c("cont", "bin")) {

    formula <- if (phenoType == "cont") {
      Y ~ X
    } else {
      Yb ~ X
    }

    y <- .getYstar(
      d$cov, d$pheno, formula, phenoType
    )

    X <- stats::model.matrix(
      ~ X,
      d$cov[match(y$ID, d$cov$ID), ]
    )

    phi.hat <- if (phenoType == "cont") {

      rep(
        sum(y$Residuals^2) /
          (nrow(y) - qr(X)$rank),
        nrow(y)
      )

    } else {

      1 / (y$Fitted * (1 - y$Fitted))
    }

    expected <- reference_cross_cov(
      reference_cross_indicators(M, y$ID),
      phi.hat
    )

    actual <- .computeCrossCov(
      M = M,
      cutoff.dup = 2.3,
      cutoff.del = 1.7,
      y = y,
      X = X,
      phenoType = phenoType,
      use.big.memory = FALSE,
      save_dir = NULL
    )

    for (nm in names(expected)) {

      expect_equal(
        as.matrix(actual[[nm]]),
        expected[[nm]],
        tolerance = 1e-10
      )
    }
  }
})

test_that(".phiDELDUP correctly combines DEL and DUP matrices", {

  del <- list(
    HAHA = matrix(c(1, 2, 2, 4), 2, 2),
    HAHB = matrix(5:8, 2, 2),
    HBHB = matrix(c(9, 10, 10, 12), 2, 2)
  )

  dup <- list(
    HAHA = matrix(c(21, 22, 22, 24), 2, 2),
    HAHB = matrix(25:28, 2, 2),
    HBHB = matrix(c(29, 30, 30, 32), 2, 2)
  )

  dupdel <- list(
    HAHA = matrix(41:44, 2, 2),
    HAHB = matrix(51:54, 2, 2),
    HBHA = matrix(61:64, 2, 2),
    HBHB = matrix(71:74, 2, 2)
  )

  expected <- list(

    HAHA = rbind(
      cbind(del$HAHA, t(dupdel$HAHA)),
      cbind(dupdel$HAHA, dup$HAHA)
    ),

    HAHB = rbind(
      cbind(del$HAHB, t(dupdel$HBHA)),
      cbind(dupdel$HAHB, dup$HAHB)
    ),

    HBHB = rbind(
      cbind(del$HBHB, t(dupdel$HBHB)),
      cbind(dupdel$HBHB, dup$HBHB)
    )
  )

  to_sparse <- function(x) {
    Matrix::Matrix(x, sparse = TRUE)
  }

  actual <- .phiDELDUP(
    lapply(del, to_sparse),
    lapply(dup, to_sparse),
    lapply(dupdel, to_sparse)
  )

  for (nm in names(expected)) {

    expect_equal(
      dim(actual[[nm]]),
      c(4L, 4L)
    )

    expect_equal(
      as.matrix(actual[[nm]]),
      expected[[nm]]
    )
  }
})

test_that(".phiDELDUP FBM matches Matrix assembly", {

  skip_if_not_installed("bigstatsr")

  tmp <- withr::local_tempdir()

  del <- list(
    HAHA = matrix(c(1, 2, 2, 4), 2, 2),
    HAHB = matrix(5:8, 2, 2),
    HBHB = matrix(c(9, 10, 10, 12), 2, 2)
  )

  dup <- lapply(del, function(x) x + 20)

  dupdel <- list(
    HAHA = matrix(41:44, 2, 2),
    HAHB = matrix(51:54, 2, 2),
    HBHA = matrix(61:64, 2, 2),
    HBHB = matrix(71:74, 2, 2)
  )

  to_sparse <- function(x) {
    Matrix::Matrix(x, sparse = TRUE)
  }

  expected <- .phiDELDUP(
    lapply(del, to_sparse),
    lapply(dup, to_sparse),
    lapply(dupdel, to_sparse)
  )

  to_fbm <- function(x) {

    out <- bigstatsr::FBM(
      nrow(x),
      ncol(x),
      type = "double",
      backingfile = tempfile(tmpdir = tmp)
    )

    out[, ] <- x

    out
  }

  actual <- .phiDELDUP(
    lapply(del, to_fbm),
    lapply(dup, to_fbm),
    lapply(dupdel, to_fbm),
    chunk_size = 1L
  )

  for (nm in names(expected)) {

    expect_true(inherits(actual[[nm]], "FBM"))

    expect_equal(
      actual[[nm]][, , drop = FALSE],
      as.matrix(expected[[nm]]),
      tolerance = 1e-10
    )
  }
})

test_that(".adjustWorkerCov.FBM matches dense reference", {

  skip_if_not_installed("bigstatsr")

  tmp <- withr::local_tempdir()

  phi <- list(
    HAHA = matrix(c(4, 1, 1, 3), 2, 2),
    HAHB = matrix(c(1, 2, 3, 4), 2, 2),
    HBHB = matrix(c(3, 1, 1, 5), 2, 2)
  )

  HAX <- matrix(
    c(0.1, 0.2, 0.3, 0.4),
    2, 2
  )

  HBX <- matrix(
    c(0.5, 0.6, 0.7, 0.8),
    2, 2
  )

  expected <- list(
    HAHA = phi$HAHA - tcrossprod(HAX),

    HAHB = phi$HAHB - tcrossprod(HAX, HBX),

    HBHB = phi$HBHB - tcrossprod(HBX)
  )

  phi_fbm <- lapply(phi, function(x) {

    out <- bigstatsr::FBM(
      nrow(x), ncol(x),
      type = "double",
      backingfile = tempfile(tmpdir = tmp)
    )

    out[, ] <- x

    out
  })

  actual <- .adjustWorkerCov.FBM(
    phi_fbm,
    HAX,
    HBX,
    chunk_size = 1L
  )

  for (nm in names(expected)) {

    expect_true(inherits(actual[[nm]], "FBM"))

    expect_equal(
      actual[[nm]][, , drop = FALSE],
      expected[[nm]],
      tolerance = 1e-10
    )

    # Ensure original summary statistics are unchanged.
    expect_equal(
      phi_fbm[[nm]][, , drop = FALSE],
      phi[[nm]],
      tolerance = 1e-10
    )
  }
})

test_that("joint worker p-values match dense reference", {

  d <- make_cross_cov_data()

  for (phenoType in c("cont", "bin")) {

    formula <- if (phenoType == "cont") {
      Y ~ X
    } else {
      Yb ~ X
    }

    result <- get_SS(
      cnvData = d$cnv,
      phenoData = d$pheno,
      cutoff.dup = 2.3,
      cutoff.del = 1.7,
      formula = formula,
      covData = d$cov,
      phenoType = phenoType,
      chr = 1L,
      use.big.memory = FALSE
    )

    y <- .getYstar(
      d$cov, d$pheno, formula, phenoType
    )

    X <- stats::model.matrix(
      ~ X,
      d$cov[match(y$ID, d$cov$ID), ]
    )

    grid <- .defineGrid(d$cnv)
    M <- .matchGrid(d$cnv, grid)

    H <- reference_cross_indicators(M, y$ID)

    # A coordinates followed by B coordinates.
    # DEL first, DUP second within each group.
    G <- cbind(
      H$DEL_A,
      H$DUP_A,
      H$DEL_B,
      H$DUP_B
    )

    phi.hat <- if (phenoType == "cont") {

      rep(
        sum(y$Residuals^2) /
          (nrow(y) - qr(X)$rank),
        nrow(y)
      )

    } else {

      1 / (y$Fitted * (1 - y$Fitted))
    }

    # Independent dense adjusted covariance.
    C <- crossprod(G, G / phi.hat)

    GX <- crossprod(G, X / phi.hat)

    XWX <- crossprod(X, X / phi.hat)

    V <- C - GX %*% solve(XWX, t(GX))

    # Fragment-length weighting.
    w <- rep(sqrt(diff(grid)), times = 4L)

    Phi <- V * tcrossprod(w)

    # Independent score calculation.
    score <- if (phenoType == "cont") {

      drop(crossprod(
        G, y$Residuals / phi.hat
      ))

    } else {

      drop(crossprod(G, y$Residuals))
    }

    ts <- sum((w * score)^2)

    active <- rowSums(abs(Phi) > 1e-15) > 0 |
      colSums(abs(Phi) > 1e-15) > 0

    lambda <- eigen(
      Phi[active, active, drop = FALSE],
      symmetric = TRUE,
      only.values = TRUE
    )$values

    expected_p <- .getPValues(
      q = ts,
      lambda = lambda,
      method = "worker"
    )

    actual <- attr(result, "SS_info")$chr_tests

    expect_equal(
      actual$test_stat,
      ts,
      tolerance = 1e-8
    )

    expect_equal(
      unname(c(
        actual$p_value_davies,
        actual$p_value_lius
      )),
      unname(as.numeric(expected_p)),
      tolerance = 1e-6
    )
  }
})

test_that("worker results are invariant to subject ordering", {

  d <- make_cross_cov_data()

  run_SS <- function(data) {

    get_SS(
      cnvData = data$cnv,
      phenoData = data$pheno,
      cutoff.dup = 2.3,
      cutoff.del = 1.7,
      formula = Yb ~ X,
      covData = data$cov,
      phenoType = "bin",
      chr = 1L,
      use.big.memory = FALSE
    )
  }

  expected <- run_SS(d)

  shuffled <- withr::with_seed(12345, {

    out <- d

    out$cov <- d$cov[
      sample(nrow(d$cov)), ,
      drop = FALSE
    ]

    out$pheno <- d$pheno[
      sample(nrow(d$pheno)), ,
      drop = FALSE
    ]

    out$cnv <- d$cnv[
      sample(nrow(d$cnv)), ,
      drop = FALSE
    ]

    out
  })

  actual <- run_SS(shuffled)

  for (event in c("DUP", "DEL", "DUPDEL")) {

    for (nm in names(expected$chr1[[event]])) {

      expect_equal(
        actual$chr1[[event]][[nm]],
        expected$chr1[[event]][[nm]],
        tolerance = 1e-10,
        ignore_attr = TRUE
      )
    }
  }

  expect_equal(
    attr(actual, "SS_info")$chr_tests,
    attr(expected, "SS_info")$chr_tests,
    tolerance = 1e-8
  )
})
