test_that(".computeTSMeta works", {
  library(Matrix)

  study1 <- list(
    DUP = list(
      grid = c(150,200,300),
      SSA = c(1,0),
      SSB = c(1,0),
      HAHA = Matrix(c(1,0,0,0),nrow = 2,ncol = 2),
      HAHB = Matrix(c(1,0,0,0),nrow = 2,ncol = 2),
      HBHB = Matrix(c(1,0,0,0),nrow = 2,ncol = 2),
      HAX = Matrix(c(1,0,0,1),nrow = 2,ncol = 2),
      HBX = Matrix(c(1,0,0,0),nrow = 2,ncol = 2)),
    DEL = list(
      grid = c(150,200,300),
      SSA = c(0,2),
      SSB = c(0,0),
      HAHA = Matrix(c(0,0,0,2),nrow = 2,ncol = 2),
      HAHB = Matrix(rep(0,4),nrow = 2,ncol = 2),
      HBHB = Matrix(rep(0,4),nrow = 2,ncol = 2),
      HAX = Matrix(c(0,0,0,1),nrow = 2,ncol = 2),
      HBX = Matrix(c(0,0,0,0),nrow = 2,ncol = 2))
  )

  study2 <- list(
    DUP = list(grid = c(100,250,350),
               SSA = c(2,1),
               SSB = c(0,0),
               HAHA = Matrix(c(0,1,0,1),nrow = 2,ncol = 2),
               HAHB = Matrix(c(0,0,0,1),nrow = 2,ncol = 2),
               HBHB = Matrix(c(0,0,0,1),nrow = 2,ncol = 2),
               HAX = Matrix(c(0,1,0,1),nrow = 2,ncol = 2),
               HBX = Matrix(c(0,0,0,1),nrow = 2,ncol = 2)),
    DEL = list(grid = c(100,250,350),
               SSA = c(0,1),
               SSB = c(0,1),
               HAHA = Matrix(c(2,0,0,0),nrow = 2,ncol = 2),
               HAHB = Matrix(rep(0,4),nrow = 2,ncol = 2),
               HBHB = Matrix(rep(0,4),nrow = 2,ncol = 2),
               HAX = Matrix(c(2,0,0,0),nrow = 2,ncol = 2),
               HBX = Matrix(c(0,0,0,0),nrow = 2,ncol = 2))
  )

  grid.meta <- c(100,150,200,250,300,350)

  study_SS <- list("DUP" = list(), "DEL" = list())

  study_SS$DUP <- rlist::list.append(study_SS$DUP, study1$DUP, study2$DUP)
  study_SS$DEL <- rlist::list.append(study_SS$DEL, study1$DEL, study2$DEL)

  meta.data1_DUP <- lapply(study_SS$DUP, .alignStudyToMeta, meta.grid = grid.meta)
  meta.data1_DEL <- lapply(study_SS$DEL, .alignStudyToMeta, meta.grid = grid.meta)
  meta.data1 <- list(meta = list(), "DUP" = meta.data1_DUP, "DEL" = meta.data1_DEL)

  meta.data2 <- meta.data1

  sum_SSA_DUP <- meta.data2$DUP[[1L]]$SSA + meta.data2$DUP[[2L]]$SSA
  sum_SSA_DEL <- meta.data2$DEL[[1L]]$SSA + meta.data2$DEL[[2L]]$SSA
  sum_SSB_DUP <- meta.data2$DUP[[1L]]$SSB + meta.data2$DUP[[2L]]$SSB
  sum_SSB_DEL <- meta.data2$DEL[[1L]]$SSB + meta.data2$DEL[[2L]]$SSB

  meta.data2$DUP[[1L]]$SSA <- NULL
  meta.data2$DUP[[1L]]$SSB <- NULL
  meta.data2$DUP[[2L]]$SSA <- NULL
  meta.data2$DUP[[2L]]$SSB <- NULL
  meta.data2$DEL[[1L]]$SSA <- NULL
  meta.data2$DEL[[1L]]$SSB <- NULL
  meta.data2$DEL[[2L]]$SSA <- NULL
  meta.data2$DEL[[2L]]$SSB <- NULL

  meta.data2$DUP$meta$TS <- .computeTS(sum_SSA_DUP, grid.meta) + .computeTS(sum_SSB_DUP, grid.meta)
  meta.data2$DEL$meta$TS <- .computeTS(sum_SSA_DEL, grid.meta)+ .computeTS(sum_SSB_DEL, grid.meta)

  expect_equal(.computeTSMeta(meta.data1$DUP, grid.meta), meta.data2$DUP)

  meta.data2$meta$TS <- .computeTS(sum_SSA_DEL, grid.meta) +
    .computeTS(sum_SSB_DEL, grid.meta)


  expect_equal(.computeTSMeta(meta.data1$DEL, grid.meta), meta.data2$DEL)

})

test_that(".eigen.Matrix works",{
  library(Matrix)
  library(rlang)
  library(RSpectra)

  withr::with_seed(12345,{
    # create a random sparse matrix 25 by 25
    Phi <- rsparsematrix(nrow = 25, ncol = 25, density = 0.1)

    # Make it symmetric
    Phi_sym <- forceSymmetric(Phi)

    # Ensure it's in a sparse symmetric class
    Phi_sym <- as(Phi_sym, "generalMatrix")
  })

  #  test1 <- RSpectra::eigs_sym(Phi_sym, 24, opts = list(retvec = FALSE))$values

  expect.values <- eigen(Phi_sym, only.values = TRUE)$values

  expect_equal(.eigen.Matrix(Phi_sym, .force_method = "base"), expect.values)


  expect_warning(vals <- .eigen.Matrix(Phi_sym, .force_method = "rspectra"),
                 "Phi is expected to be sparse, the input Phi is not sparse")

  expect_true(is.numeric(vals))

  expect_equal(vals, expect.values)
})

test_that(".eigen.FBM works", {
  library(Matrix)
  library(bigstatsr)

  withr::with_seed(12345,{
    # create a random sparse matrix 25 by 25
    Phi <- rsparsematrix(nrow = 25, ncol = 25, density = 0.1)

    # Make it symmetric
    Phi_sym <- forceSymmetric(Phi)
  })

  Phi1 <- as.matrix(Phi_sym)
  Phi2 <- as_FBM(Phi1)

  vals <- sort(.eigen.Matrix(Phi_sym), decreasing = TRUE)
  expect_equal(sort(.eigen.FBM(Phi2), decreasing = TRUE), vals, tolerance = 1e-6)

})

test_that(".getPValues works", {

  withr::with_seed(12345,{
    # 10 eigenvalues between -2 and 2
    eigvals <- runif(10, min = -2, max = 2)
    q <- runif(1, min = 10, max = 20)
  })
  exp.val <- c("davies" = CompQuadForm::davies(q, lambda = eigvals)$Qq,
               "liu" = CompQuadForm::liu(q, lambda = eigvals))

  expect_equal(.getPValues(q, eigvals), exp.val)

  expect_error(.getPValues(NULL, eigvals), "`q` must be a numeric vector")

  expect_error(.getPValues(q, NULL), "`lambda` must be a numeric vector")
})

test_that("Meta works",{
  library(Matrix)
  library(bigstatsr)

  withr::with_seed(12345,{
    # create a random sparse matrix 20 by 20
    HA1 <- rsparsematrix(nrow = 10, ncol = 10, density = 0.1)
    HB1 <- rsparsematrix(nrow = 10, ncol = 10, density = 0.1)
    HAB1 <- rsparsematrix(nrow = 10, ncol = 10, density = 0.1)
    grid <- cumsum(c(sample(101:200, 1),
                     sample(50:100, size = 10, replace = TRUE)))

    study1 <- list(
      DUP = list(grid = grid,
                 SSA = sample(1:10, 10, replace = TRUE),
                 SSB = sample(1:10, 10, replace = TRUE),
                 HAHA = (HA1 + t(HA1)) / 2,
                 HAHB = (HAB1 + t(HAB1)) / 2,
                 HBHB = (HB1 +t(HB1)) / 2,
                 HAX = sparseMatrix(i = sample(1:10, 5, replace = TRUE),
                                    j = sample(1:5, 5, replace = TRUE),
                                    x = rnorm(5), dims = c(10, 5)),
                 HBX = sparseMatrix(i = sample(1:10, 5, replace = TRUE),
                                    j = sample(1:5, 5, replace = TRUE),
                                    x = rnorm(5), dims = c(10, 5))),
      DEL = list(grid = grid,
                 SSA = sample(1:10, 10, replace = TRUE),
                 SSB = sample(1:10, 10, replace = TRUE),
                 HAHA = (HA1 + t(HA1)) / 2,
                 HAHB = (HAB1 + t(HAB1)) / 2,
                 HBHB = (HB1 +t(HB1)) / 2,
                 HAX = sparseMatrix(i = sample(1:10, 5, replace = TRUE),
                                    j = sample(1:5, 5, replace = TRUE),
                                    x = rnorm(5), dims = c(10, 5)),
                 HBX = sparseMatrix(i = sample(1:10, 5, replace = TRUE),
                                    j = sample(1:5, 5, replace = TRUE),
                                    x = rnorm(5), dims = c(10, 5)))
    )

    HA2 <- rsparsematrix(nrow = 10, ncol = 10, density = 0.1)
    HB2 <- rsparsematrix(nrow = 10, ncol = 10, density = 0.1)
    HAB2 <- rsparsematrix(nrow = 10, ncol = 10, density = 0.1)
    grid <- cumsum(c(sample(101:200, 1),
                     sample(50:100, size = 10, replace = TRUE)))
    study2 <- list(
      DUP = list(grid = grid,
                 SSA = sample(1:10, 10, replace = TRUE),
                 SSB = sample(1:10, 10, replace = TRUE),
                 HAHA = (HA2 + t(HA2)) / 2,
                 HAHB = (HAB2 + t(HAB2)) / 2,
                 HBHB = (HB2 +t(HB2)) / 2,
                 HAX = sparseMatrix(i = sample(1:10, 5, replace = TRUE),
                                    j = sample(1:5, 5, replace = TRUE),
                                    x = rnorm(5), dims = c(10, 5)),
                 HBX = sparseMatrix(i = sample(1:10, 5, replace = TRUE),
                                    j = sample(1:5, 5, replace = TRUE),
                                    x = rnorm(5), dims = c(10, 5))
      ),
      DEL = list(grid = grid,
                 SSA = sample(1:10, 10, replace = TRUE),
                 SSB = sample(1:10, 10, replace = TRUE),
                 HAHA = (HA2 + t(HA2)) / 2,
                 HAHB = (HAB2 + t(HAB2)) / 2,
                 HBHB = (HB2 +t(HB2)) / 2,
                 HAX = sparseMatrix(i = sample(1:10, 5, replace = TRUE),
                                    j = sample(1:5, 5, replace = TRUE),
                                    x = rnorm(5), dims = c(10, 5)),
                 HBX = sparseMatrix(i = sample(1:10, 5, replace = TRUE),
                                    j = sample(1:5, 5, replace = TRUE),
                                    x = rnorm(5), dims = c(10, 5))
      ))
  })

  meta_grid <- list(study1$DEL$grid,study2$DEL$grid) |> unlist() |> unique() |> sort()

  study_SS <- list("DUP" = list(), "DEL" = list())

  study_SS$DUP <- rlist::list.append(study_SS$DUP, study1$DUP, study2$DUP)
  study_SS$DEL <- rlist::list.append(study_SS$DEL, study1$DEL, study2$DEL)

  meta.data1_DUP <- lapply(study_SS$DUP, .alignStudyToMeta, meta.grid = meta_grid)
  meta.data1_DEL <- lapply(study_SS$DEL, .alignStudyToMeta, meta.grid = meta_grid)
  meta.data1 <- list(meta = list(), "DUP" = meta.data1_DUP, "DEL" = meta.data1_DEL)

  meta.data1$DUP <- .computeTSMeta(meta.data1$DUP, meta_grid)
  meta.data1$DUP <- .sumHAHA(meta.data1$DUP)
  meta.data1$DUP <- .sumHAHB(meta.data1$DUP)
  meta.data1$DUP <- .sumHBHB(meta.data1$DUP)
  meta.data1$DUP <- .rmStudies(meta.data1$DUP)

  meta.data1$DEL <- .computeTSMeta(meta.data1$DEL, meta_grid)
  meta.data1$DEL <- .sumHAHA(meta.data1$DEL)
  meta.data1$DEL <- .sumHAHB(meta.data1$DEL)
  meta.data1$DEL <- .sumHBHB(meta.data1$DEL)
  meta.data1$DEL <- .rmStudies(meta.data1$DEL)

  meta.data1$TSmeta <- meta.data1$DEL$meta$TS + meta.data1$DUP$meta$TS

  meta.data1$meta <- .combineDELDUP(meta.data1$DEL, meta.data1$DUP)

  Phi <- .combineBlocks(meta.data1$meta$meta, meta_grid)

  ee_meta <- .eigen.Matrix(Phi)

  exp.res <- .getPValues(q = meta.data1$meta$meta$TS, lambda = ee_meta, method = "meta")

  expect_equal(FedCONCUR(study1, study2), exp.res)
  withr::defer({
    rm(list = ls())
    gc()
  }, envir = environment())

})

test_that("FedCONCUR works",{
  library(Matrix)
  library(bigstatsr)

  withr::with_seed(12345,{
    # create a random sparse matrix 20 by 20
    HA1 <- rsparsematrix(nrow = 10, ncol = 10, density = 0.1)
    HB1 <- rsparsematrix(nrow = 10, ncol = 10, density = 0.1)
    HAB1 <- rsparsematrix(nrow = 10, ncol = 10, density = 0.1)
    grid <- cumsum(c(sample(101:200, 1),
                     sample(50:100, size = 10, replace = TRUE)))

    study1 <- list(
      DUP = list(grid = grid,
                 SSA = sample(1:10, 10, replace = TRUE),
                 SSB = sample(1:10, 10, replace = TRUE),
                 HAHA = (HA1 + t(HA1)) / 2,
                 HAHB = (HAB1 + t(HAB1)) / 2,
                 HBHB = (HB1 +t(HB1)) / 2,
                 HAX = sparseMatrix(i = sample(1:10, 5, replace = TRUE),
                                    j = sample(1:5, 5, replace = TRUE),
                                    x = rnorm(5), dims = c(10, 5)),
                 HBX = sparseMatrix(i = sample(1:10, 5, replace = TRUE),
                                    j = sample(1:5, 5, replace = TRUE),
                                    x = rnorm(5), dims = c(10, 5))),
      DEL = list(grid = grid,
                 SSA = sample(1:10, 10, replace = TRUE),
                 SSB = sample(1:10, 10, replace = TRUE),
                 HAHA = (HA1 + t(HA1)) / 2,
                 HAHB = (HAB1 + t(HAB1)) / 2,
                 HBHB = (HB1 +t(HB1)) / 2,
                 HAX = sparseMatrix(i = sample(1:10, 5, replace = TRUE),
                                    j = sample(1:5, 5, replace = TRUE),
                                    x = rnorm(5), dims = c(10, 5)),
                 HBX = sparseMatrix(i = sample(1:10, 5, replace = TRUE),
                                    j = sample(1:5, 5, replace = TRUE),
                                    x = rnorm(5), dims = c(10, 5)))
    )

    HA2 <- rsparsematrix(nrow = 10, ncol = 10, density = 0.1)
    HB2 <- rsparsematrix(nrow = 10, ncol = 10, density = 0.1)
    HAB2 <- rsparsematrix(nrow = 10, ncol = 10, density = 0.1)
    grid <- cumsum(c(sample(101:200, 1),
                     sample(50:100, size = 10, replace = TRUE)))
    study2 <- list(
      DUP = list(grid = grid,
                 SSA = sample(1:10, 10, replace = TRUE),
                 SSB = sample(1:10, 10, replace = TRUE),
                 HAHA = (HA2 + t(HA2)) / 2,
                 HAHB = (HAB2 + t(HAB2)) / 2,
                 HBHB = (HB2 +t(HB2)) / 2,
                 HAX = sparseMatrix(i = sample(1:10, 5, replace = TRUE),
                                    j = sample(1:5, 5, replace = TRUE),
                                    x = rnorm(5), dims = c(10, 5)),
                 HBX = sparseMatrix(i = sample(1:10, 5, replace = TRUE),
                                    j = sample(1:5, 5, replace = TRUE),
                                    x = rnorm(5), dims = c(10, 5))
      ),
      DEL = list(grid = grid,
                 SSA = sample(1:10, 10, replace = TRUE),
                 SSB = sample(1:10, 10, replace = TRUE),
                 HAHA = (HA2 + t(HA2)) / 2,
                 HAHB = (HAB2 + t(HAB2)) / 2,
                 HBHB = (HB2 +t(HB2)) / 2,
                 HAX = sparseMatrix(i = sample(1:10, 5, replace = TRUE),
                                    j = sample(1:5, 5, replace = TRUE),
                                    x = rnorm(5), dims = c(10, 5)),
                 HBX = sparseMatrix(i = sample(1:10, 5, replace = TRUE),
                                    j = sample(1:5, 5, replace = TRUE),
                                    x = rnorm(5), dims = c(10, 5))
      ))
  })

  meta_grid <- list(study1$DEL$grid,study2$DEL$grid) |> unlist() |> unique() |> sort()

  study_SS <- list("DUP" = list(), "DEL" = list())

  study_SS$DUP <- rlist::list.append(study_SS$DUP, study1$DUP, study2$DUP)
  study_SS$DEL <- rlist::list.append(study_SS$DEL, study1$DEL, study2$DEL)

  meta.data1_DUP <- lapply(study_SS$DUP, .alignStudyToMeta, meta.grid = meta_grid)
  meta.data1_DEL <- lapply(study_SS$DEL, .alignStudyToMeta, meta.grid = meta_grid)
  meta.data1 <- list(meta = list(), "DUP" = meta.data1_DUP, "DEL" = meta.data1_DEL)

  # test for FBM
  study_SS2 <- study_SS
  for (si in 1:2) {
    for (sj in c("HAHA", "HAHB", "HBHB", "HAX", "HBX")) {
      study_SS2$DEL[[si]][[sj]] <- as.matrix(study_SS2$DEL[[si]][[sj]])
      study_SS2$DUP[[si]][[sj]] <- as.matrix(study_SS2$DUP[[si]][[sj]])
      study_SS2$DEL[[si]][[sj]] <- as_FBM(study_SS2$DEL[[si]][[sj]])
      study_SS2$DUP[[si]][[sj]] <- as_FBM(study_SS2$DUP[[si]][[sj]])

      meta.data1$DEL[[si]][[sj]] <- as.matrix(meta.data1$DEL[[si]][[sj]])
      meta.data1$DUP[[si]][[sj]] <- as.matrix(meta.data1$DUP[[si]][[sj]])
      meta.data1$DEL[[si]][[sj]] <- as_FBM(meta.data1$DEL[[si]][[sj]])
      meta.data1$DUP[[si]][[sj]] <- as_FBM(meta.data1$DUP[[si]][[sj]])
    }
  }

  meta.data1$DUP <- .computeTSMeta(meta.data1$DUP, meta_grid)
  meta.data1$DUP <- .sumHAHA(meta.data1$DUP)
  meta.data1$DUP <- .sumHAHB(meta.data1$DUP)
  meta.data1$DUP <- .sumHBHB(meta.data1$DUP)
  meta.data1$DUP <- .rmStudies(meta.data1$DUP)

  meta.data1$DEL <- .computeTSMeta(meta.data1$DEL, meta_grid)
  meta.data1$DEL <- .sumHAHA(meta.data1$DEL)
  meta.data1$DEL <- .sumHAHB(meta.data1$DEL)
  meta.data1$DEL <- .sumHBHB(meta.data1$DEL)
  meta.data1$DEL <- .rmStudies(meta.data1$DEL)

  meta.data1$TSmeta <- meta.data1$DEL$meta$TS + meta.data1$DUP$meta$TS
  meta.data1$meta <- .combineDELDUP(meta.data1$DEL, meta.data1$DUP)

  Phi2 <- .combineBlocks(meta.data1$meta$meta, meta_grid)

  ee_meta2 <- .eigen.FBM(Phi2)

  exp.res2 <- .getPValues(q = meta.data1$meta$meta$TS, lambda = ee_meta2, method = "meta")

  expect_equal(FedCONCUR(study1,study2), exp.res2)

  expect_error(FedCONCUR(NULL))
})


test_that("FedCONCUR handles missing CNV event types", {

  library(Matrix)

  # Construct valid study-specific summary statistics
  make_stats <- function(grid, scores) {
    n <- length(grid) - 1L

    list(
      grid = grid,
      SSA = scores,
      SSB = rep(0, n),
      HAHA = Diagonal(n, x = rep(2, n)),
      HAHB = Matrix(0, n, n, sparse = TRUE),
      HBHB = Diagonal(n, x = rep(1, n)),
      HAX = Matrix(0, n, 1, sparse = TRUE),
      HBX = Matrix(0, n, 1, sparse = TRUE)
    )
  }

  study1 <- list(
    DEL = make_stats(c(100, 200, 300), c(1, 2)),
    DUP = make_stats(c(100, 200, 300), c(2, 1))
  )

  study2 <- list(
    DEL = make_stats(c(100, 200, 300), c(2, 1)),
    DUP = make_stats(c(100, 200, 300), c(1, 3))
  )

  # Independently calculate the expected result for
  # one event type using the existing helper functions
  expected_single_event <- function(s1, s2) {

    grid <- sort(unique(c(s1$grid, s2$grid)))

    aligned <- lapply(
      list(s1, s2),
      .alignStudyToMeta,
      meta.grid = grid
    )

    aligned$meta <- list()

    aligned <- .computeTSMeta(aligned, grid)
    aligned <- .sumHAHA(aligned)
    aligned <- .sumHAHB(aligned)
    aligned <- .sumHBHB(aligned)
    aligned <- .rmStudies(aligned)

    Phi <- .combineBlocks(aligned$meta, grid)

    .getPValues(
      q = aligned$meta$TS,
      lambda = .eigen.Matrix(Phi),
      method = "meta"
    )
  }

  # Case 1: Both studies have DEL only
  expected_del <- expected_single_event(
    study1$DEL, study2$DEL
  )

  result_del <- FedCONCUR(
    list(DEL = study1$DEL),
    list(DEL = study2$DEL)
  )

  expect_equal(result_del, expected_del)

  # Case 2: Both studies have DUP only
  expected_dup <- expected_single_event(
    study1$DUP, study2$DUP
  )

  result_dup <- FedCONCUR(
    list(DUP = study1$DUP),
    list(DUP = study2$DUP)
  )

  expect_equal(result_dup, expected_dup)

  # Case 3: Study 1 has both types,
  # Study 2 has DEL only
  result_mixed <- FedCONCUR(
    study1,
    list(DEL = study2$DEL)
  )

  expect_named(result_mixed, c("davies", "liu"))
  expect_true(all(is.finite(result_mixed)))
  expect_true(all(result_mixed >= 0 & result_mixed <= 1))

  # Study order should not change the result
  expect_equal(
    result_mixed,
    FedCONCUR(list(DEL = study2$DEL), study1),
    tolerance = 1e-8
  )

  # Case 4: Study 1 has DEL only,
  # Study 2 has DUP only
  result_separate <- FedCONCUR(
    list(DEL = study1$DEL),
    list(DUP = study2$DUP)
  )

  expect_named(result_separate, c("davies", "liu"))
  expect_true(all(is.finite(result_separate)))
  expect_true(all(result_separate >= 0 & result_separate <= 1))

  # Case 5: No valid event type
  expect_error(
    FedCONCUR(list(), list(DEL = study2$DEL)),
    "DEL and/or DUP"
  )

  # Case 6: Only one study
  expect_error(
    FedCONCUR(list(DEL = study1$DEL)),
    "At least two studies"
  )
})

test_that("load_chr_stats works with in-memory mode", {
  tmp <- withr::local_tempdir()
  chr_name <- "chr1"
  chr_dir <- file.path(tmp, chr_name)
  dir.create(chr_dir)

  stats <- list(
    chr1 = list(
      DUP = list(grid = c(150,200,300),
                 SSA = c(1,0,0,2),
                 SSB = c(1,0,0,0),
                 HAHA = rbind(cbind(Matrix(c(1,0,0,0),nrow = 2,ncol = 2),
                                    Matrix(rep(0,4),nrow = 2,ncol = 2)),
                              cbind(Matrix(rep(0,4),nrow = 2,ncol = 2),
                                    Matrix(c(0,0,0,2),nrow = 2,ncol = 2))),
                 HAHB = forceSymmetric(rbind(cbind(Matrix(c(1,0,0,0),nrow = 2,ncol = 2),
                                                   Matrix(rep(0,4),nrow = 2,ncol = 2)),
                                             cbind(Matrix(rep(0,4),nrow = 2,ncol = 2),
                                                   Matrix(rep(0,4),nrow = 2,ncol = 2)))),
                 HBHB = forceSymmetric(rbind(cbind(Matrix(c(1,0,0,0),nrow = 2,ncol = 2),
                                                   Matrix(rep(0,4),nrow = 2,ncol = 2)),
                                             cbind(Matrix(rep(0,4),nrow = 2,ncol = 2),
                                                   Matrix(rep(0,4),nrow = 2,ncol = 2)))),
                 HAX = Matrix(c(1,0,0,1,0,0,0,1),nrow = 4,ncol = 2),
                 HBX = Matrix(c(1,0,0,0,0,0,0,0),nrow = 4,ncol = 2)),
      DEL = list(grid = c(150,200,300),
                 SSA = c(1,0,0,2),
                 SSB = c(1,0,0,0),
                 HAHA = rbind(cbind(Matrix(c(1,0,0,0),nrow = 2,ncol = 2),
                                    Matrix(rep(0,4),nrow = 2,ncol = 2)),
                              cbind(Matrix(rep(0,4),nrow = 2,ncol = 2),
                                    Matrix(c(0,0,0,2),nrow = 2,ncol = 2))),
                 HAHB = forceSymmetric(rbind(cbind(Matrix(c(1,0,0,0),nrow = 2,ncol = 2),
                                                   Matrix(rep(0,4),nrow = 2,ncol = 2)),
                                             cbind(Matrix(rep(0,4),nrow = 2,ncol = 2),
                                                   Matrix(rep(0,4),nrow = 2,ncol = 2)))),
                 HBHB = forceSymmetric(rbind(cbind(Matrix(c(1,0,0,0),nrow = 2,ncol = 2),
                                                   Matrix(rep(0,4),nrow = 2,ncol = 2)),
                                             cbind(Matrix(rep(0,4),nrow = 2,ncol = 2),
                                                   Matrix(rep(0,4),nrow = 2,ncol = 2)))),
                 HAX = Matrix(c(1,0,0,1,0,0,0,1),nrow = 4,ncol = 2),
                 HBX = Matrix(c(1,0,0,0,0,0,0,0),nrow = 4,ncol = 2))
    )
  )

  # Save using your save helper
  chr_dir.dup <- file.path(chr_dir, "DUP")
  chr_dir.del <- file.path(chr_dir, "DEL")

  .save_chr_stats(stats$chr1$DUP, use.big.memory = FALSE, chr_dir.dup)
  .save_chr_stats(stats$chr1$DEL, use.big.memory = FALSE, chr_dir.del)

  # Reload
  reloaded <- load_chr_stats(chr_name, tmp, use.big.memory = FALSE)

  # Check structure and values
  expect_equal(names(reloaded), names(stats$chr1))
  expect_equal(reloaded$DUP$grid, stats$chr1$DUP$grid)
  expect_equal(reloaded$DUP$SSA, stats$chr1$DUP$SSA)
  expect_equal(reloaded$DUP$SSB, stats$chr1$DUP$SSB)
  expect_equal(reloaded$DUP$HAHA, stats$chr1$DUP$HAHA)
})


test_that("load_chr_stats works with big-memory mode", {
  tmp <- withr::local_tempdir()
  chr_name <- "chr2"
  chr_dir <- file.path(tmp, chr_name)
  dir.create(chr_dir)

  chr_dir.dup <- file.path(chr_dir, "DUP")
  chr_dir.del <- file.path(chr_dir, "DEL")

  # Create fake FBMs
  HAHA <- bigstatsr::FBM(4, 4, backingfile = file.path(chr_dir.dup, "HAHA"))
  HAHA$save()
  HAHB <- bigstatsr::FBM(4, 4, backingfile = file.path(chr_dir.dup, "HAHB"))
  HAHB$save()
  HBHB <- bigstatsr::FBM(4, 4, backingfile = file.path(chr_dir.dup, "HBHB"))
  HBHB$save()
  HAX  <- bigstatsr::FBM(4, 4, backingfile = file.path(chr_dir.dup, "HAX"))
  HAX$save()
  HBX  <- bigstatsr::FBM(4, 4, backingfile = file.path(chr_dir.dup, "HBX"))
  HBX$save()

  # Create fake FBMs
  HAHA <- bigstatsr::FBM(4, 4, backingfile = file.path(chr_dir.del, "HAHA"))
  HAHA$save()
  HAHB <- bigstatsr::FBM(4, 4, backingfile = file.path(chr_dir.del, "HAHB"))
  HAHB$save()
  HBHB <- bigstatsr::FBM(4, 4, backingfile = file.path(chr_dir.del, "HBHB"))
  HBHB$save()
  HAX  <- bigstatsr::FBM(4, 4, backingfile = file.path(chr_dir.del, "HAX"))
  HAX$save()
  HBX  <- bigstatsr::FBM(4, 4, backingfile = file.path(chr_dir.del, "HBX"))
  HBX$save()

  stats <- list(
    chr2 = list(
      DUP = list(grid = c(150,200,300),
                 SSA = c(1,0,0,2),
                 SSB = c(1,0,0,0),
                 HAHA = HAHA, HAHB = HAHB, HBHB = HBHB, HAX = HAX, HBX = HBX),
      DEL = list(grid = c(150,200,300),
                 SSA = c(1,0,0,2),
                 SSB = c(1,0,0,0),
                 HAHA = HAHA, HAHB = HAHB, HBHB = HBHB, HAX = HAX, HBX = HBX))
  )

  .save_chr_stats(stats$chr2$DUP, use.big.memory = TRUE, chr_dir.dup)
  .save_chr_stats(stats$chr2$DEL, use.big.memory = TRUE, chr_dir.del)

  # Reload
  reloaded <- load_chr_stats(chr_name, tmp, use.big.memory = TRUE)

  # Check structure
  expect_equal(names(reloaded), names(stats$chr2))

  # Check small stats reload properly
  expect_equal(reloaded$DUP$SSA, stats$chr2$DUP$SSA)
  expect_equal(reloaded$DUP$SSB, stats$chr2$DUP$SSB)

  # Check FBMs reload as FBM class
  expect_s4_class(reloaded$DUP$HAHA, "FBM")
  expect_s4_class(reloaded$DUP$HBX, "FBM")
})


test_that("load_chr_stats handles missing CNV event types", {

  library(Matrix)

  tmp <- withr::local_tempdir()

  make_stats <- function() {
    list(
      grid = c(100, 200, 300),
      SSA = c(1, 2),
      SSB = c(0, 1),
      HAHA = Diagonal(2, x = c(2, 3)),
      HAHB = Matrix(0, 2, 2, sparse = TRUE),
      HBHB = Diagonal(2, x = c(1, 2)),
      HAX = Matrix(0, 2, 1, sparse = TRUE),
      HBX = Matrix(0, 2, 1, sparse = TRUE)
    )
  }

  # Case 1: DEL only
  del_stats <- make_stats()

  .save_chr_stats(
    del_stats,
    use.big.memory = FALSE,
    file.path(tmp, "chr1", "DEL")
  )

  loaded_del <- load_chr_stats(
    chr_name = "chr1",
    save_dir = tmp,
    use.big.memory = FALSE
  )

  expect_named(loaded_del, "DEL")
  expect_equal(loaded_del$DEL, del_stats)
  expect_null(loaded_del$DUP)

  # Case 2: DUP only
  dup_stats <- make_stats()

  .save_chr_stats(
    dup_stats,
    use.big.memory = FALSE,
    file.path(tmp, "chr2", "DUP")
  )

  loaded_dup <- load_chr_stats(
    chr_name = "chr2",
    save_dir = tmp,
    use.big.memory = FALSE
  )

  expect_named(loaded_dup, "DUP")
  expect_equal(loaded_dup$DUP, dup_stats)
  expect_null(loaded_dup$DEL)

  # Case 3: Both event types missing
  dir.create(file.path(tmp, "chr3"))

  expect_error(
    load_chr_stats(
      chr_name = "chr3",
      save_dir = tmp
    ),
    "No DEL or DUP directories"
  )
})

