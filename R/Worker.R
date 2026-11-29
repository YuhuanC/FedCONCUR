#' Identify the Coarsened Grid Boundaries
#'
#' Given start and end locations, identify the boundary values of the coarsened
#'   grid
#'
#' @noRd
#'
#' @param cnvData A data.frame object. Must contain column headers BP1 and BP2;
#'   all other columns are ignored.
#'
#' @return A vector of boundaries.
#'
#' @keywords internal
.defineGrid <- function(cnvData) {

  stopifnot(
    "`cnvData` is not properly specified" = !missing(cnvData) &&
      inherits(cnvData, "cnvData")
    )

  # grid is defined by the start/end points
  c(cnvData$BP1, cnvData$BP2) |> unique() |> sort()
}

#' Match the start and end locations to the coarsened grid units
#'
#' Match the start and end locations of each event to the units that define the
#'   coarsened grid.
#'
#' @noRd
#' @param cnvData A data.frame object. The CNV data. At a minimum this must
#'   contain column headers BP1 and BP2. All other columns are ignored.
#' @param grid A vector object. The boundaries that define the coarsened grid.
#'
#' @return A data.frame. The first column contains the ID of the event record.
#'   The second column (TYPE) contains the unaltered TYPE of the event record.
#'   The third column (lower) contains the index of the unit of the coarsened
#'   grid with lower boundary equal to the BP1 of the record. The fourth column
#'   (upper) contains the index of the unit of the coarsened grid with upper
#'   boundary equal to the BP2 of the record.
#'
#' @include helpful_tests.R
#' @keywords internal
.matchGrid <- function(cnvData, grid) {
  stopifnot(
    "`cnvData` is not properly specified" = !missing(cnvData) &&
      inherits(cnvData, "cnvData"),
    "`grid` must be a numeric vector" =
      !missing(grid) && .isNumericVector(grid) && length(grid) > 1L)

  data.frame("ID" = cnvData$ID,
             "TYPE" = cnvData$TYPE,
             "lower" = findInterval(cnvData$BP1, grid),
             "upper" = findInterval(cnvData$BP2, grid, left.open = TRUE))
}

#' Compute the Residual
#'
#' Calculates the residual of the provided linear model.
#'
#' @noRd
#' @param covData A data.frame object. The covariates.
#' @param phenoData A data.frame object. The phenotype data.
#' @param formula A formula object. The model. Must be of the form LHS ~ RHS.
#' @param phenoType A character object. Must be one of "bin" or "cont" indicating
#'   that that phenotype of interest is binary or continuous, respectively.
#'
#' @return A data.frame containing "ID", "Residual", "Fitted".
#'
#' @importFrom stats fitted.values glm lm residuals
#' @keywords internal
.getYstar <- function(covData, phenoData, formula, phenoType = c("bin", "cont")) {

  phenoType <- match.arg(phenoType)

  stopifnot(
    "`covData` must be a data.frame" =
      !missing(covData) && is.data.frame(covData),
    "`phenoData` must be a data.frame" =
      !missing(phenoData) && is.data.frame(phenoData),
    "`formula` must be a formula of the form LHS ~ RHS" =
      !missing(formula) && inherits(formula, "formula") && length(formula) == 3L,
    "`covData` and `phenoData` must contain the same IDs" =
      "ID" %in% colnames(covData) && "ID" %in% colnames(phenoData) &&
      all(covData$ID %in% phenoData$ID) && nrow(covData) == nrow(phenoData))

  id_order <- order(covData$ID)
  covData <- covData[id_order, ]
  phenoData <- phenoData[id_order, ]

  model <- tryCatch(
    switch(phenoType,
           "cont" = stats::lm(formula, cbind(covData, phenoData)),
           "bin" = stats::glm(formula, cbind(covData, phenoData),
                              family = "binomial")),
    error = function(e) {
      stop("unable to fit phenotype\n\t", e$message,
           call. = FALSE)
    })

  res <- stats::residuals(model, type = "response")
  if (length(res) != nrow(covData)) {
    stop("a residual was not returned for all records", call. = FALSE)
  }

  data.frame("ID" = covData$ID,
             "Residuals" = res,
             "Fitted" = stats::fitted.values(model))
}

#' Compute Score Statistic on Coarsened Grid
#'
#' @noRd
#' @param Y A data.frame object. Contains the ID, Residuals, and Fitted values.
#' @param grid.ind A data.frame object. Contains the ID, TYPE, and the indices
#'   of the lower and upper grid units of each event record.
#' @param test.func A function. A function specifying the indicator function
#'   defining the H component under consideration. Note that this function
#'   takes as input the copy number vector, TYPE, and returns 0L/1L.
#' @param cutoff A numeric. The cutoff for the the indicator function specified
#'   by `test.func`.
#' @param px A numeric.The number of covariates plus one.
#' @param phenoType A character object. Must be one of "bin" or "cont" indicating
#'   that that phenotype of interest is binary or continuous, respectively.
#'
#' @return A vector. The score statistic on each grid unit. If a grid unit does
#'   note contain data, it will be zero.
#'
#' @include helpful_tests.R
#' @keywords internal
.computeSS <- function(Y, grid.ind, test.func, cutoff, px,
                       phenoType = c("bin", "cont")) {

  phenoType <- match.arg(phenoType)

  stopifnot(
    "`Y` must be a data.frame with columns ID, Residuals, Fitted" = !missing(Y) &&
      is.data.frame(Y) && ncol(Y) == 3L &&
      all(c("ID", "Residuals", "Fitted") %in% colnames(Y)),
    "`grid.ind` must be a data.frame with columns lower, upper, TYPE, and ID" =
      !missing(grid.ind) && is.data.frame(grid.ind) &&
      all(c("lower", "upper", "ID", "TYPE") %in% colnames(grid.ind)),
    "`test.func` must be a function with inputs `x` and `cutoff`" = !missing(test.func) &&
      is.function(test.func) && length(names(formals(test.func))) == 2L,
    "`cutoff` must be a scalar" = !missing(cutoff) && .isNumericVector(cutoff, 1L),
    "IDs of `grid.ind` must be in IDs of `Y`" = all(grid.ind$ID %in% Y$ID))

  # calculate the indicator - note that this is now a logical
  H <- do.call(test.func, list(grid.ind$TYPE, cutoff))

  ### Getting unbiased estimator of residual variance

  n <- nrow(Y)

  # normalization term
  phi <- switch(phenoType,
                "cont" = as.numeric(crossprod(Y$Residuals)/(n-px)) |> drop(),
                "bin" = 1.0)

  # shift Y to structure of the grid
  ids <- match(grid.ind$ID, Y$ID)
  Y_local <- Y$Residuals[ids]

  SS <- numeric(max(grid.ind$upper) + 1L)
  for (i in seq_len(nrow(grid.ind))) {
    if (H[i]) {
      val <- Y_local[i] / phi
      SS[grid.ind$lower[i]] <- SS[grid.ind$lower[i]] + val
      SS[grid.ind$upper[i] + 1L] <- SS[grid.ind$upper[i] + 1L] - val
    }
  }
  SS <- cumsum(SS)
  head(SS, -1L)
}

#' Calculate (X^T V^{-1} X)^{-1/2} Using Eigen Decomposition
#'
#' @noRd
#' @param X A data.frame object. The covariates. Must include column ID.
#' @param phi.hat A numeric vector. The variance.
#'
#' @return A matrix. (X^T V^{-1} X)^{-1/2}
#'
#' @importFrom stats model.matrix update.formula
#' @include helpful_tests.R
#' @keywords internal
.computeXTXinvsqrt <- function(X, phi.hat) {

  stopifnot(
    "`X` must be a matrix" = !missing(X) && is.matrix(X),
    "`phi.hat` must be a numeric vector" = !missing(phi.hat) &&
      .isNumericVector(phi.hat, nrow(X))
  )

  # calculate (X^T X)^{-1/2} using eigen decomposition
  Xw <- X / sqrt(phi.hat)
  A  <- crossprod(Xw)
  xtvx_eigen <- eigen(A, symmetric = TRUE)

  Q <- xtvx_eigen$vectors
  d <- xtvx_eigen$values

  if (any(xtvx_eigen$values < 1e-16)) {
    d <- {d + abs(d)} / 2.0
    d2 <- 1.0 / sqrt(d)
    d2[abs(d) < 1e-16] <- 0.0
  } else {
    d2 <- 1.0 / sqrt(d)
  }

  Qscaled <- sweep(Q, 2L, d2, `*`)
  tcrossprod(Qscaled, Q)
}

#' Compute Covariance Components on Coarsened Grid
#'
#' @noRd
#' @param y A data.frame object. Contains column ID, Fitted (the fitted values
#'   of the outcome regression), and Residual (the residuals of the outcome
#'   regression).
#' @param X A data.frame object. The covariates. Must include column ID.
#' @param xtx_inv_sqrt A matrix. (X^T V X)^{-1/2}
#' @param phi.hat A numeric vector. The variance.
#' @param grid.ind A data.frame object. Contains the ID, TYPE, and the indices
#'   of the lower and upper grid units of each event record.
#' @param HA A numeric vector. The indicator functions.
#' @param HB A numeric vector. The indicator functions.
#'
#' @return A list containing:
#'   \item{HAHA}{H_A^T V^{-1} H_A}
#'   \item{HAHB}{H_A^T V^{-1} H_B}
#'   \item{HBHB}{H_B^T V^{-1} H_B}
#'   \item{HAX}{H_A^T V^{-1} X (X^T V^{-1} X)^{-1/2}}
#'   \item{HBX}{H_B^T V^{-1} X (X^T V^{-1} X)^{-1/2}}
#'
#' @importFrom Matrix Matrix
#' @importFrom methods as
#' @importFrom stats model.matrix update.formula
#' @keywords internal
.computeCov.Matrix <- function(y, X, xtx_inv_sqrt, phi.hat, grid.ind, HA, HB) {

  stopifnot(
    "`y` must be a data.frame" = !missing(y) && is.data.frame(y) &&
      all(c("ID", "Fitted", "Residuals") %in% colnames(y)),
    "`X` must be a matrix" = !missing(X) && is.matrix(X),
    "`phi.hat` must be a numeric vector" = !missing(phi.hat) &&
      .isNumericVector(phi.hat, nrow(X)),
    "`grid.ind` must be a data.frame" = !missing(grid.ind) &&
      is.data.frame(grid.ind) &&
      all(c("ID", "TYPE", "lower", "upper") %in% colnames(grid.ind)),
    "`HA` must be a logical vector" = !missing(HA) &&
      .isLogicalVector(HA, nrow(grid.ind)),
    "`HB` must be a logical vector" = !missing(HB) &&
      .isLogicalVector(HB, nrow(grid.ind))
  )

  ids <- y$ID

  # Now need H^T V^{-1} X = 1/phi_hat H X and HT V^{-1} H

  # number of bins in coarse grid
  L <- max(grid.ind$upper)

  p <- ncol(X)

  # initialize covariance components matrices
  HAX <- Matrix::Matrix(0.0, nrow = L, ncol = p, sparse = TRUE)
  HBX <- Matrix::Matrix(0.0, nrow = L, ncol = p, sparse = TRUE)
  HAHA <- Matrix::Matrix(0.0, nrow = L, ncol = L, sparse = TRUE)
  HAHB <- Matrix::Matrix(0.0, nrow = L, ncol = L, sparse = TRUE)
  HBHB <- Matrix::Matrix(0.0, nrow = L, ncol = L, sparse = TRUE)

  # unique ID in the event data
  unique_ids <- unique(grid.ind$ID)

  # group the row indices of grid.ind that pertain to each ID
  rows_by_id <- split(seq_len(nrow(grid.ind)), grid.ind$ID)

  for (i in unique_ids) {

    # identify which rows of grid.ind pertain to the case under consideration
    # further limit to only those with H = 1
    rows <- rows_by_id[[as.character(i)]]
    cases_A <- rows[HA[rows]]
    cases_B <- rows[HB[rows]]

    if (length(cases_A) + length(cases_B) > 0L) {
      use <- match(i, ids)
      if (is.na(use)) next
      v <- 1.0 / phi.hat[use]
      # Xvec <- X[use, ]
      Xvec <- as.numeric(X[use, ])
    } else {
      next
    }

    if (length(cases_A) > 0L) {
      # get all grid units spanned by the events of this case
      idx <- unlist(Map(seq, grid.ind$lower[cases_A], grid.ind$upper[cases_A]),
                    use.names = FALSE)

      uA <- Matrix::sparseVector(x = 1.0, i = idx, length = L)

      HAHA <- HAHA + v * tcrossprod(uA)

      HAX <- HAX + Matrix::tcrossprod(as(uA, "sparseMatrix"), Xvec * v)

      if (length(cases_B) > 0L) {
        idxB <- unlist(Map(seq, grid.ind$lower[cases_B], grid.ind$upper[cases_B]),
                       use.names = FALSE)

        uB <- Matrix::sparseVector(x = 1.0, i = as.numeric(idxB), length = L)

        HAHB <- HAHB + v * tcrossprod(uA, uB)
        HBHB <- HBHB + v * tcrossprod(uB)
        HBX <- HBX + Matrix::tcrossprod(as(uB, "sparseMatrix"), Xvec * v)
      }

    } else if (length(cases_B) > 0L) {
      # get all grid units spanned by the events of this case
      idx <- unlist(Map(seq, grid.ind$lower[cases_B], grid.ind$upper[cases_B]),
                    use.names = FALSE)
      uB <- Matrix::sparseVector(x = 1.0, i = idx, length = L)

      HBHB <- HBHB + v * tcrossprod(uB)
      HBX <- HBX + Matrix::tcrossprod(as(uB, "sparseMatrix"), Xvec * v)
    }
  }


  HAHA <- Matrix::forceSymmetric(HAHA, uplo = "U")
  HBHB <- Matrix::forceSymmetric(HBHB, uplo = "U")

  HAX <- HAX %*% xtx_inv_sqrt
  HBX <- HBX %*% xtx_inv_sqrt

  list("HAHA" = HAHA,
       "HAHB" = HAHB,
       "HBHB" = HBHB,
       "HAX" = HAX,
       "HBX" = HBX)
}

#' Compute Cross-Event Covariance Components Using In-Memory Matrices
#'
#' Compute cross-event covariance components between duplications
#' and deletions before covariate adjustment and fragment-length weighting.
#'
#' @param y A data.frame containing subject-level information and IDs.
#' @param phi.hat A numeric vector of variance terms aligned with \code{y}.
#' @param grid.ind A data.frame containing CNV fragment indices
#'   with columns \code{ID}, \code{lower}, and \code{upper}.
#' @param HA.dup,HB.dup Logical vectors identifying duplication
#'   events in groups A and B, respectively.
#' @param HA.del,HB.del Logical vectors identifying deletion
#'   events in groups A and B, respectively.
#'
#' @return A named list of four sparse \eqn{L \times L} matrices
#'   (\code{HAHA}, \code{HAHB}, \code{HBHA}, and \code{HBHB}),
#'   where rows correspond to duplication fragments and columns
#'   correspond to deletion fragments. Zero matrices are returned
#'   if no subjects carry both event types.
#' @noRd
#' @keywords internal
.computeCrossCov.Matrix <- function(
    y, phi.hat, grid.ind,
    HA.dup, HB.dup, HA.del, HB.del
) {

  stopifnot(
    "`HA.dup` must be a logical vector" = !missing(HA.dup) &&
      .isLogicalVector(HA.dup, nrow(grid.ind)),

    "`HB.dup` must be a logical vector" = !missing(HB.dup) &&
      .isLogicalVector(HB.dup, nrow(grid.ind)),

    "`HA.del` must be a logical vector" = !missing(HA.del) &&
      .isLogicalVector(HA.del, nrow(grid.ind)),

    "`HB.del` must be a logical vector" = !missing(HB.del) &&
      .isLogicalVector(HB.del, nrow(grid.ind)),

    "`HB.dup` must be nested within `HA.dup`" =
      all(!HB.dup | HA.dup),

    "`HB.del` must be nested within `HA.del`" =
      all(!HB.del | HA.del)
  )

  ids <- as.character(y$ID)

  # Number of bins in the common coarse grid
  L <- max(grid.ind$upper)

  # Initialize cross-event covariance matrices
  HAHA <- Matrix::Matrix(
    0.0, nrow = L, ncol = L, sparse = TRUE
  )
  HAHB <- Matrix::Matrix(
    0.0, nrow = L, ncol = L, sparse = TRUE
  )
  HBHA <- Matrix::Matrix(
    0.0, nrow = L, ncol = L, sparse = TRUE
  )
  HBHB <- Matrix::Matrix(
    0.0, nrow = L, ncol = L, sparse = TRUE
  )

  # Only subjects with both DUP and DEL events
  unique_ids <- intersect(
    grid.ind$ID[HA.dup],
    grid.ind$ID[HA.del]
  )

  # Group event records by subject ID
  rows_by_id <- split(
    seq_len(nrow(grid.ind)),
    as.character(grid.ind$ID)
  )

  # Construct a sparse fragment indicator vector
  make_u <- function(cases) {

    if (length(cases) == 0L) return(NULL)

    idx <- unlist(
      Map(
        seq,
        grid.ind$lower[cases],
        grid.ind$upper[cases]
      ),
      use.names = FALSE
    )

    idx <- unique(as.integer(idx))

    Matrix::sparseVector(
      x = rep(1.0, length(idx)),
      i = idx,
      length = L
    )
  }

  for (i in as.character(unique_ids)) {

    rows <- rows_by_id[[i]]

    cases_A_dup <- rows[HA.dup[rows]]
    cases_B_dup <- rows[HB.dup[rows]]

    cases_A_del <- rows[HA.del[rows]]
    cases_B_del <- rows[HB.del[rows]]

    use <- match(i, ids)
    if (is.na(use)) next

    v <- 1.0 / phi.hat[use]

    # Construct four sparse indicator vectors
    uA_dup <- make_u(cases_A_dup)
    uB_dup <- make_u(cases_B_dup)

    uA_del <- make_u(cases_A_del)
    uB_del <- make_u(cases_B_del)

    # DUP A x DEL A
    if (!is.null(uA_dup) && !is.null(uA_del)) {
      HAHA <- HAHA +
        v * tcrossprod(uA_dup, uA_del)
    }

    # DUP A x DEL B
    if (!is.null(uA_dup) && !is.null(uB_del)) {
      HAHB <- HAHB +
        v * tcrossprod(uA_dup, uB_del)
    }

    # DUP B x DEL A
    if (!is.null(uB_dup) && !is.null(uA_del)) {
      HBHA <- HBHA +
        v * tcrossprod(uB_dup, uA_del)
    }

    # DUP B x DEL B
    if (!is.null(uB_dup) && !is.null(uB_del)) {
      HBHB <- HBHB +
        v * tcrossprod(uB_dup, uB_del)
    }
  }

  list(
    "HAHA" = HAHA,
    "HAHB" = HAHB,
    "HBHA" = HBHA,
    "HBHB" = HBHB
  )
}


#' Compute Covariance Components on Coarsened Grid, Return FBM
#'
#' @noRd
#' @param y A data.frame object. Contains column ID, Fitted (the fitted values
#'   of the outcome regression), and Residual (the residuals of the outcome
#'   regression).
#' @param X A data.frame object. The covariates. Must include column ID.
#' @param xtx_inv_sqrt A matrix. (X^T V X)^{-1/2}
#' @param phi.hat A numeric vector. The variance.
#' @param grid.ind A data.frame object. Contains the ID, TYPE, and the indices
#'   of the lower and upper grid units of each event record.
#' @param HA A logical vector. The indicator functions.
#' @param HB A logical vector. The indicator functions.
#' @param save_dir A directory path where summary statistics will be saved.
#'
#' @return A list containing FBM objects:
#'   \item{HAHA}{H_A^T V^{-1} H_A}
#'   \item{HAHB}{H_A^T V^{-1} H_B}
#'   \item{HBHB}{H_B^T V^{-1} H_B}
#'   \item{HAX}{H_A^T V^{-1} X (X^T V^{-1} X)^{-1/2}}
#'   \item{HBX}{H_B^T V^{-1} X (X^T V^{-1} X)^{-1/2}}
#'
#' @import bigstatsr
#' @importFrom Matrix Matrix
#' @importFrom stats model.matrix update.formula
#' @keywords internal
.computeCov.FBM <- function(y, X, xtx_inv_sqrt, phi.hat, grid.ind, HA, HB, save_dir) {

  stopifnot(
    "`y` must be a data.frame" = !missing(y) && is.data.frame(y) &&
      all(c("ID", "Fitted", "Residuals") %in% colnames(y)),
    "`X` must be a matrix" = !missing(X) && is.matrix(X),
    "`phi.hat` must be a numeric vector" = !missing(phi.hat) &&
      .isNumericVector(phi.hat, nrow(X)),
    "`grid.ind` must be a data.frame" = !missing(grid.ind) &&
      is.data.frame(grid.ind) &&
      all(c("ID", "TYPE", "lower", "upper") %in% colnames(grid.ind)),
    "`HA` must be an integer vector" = !missing(HA) &&
      .isLogicalVector(HA, nrow(grid.ind)),
    "`HB` must be a integer vector" = !missing(HB) &&
      .isLogicalVector(HB, nrow(grid.ind))
  )

  ids <- y$ID

  # Now need H^T V^{-1} X = 1/phi_hat H X and HT V^{-1} H

  # number of bins in coarse grid
  L <- max(grid.ind$upper)

  p <- ncol(X)

  # initialize covariance components FBM
  HAX <- bigstatsr::FBM(nrow = L, ncol = p,
                        type = "double", init = 0.0,
                        backingfile = file.path(save_dir, "HAX"))
  HBX <- bigstatsr::FBM(nrow = L, ncol = p,
                        type = "double", init = 0.0,
                        backingfile = file.path(save_dir, "HBX"))
  HAHA <- bigstatsr::FBM(nrow = L, ncol = L,
                         type = "double", init = 0.0,
                         backingfile = file.path(save_dir, "HAHA"))
  HAHB <- bigstatsr::FBM(nrow = L, ncol = L,
                         type = "double", init = 0.0,
                         backingfile = file.path(save_dir, "HAHB"))
  HBHB <- bigstatsr::FBM(nrow = L, ncol = L,
                         type = "double", init = 0.0,
                         backingfile = file.path(save_dir, "HBHB"))

  # unique ID in the event data
  unique_ids <- unique(grid.ind$ID)

  # group the row indices of grid.ind that pertain to each ID
  rows_by_id <- split(seq_len(nrow(grid.ind)), grid.ind$ID)

  for (i in unique_ids) {

    # identify which rows of grid.ind pertain to the case under consideration
    # further limit to only those with H = 1
    rows <- rows_by_id[[as.character(i)]]
    cases_A <- rows[HA[rows]]
    cases_B <- rows[HB[rows]]

    if (length(cases_A) + length(cases_B) > 0L) {
      use <- match(i, ids)
      if (is.na(use)) next
      v <- 1.0 / phi.hat[use]
      Xvec <- X[use, , drop = FALSE]
    } else {
      next
    }

    if (length(cases_A) > 0L) {
      # get all grid units spanned by the events of this case
      idx <- unlist(Map(seq, grid.ind$lower[cases_A], grid.ind$upper[cases_A]),
                    use.names = FALSE)

      # update H^T H and H^T X
      HAHA[idx, idx] <- HAHA[idx, idx] + v
      HAX[idx, ] <- HAX[idx, ] +  Xvec[rep(1L, length(idx)), ] * v

      if (length(cases_B) > 0L) {
        idxB <- unlist(Map(seq, grid.ind$lower[cases_B], grid.ind$upper[cases_B]),
                       use.names = FALSE)

        HAHB[idx, idxB] <- HAHB[idx, idxB] + v
        HBHB[idxB, idxB] <- HBHB[idxB, idxB] + v

        HBX[idxB, ] <- HBX[idxB, ] +  Xvec[rep(1L, length(idxB)), ] * v
      }

    } else if (length(cases_B) > 0L) {
      # get all grid units spanned by the events of this case
      idx <- unlist(Map(seq, grid.ind$lower[cases_B], grid.ind$upper[cases_B]),
                    use.names = FALSE)

      # update H^T H and H^T X
      HBHB[idx, idx] <- HBHB[idx, idx] + v
      HBX[idx,] <- HBX[idx, ] +   Xvec[rep(1L, length(idx)), ] * v
    }
  }

  HAHA$save()
  HAHB$save()
  HBHB$save()

  # Apply the covariate adjustment in place using row blocks
  block.size <- 100L

  for (i in seq.int(1L, L, by = block.size)) {
    rows <- i:min(i + block.size - 1L, L)

    HAX[rows, ] <- HAX[rows, , drop = FALSE] %*% xtx_inv_sqrt
    HBX[rows, ] <- HBX[rows, , drop = FALSE] %*% xtx_inv_sqrt
  }

  HAX$save()
  HBX$save()

  list("HAHA" = HAHA,
       "HAHB" = HAHB,
       "HBHB" = HBHB,
       "HAX" = HAX,
       "HBX" = HBX)
}

#' Compute Cross-Event Covariance Components Using File-Backed Matrices
#'
#' Compute cross-event covariance components between duplications
#' and deletions before covariate adjustment and fragment-length weighting.
#'
#' @param y A data.frame containing columns \code{ID},
#'   \code{Fitted}, and \code{Residuals}.
#' @param phi.hat A numeric vector of variance terms aligned with \code{y}.
#' @param grid.ind A data.frame containing CNV fragment indices
#'   with columns \code{ID}, \code{TYPE}, \code{lower}, and \code{upper}.
#' @param HA.dup,HB.dup Logical vectors identifying duplication
#'   events in groups A and B, respectively.
#' @param HA.del,HB.del Logical vectors identifying deletion
#'   events in groups A and B, respectively.
#' @param save_dir A directory path for storing file-backed matrices
#'   and their associated metadata files.
#'
#' @return A named list of four \eqn{L \times L} file-backed matrices
#'   (\code{HAHA}, \code{HAHB}, \code{HBHA}, and \code{HBHB}),
#'   where rows correspond to duplication fragments and columns
#'   correspond to deletion fragments. Zero matrices are returned
#'   if no subjects carry both event types.
#' @noRd
#' @keywords internal
.computeCrossCov.FBM <- function(
    y, phi.hat, grid.ind,
    HA.dup, HB.dup, HA.del, HB.del,
    save_dir
) {

  stopifnot(
    "`y` must be a data.frame" = !missing(y) &&
      is.data.frame(y) &&
      all(c("ID", "Fitted", "Residuals") %in% colnames(y)),

    "`phi.hat` must be a numeric vector" = !missing(phi.hat) &&
      .isNumericVector(phi.hat, nrow(y)),

    "`grid.ind` must be a data.frame" = !missing(grid.ind) &&
      is.data.frame(grid.ind) &&
      all(c("ID", "TYPE", "lower", "upper") %in% colnames(grid.ind)),

    "`HA.dup` must be a logical vector" = !missing(HA.dup) &&
      .isLogicalVector(HA.dup, nrow(grid.ind)),

    "`HB.dup` must be a logical vector" = !missing(HB.dup) &&
      .isLogicalVector(HB.dup, nrow(grid.ind)),

    "`HA.del` must be a logical vector" = !missing(HA.del) &&
      .isLogicalVector(HA.del, nrow(grid.ind)),

    "`HB.del` must be a logical vector" = !missing(HB.del) &&
      .isLogicalVector(HB.del, nrow(grid.ind)),

    "`HB.dup` must be nested within `HA.dup`" =
      all(!HB.dup | HA.dup),

    "`HB.del` must be nested within `HA.del`" =
      all(!HB.del | HA.del),

    "`save_dir` must be provided" = !missing(save_dir) &&
      !is.null(save_dir)
  )

  dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)

  ids <- y$ID

  # Number of bins in the common coarse grid
  L <- max(grid.ind$upper)

  # Initialize cross-event covariance components
  HAHA <- bigstatsr::FBM(
    nrow = L, ncol = L,
    type = "double", init = 0.0,
    backingfile = file.path(save_dir, "HAHA")
  )

  HAHB <- bigstatsr::FBM(
    nrow = L, ncol = L,
    type = "double", init = 0.0,
    backingfile = file.path(save_dir, "HAHB")
  )

  HBHA <- bigstatsr::FBM(
    nrow = L, ncol = L,
    type = "double", init = 0.0,
    backingfile = file.path(save_dir, "HBHA")
  )

  HBHB <- bigstatsr::FBM(
    nrow = L, ncol = L,
    type = "double", init = 0.0,
    backingfile = file.path(save_dir, "HBHB")
  )

  # Only subjects with both DUP and DEL events
  unique_ids <- intersect(
    grid.ind$ID[HA.dup],
    grid.ind$ID[HA.del]
  )

  # Group the row indices of grid.ind by ID
  rows_by_id <- split(
    seq_len(nrow(grid.ind)),
    as.character(grid.ind$ID)
  )

  # Get all grid units spanned by the selected events
  get_idx <- function(cases) {

    if (length(cases) == 0L) return(integer(0))

    unique(unlist(
      Map(seq,
          grid.ind$lower[cases],
          grid.ind$upper[cases]),
      use.names = FALSE
    ))
  }

  for (i in as.character(unique_ids)) {

    rows <- rows_by_id[[i]]

    cases_A_dup <- rows[HA.dup[rows]]
    cases_B_dup <- rows[HB.dup[rows]]

    cases_A_del <- rows[HA.del[rows]]
    cases_B_del <- rows[HB.del[rows]]

    use <- match(i, ids)
    if (is.na(use)) next

    v <- 1.0 / phi.hat[use]

    # Grid indices for the four dosage indicators
    idxA_dup <- get_idx(cases_A_dup)
    idxB_dup <- get_idx(cases_B_dup)

    idxA_del <- get_idx(cases_A_del)
    idxB_del <- get_idx(cases_B_del)

    # DUP A x DEL A
    if (length(idxA_dup) > 0L && length(idxA_del) > 0L) {
      HAHA[idxA_dup, idxA_del] <-
        HAHA[idxA_dup, idxA_del] + v
    }

    # DUP A x DEL B
    if (length(idxA_dup) > 0L && length(idxB_del) > 0L) {
      HAHB[idxA_dup, idxB_del] <-
        HAHB[idxA_dup, idxB_del] + v
    }

    # DUP B x DEL A
    if (length(idxB_dup) > 0L && length(idxA_del) > 0L) {
      HBHA[idxB_dup, idxA_del] <-
        HBHA[idxB_dup, idxA_del] + v
    }

    # DUP B x DEL B
    if (length(idxB_dup) > 0L && length(idxB_del) > 0L) {
      HBHB[idxB_dup, idxB_del] <-
        HBHB[idxB_dup, idxB_del] + v
    }
  }

  HAHA$save()
  HAHB$save()
  HBHA$save()
  HBHB$save()

  list(
    "HAHA" = HAHA,
    "HAHB" = HAHB,
    "HBHA" = HBHA,
    "HBHB" = HBHB
  )
}

#' Compute Cross-Event Covariance Components
#'
#' Define duplication and deletion dosage indicators and null-model
#' weights, then compute cross-event covariance components using
#' in-memory or file-backed matrices.
#'
#' @param M A data.frame containing CNV events mapped to the
#'   study-specific genomic fragment grid.
#' @param cutoff.dup,cutoff.del Numeric scalars specifying the
#'   copy number thresholds for duplications and deletions, respectively.
#' @param y A data.frame containing columns \code{ID},
#'   \code{Fitted}, and \code{Residuals}.
#' @param X The covariate design matrix.
#' @param phenoType A character string specifying the phenotype type:
#'   \code{"bin"} or \code{"cont"}.
#' @param use.big.memory A logical indicating whether to use
#'   file-backed matrices.
#' @param save_dir A directory path for storing file-backed matrices.
#'   Required when \code{use.big.memory = TRUE}.
#'
#' @return A named list of four \eqn{L \times L} cross-event
#'   covariance components (\code{HAHA}, \code{HAHB},
#'   \code{HBHA}, and \code{HBHB}) before covariate adjustment
#'   and fragment-length weighting, with duplication fragments
#'   as rows and deletion fragments as columns.
#' @noRd
.computeCrossCov <- function(
    M, cutoff.dup, cutoff.del,
    y, X, phenoType = c("bin", "cont"),
    use.big.memory, save_dir
) {

  phenoType <- match.arg(phenoType)

  # Same threshold functions as .subscoreProcedure()
  func.dup <- function(x, cutoff) {
    x > cutoff + 1e-8
  }

  func.del <- function(x, cutoff) {
    x < cutoff - 1e-8
  }

  # Four logical indicator vectors
  HA.dup <- func.dup(M$TYPE, cutoff.dup)
  HB.dup <- func.dup(M$TYPE, cutoff.dup + 1.0)

  HA.del <- func.del(M$TYPE, cutoff.del)
  HB.del <- func.del(M$TYPE, cutoff.del - 1.0)

  # Same null-model weights as .subscoreProcedure()
  n <- nrow(y)
  px <- qr(X)$rank

  phi.hat <- switch(
    phenoType,
    "cont" = rep(
      as.numeric(crossprod(y$Residuals) / (n - px)),
      n
    ),
    "bin" = 1.0 / (y$Fitted * (1.0 - y$Fitted))
  )

  if (use.big.memory) {

    .computeCrossCov.FBM(
      y, phi.hat, M,
      HA.dup, HB.dup,
      HA.del, HB.del,
      save_dir = save_dir
    )

  } else {

    .computeCrossCov.Matrix(
      y, phi.hat, M,
      HA.dup, HB.dup,
      HA.del, HB.del
    )

  }
}

#' Compute Event-Specific Covariance Components
#'
#' Compute variance-covariance and covariate-adjustment matrix
#' components for a single CNV event type on the study-specific
#' genomic fragment grid.
#'
#' @param y A data.frame containing columns \code{ID},
#'   \code{Fitted}, and \code{Residuals}.
#' @param X The covariate design matrix.
#' @param phi.hat A numeric vector of variance terms aligned with \code{y}.
#' @param grid.ind A data.frame containing CNV fragment indices
#'   with columns \code{ID}, \code{TYPE}, \code{lower}, and \code{upper}.
#' @param HA,HB Logical vectors identifying CNV events in groups
#'   A and B, respectively.
#' @param use.big.memory A logical indicating whether to use
#'   file-backed matrices.
#' @param save_dir A directory path for storing file-backed matrices.
#'   Required when \code{use.big.memory = TRUE}.
#'
#' @return A named list containing five matrix components:
#'   \describe{
#'     \item{HAHA}{\eqn{H_A^T \Sigma^{-1} H_A}.}
#'     \item{HAHB}{\eqn{H_A^T \Sigma^{-1} H_B}.}
#'     \item{HBHB}{\eqn{H_B^T \Sigma^{-1} H_B}.}
#'     \item{HAX}{\eqn{H_A^T \Sigma^{-1} X
#'       (X^T \Sigma^{-1} X)^{-1/2}}.}
#'     \item{HBX}{\eqn{H_B^T \Sigma^{-1} X
#'       (X^T \Sigma^{-1} X)^{-1/2}}.}
#'   }
#'   The first three components have dimensions \eqn{L \times L},
#'   and the remaining two have dimensions \eqn{L \times p},
#'   where \eqn{L} is the number of fragments and \eqn{p} is
#'   the number of columns in \eqn{X}.
#'
#' @import bigstatsr
#' @importFrom Matrix Matrix
#' @importFrom stats model.matrix update.formula
#' @noRd
.computeCov <- function(y, X, phi.hat, grid.ind, HA, HB, use.big.memory, save_dir) {

  stopifnot(
    "`y` must be a data.frame" = !missing(y) && is.data.frame(y) &&
      all(c("ID", "Fitted", "Residuals") %in% colnames(y)),
    "`X` must be a matrix" = !missing(X) && is.matrix(X),
    "`phi.hat` must be a numeric vector" = !missing(phi.hat) &&
      .isNumericVector(phi.hat, nrow(X)),
    "`grid.ind` must be a data.frame" = !missing(grid.ind) &&
      is.data.frame(grid.ind) &&
      all(c("ID", "TYPE", "lower", "upper") %in% colnames(grid.ind)),
    "`HA` must be an logical vector" = !missing(HA) &&
      .isLogicalVector(HA, nrow(grid.ind)),
    "`HB` must be an logical vector" = !missing(HB) &&
      .isLogicalVector(HB, nrow(grid.ind)),
    "`use.big.memory` must be a logical" = !missing(use.big.memory) &&
      .isLogicalVector(use.big.memory, 1L)
  )

  xtx_inv_sqrt <- .computeXTXinvsqrt(X, phi.hat)

  if (use.big.memory) {
    .computeCov.FBM(y, X, xtx_inv_sqrt, phi.hat, grid.ind, HA, HB, save_dir)
  } else{
    .computeCov.Matrix(y, X, xtx_inv_sqrt, phi.hat, grid.ind, HA, HB)
  }
}

#' Compute Event-Specific Summary Statistics
#'
#' Compute score statistics, covariance components, and
#' covariate-adjustment components for a single CNV event type.
#'
#' @param L A numeric vector of study-specific grid boundaries.
#' @param M A data.frame containing CNV fragment indices
#'   with columns \code{ID}, \code{TYPE}, \code{lower}, and \code{upper}.
#' @param cutoff A numeric scalar specifying the copy number
#'   threshold for the selected CNV event type.
#' @param y A data.frame containing columns \code{ID},
#'   \code{Fitted}, and \code{Residuals}.
#' @param X The covariate design matrix.
#' @param phenoType A character string specifying the phenotype type:
#'   \code{"bin"} or \code{"cont"}.
#' @param event A character string specifying the CNV event type:
#'   \code{"dup"} or \code{"del"}.
#' @param use.big.memory A logical indicating whether to use
#'   file-backed matrices.
#' @param save_dir A directory path for storing file-backed matrices.
#'   Required when \code{use.big.memory = TRUE}.
#'
#' @return A named list containing:
#'   \describe{
#'     \item{grid}{The study-specific grid boundaries.}
#'     \item{SSA, SSB}{Score vectors for groups A and B.}
#'     \item{HAHA, HAHB, HBHB}{Covariance matrix components.}
#'     \item{HAX, HBX}{Covariate-adjustment matrix components.}
#'   }
#'   All components are computed before fragment-length weighting.
#' @noRd
.subscoreProcedure <- function(L, M, cutoff,
                               y, X, phenoType = c("bin", "cont"),
                               event = c("dup","del"),
                               use.big.memory, save_dir) {

  phenoType <- match.arg(phenoType)
  event <- match.arg(event)

  stopifnot(
    #"`cnvData` must be a data.frame" = !missing(cnvData) && .isCNV(cnvData),
    "`cutoff` must be a scalar" = !missing(cutoff) && .isNumericVector(cutoff, 1L),
    "`y` must be a data.frame" = !missing(y) && is.data.frame(y) &&
      all(c("ID", "Fitted", "Residuals") %in% colnames(y)),
    "`X` must be a matrix" = !missing(X) && is.matrix(X),
    "`use.big.memory` must be a logical" = !missing(use.big.memory) &&
      .isLogicalVector(use.big.memory, 1L)
  )

  # switch function and cutoff for SSB based on dup or del
  func <- switch(event,
                 "dup" = function(x, cutoff) { x > {cutoff + 1e-8} },
                 "del" = function(x, cutoff) { x < {cutoff - 1e-8} })

  cutoff2 <- switch(event,
                    "dup" = cutoff + 1.0,
                    "del" = cutoff - 1.0)

  # calculate score
  #px <- ncol(X)

  px <- qr(X)$rank # wrap as if else, if binary set as 1, if continuous, try catch qr (default as ncol)

  result <- list()
  result[["grid"]] <- L
  result[["SSA"]] <- .computeSS(y, M, func, cutoff, px, phenoType)
  result[["SSB"]] <- .computeSS(y, M, func, cutoff2, px, phenoType)

  # Compute H outside the loop -- note that HA and HB are now Logical
  HA <- do.call(func, list(M$TYPE, cutoff))
  HB <- do.call(func, list(M$TYPE, cutoff2))

  n <- nrow(y)

  phi.hat <- switch(phenoType,
                    "cont" = rep(as.numeric(crossprod(y$Residuals) / {n - px})|> drop(), nrow(y)),
                    "bin" = 1.0 / {y$Fitted * {1.0 - y$Fitted}})

  Convfun <- .computeCov(y, X, phi.hat, M, HA, HB,
                         use.big.memory = use.big.memory, save_dir)

  c(result, Convfun)

}

#' Compute Within-Study CNV Summary Statistics
#'
#' Define a common study-specific fragment grid and compute
#' event-specific and cross-event summary statistics for
#' the available CNV event types.
#'
#' @param cnvData A data.frame containing CNV event records.
#' @param cutoff.dup,cutoff.del Numeric scalars specifying the
#'   copy number thresholds for duplications and deletions, respectively.
#' @param y A data.frame containing columns \code{ID},
#'   \code{Fitted}, and \code{Residuals}.
#' @param X The covariate design matrix.
#' @param phenoType A character string specifying the phenotype type:
#'   \code{"bin"} or \code{"cont"}.
#' @param use.big.memory A logical indicating whether to use
#'   file-backed matrices.
#' @param save_dir.dup,save_dir.del,save_dir.dupdel Directory paths
#'   for storing file-backed matrices for duplication, deletion,
#'   and cross-event components, respectively.
#'
#' @return A named list containing the available components:
#'   \describe{
#'     \item{DUP}{Duplication-specific summary statistics.}
#'     \item{DEL}{Deletion-specific summary statistics.}
#'     \item{DUPDEL}{Cross-event covariance components,
#'       included only when both event types are present.}
#'   }
#' @noRd
.scoreProcedure <- function(cnvData, cutoff.dup, cutoff.del,
                            y, X, phenoType = c("bin", "cont"),
                            use.big.memory,
                            save_dir.dup, save_dir.del, save_dir.dupdel) {

  phenoType <- match.arg(phenoType)

  for (cutoff in list(cutoff.dup, cutoff.del)) {
    if (!is.numeric(cutoff) ||
        length(cutoff) != 1L ||
        is.na(cutoff) ||
        !is.finite(cutoff)) {
      stop("`cutoff` must be a scalar finite numeric value.",
           call. = FALSE)
    }
  }
  # Identify event types using the same cutoff rules
  # as .subscoreProcedure()
  has_dup <- any(cnvData$TYPE > cutoff.dup + 1e-8)
  has_del <- any(cnvData$TYPE < cutoff.del - 1e-8)

  if (!has_dup && !has_del) {
    stop("No DEL or DUP events satisfy the specified cutoffs.",
         call. = FALSE)
  }

  # Preserve the original common grid definition
  L <- .defineGrid(cnvData)
  M <- .matchGrid(cnvData, L)

  res <- list()

  if (has_dup) {
    res$DUP <- .subscoreProcedure(
      L, M, cutoff.dup,
      y, X, phenoType,
      event = "dup",
      use.big.memory = use.big.memory,
      save_dir = save_dir.dup
    )
  }

  if (has_del) {
    res$DEL <- .subscoreProcedure(
      L, M, cutoff.del,
      y, X, phenoType,
      event = "del",
      use.big.memory = use.big.memory,
      save_dir = save_dir.del
    )
  }

  # NEW: Cross-event covariance components
  if (has_dup && has_del) {
    res$DUPDEL <- .computeCrossCov(
      M = M,
      cutoff.dup = cutoff.dup,
      cutoff.del = cutoff.del,
      y = y,
      X = X,
      phenoType = phenoType,
      use.big.memory = use.big.memory,
      save_dir = save_dir.dupdel
    )
  }

  res
}


#' Compute Test statistics
#'
#' @noRd
#' @param score Score statistic vector, SSA or SSB.
#' @param grid A vector of the grid boundaries.
#'
#' @return A scaler.
#' @keywords internal
.computeTS <- function(score, grid) {
  stopifnot(
    "`score` must be a numeric vector with length of `grid`" =
      !missing(score) &&.isNumericVector(score, (length(grid)-1)),
    "`grid` must be a numeric vector" =
      !missing(grid) && .isNumericVector(grid) && length(grid) > 1L)

  crossprod(score * diff(grid), score) |> drop()
}

#' Save Chromosome-Specific Summary Statistics
#'
#' Save event-specific or cross-event summary statistics
#' in the appropriate storage format.
#'
#' @param stats A list of summary statistics for a single chromosome
#'   and event type or cross-event covariance components.
#' @param use.big.memory A logical indicating whether the matrix
#'   components are stored as file-backed matrices.
#' @param save_dir A directory path for storing summary statistics.
#'   Required when \code{use.big.memory = TRUE}.
#' @param cross.event A logical indicating whether \code{stats}
#'   contains cross-event covariance components.
#'
#' @details
#' For in-memory summary statistics, the entire list is saved as
#' \code{SS.rds} if \code{save_dir} is provided.
#' For file-backed summary statistics, non-FBM components, if present,
#' are saved as \code{wo_FBM.rds}. The FBM components are saved
#' during their construction.
#'
#' @return Invisible \code{NULL}.
#' @noRd
.save_chr_stats <- function(stats, use.big.memory = FALSE, save_dir = NULL,
                            cross.event = FALSE) {

  if (cross.event) {
    fbm_names <- c("HAHA", "HAHB", "HBHA", "HBHB")
    rds_names <- character(0)
  } else {
    fbm_names <- c("HAHA", "HAHB", "HBHB", "HAX", "HBX")
    rds_names <- c("grid", "SSA", "SSB")
  }

  if (use.big.memory) {
    # Case 1: big.memory = TRUE, require save_dir
    stopifnot(!is.null(save_dir))
    dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)

    # Save FBM metadata using consistent component names
    for (nm in fbm_names) {

      stopifnot(inherits(stats[[nm]], "FBM"))

      saveRDS(
        stats[[nm]],
        file.path(save_dir, paste0(nm, ".rds"))
      )
    }

    # Save small objects together
    small_stats <- stats[rds_names]

    if (length(small_stats) > 0L) {
      saveRDS(small_stats, file.path(save_dir, "wo_FBM.rds"))
    }

    message("Summary statistics (using big memory) saved to: ",
            normalizePath(save_dir))

  } else {
    # Case 2: big.memory = FALSE
    if (!is.null(save_dir)) {
      dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)

      # Save the whole list in one .rds
      saveRDS(stats, file.path(save_dir, "SS.rds"))

      message("Summary statistics saved to: ",
              normalizePath(save_dir))
    } else {
      message("No save_dir provided, summary statistics not saved")
    }
  }

  invisible(NULL)
}

#' Generate Chromosome-Specific Summary Statistics at a Worker Site
#'
#' Fit the null phenotype model and compute event-specific and
#' cross-event summary statistics for each selected chromosome.
#'
#' @param cnvData A data.frame containing CNV event records.
#' @param phenoData A data.frame containing phenotype data.
#' @param cutoff.dup,cutoff.del Numeric scalars specifying the
#'   copy number thresholds for duplications and deletions, respectively.
#' @param formula A formula specifying the null phenotype model.
#' @param covData A data.frame containing covariates and subject IDs.
#' @param phenoType A character string specifying the phenotype type:
#'   \code{"bin"} or \code{"cont"}.
#' @param chr A vector of chromosome numbers or \code{"all"} to
#'   process all chromosomes present in \code{cnvData}.
#' @param use.big.memory A logical indicating whether to use
#'   file-backed matrices.
#' @param save_dir A directory path for storing summary statistics.
#'   Required when \code{use.big.memory = TRUE}.
#'
#' @return A named list indexed by chromosome (e.g., \code{chr1}).
#'   Each chromosome contains the available components:
#'   \describe{
#'     \item{DUP}{Duplication-specific summary statistics.}
#'     \item{DEL}{Deletion-specific summary statistics.}
#'     \item{DUPDEL}{Cross-event covariance components,
#'       included only when both event types are present.}
#'   }
#' @noRd
.CONCUR_worker <- function(cnvData, phenoData, cutoff.dup, cutoff.del,
                          formula, covData, phenoType = c("bin", "cont"),
                          chr = "all", use.big.memory = FALSE, save_dir = NULL) {
  phenoType <- match.arg(phenoType)

  class(cnvData) <- c(class(cnvData), "cnvData")

  phenoData <- phenoData[order(phenoData$ID), ]
  covData <- covData[order(covData$ID), ]


  chr_in_data <- sort(unique(cnvData$CHR))

  if (is.character(chr) && length(chr) == 1L &&
      !is.na(chr) && chr == "all") {

    chr <- chr_in_data

  } else {

    if (!is.numeric(chr) || length(chr) == 0L ||
        anyNA(chr) || any(chr != floor(chr))) {
      stop("`chr` must be 'all' or a vector of chromosome numbers.",
           call. = FALSE)
    }

    missing_chr <- setdiff(chr, chr_in_data)

    if (length(missing_chr) > 0L) {
      stop(
        "Chromosome(s) not present in `cnvData`: ",
        paste(missing_chr, collapse = ", "),
        call. = FALSE
      )
    }

    chr <- sort(unique(chr))
  }

  # fit phenotype model
  y.star <- .getYstar(covData, phenoData, formula, phenoType)

  # removing response variable as model.matrix expects it and we don't need it
  formula <- stats::update.formula(formula, NULL ~ .)

  # keeping IDs to ensure that we can match across cov/cnv datasets
  ids <- covData[order(covData$ID),]$ID

  # covariates of model with rownames set as original ID values
  X <- stats::model.matrix(formula, covData[order(covData$ID),])

  # assign ID back to X matrix
  rownames(X) <- ids

  res <- list()

  for (ch in chr) {
    chr_name <- paste0("chr", ch)
    # generate a directory for each chromosome to store SS
    chr_dir <- if (!is.null(save_dir)) file.path(save_dir, chr_name) else NULL

    chr_dir.dup <- if (!is.null(chr_dir)) file.path(chr_dir, "DUP") else NULL

    chr_dir.del <- if (!is.null(chr_dir)) file.path(chr_dir, "DEL") else NULL

    # Directory for cross-event covariance components
    chr_dir.dupdel <- if (!is.null(chr_dir)) file.path(chr_dir, "DUPDEL") else NULL

    if (!is.null(chr_dir)){
      dir.create(chr_dir, recursive = TRUE, showWarnings = FALSE)
    }

    cnv_subset <- cnvData[cnvData$CHR == ch, ]
    cnv_subset <- cnv_subset[order(cnv_subset$ID, cnv_subset$BP1), ]

    chr_stats <- .scoreProcedure(cnv_subset,
                                 cutoff.dup,
                                 cutoff.del,
                                 y.star, X,
                                 phenoType,
                                 use.big.memory = use.big.memory,
                                 save_dir.dup = chr_dir.dup,
                                 save_dir.del = chr_dir.del,
                                 save_dir.dupdel = chr_dir.dupdel)

    if (!is.null(chr_stats$DUP)) {
      .save_chr_stats(chr_stats$DUP, use.big.memory, chr_dir.dup)
    }

    if (!is.null(chr_stats$DEL)) {
      .save_chr_stats(chr_stats$DEL, use.big.memory, chr_dir.del)
    }

    if (!is.null(chr_stats$DUPDEL)) {
      .save_chr_stats(chr_stats$DUPDEL, use.big.memory,
                      chr_dir.dupdel, cross.event = TRUE)
    }

    res[[chr_name]] <- chr_stats
  }

  res

}

#' Combine Deletion and Duplication Covariance Components
#'
#' Combine within-event and cross-event covariance components
#' into joint covariance blocks using in-memory or file-backed matrices.
#'
#' @param del,dup Lists of deletion- and duplication-specific
#'   covariance components defined on the same fragment grid.
#' @param dupdel A list of cross-event covariance components
#'   with duplication fragments as rows and deletion fragments as columns.
#' @param chunk_size An integer specifying the block size for
#'   copying file-backed matrix components.
#'
#' @return A named list of three \eqn{2L \times 2L} matrices
#'   (\code{HAHA}, \code{HAHB}, and \code{HBHB}), with deletion
#'   fragments followed by duplication fragments, where \eqn{L}
#'   is the number of genomic fragments.
#' @noRd
.phiDELDUP <- function(del, dup, dupdel,
                       chunk_size = 100L) {

  stopifnot(
    identical(del$grid, dup$grid),
    !is.null(dupdel),
    all(c("HAHA", "HAHB", "HBHA", "HBHB") %in%
          names(dupdel))
  )

  L <- nrow(del$HAHA)

  if (inherits(del$HAHA, "FBM")) {

    copy_block <- function(target, source,
                           row_offset, col_offset,
                           transpose = FALSE) {

      for (i in seq.int(1L, L, by = chunk_size)) {

        rows <- i:min(i + chunk_size - 1L, L)

        for (j in seq.int(1L, L, by = chunk_size)) {

          cols <- j:min(j + chunk_size - 1L, L)

          block <- source[rows, cols, drop = FALSE]

          if (transpose) {
            target[row_offset + cols,
                   col_offset + rows] <- t(block)
          } else {
            target[row_offset + rows,
                   col_offset + cols] <- block
          }
        }
      }

      invisible(NULL)
    }

    upper_cross <- c(
      "HAHA" = "HAHA",
      "HAHB" = "HBHA",
      "HBHB" = "HBHB"
    )

    phi <- list()

    for (el in c("HAHA", "HAHB", "HBHB")) {

      FBM_Combined <- bigstatsr::FBM(
        nrow = 2L * L,
        ncol = 2L * L,
        type = "double",
        init = 0.0,
        backingfile = tempfile(
          paste0(el, "_combined"),
          tmpdir = tempdir()
        )
      )

      # Upper-left: DEL x DEL
      copy_block(
        FBM_Combined, del[[el]],
        row_offset = 0L,
        col_offset = 0L
      )

      # Lower-right: DUP x DUP
      copy_block(
        FBM_Combined, dup[[el]],
        row_offset = L,
        col_offset = L
      )

      # Lower-left: DUP x DEL
      copy_block(
        FBM_Combined, dupdel[[el]],
        row_offset = L,
        col_offset = 0L
      )

      # Upper-right: DEL x DUP
      copy_block(
        FBM_Combined,
        dupdel[[upper_cross[[el]]]],
        row_offset = 0L,
        col_offset = L,
        transpose = TRUE
      )

      phi[[el]] <- FBM_Combined
    }

  } else {

    phi <- list(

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
  }

  phi
}

#' Construct the Worker-Site Covariance Matrix Using File-Backed Matrices
#'
#' Identify active covariance components, apply fragment-length
#' weighting, and assemble the final covariance matrix in blocks.
#'
#' @param blocks A list of file-backed covariance components
#'   (\code{HAHA}, \code{HAHB}, and \code{HBHB}).
#' @param grid A numeric vector of study-specific grid boundaries.
#' @param chunk_size An integer specifying the block size for
#'   processing file-backed matrices.
#'
#' @return A symmetric file-backed covariance matrix with
#'   fragment-length weighting applied and inactive rows and
#'   columns removed.
#' @noRd
.combineBlocksWorkerFBM <- function(blocks, grid,
                                    chunk_size = 100L) {

  L <- nrow(blocks$HAHA)

  base_w <- sqrt(diff(grid))

  if (L %% length(base_w) != 0L) {
    stop("Covariance dimensions are incompatible with grid.")
  }

  w <- rep(base_w, times = L / length(base_w))

  stopifnot(
    all(vapply(
      blocks[c("HAHA", "HAHB", "HBHB")],
      function(x) {
        identical(as.integer(dim(x)), c(L, L))
      },
      logical(1)
    ))
  )

  active_A <- rep(FALSE, L)
  active_B <- rep(FALSE, L)

  # Identify nonzero columns of HAHA, HAHB, HBHB
  # and nonzero rows of HAHB.
  for (j in seq.int(1L, L, by = chunk_size)) {
    cols <- j:min(j + chunk_size - 1L, L)

    for (i in seq.int(1L, L, by = chunk_size)) {
      rows <- i:min(i + chunk_size - 1L, L)

      AA <- blocks$HAHA[rows, cols, drop = FALSE]
      AB <- blocks$HAHB[rows, cols, drop = FALSE]
      BB <- blocks$HBHB[rows, cols, drop = FALSE]

      active_A[cols] <- active_A[cols] |
        colSums(abs(AA) > 1e-15) > 0

      active_A[rows] <- active_A[rows] |
        rowSums(abs(AB) > 1e-15) > 0

      active_B[cols] <- active_B[cols] |
        colSums(abs(AB) > 1e-15) > 0 |
        colSums(abs(BB) > 1e-15) > 0
    }
  }

  idx_A <- which(active_A)
  idx_B <- which(active_B)

  nA <- length(idx_A)
  nB <- length(idx_B)
  n <- nA + nB

  if (n == 0L) {
    stop("All covariance components are zero.",
         call. = FALSE)
  }

  Phi <- bigstatsr::FBM(
    nrow = n,
    ncol = n,
    type = "double",
    init = 0
  )

  copy_block <- function(source, row_idx, col_idx,
                         row_offset, col_offset,
                         transpose = FALSE) {

    if (!length(row_idx) || !length(col_idx)) {
      return(invisible(NULL))
    }

    for (i in seq.int(1L, length(row_idx),
                      by = chunk_size)) {

      ir <- i:min(i + chunk_size - 1L, length(row_idx))
      rr <- row_idx[ir]

      for (j in seq.int(1L, length(col_idx),
                        by = chunk_size)) {

        jc <- j:min(j + chunk_size - 1L, length(col_idx))
        cc <- col_idx[jc]

        block <- source[rr, cc, drop = FALSE]
        block <- sweep(block, 1L, w[rr], `*`)
        block <- sweep(block, 2L, w[cc], `*`)

        if (transpose) {
          Phi[col_offset + jc, row_offset + ir] <-
            t(block)
        } else {
          Phi[row_offset + ir, col_offset + jc] <-
            block
        }
      }
    }

    invisible(NULL)
  }

  copy_block(blocks$HAHA, idx_A, idx_A, 0L, 0L)
  copy_block(blocks$HAHB, idx_A, idx_B, 0L, nA)
  copy_block(blocks$HAHB, idx_A, idx_B, 0L, nA,
             transpose = TRUE)
  copy_block(blocks$HBHB, idx_B, idx_B, nA, nA)

  Phi
}

.adjustWorkerCov <- function(phi, HAX, HBX) {

  phi$HAHA <- phi$HAHA -
    Matrix::tcrossprod(HAX)

  phi$HAHB <- phi$HAHB -
    Matrix::tcrossprod(HAX, HBX)

  phi$HBHB <- phi$HBHB -
    Matrix::tcrossprod(HBX)

  phi
}

.adjustWorkerCov.FBM <- function(phi, HAX, HBX,
                                 chunk_size = 100L) {

  L <- nrow(phi$HAHA)

  stopifnot(
    nrow(HAX) == L,
    nrow(HBX) == L,
    ncol(HAX) == ncol(HBX)
  )

  adjust_block <- function(source, HX1, HX2, nm) {

    adjusted <- bigstatsr::FBM(
      nrow = L,
      ncol = L,
      type = "double",
      init = 0.0,
      backingfile = tempfile(
        pattern = paste0(nm, "_adjusted_"),
        tmpdir = tempdir()
      )
    )

    for (i in seq.int(1L, L, by = chunk_size)) {

      rows <- i:min(i + chunk_size - 1L, L)
      X1 <- HX1[rows, , drop = FALSE]

      for (j in seq.int(1L, L, by = chunk_size)) {

        cols <- j:min(j + chunk_size - 1L, L)
        X2 <- HX2[cols, , drop = FALSE]

        adjusted[rows, cols] <-
          source[rows, cols, drop = FALSE] -
          tcrossprod(X1, X2)
      }
    }

    adjusted
  }

  list(
    "HAHA" = adjust_block(phi$HAHA, HAX, HAX, "HAHA"),
    "HAHB" = adjust_block(phi$HAHB, HAX, HBX, "HAHB"),
    "HBHB" = adjust_block(phi$HBHB, HBX, HBX, "HBHB")
  )
}

.calc_pvalue <- function(ts, ss) {

  has_del <- !is.null(ss$DEL)
  has_dup <- !is.null(ss$DUP)

  if (!has_del && !has_dup) {
    stop("No DEL or DUP summary statistics available.",
         call. = FALSE)
  }

  # Combine event-specific covariance components
  if (has_del && has_dup) {

    stopifnot(identical(ss$DEL$grid, ss$DUP$grid))

    if (is.null(ss$DUPDEL)) {
      stop(
        "Cross-event covariance components (DUPDEL) are missing.",
        call. = FALSE
      )
    }

    phi <- .phiDELDUP(
      ss$DEL,
      ss$DUP,
      ss$DUPDEL
    )

    # Same ordering as .phiDELDUP(): DEL, then DUP
    if (inherits(phi$HAHA, "FBM")) {

      HAX <- rbind(
        ss$DEL$HAX[, , drop = FALSE],
        ss$DUP$HAX[, , drop = FALSE]
      )

      HBX <- rbind(
        ss$DEL$HBX[, , drop = FALSE],
        ss$DUP$HBX[, , drop = FALSE]
      )

    } else {

      HAX <- rbind(ss$DEL$HAX, ss$DUP$HAX)
      HBX <- rbind(ss$DEL$HBX, ss$DUP$HBX)
    }

  } else if (has_del) {

    phi <- ss$DEL
    HAX <- ss$DEL$HAX
    HBX <- ss$DEL$HBX

  } else {

    phi <- ss$DUP
    HAX <- ss$DUP$HAX
    HBX <- ss$DUP$HBX
  }

  grid <- if (has_del) ss$DEL$grid else ss$DUP$grid

  if (inherits(phi$HAHA, "FBM")) {

    # Chunked covariate adjustment
    phi <- .adjustWorkerCov.FBM(phi, HAX, HBX)

    # Assemble and length-weight covariance matrix
    Phi <- .combineBlocksWorkerFBM(phi, grid)

  } else {

    # Covariate adjustment
    phi <- .adjustWorkerCov(phi, HAX, HBX)

    # Convert covariance blocks to compressed sparse matrices
    for (nm in c("HAHA", "HAHB", "HBHB")) {
      phi[[nm]] <- methods::as(
        methods::as(phi[[nm]], "generalMatrix"),
        "CsparseMatrix"
      )
    }

    Phi <- .combineBlocks(phi, grid)
  }

  ee_worker <- .eigen(Phi)

  .getPValues(
    q = ts,
    lambda = ee_worker,
    method = "worker"
  )
}


.calculate_tests_from_SS <- function(ss) {

  do.call(
    rbind,
    lapply(names(ss), function(chr_name) {

      chr_ss <- ss[[chr_name]]

      available_types <- Filter(
        function(type) !is.null(chr_ss[[type]]),
        c("DUP", "DEL")
      )

      if (length(available_types) == 0L) {
        stop("No CNV event types available for ", chr_name,
             call. = FALSE)
      }

      test_stat <- sum(vapply(
        available_types,
        function(type) {
          event_ss <- chr_ss[[type]]

          .computeTS(event_ss$SSA, event_ss$grid) +
            .computeTS(event_ss$SSB, event_ss$grid)
        },
        numeric(1)
      ))

      p_value <- .calc_pvalue(test_stat, chr_ss)

      data.frame(
        chr = chr_name,
        test_stat = test_stat,
        p_value_davies = p_value[1],
        p_value_lius = p_value[2],
        row.names = NULL
      )
    })
  )
}


#' Generate Study-Specific Summary Statistics for Federated CNV Association Analysis
#'
#' Generate portable summary statistics from individual-level CNV,
#' phenotype, and covariate data for subsequent federated CNV
#' association analysis using \code{\link{FedCONCUR}}.
#'
#' @details
#' For each chromosome, study-specific genomic fragments are defined
#' using CNV breakpoints. Fragment-level score statistics and
#' variance-covariance matrix components are then computed separately
#' for deletions (DEL) and duplications (DUP).
#'
#' Within each CNV event type, group A represents fragments exceeding
#' the specified copy number deviation threshold, while group B
#' represents fragments with an additional copy number deviation
#' of one unit. These groups accommodate different levels of copy
#' number variation.
#'
#' Summary statistics are generated only for CNV event types present
#' under the specified copy number thresholds. When both event types
#' are present, additional cross-event covariance components are
#' generated to account for the dependence between deletion and
#' duplication score statistics.
#'
#' The same duplication and deletion cutoffs should be used across
#' participating studies to ensure that their summary statistics are
#' comparable for federated analysis.
#'
#' By default, matrix components are stored as in-memory matrix objects.
#' For genomic regions containing a large number of fragments,
#' file-backed matrices (FBMs) can be used to reduce memory requirements.
#' This option introduces additional computational and disk I/O overhead
#' and is primarily intended for analyses where the matrix components
#' may exceed available memory.
#'
#' When \code{save_dir} is specified, the summary statistics are
#' automatically saved to the specified directory. Alternatively,
#' in-memory results can be saved subsequently using
#' \code{\link{save_res}}. For file-backed results, the complete output
#' directory, including both the backing files and their associated
#' metadata files, must be retained for subsequent federated analysis.
#'
#' @param cnvData A data.frame containing CNV event data.
#' @param phenoData A data.frame containing phenotype data.
#' @param cutoff.dup A numeric scalar specifying the copy number
#'   threshold above which CNV events are classified as duplications.
#' @param cutoff.del A numeric scalar specifying the copy number
#'   threshold below which CNV events are classified as deletions.
#'   Must be less than or equal to \code{cutoff.dup}.
#' @param formula A formula of the form \code{LHS ~ RHS} specifying
#'   the phenotype and covariates for the null regression model.
#' @param covData A data.frame containing covariate data.
#'   Must include the column \code{ID}.
#' @param phenoType A character string specifying the phenotype type:
#'   \code{"bin"} for binary phenotypes or \code{"cont"} for
#'   continuous phenotypes.
#' @param chr An integer vector specifying one or more chromosomes
#'   to analyze, or \code{"all"} (default) to analyze all chromosomes
#'   present in \code{cnvData}.
#' @param use.big.memory A logical indicating whether large matrix
#'   components should be stored as file-backed matrices.
#'   The default is \code{FALSE}, which uses in-memory matrices.
#' @param save_dir A character string specifying the directory in
#'   which summary statistics will be saved. Required when
#'   \code{use.big.memory = TRUE}. When \code{NULL} (default),
#'   in-memory results are returned without being saved to disk.
#'
#' @return A nested list of chromosome-specific summary statistics,
#'   with chromosome names such as \code{chr1} and \code{chr2}.
#'   Each chromosome contains one or both of the named elements
#'   \code{DEL} and \code{DUP}, depending on the CNV event types
#'   present. Each event-specific element contains:
#'   \describe{
#'     \item{grid}{A numeric vector of genomic fragment boundaries
#'       of length \eqn{L+1}.}
#'     \item{SSA}{A vector of fragment-level score statistics
#'       for group A of length \eqn{L}.}
#'     \item{SSB}{A vector of fragment-level score statistics
#'       for group B of length \eqn{L}.}
#'     \item{HAHA}{An \eqn{L \times L} variance-covariance
#'       matrix component for group A.}
#'     \item{HAHB}{An \eqn{L \times L} cross-covariance
#'       matrix component between groups A and B.}
#'     \item{HBHB}{An \eqn{L \times L} variance-covariance
#'       matrix component for group B.}
#'     \item{HAX}{An \eqn{L \times p} covariate-adjustment
#'       matrix component for group A.}
#'     \item{HBX}{An \eqn{L \times p} covariate-adjustment
#'       matrix component for group B.}
#'   }
#'   Here, \eqn{L} is the number of study-specific genomic fragments
#'   and \eqn{p} is the number of columns in the covariate design
#'   matrix, including the intercept if present.
#'
#'   When both DEL and DUP are present, an additional element
#'   \code{DUPDEL} contains four \eqn{L \times L} cross-event
#'   covariance matrix components:
#'   \describe{
#'     \item{HAHA}{Between duplication group A and deletion group A.}
#'     \item{HAHB}{Between duplication group A and deletion group B.}
#'     \item{HBHA}{Between duplication group B and deletion group A.}
#'     \item{HBHB}{Between duplication group B and deletion group B.}
#'   }
#'   The rows of these components correspond to duplication fragments
#'   and the columns correspond to deletion fragments.
#'
#'   The returned list also has an \code{SS_info} attribute containing
#'   the function call, analysis parameters, analyzed chromosomes,
#'   and chromosome-level association test results.
#'
#' @seealso \code{\link{FedCONCUR}}, \code{\link{save_res}},
#'   \code{\link{load_chr_stats}}
#'
#' @examples
#' # Load example data
#' data(study1)
#'
#' cutoff.dup <- 2
#' cutoff.del <- 2
#' formula_bin <- PHEB ~ SEX + X
#'
#' # Generate study-specific summary statistics
#' s1_SS <- get_SS(
#'   cnvData = study1$cnv,
#'   phenoData = study1$pheno,
#'   cutoff.dup = cutoff.dup,
#'   cutoff.del = cutoff.del,
#'   formula = formula_bin,
#'   covData = study1$cov,
#'   phenoType = "bin",
#'   chr = 1,
#'   use.big.memory = FALSE,
#'   save_dir = NULL
#' )
#'
#' # Inspect chromosome-specific summary statistics
#' names(s1_SS)
#' names(s1_SS$chr1)
#' names(s1_SS$chr1$DEL)
#'
#' # Inspect analysis information and study-specific test results
#' attr(s1_SS, "SS_info")
#'
#' @export
get_SS <- function(cnvData, phenoData, cutoff.dup, cutoff.del,
                   formula, covData, phenoType = c("bin", "cont"),
                   chr = "all", use.big.memory = FALSE, save_dir = NULL) {

  stopifnot(
    "`cnvData` must be a data.frame with columns 'ID', 'CHR', 'BP1', 'BP2', and 'TYPE'" =
      !missing(cnvData) && .isCNV(cnvData),
    "`phenoData` must be a data.frame" = !missing(phenoData) &&
      is.data.frame(phenoData),
    "`cutoff.dup` must be a scalar" = !missing(cutoff.dup) && .isNumericVector(cutoff.dup, 1L),
    "`cutoff.del` must be a scalar" = !missing(cutoff.del) && .isNumericVector(cutoff.del, 1L),
    "`covData` must be a data.frame" =
      !missing(covData) && is.data.frame(covData),
    "`formula` must be a formula of the form LHS ~ RHS" =
      !missing(formula) && inherits(formula, "formula") && length(formula) == 3L,
    #"`covData` must contain the same IDs" = "ID" %in% colnames(covData),
    "`use.big.memory` must be a logical" = !missing(use.big.memory) &&
      .isLogicalVector(use.big.memory, 1L),
    "`save_dir` must be specified if using big memory" =
      !use.big.memory || {use.big.memory &&!is.null(save_dir)}
  )

  if (cutoff.dup < cutoff.del) {
    stop(
      "`cutoff.dup` (", cutoff.dup,
      ") must be greater than or equal to `cutoff.del` (", cutoff.del, ").",
      call. = FALSE
    )
  }

  user_call <- match.call()

  res <- .CONCUR_worker(cnvData = cnvData,
                        phenoData = phenoData,
                        cutoff.dup = cutoff.dup,
                        cutoff.del = cutoff.del,
                        formula = formula,
                        covData = covData,
                        phenoType = phenoType,
                        chr = chr,
                        use.big.memory = use.big.memory,
                        save_dir = save_dir)

  chr_tests <- .calculate_tests_from_SS(res)

  attr(res, "SS_info") <- list(
    call = user_call,
    parameters = list(
      cutoff.dup = cutoff.dup,
      cutoff.del = cutoff.del,
      formula = formula,
      phenoType = phenoType,
      chr = chr,
      use.big.memory = use.big.memory,
      save_dir = save_dir
    ),
    message = "Cutoff thresholds need to stay same across participating studies.",
    chromosomes = names(res),
    chr_tests = chr_tests
  )

  info <- attr(res, "SS_info")
  if(!is.null(save_dir)){
    if (!is.null(info)) {
      saveRDS(info, file.path(save_dir, "SS_info.rds"))
    }
  }

  res
}

#' Save Study-Specific Summary Statistics for Federated Analysis
#'
#' Save in-memory summary statistics generated by \code{\link{get_SS}}
#' as portable files for transfer to the coordinating center.
#'
#' @details
#' This function is intended for results generated by
#' \code{get_SS()} with \code{use.big.memory = FALSE}.
#' The saved files retain the chromosome- and event-specific
#' organization of the original summary statistics, including
#' \code{DEL}, \code{DUP}, and \code{DUPDEL}, when present.
#' Each set of summary statistics is saved as an \code{SS.rds} file
#' in its corresponding subdirectory.
#'
#' The \code{SS_info} attribute, when available, is saved separately
#' as \code{SS_info.rds} in the specified output directory.
#'
#' For file-backed matrix results generated with
#' \code{use.big.memory = TRUE}, summary statistics are automatically
#' saved to the directory specified in \code{get_SS()}, and
#' \code{save_res()} is not required.
#'
#' Saved chromosome-specific summary statistics can be retrieved
#' using \code{\link{load_chr_stats}} for subsequent federated
#' association analysis.
#'
#' @param res A list of study-specific summary statistics returned
#'   by \code{get_SS()} with \code{use.big.memory = FALSE}.
#' @param save_dir A character string specifying the directory
#'   in which summary statistics will be saved. The directory
#'   is created if it does not already exist.
#'
#' @return Invisibly returns \code{NULL}. Summary statistics
#'   are written to the specified output directory.
#'
#' @seealso \code{\link{get_SS}}, \code{\link{load_chr_stats}},
#'   \code{\link{FedCONCUR}}
#' @export
save_res <- function(res, save_dir) {

  stopifnot(
    "`res` must be a list" = is.list(res),
    "`save_dir` must be a non-empty character scalar" =
      is.character(save_dir) && length(save_dir) == 1L && nzchar(save_dir)
  )

  fbm_names <- c("HAHA", "HAHB", "HBHA", "HBHB", "HAX", "HBX")

  dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)

  for (chr_name in names(res)) {

    chr_res <- res[[chr_name]]
    chr_dir <- file.path(save_dir, chr_name)
    dir.create(chr_dir, recursive = TRUE, showWarnings = FALSE)

    for (cnv_type in c("DUP", "DEL", "DUPDEL")) {

      if (is.null(chr_res[[cnv_type]])) next

      stats <- chr_res[[cnv_type]]

      has_fbm <- any(vapply(
        stats[intersect(fbm_names, names(stats))],
        inherits,
        logical(1),
        what = "FBM"
      ))

      if (has_fbm) {
        stop(
          "`save_res()` only supports results generated with ",
          "`use.big.memory = FALSE`.\n",
          "For `use.big.memory = TRUE`, please provide `save_dir` ",
          "directly in `get_SS()`.",
          call. = FALSE
        )
      }

      cnv_dir <- file.path(chr_dir, cnv_type)
      dir.create(cnv_dir, recursive = TRUE, showWarnings = FALSE)

      saveRDS(stats, file.path(cnv_dir, "SS.rds"))
    }
  }

  info <- attr(res, "SS_info")
  if (!is.null(info)) {
    saveRDS(info, file.path(save_dir, "SS_info.rds"))
  }

  message("Results saved to: ", normalizePath(save_dir))
  invisible(NULL)
}
