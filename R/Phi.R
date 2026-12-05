#' Apply fragment-length weights and combine covariance matrices
#'
#' @description Applies federated fragment-length weights to the
#' aggregated covariance components, removes inactive dimensions,
#' and constructs the covariance matrix for eigendecomposition.
#'
#' @param blocks A list containing aggregated covariance components
#'   HAHA, HAHB, and HBHB.
#' @param grid A numeric vector of federated fragment boundaries.
#'
#' @return A dense base matrix: the length-weighted covariance of the
#'   active coordinates, ordered group A then group B.
#'
#' @noRd
#' @keywords internal
.combineBlocksSmall <- function(blocks, grid) {

  L <- length(grid) - 1L
  N <- nrow(blocks$HAHA)
  n_events <- N / L

  stopifnot(n_events %in% c(1L, 2L))

  # dense from here on
  AA <- as.matrix(blocks$HAHA)
  AB <- as.matrix(blocks$HAHB)
  BB <- as.matrix(blocks$HBHB)

  # fragment-length weights; the zero threshold applies after weighting
  sG_H <- sqrt(rep(diff(grid), times = n_events))

  idx_A <- which(.activeCoordinates(diag(AA) * sG_H^2))
  idx_B <- which(.activeCoordinates(diag(BB) * sG_H^2))

  n_A <- length(idx_A)
  n_B <- length(idx_B)

  if (n_A + n_B == 0L) {
    stop("All covariance components are numerically zero.",
         call. = FALSE)
  }

  rows_A <- seq_len(n_A)
  rows_B <- n_A + seq_len(n_B)

  phi <- matrix(0.0, n_A + n_B, n_A + n_B)

  phi[rows_A, rows_A] <- AA[idx_A, idx_A, drop = FALSE]
  phi[rows_B, rows_B] <- BB[idx_B, idx_B, drop = FALSE]

  if (n_A > 0L && n_B > 0L) {
    AB <- AB[idx_A, idx_B, drop = FALSE]
    phi[rows_A, rows_B] <- AB
    phi[rows_B, rows_A] <- t(AB)
  }

  # W Phi W in column blocks
  w <- c(sG_H[idx_A], sG_H[idx_B])
  n <- length(w)

  for (j0 in seq.int(1L, n, by = 1000L)) {
    ind <- j0:min(j0 + 999L, n)
    phi[, ind] <- phi[, ind, drop = FALSE] * tcrossprod(w, w[ind])
  }

  phi
}

#' Active coordinates of a PSD block from its diagonal
#'
#' @param d A numeric vector. The length-weighted diagonal.
#' @param tol A numeric. Entries at or below it are zero.
#'
#' @return A logical vector.
#'
#' @noRd
#' @keywords internal
.activeCoordinates <- function(d, tol = 1e-15) {
  abs(d) > tol
}

#' Diagonal of an FBM, read in blocks
#'
#' @noRd
#' @param x An FBM.
#' @param block.size An integer. Rows per read.
#'
#' @return A numeric vector.
#' @keywords internal
.diagFBM <- function(x, block.size = 100L) {

  N <- nrow(x)
  d <- numeric(N)

  for (j0 in seq.int(1L, N, by = block.size)) {
    ind <- j0:min(j0 + block.size - 1L, N)
    d[ind] <- diag(x[ind, ind, drop = FALSE])
  }

  d
}

#' Apply fragment-length weights and combine covariance FBMs
#'
#' @description Applies federated fragment-length weights to the
#' aggregated covariance components, removes inactive dimensions,
#' and constructs the covariance FBM for eigendecomposition
#' using blockwise computations.
#'
#' @param blocks A list containing aggregated covariance components
#'   HAHA, HAHB, and HBHB.
#' @param grid A numeric vector of federated fragment boundaries.
#' @param block.size Number of columns processed per block.
#'
#' @return An FBM containing the combined covariance matrix.
#'
#' @import bigstatsr
#' @noRd
#' @keywords internal
.combineBlocksBig <- function(blocks, grid,
                              block.size = 100L) {

  L <- length(grid) - 1L
  N <- nrow(blocks$HAHA)
  n_events <- N / L

  stopifnot(n_events %in% c(1L, 2L))

  sG_H <- sqrt(rep(diff(grid), times = n_events))

  # active coordinates from the length-weighted diagonals
  idx_A <- which(.activeCoordinates(
    .diagFBM(blocks$HAHA, block.size) * sG_H^2
  ))
  idx_B <- which(.activeCoordinates(
    .diagFBM(blocks$HBHB, block.size) * sG_H^2
  ))

  n_A <- length(idx_A)
  n_B <- length(idx_B)

  # Handle the case where all covariance components are zero
  if (n_A + n_B == 0L) {
    stop("All covariance components are numerically zero.",
         call. = FALSE)
  }

  # Allocate the final covariance FBM
  phi <- bigstatsr::FBM(
    nrow = n_A + n_B,
    ncol = n_A + n_B,
    type = "double",
    init = 0.0
  )

  completed <- FALSE

  on.exit({
    if (!completed) {
      unused_files <- phi$backingfile
      rm(phi)
      gc()
      .removeTempFBMFiles(unused_files)
    }
  }, add = TRUE)

  # Populate HAHA
  if (n_A > 0L) {

    for (j0 in seq.int(1L, n_A, by = block.size)) {

      j1 <- min(j0 + block.size - 1L, n_A)
      ind <- j0:j1
      cols <- idx_A[ind]

      phi[seq_len(n_A), ind] <-
        blocks$HAHA[idx_A, cols, drop = FALSE] *
        tcrossprod(sG_H[idx_A], sG_H[cols])
    }
  }

  # Populate HAHB, HBHA, and HBHB
  if (n_B > 0L) {

    for (j0 in seq.int(1L, n_B, by = block.size)) {

      j1 <- min(j0 + block.size - 1L, n_B)
      ind <- j0:j1
      cols <- idx_B[ind]

      if (n_A > 0L) {

        AB <- blocks$HAHB[idx_A, cols, drop = FALSE] *
          tcrossprod(sG_H[idx_A], sG_H[cols])

        phi[seq_len(n_A), n_A + ind] <- AB

        phi[n_A + ind, seq_len(n_A)] <- t(AB)
      }

      phi[n_A + seq_len(n_B), n_A + ind] <-
        blocks$HBHB[idx_B, cols, drop = FALSE] *
        tcrossprod(sG_H[idx_B], sG_H[cols])
    }
  }

  completed <- TRUE

  phi
}

# Switch for small Matrix Phi or big memory Phi FBM
#' @noRd
#' @keywords internal
.combineBlocks <- function(blocks, grid) {

  stopifnot(
    "`blocks` must be a list of lists of covariance matrix components" =
      !missing(blocks) && is.list(blocks) &&
      all(c("HAHA", "HAHB", "HBHB") %in% names(blocks)),
    "`grid` must be a numeric vector" =
      !missing(grid) && .isNumericVector(grid) && length(grid) > 1L
  )

  if (inherits(blocks$HAHA, "FBM")) {
    .combineBlocksBig(blocks, grid)
  } else {
    .combineBlocksSmall(blocks, grid)
  }

}
