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
#' @return A sparse covariance matrix.
#'
#' @import Matrix
#' @noRd
#' @keywords internal
.combineBlocksSmall <- function(blocks, grid) {

  L <- length(grid) - 1L
  n_events <- nrow(blocks$HAHA) / L

  stopifnot(n_events %in% c(1L, 2L))

  # Fragment-length weights
  sG_H <- sqrt(rep(diff(grid), times = n_events))

  W <- Matrix::Diagonal(x = sG_H)

  # Apply length weighting
  for (block in c("HAHA", "HAHB", "HBHB")) {

    blocks[[block]] <- W %*% blocks[[block]] %*% W
  }

  # Identify active rows and columns
  tol <- 1e-15

  nonzeros <- list()

  nonzeros$HAHA <-
    Matrix::colSums(abs(blocks$HAHA) > tol) > 0L

  nonzeros$HAHB <-
    Matrix::colSums(abs(blocks$HAHB) > tol) > 0L

  nonzeros$HBHA <-
    Matrix::rowSums(abs(blocks$HAHB) > tol) > 0L

  nonzeros$HBHB <-
    Matrix::colSums(abs(blocks$HBHB) > tol) > 0L

  cols_non_zero_left <-
    nonzeros$HAHA | nonzeros$HBHA

  cols_non_zero_right <-
    nonzeros$HAHB | nonzeros$HBHB

  if (!any(cols_non_zero_left) &&
      !any(cols_non_zero_right)) {

    stop("All covariance components are numerically zero.",
         call. = FALSE)
  }

  # Extract active covariance components
  AA <- blocks$HAHA[
    cols_non_zero_left,
    cols_non_zero_left,
    drop = FALSE
  ]

  AB <- blocks$HAHB[
    cols_non_zero_left,
    cols_non_zero_right,
    drop = FALSE
  ]

  BB <- blocks$HBHB[
    cols_non_zero_right,
    cols_non_zero_right,
    drop = FALSE
  ]

  # Construct the final covariance matrix
  phi <- rbind(
    cbind(AA, AB),
    cbind(Matrix::t(AB), BB)
  )

  phi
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

  tol <- 1e-15

  # Identify active dimensions
  active_A <- rep(FALSE, N)
  active_B <- rep(FALSE, N)

  for (j0 in seq.int(1L, N, by = block.size)) {

    j1 <- min(j0 + block.size - 1L, N)
    ind <- j0:j1

    # Fragment-length weights for the current block
    weight <- tcrossprod(sG_H, sG_H[ind])

    AA <- blocks$HAHA[, ind, drop = FALSE] * weight
    AB <- blocks$HAHB[, ind, drop = FALSE] * weight
    BB <- blocks$HBHB[, ind, drop = FALSE] * weight

    active_A[ind] <- active_A[ind] |
      (colSums(abs(AA) > tol) > 0L)

    active_A <- active_A |
      (rowSums(abs(AB) > tol) > 0L)

    active_B[ind] <- active_B[ind] |
      (colSums(abs(AB) > tol) > 0L) |
      (colSums(abs(BB) > tol) > 0L)
  }

  idx_A <- which(active_A)
  idx_B <- which(active_B)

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


#' Combine deletion and duplication covariance matrices
#'
#' @description Combines aggregated within-event and cross-event
#' covariance components using in-memory matrices.
#'
#' @param del A list containing aggregated deletion summary statistics.
#' @param dup A list containing aggregated duplication summary statistics.
#' @param cross_meta A list containing aggregated cross-event covariance
#'   components, or NULL if no study contains both event types.
#'
#' @return A list containing the combined covariance components
#'   in its meta element.
#'
#' @noRd
#' @keywords internal
.combineDELDUP.Matrix <- function(del, dup, cross_meta) {

  if (is.null(cross_meta)) {

    for (el in c("HAHA", "HAHB", "HBHB")) {
      del$meta[[el]] <- Matrix::bdiag(
        del$meta[[el]],
        dup$meta[[el]]
      )
    }

  } else {

    del$meta$HAHA <- rbind(
      cbind(
        del$meta$HAHA,
        Matrix::t(cross_meta$HAHA)
      ),
      cbind(
        cross_meta$HAHA,
        dup$meta$HAHA
      )
    )

    del$meta$HAHB <- rbind(
      cbind(
        del$meta$HAHB,
        Matrix::t(cross_meta$HBHA)
      ),
      cbind(
        cross_meta$HAHB,
        dup$meta$HAHB
      )
    )

    del$meta$HBHB <- rbind(
      cbind(
        del$meta$HBHB,
        Matrix::t(cross_meta$HBHB)
      ),
      cbind(
        cross_meta$HBHB,
        dup$meta$HBHB
      )
    )
  }

  del
}

#' Combine deletion and duplication covariance FBMs
#'
#' @description Combines aggregated within-event and cross-event
#' covariance components using blockwise file-backed matrix computations.
#'
#' @param del A list containing aggregated deletion summary statistics.
#' @param dup A list containing aggregated duplication summary statistics.
#' @param cross_meta A list containing aggregated cross-event covariance
#'   components, or NULL if no study contains both event types.
#' @param block.size Number of columns processed per block.
#'
#' @return A list containing the combined covariance FBMs
#'   in its meta element.
#'
#' @noRd
#' @keywords internal
.combineDELDUP.FBM <- function(del, dup, cross_meta,
                               block.size = 100L) {

  L <- nrow(del$meta$HAHA)

  idx_del <- seq_len(L)
  idx_dup <- L + seq_len(L)

  created_files <- character(0)
  completed <- FALSE

  on.exit({
    if (!completed) {

      rm(del)

      if (exists("combined", inherits = FALSE)) {
        rm(combined)
      }

      gc()

      .removeTempFBMFiles(created_files)
    }
  }, add = TRUE)

  for (el in c("HAHA", "HAHB", "HBHB")) {

    combined <- bigstatsr::FBM(
      nrow = 2L * L,
      ncol = 2L * L,
      type = "double",
      init = 0.0
    )

    created_files <- c(
      created_files,
      combined$backingfile
    )

    # Identify the upper-right cross-event component
    upper_el <- if (el == "HAHB") "HBHA" else el

    for (j0 in seq.int(1L, L, by = block.size)) {

      j1 <- min(j0 + block.size - 1L, L)
      ind <- j0:j1

      # Upper-left: DEL
      combined[idx_del, ind] <-
        del$meta[[el]][, ind, drop = FALSE]

      # Lower-right: DUP
      combined[idx_dup, L + ind] <-
        dup$meta[[el]][, ind, drop = FALSE]

      if (!is.null(cross_meta)) {

        # Lower-left: DUP x DEL
        combined[idx_dup, ind] <-
          cross_meta[[el]][, ind, drop = FALSE]

        # Upper-right: DEL x DUP
        combined[idx_del, L + ind] <-
          t(cross_meta[[upper_el]][ind, , drop = FALSE])
      }
    }

    del$meta[[el]] <- combined
  }

  completed <- TRUE

  del
}

#' Combine aggregated deletion and duplication covariance components
#'
#' @param del A list containing aggregated deletion summary statistics.
#' @param dup A list containing aggregated duplication summary statistics.
#' @param cross_meta A list containing aggregated cross-event covariance
#'   components, or NULL if no study contains both event types.
#' @param use.big.memory A logical value indicating whether
#'   to use file-backed matrix computations.
#'
#' @return A list containing the combined covariance components
#'   in its meta element.
#'
#' @noRd
#' @keywords internal
.combineDELDUP <- function(del, dup, cross_meta,
                           use.big.memory) {

  if (use.big.memory) {
    .combineDELDUP.FBM(del, dup, cross_meta)
  } else {
    .combineDELDUP.Matrix(del, dup, cross_meta)
  }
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
