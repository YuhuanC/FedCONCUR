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

