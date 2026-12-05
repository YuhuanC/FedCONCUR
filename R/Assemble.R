# Assembly of the federated test statistic and covariance matrix

#' Assemble the federated test statistic and covariance matrix
#'
#' @description Implements a single-pass solution transferring study-specific
#' summary statistics to the federated test statistic and constructing the
#' fragment-length-weighted covariance matrix. Used for both in-memory and
#' FBM types. General idea is:
#' \enumerate{
#'   \item Each common fragment is mapped to the study fragments.
#'   \item The "active coordinates" are identified through the diagonal of the
#'     covariance -- blocks are positive semidefinite so use Cauchy-Schwarz.
#'   \item Phi is allocated once at the "active" size, in memory or as an
#'     FBM.
#' }
#' Coordinates are ordered group A then group B and, within a group, DEL
#' then DUP.
#'
#' @param meta.data A list of validated study-specific summary statistics,
#'   one element per study, each with \code{DEL} and/or \code{DUP} and,
#'   when both are present, \code{DUPDEL}. Blocks may be sparse or dense
#'   matrices or FBMs, in any mixture.
#' @param meta.grid A numeric vector of common fragment boundaries.
#' @param use.big.memory Logical. If \code{TRUE}, Phi is a file-backed
#'   matrix with a temporary backing file.
#' @param tol Coordinates whose length-weighted variance is at or below
#'   this value are inactive.
#' @param block.size Columns per block when filling Phi.
#'
#' @return A list with \code{TS}, the federated test statistic, and
#'   \code{Phi}, a dense base matrix or an FBM.
#'
#' @import Matrix
#' @import bigstatsr
#' @noRd
#' @keywords internal
.assemblePhi <- function(meta.data, meta.grid, use.big.memory = FALSE,
                         tol = 1e-15, block.size = 1000L) {

  event_types <- c("DEL", "DUP")

  types <- event_types[vapply(event_types, function(type) {
    any(vapply(meta.data, function(study) !is.null(study[[type]]), logical(1)))
  }, logical(1))]

  groups <- c("A", "B")

  L <- length(meta.grid) - 1L
  len <- diff(meta.grid)

  # study fragment holding each common fragment
  maps <- lapply(meta.data, function(study) {

    if (all(event_types %in% names(study))) {
      stopifnot(
        "DEL and DUP must share the same study-specific grid" =
          identical(study$DEL$grid, study$DUP$grid)
      )
    }

    type <- intersect(types, names(study))[1L]
    .gridMap(study[[type]]$grid, meta.grid)
  })

  # Adjustment blocks are L_s x p
  HX <- lapply(meta.data, function(study) {
    out <- lapply(types, function(type) {
      ev <- study[[type]]
      if (is.null(ev)) NULL else list(A = .denseBlock(ev$HAX), B = .denseBlock(ev$HBX))
    })
    names(out) <- types
    out
  })

  # test statistic and active coordinates
  TS <- 0
  layout <- list()
  offset <- 0L

  for (g in groups) {
    for (type in types) {

      SS <- numeric(L)
      d <- numeric(L)

      for (s in seq_along(meta.data)) {

        ev <- meta.data[[s]][[type]]
        if (is.null(ev)) next

        covered <- which(!is.na(maps[[s]]))
        src <- maps[[s]][covered]

        SS[covered] <- SS[covered] + ev[[paste0("SS", g)]][src]

        hx <- HX[[s]][[type]][[g]]

        v <- .diagonal(ev[[paste0("H", g, "H", g)]]) - rowSums(hx * hx)

        d[covered] <- d[covered] + v[src]
      }

      TS <- TS + .computeTS(SS, meta.grid)

      meta_idx <- which(.activeCoordinates(d * len, tol))

      layout[[paste(g, type)]] <- list(
        group = g,
        type = type,
        meta = meta_idx,
        pos = offset + seq_along(meta_idx)
      )

      offset <- offset + length(meta_idx)
    }
  }

  n <- offset

  if (n == 0L) {
    stop("All covariance components are numerically zero.", call. = FALSE)
  }

  # study fragment of each active coordinate, NA where not covered
  cover <- lapply(maps, function(m) lapply(layout, function(b) m[b$meta]))

  rm(maps)

  if (use.big.memory) {

    Phi <- bigstatsr::FBM(n, n, type = "double", init = 0.0)

    completed <- FALSE

    on.exit({
      if (!completed) {
        unused_files <- Phi$backingfile
        rm(Phi)
        gc()
        .removeTempFBMFiles(unused_files)
      }
    }, add = TRUE)

  } else {

    Phi <- matrix(0.0, n, n)
  }

  # stacked adjustment blocks: Phi = sum_s raw_s - Z Z'
  p <- vapply(HX, function(h) {
    ncol(Filter(Negate(is.null), h)[[1L]]$A)
  }, integer(1))

  Z <- matrix(0.0, n, sum(p))
  col_offset <- 0L

  for (s in seq_along(meta.data)) {

    cols <- col_offset + seq_len(p[s])
    col_offset <- col_offset + p[s]

    for (i in seq_along(layout)) {

      b <- layout[[i]]
      hx <- HX[[s]][[b$type]]

      if (is.null(hx)) next

      rows <- cover[[s]][[i]]
      keep <- which(!is.na(rows))

      if (length(keep) == 0L) next

      Z[b$pos[keep], cols] <- hx[[b$group]][rows[keep], , drop = FALSE]
    }
  }

  rm(HX)

  # fragment-length weights of the active coordinates
  w <- sqrt(len)[unlist(lapply(layout, `[[`, "meta"))]

  # quadrants of Phi, filled in column blocks
  for (i in seq_along(layout)) {
    for (j in i:length(layout)) {

      bi <- layout[[i]]
      bj <- layout[[j]]

      n_i <- length(bi$meta)
      n_j <- length(bj$meta)

      if (n_i == 0L || n_j == 0L) next

      blocks <- lapply(meta.data, .studyBlock, bi = bi, bj = bj)

      contributing <- which(!vapply(blocks, is.null, logical(1)))

      for (j0 in seq.int(1L, n_j, by = block.size)) {

        ind <- j0:min(j0 + block.size - 1L, n_j)

        Q <- matrix(0.0, n_i, length(ind))

        for (s in contributing) {

          rows <- cover[[s]][[i]]
          keep <- which(!is.na(rows))

          cols <- cover[[s]][[j]][ind]
          sel <- which(!is.na(cols))

          if (length(keep) == 0L || length(sel) == 0L) next

          Q[keep, sel] <- Q[keep, sel] +
            .gatherBlock(blocks[[s]], rows[keep], cols[sel])
        }

        # covariate adjustment and fragment-length weights
        Q <- (Q - tcrossprod(Z[bi$pos, , drop = FALSE], Z[bj$pos[ind], , drop = FALSE])) *
          tcrossprod(w[bi$pos], w[bj$pos[ind]])

        Phi[bi$pos, bj$pos[ind]] <- Q

        if (i != j) {
          Phi[bj$pos[ind], bi$pos] <- t(Q)
        }
      }
    }
  }

  if (use.big.memory) {
    completed <- TRUE
  }

  list(TS = TS, Phi = Phi)
}

#' Map common fragments to the study fragments that contain them
#'
#' @param grid.study A numeric vector of study fragment boundaries.
#' @param grid.meta A numeric vector of common fragment boundaries, which
#'   must contain every study boundary.
#'
#' @return An integer vector with one entry per common fragment: the index
#'   of the study fragment containing it, or NA where the common fragment
#'   lies outside the study's range.
#'
#' @noRd
#' @keywords internal
.gridMap <- function(grid.study, grid.meta) {

  stopifnot(
    "`grid.study` must be a numeric vector" =
      !missing(grid.study) && .isNumericVector(grid.study) &&
      length(grid.study) > 1L,
    "`grid.meta` must be a numeric vector" =
      !missing(grid.meta) && .isNumericVector(grid.meta) &&
      length(grid.meta) > 1L,
    "`grid.meta` must contain `grid.study`" =
      all(grid.study %in% grid.meta)
  )

  index <- findInterval(grid.meta[-length(grid.meta)], grid.study)

  index[index < 1L | index > length(grid.study) - 1L] <- NA_integer_

  index
}

#' The study block whose rows and columns are two coordinate sets
#'
#' @param study One study's summary statistics.
#' @param bi,bj Layout entries (group and type) for the rows and columns.
#'
#' @return NULL if the study lacks the block; otherwise a list with
#'   \code{x}, the shipped block, and \code{transpose}, TRUE when its
#'   rows are \code{bj} and its columns \code{bi}.
#'
#' @noRd
#' @keywords internal
.studyBlock <- function(study, bi, bj) {

  if (bi$type == bj$type) {

    ev <- study[[bi$type]]
    if (is.null(ev)) return(NULL)

    return(list(
      x = ev[[paste0("H", bi$group, "H", bj$group)]],
      transpose = FALSE
    ))
  }

  cross <- study$DUPDEL
  if (is.null(cross)) return(NULL)

  # cross-event blocks have DUP rows and DEL columns
  if (bi$type == "DUP") {
    list(x = cross[[paste0("H", bi$group, "H", bj$group)]], transpose = FALSE)
  } else {
    list(x = cross[[paste0("H", bj$group, "H", bi$group)]], transpose = TRUE)
  }
}

#' Gather rows and columns of a study block as a dense matrix
#'
#' @param block A list as returned by \code{.studyBlock()}.
#' @param rows,cols Integer indices, repeats allowed.
#'
#' @return A dense base matrix.
#'
#' @noRd
#' @keywords internal
.gatherBlock <- function(block, rows, cols) {

  if (block$transpose) {
    t(as.matrix(block$x[cols, rows, drop = FALSE]))
  } else {
    as.matrix(block$x[rows, cols, drop = FALSE])
  }
}

#' Read a small block into a dense base matrix
#'
#' @noRd
#' @keywords internal
.denseBlock <- function(x) {

  if (inherits(x, "FBM")) {
    x[, , drop = FALSE]
  } else {
    as.matrix(x)
  }
}

#' Diagonal of a square block of any supported class
#'
#' @noRd
#' @keywords internal
.diagonal <- function(x) {

  if (inherits(x, "FBM")) {
    .diagFBM(x)
  } else {
    Matrix::diag(x)
  }
}

#' Does a study carry any file-backed component?
#'
#' @param study.data One study's summary statistics.
#'
#' @return A logical.
#'
#' @noRd
#' @keywords internal
.hasFBM <- function(study.data) {

  types <- intersect(
    c("DEL", "DUP", "DUPDEL"),
    names(study.data)
  )

  any(vapply(types, function(type) {

    any(vapply(
      study.data[[type]],
      function(x) inherits(x, "FBM"),
      logical(1)
    ))

  }, logical(1)))
}
