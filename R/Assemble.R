# Alignment helpers for the coordinator assembly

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
