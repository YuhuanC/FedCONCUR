# Sum aligned summary statistics across studies

#' Sum Aligned HH, HX Matrix across studies
#'
#' @description This function takes a list of aligned summary statistics as input,
#' sum all HxHx Matrices and all HxX Matrices separately for the same x (either A or B).
#'
#' @noRd
#' @param meta.data A list of aligned summary statistics from different studies.
#' @param x.name A character. Specify A or B.
#'
#' @return A list with a meta object named `meta` that stores summed HxHx, summed HxX.
#'
#' @import Matrix
#' @importFrom methods as
#'
#' @keywords internal
.sumHxHx.Matrix <- function(meta.data, x.name) {

  if (x.name == "A") {
    HH <- "HAHA"
    HX <- "HAX"
  } else {
    HH <- "HBHB"
    HX <- "HBX"
  }

  meta_obj <- which(names(meta.data) == "meta")
  n_studies <- length(meta.data)
  idx <- c(1L:n_studies)[-meta_obj]

  sum_HH <- meta.data[[idx[1L]]][[HH]] -
    as(Matrix::tcrossprod(meta.data[[idx[1L]]][[HX]]), "symmetricMatrix")
  meta.data[[idx[1L]]][[HH]] <- NULL

  for (i in idx[-1L]) {
    sum_HH <- sum_HH + meta.data[[i]][[HH]] -
      as(Matrix::tcrossprod(meta.data[[i]][[HX]]), "symmetricMatrix")
    meta.data[[i]][[HH]] <- NULL
  }

  meta.data$meta[[HH]] <- sum_HH
  meta.data
}

#' Sum Aligned HAHB Matrix across studies
#'
#' @description This function takes a list of aligned summary statistics as input,
#' sum all HAHB Matrices across studies.
#'
#' @noRd
#' @param meta.data A list of aligned summary statistics from different studies.
#'
#' @return A list with a meta object named `meta` that stores summed HAHB.
#'
#' @import Matrix
#'
#' @keywords internal
.sumHxHy.Matrix <- function(meta.data) {

  meta_obj <- which(names(meta.data) == "meta")
  n_studies <- length(meta.data)
  idx <- c(1L:n_studies)[-meta_obj]

  sum_HH <- meta.data[[idx[1L]]]$HAHB -
    Matrix::tcrossprod(meta.data[[idx[1L]]]$HAX, meta.data[[idx[1L]]]$HBX)
  meta.data[[idx[1L]]]$HAHB <- NULL

  for (i in idx[-1L]) {
    sum_HH <- sum_HH + meta.data[[i]]$HAHB -
      Matrix::tcrossprod(meta.data[[i]]$HAX, meta.data[[i]]$HBX)
    meta.data[[i]]$HAHB <- NULL
  }
  meta.data$meta$HAHB <- sum_HH
  meta.data
}

#' Sum Aligned HH, HX FBMs across studies
#'
#' @description This function takes a list of aligned summary statistics as input,
#' sum all HxHx FBMs and all HxX FBMs separately for the same x (either A or B).
#'
#' @noRd
#' @param meta.data A list of aligned summary statistics (FBMs) from different studies.
#' @param x.name A character. Specify A or B.
#'
#' @return A list with a meta object named `meta` that stores summed HxHx, summed HxX as FBMs.
#'
#' @import bigstatsr
#'
#' @keywords internal
.sumHxHx.FBM <- function(meta.data, x.name,
                         block.size = 100L) {

  if (x.name == "A") {
    HH <- "HAHA"
    HX <- "HAX"
  } else {
    HH <- "HBHB"
    HX <- "HBX"
  }

  meta_obj <- which(names(meta.data) == "meta")
  n_studies <- length(meta.data)
  idx <- c(1L:n_studies)[-meta_obj]

  sum_HH <- FBM(
    nrow = nrow(meta.data[[idx[1L]]][[HH]]),
    ncol = ncol(meta.data[[idx[1L]]][[HH]]),
    type = "double",
    init = 0.0
  )

  completed <- FALSE

  on.exit({
    if (!completed) {
      unused_files <- sum_HH$backingfile
      rm(sum_HH)
      gc()
      .removeTempFBMFiles(unused_files)
    }
  }, add = TRUE)

  for (i in idx) {

    hh <- meta.data[[i]][[HH]]
    hx <- meta.data[[i]][[HX]][, , drop = FALSE]

    for (j0 in seq.int(1L, ncol(hh), by = block.size)) {

      j1 <- min(j0 + block.size - 1L, ncol(hh))
      ind <- j0:j1

      sum_HH[, ind] <-
        sum_HH[, ind, drop = FALSE] +
        hh[, ind, drop = FALSE] -
        tcrossprod(hx, hx[ind, , drop = FALSE])
    }

    meta.data[[i]][[HH]] <- NULL
  }

  meta.data$meta[[HH]] <- sum_HH

  completed <- TRUE

  meta.data
}

#' Sum Aligned HAHB FBMs across studies
#'
#' @description This function takes a list of aligned summary statistics as input,
#' sum all HAHB FBMs.
#'
#' @noRd
#' @param meta.data A list of aligned summary statistics (FBMs) from different studies.
#'
#' @return A list with a meta object named `meta` that stores summed HAHB as FBMs.
#'
#' @import bigstatsr
#'
#' @keywords internal
.sumHxHy.FBM <- function(meta.data,
                         block.size = 100L) {

  meta_obj <- which(names(meta.data) == "meta")
  n_studies <- length(meta.data)
  idx <- c(1L:n_studies)[-meta_obj]

  sum_HH <- FBM(
    nrow = nrow(meta.data[[idx[1L]]]$HAHB),
    ncol = ncol(meta.data[[idx[1L]]]$HAHB),
    type = "double",
    init = 0.0
  )

  completed <- FALSE

  on.exit({
    if (!completed) {
      unused_files <- sum_HH$backingfile
      rm(sum_HH)
      gc()
      .removeTempFBMFiles(unused_files)
    }
  }, add = TRUE)

  for (i in idx) {

    hh <- meta.data[[i]]$HAHB
    hx <- meta.data[[i]]$HAX[, , drop = FALSE]
    hy <- meta.data[[i]]$HBX[, , drop = FALSE]

    for (j0 in seq.int(1L, ncol(hh), by = block.size)) {

      j1 <- min(j0 + block.size - 1L, ncol(hh))
      ind <- j0:j1

      sum_HH[, ind] <-
        sum_HH[, ind, drop = FALSE] +
        hh[, ind, drop = FALSE] -
        tcrossprod(hx, hy[ind, , drop = FALSE])
    }

    meta.data[[i]]$HAHB <- NULL
  }

  meta.data$meta$HAHB <- sum_HH

  completed <- TRUE

  meta.data
}

#' Convert matrix-like object to FBM if needed
#'
#' @description Converts an in-memory matrix to a file-backed matrix
#' (FBM) using blockwise column extraction to avoid allocating the
#' entire dense matrix in memory. Existing FBMs are returned unchanged.
#' This helper standardizes matrix representations when at least one
#' participating study uses FBMs.
#'
#' @param x A matrix-like object of class \code{matrix},
#'   \code{Matrix}, or \code{FBM}.
#' @param block.size A positive integer specifying the number of
#'   columns processed per block. Defaults to 100.
#'
#' @return An object of class \code{FBM} with the same dimensions
#'   and numerical values as the input.
#'
#' @import bigstatsr
#' @noRd
#' @keywords internal
.as_FBM_if_needed <- function(x, block.size = 100L) {

  if (inherits(x, "FBM")) return(x)

  if (!(inherits(x, "Matrix") || is.matrix(x))) {
    stop("Input must be a matrix, Matrix, or FBM.",
         call. = FALSE)
  }

  fbm <- FBM(
    nrow = nrow(x),
    ncol = ncol(x),
    type = "double"
  )

  for (j0 in seq.int(1L, ncol(x), by = block.size)) {

    j1 <- min(j0 + block.size - 1L, ncol(x))
    ind <- j0:j1

    fbm[, ind] <- as.matrix(x[, ind, drop = FALSE])
  }

  fbm
}

#' Convert study-specific matrix components to FBMs
#'
#' @param study.data A list of study-specific summary statistics.
#'
#' @return A list of summary statistics with all matrix
#' components represented as FBMs.
#'
#' @noRd
#' @keywords internal
.convertStudyToFBM <- function(study.data) {

  matrix_fields <- c("HAHA", "HAHB", "HBHB", "HAX", "HBX")
  cross_fields <- c("HAHA", "HAHB", "HBHA", "HBHB")

  types <- intersect(c("DEL", "DUP"), names(study.data))

  for (type in types) {

    for (field in matrix_fields) {

      study.data[[type]][[field]] <-
        .as_FBM_if_needed(study.data[[type]][[field]])
    }
  }

  if (!is.null(study.data$DUPDEL)) {

    for (field in cross_fields) {

      study.data$DUPDEL[[field]] <-
        .as_FBM_if_needed(study.data$DUPDEL[[field]])
    }
  }

  study.data
}

#' Detect file-backed matrices in study-specific summary statistics
#'
#' @description Checks whether any matrix component in the
#' study-specific summary statistics is represented as an FBM.
#'
#' @param study.data A list of study-specific summary statistics.
#'
#' @return A logical value indicating whether the study
#' contains at least one FBM.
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

#' Switch for small HAHA/HAX Matrix or big memory HAHA/HAX FBM
#'
#' @param meta.data A list of aligned summary statistics from different studies.
#' @param use.big.memory A logical value indicating whether to use file-backed
#' matrix computations.
#'
#' @return A list with a meta object named \code{meta} that stores summed HAHA.
#'
#' @keywords internal
#' @noRd
.sumHAHA <- function(meta.data, use.big.memory) {

  if (use.big.memory) {
    .sumHxHx.FBM(meta.data, "A")
  } else {
    .sumHxHx.Matrix(meta.data, "A")
  }
}


#' Switch for small HAHB/HAX/HBX Matrix or big memory HAHB/HAX/HBX FBM
#'
#' @param meta.data A list of aligned summary statistics from different studies.
#' @param use.big.memory A logical value indicating whether to use file-backed
#' matrix computations.
#'
#' @return A list with a meta object named \code{meta} that stores summed HAHB.
#'
#' @keywords internal
#' @noRd
.sumHAHB <- function(meta.data, use.big.memory) {

  if (use.big.memory) {
    .sumHxHy.FBM(meta.data)
  } else {
    .sumHxHy.Matrix(meta.data)
  }
}

#' Switch for small HBHB/HBX Matrix or big memory HBHB/HBX FBM
#'
#' @param meta.data A list of aligned summary statistics from different studies.
#' @param use.big.memory A logical value indicating whether to use file-backed
#' matrix computations.
#'
#' @return A list with a meta object named \code{meta} that stores summed HBHB.
#'
#' @keywords internal
#' @noRd
.sumHBHB <- function(meta.data, use.big.memory) {

  if (use.big.memory) {
    .sumHxHx.FBM(meta.data, "B")
  } else {
    .sumHxHx.Matrix(meta.data, "B")
  }
}


# remove input study-specific SS
.rmStudies <- function(meta.data) {

  meta_obj <- which(names(meta.data) == "meta")
  n_studies <- length(meta.data)
  idx <- c(1L:n_studies)[-meta_obj]
  meta.data[idx] <- NULL
  meta.data
}

#' Sum aligned cross-event covariance matrices across studies
#'
#' @description Computes study-specific covariate-adjusted
#' cross-event covariance matrices and sums them across
#' studies containing both deletions and duplications.
#'
#' @param meta.data A list of aligned study-specific summary
#' statistics.
#' @param x.name A character specifying A or B for duplications.
#' @param y.name A character specifying A or B for deletions.
#'
#' @return A covariate-adjusted cross-event covariance matrix
#' summed across studies, or NULL if no study contains both
#' event types.
#'
#' @import Matrix
#'
#' @noRd
#' @keywords internal
.sumCrossHH.Matrix <- function(meta.data, x.name, y.name) {

  HH <- paste0("H", x.name, "H", y.name)
  HX <- paste0("H", x.name, "X")
  HY <- paste0("H", y.name, "X")

  idx <- which(vapply(
    meta.data,
    function(study) !is.null(study$DUPDEL),
    logical(1)
  ))

  if (length(idx) == 0L) {
    return(NULL)
  }

  sum_HH <- NULL

  for (i in idx) {

    study <- meta.data[[i]]

    adjusted_HH <- study$DUPDEL[[HH]] -
      Matrix::tcrossprod(
        study$DUP[[HX]],
        study$DEL[[HY]]
      )

    if (is.null(sum_HH)) {
      sum_HH <- adjusted_HH
    } else {
      sum_HH <- sum_HH + adjusted_HH
    }
  }

  sum_HH
}


#' Sum aligned cross-event covariance FBMs across studies
#'
#' @description Computes study-specific covariate-adjusted
#' cross-event covariance matrices and sums them across
#' studies containing both deletions and duplications
#' using file-backed matrix computations.
#'
#' @param meta.data A list of aligned study-specific summary statistics.
#' @param x.name A character specifying A or B for duplications.
#' @param y.name A character specifying A or B for deletions.
#' @param block.size Number of columns processed per block.
#'
#' @return An FBM containing the summed covariate-adjusted
#' cross-event covariance matrix, or NULL if no study
#' contains both event types.
#' @import bigstatsr
#'
#' @noRd
#' @keywords internal
.sumCrossHH.FBM <- function(meta.data, x.name, y.name,
                            block.size = 100L) {

  HH <- paste0("H", x.name, "H", y.name)
  HX <- paste0("H", x.name, "X")
  HY <- paste0("H", y.name, "X")

  idx <- which(vapply(
    meta.data,
    function(study) !is.null(study$DUPDEL),
    logical(1)
  ))

  if (length(idx) == 0L) {
    return(NULL)
  }

  sum_HH <- FBM(
    nrow = nrow(meta.data[[idx[1L]]]$DUPDEL[[HH]]),
    ncol = ncol(meta.data[[idx[1L]]]$DUPDEL[[HH]]),
    type = "double",
    init = 0.0
  )

  completed <- FALSE

  on.exit({
    if (!completed) {
      unused_files <- sum_HH$backingfile
      rm(sum_HH)
      gc()
      .removeTempFBMFiles(unused_files)
    }
  }, add = TRUE)

  for (i in idx) {

    study <- meta.data[[i]]

    hh <- study$DUPDEL[[HH]]
    hx <- study$DUP[[HX]]
    hy <- study$DEL[[HY]]

    for (j0 in seq.int(1L, ncol(hh), by = block.size)) {

      j1 <- min(j0 + block.size - 1L, ncol(hh))
      ind <- j0:j1

      sum_HH[, ind] <-
        sum_HH[, ind, drop = FALSE] +
        hh[, ind, drop = FALSE] -
        hx %*% t(hy[ind, , drop = FALSE])
    }
  }

  completed <- TRUE

  sum_HH
}

#' Sum aligned cross-event covariance components across studies
#'
#' @description Aggregates the four covariate-adjusted cross-event
#' covariance components using either in-memory or file-backed
#' matrix computations.
#'
#' @param meta.data A list of aligned study-specific summary statistics.
#' @param use.big.memory A logical value indicating whether
#'   to use file-backed matrix computations.
#'
#' @return A list containing the four aggregated cross-event
#' covariance components, or NULL if no study contains both
#' deletions and duplications.
#'
#' @noRd
#' @keywords internal
.sumCrossHH <- function(meta.data, use.big.memory) {

  has_cross <- any(vapply(
    meta.data,
    function(study) !is.null(study$DUPDEL),
    logical(1)
  ))

  if (!has_cross) {
    return(NULL)
  }

  sum_fun <- if (use.big.memory) {
    .sumCrossHH.FBM
  } else {
    .sumCrossHH.Matrix
  }

  list(
    HAHA = sum_fun(meta.data, "A", "A"),
    HAHB = sum_fun(meta.data, "A", "B"),
    HBHA = sum_fun(meta.data, "B", "A"),
    HBHB = sum_fun(meta.data, "B", "B")
  )
}





