
#' Shift Study-Specific Score Statistics to Aligned Score Statistic
#'
#' @description This function takes study-specific score statistics with length
#' equal to the number of grids of a single study as input and returns
#' aligned score statistics with length equal to the number of meta grids.
#'
#' @noRd
#' @param SS A vector. The score statistic of a single study.
#' @param grid.study A vector. The grid boundaries of a single study.
#' @param grid.meta A vector. The grid boundaries of the combined studies.
#' @return A vector. The aligned score statistics.
#' @keywords internal

.dotMatch <- function(SS, grid.study, grid.meta) {

  stopifnot(
    "`grid.study` must be a numeric vector" =
      !missing(grid.study) &&
      .isNumericVector(grid.study) &&
      length(grid.study) > 1L,

    "`grid.meta` must be a numeric vector" =
      !missing(grid.meta) &&
      .isNumericVector(grid.meta) &&
      length(grid.meta) > 1L,

    "`SS` must be a numeric vector with one entry per fragment" =
      !missing(SS) &&
      .isNumericVector(SS) &&
      length(SS) == length(grid.study) - 1L,

    "`grid.meta` must contain `grid.study`" =
      all(grid.study %in% grid.meta)
  )

  # n_bin_meta <- length(grid.meta) - 1L
  n_bin_study <- length(grid.study) - 1L

  index <- findInterval(grid.meta, grid.study)
  index <- index[-length(index)]

  # Taking care of zeros and out-of-boundary index
  store_zeros <- which(is.na(index) | {index == 0L} | {index > n_bin_study})
  index[store_zeros] <- NA

  SSm <- SS[index]
  SSm[is.na(SSm)] <- 0.0

  SSm
}

# Switch for small matrix or big memory
.dotHH <- function(study.HH, ...) {
  UseMethod(".dotHH", study.HH)
}


#' Shift Study HH Matrix to Aligned HH Matrix
#'
#' @description This function takes study-specific summary statistic HxHx matrix
#' as input and returns an updated HxHx sparse matrix.
#'
#' @noRd
#' @param HH An HxHx Matrix for a single study.
#' @param grid.study A vector. The grid boundaries of a single study.
#' @param grid.meta A vector. The grid boundaries of the combined studies.
#'
#' @return A sparse Matrix. The updated HxHx sparse matrix.
#' @importFrom Matrix Matrix
#' @importFrom methods as
#'
#' @keywords internal
.dotHH.Matrix <- function(study.HH, grid.study, grid.meta, ...) {

  stopifnot(
    "`grid.study` must be a numeric vector" =
      !missing(grid.study) && .isNumericVector(grid.study) && length(grid.study) > 1L,
    "`grid.meta` must be a numeric vector" =
      !missing(grid.meta) && .isNumericVector(grid.meta) && length(grid.meta) > 1L,
    "`grid.meta` must contain `grid.study`" = all(grid.study %in% grid.meta))

  # n_bin_meta <- length(grid.meta) - 1L
  n_bin_study <- length(grid.study) - 1L

  index <- findInterval(grid.meta, grid.study)
  index <- index[-length(index)]

  # Taking care of zeros and out-of-boundary index
  store_zeros <- which(is.na(index) | {index == 0L} | {index > n_bin_study})
  index[store_zeros] <- 1L

  # Update dup by dup
  HHm1 <- as(
    study.HH[index, index, drop = FALSE],
    "sparseMatrix"
  )
  HHm1[store_zeros, ] <- Matrix(0, nrow = length(store_zeros), ncol = ncol(HHm1), sparse = TRUE)
  HHm1[, store_zeros] <- Matrix(0, nrow = nrow(HHm1), ncol = length(store_zeros), sparse = TRUE)

  as(HHm1, "sparseMatrix")
}

#' Shift Study HH Matrix to Meta Grid
#'
#' @noRd
#' @param HH An HxHx FBM object for a single study
#' @param grid.study grid of a single study
#' @param grid.meta grid of the combined studies
#'
#' @return An FBM object.
#' @import bigstatsr
#'
#' @keywords internal
.dotHH.FBM <- function(study.HH, grid.study, grid.meta, ...) {

  stopifnot(
    "`grid.study` must be a numeric vector" =
      !missing(grid.study) && .isNumericVector(grid.study) && length(grid.study) > 1L,
    "`grid.meta` must be a numeric vector" =
      !missing(grid.meta) && .isNumericVector(grid.meta) && length(grid.meta) > 1L,
    "`grid.meta` must contain `grid.study`" = all(grid.study %in% grid.meta))

  n_bin_meta <- length(grid.meta) - 1L
  n_bin_study <- length(grid.study) - 1L

  # vector of length n_bin_meta
  index <- findInterval(grid.meta, grid.study)
  index <- utils::head(index, -1L)

  # taking care of zeros and out-of-boundary index
  store_zeros <- which(is.na(index) | {index == 0L} | {index > n_bin_study})
  index[store_zeros] <- 1L

  # print(paste0("Start creating matrix with dimension ", 2L*n_bin_meta, " by ", 2L*n_bin_meta))

  HHc <- FBM(nrow = n_bin_meta,
             ncol = n_bin_meta,
             type = "double",
             init = 0.0)

  completed <- FALSE

  on.exit({
    if (!completed) {
      unused_files <- HHc$backingfile
      rm(HHc)
      gc()
      .removeTempFBMFiles(unused_files)
    }
  }, add = TRUE)

  for (j0 in seq.int(1L, n_bin_meta, by = 100L)) {
    j1 <- min(j0 + 100L - 1L, n_bin_meta)
    cols_meta <- j0:j1
    cols_study <- index[cols_meta]

    # pull submatrix into RAM
    block <- study.HH[index, cols_study, drop = FALSE]

    # zero invalid rows
    if (length(store_zeros) > 0L) {
      block[store_zeros, ] <- 0.0

      bad_cols <- which(cols_meta %in% store_zeros)
      if (length(bad_cols) > 0L)
        block[, bad_cols] <- 0.0
    }

    HHc[, cols_meta] <- block
  }

  completed <- TRUE

  HHc

}

# Switch for small Matrix or big memory
.dotHX <- function(study.HX, ...) {
  UseMethod(".dotHX", study.HX)
}

#methods::setOldClass("Matrix")

#' Shift Study HX Matrix to Aligned HX Matrix
#'@description This function takes study-specific summary statistic HxX matrix
#' as input and returns an updated HxX sparse matrix.
#'
#' @noRd
#' @param HX An HxX Matrix for a single study
#' @param grid.study A vector. The grid boundaries of a single study.
#' @param grid.meta A vector. The grid boundaries of the combined studies.
#'
#' @return A Matrix.
#' @importFrom Matrix Matrix
#' @importFrom methods as
#'
#' @keywords internal
.dotHX.Matrix <- function(study.HX, grid.study, grid.meta, ...) {

  stopifnot(
    "`grid.study` must be a numeric vector" =
      !missing(grid.study) && .isNumericVector(grid.study) && length(grid.study) > 1L,
    "`grid.meta` must be a numeric vector" =
      !missing(grid.meta) && .isNumericVector(grid.meta) && length(grid.meta) > 1L,
    "`grid.meta` must contain `grid.study`" = all(grid.study %in% grid.meta))

  n_bin_meta <- length(grid.meta) - 1L
  n_bin_study <- length(grid.study) - 1L

  index <- findInterval(grid.meta, grid.study)
  index <- utils::head(index, -1L)

  # Taking care of zeros and out-of-boundary index
  store_zeros <- which(is.na(index) | {index == 0L} | {index > n_bin_study})
  index[store_zeros] <- 1L

  HXc <- as(
    study.HX[c(index), , drop = FALSE ],
    "sparseMatrix")
  HXc[c(store_zeros), ] <-
    Matrix(0, nrow = length(c(store_zeros)),
           ncol = ncol(HXc), sparse = TRUE)
  HXc
}

#' Shift Study HX Matrix to Meta Grid
#' #'@description This function takes study-specific summary statistic HxX matrix
#' as input and returns an updated HxX sparse matrix.
#'
#' @noRd
#' @param HX An HxX FBM object for a single study
#' @param grid.study grid of a single study
#' @param grid.meta grid of the combined studies
#'
#' @return An FBM object.
#' @import bigstatsr
#'
#' @keywords internal
.dotHX.FBM <- function(study.HX, grid.study, grid.meta, ...) {

  stopifnot(
    "`grid.study` must be a numeric vector" =
      !missing(grid.study) && .isNumericVector(grid.study) && length(grid.study) > 1L,
    "`grid.meta` must be a numeric vector" =
      !missing(grid.meta) && .isNumericVector(grid.meta) && length(grid.meta) > 1L,
    "`grid.meta` must contain `grid.study`" = all(grid.study %in% grid.meta))

  n_bin_meta <- length(grid.meta) - 1L
  n_bin_study <- length(grid.study) - 1L

  index <- findInterval(grid.meta, grid.study)
  index <- utils::head(index, -1L)

  # Taking care of zeros and out-of-boundary index
  store_zeros <- which(is.na(index) | {index == 0L} | {index > n_bin_study})
  index[store_zeros] <- 1L

  HXc <- FBM(nrow = n_bin_meta, ncol = ncol(study.HX),
             type = "double", init = 0.0)
  completed <- FALSE

  on.exit({
    if (!completed) {
      unused_files <- HXc$backingfile
      rm(HXc)
      gc()
      .removeTempFBMFiles(unused_files)
    }
  }, add = TRUE)

  for (j0 in seq.int(1L, n_bin_meta, by = 100L)) {
    j1 <- min(j0 + 100L - 1L, n_bin_meta)
    rows_meta <- j0:j1
    rows_study <- index[rows_meta]

    # pull submatrix into RAM
    block <- study.HX[rows_study, , drop = FALSE]

    # zero invalid rows
    bad <- which(rows_meta %in% store_zeros)
    if (length(bad) > 0L) {
      block[bad, ] <- 0.0
    }

    HXc[rows_meta, ] <- block
  }

  completed <- TRUE

  HXc
}


#' Shift Study-Specific Summary Statistics to Aligned Summary Statistic
#'
#' @description This function takes a list of study-specific summary statistics,
#' including a study-specific grid vector, score statistics, covariance matrices,
#' as well as a meta grid vector as input and returns aligned summary statistics.
#'
#' @noRd
#' @param study.data A list that contains `$grid` a vector of the grid boundaries;
#'  `$SSA` the score statistic for group A; `$SSB` the score statistic for group
#'  B; `$HAX` an Lxp matrix of H_A x; `$HBX` an Lxp matrix of H_B X;
#'  `$HAHA` an LxL matrix; `$HAHB` an LxL matrix; and `$HBHB` an LxL matrix.
#' @param meta.grid A vector. The grid boundaries of the combined studies.
#' @return A list. The aligned summary statistics.
#' @keywords internal
.alignStudyToMeta <- function(study.data, meta.grid) {

  required_fields <- c(
    "grid", "SSA", "SSB",
    "HAHA", "HAHB", "HBHB", "HAX", "HBX"
  )

  stopifnot(
    "`study.data` must be a list of summary statistics in Worker-Output form" =
      !missing(study.data) &&
      is.list(study.data) &&
      all(required_fields %in% names(study.data)),

    "`meta.grid` must be a numeric vector" =
      !missing(meta.grid) &&
      .isNumericVector(meta.grid) &&
      length(meta.grid) > 1L,

    "`meta.grid` must contain `grid.study`" =
      all(study.data$grid %in% meta.grid)
  )

  study_grid <- study.data$grid

  result <- list()
  completed <- FALSE

  on.exit({
    if (!completed) {
      unused_files <- .getFBMFiles(result)

      rm(result)
      gc()

      .removeTempFBMFiles(
        unused_files,
        protected_files = .getFBMFiles(study.data)
      )
    }
  }, add = TRUE)

  # Grid corresponding to the aligned summary statistics
  result$grid <- meta.grid

  # Align per-base-pair score vectors
  for (field in c("SSA", "SSB")) {
    result[[field]] <- .dotMatch(
      study.data[[field]],
      study_grid,
      meta.grid
    )
  }

  # Align covariance components
  for (field in c("HAHA", "HAHB", "HBHB")) {
    result[[field]] <- .dotHH(
      study.data[[field]],
      study_grid,
      meta.grid
    )
  }

  # Align covariate adjustment factors
  for (field in c("HAX", "HBX")) {
    result[[field]] <- .dotHX(
      study.data[[field]],
      study_grid,
      meta.grid
    )
  }

  completed <- TRUE

  result
}

#' Align All Summary Statistics from a Single Study
#'
#' @param study.data A chromosome-specific list of
#'   study-specific summary statistics.
#' @param meta.grid A numeric vector of federated
#'   fragment boundaries.
#' @return A list of aligned summary statistics,
#'   preserving the event-specific organization.
#' @noRd
.alignAllStudyToMeta <- function(study.data, meta.grid) {

  result <- list()

  types <- intersect(
    c("DEL", "DUP"),
    names(study.data)
  )

  # Align event-specific summary statistics
  for (type in types) {
    result[[type]] <- .alignStudyToMeta(
      study.data[[type]],
      meta.grid
    )
  }

  # Align cross-event covariance components
  if (all(c("DEL", "DUP") %in% types)) {

    cross_fields <- c(
      "HAHA", "HAHB", "HBHA", "HBHB"
    )

    stopifnot(
      "Cross-event covariance components are required" =
        is.list(study.data$DUPDEL) &&
        all(cross_fields %in% names(study.data$DUPDEL)),

      "DEL and DUP must share the same study-specific grid" =
        identical(
          study.data$DEL$grid,
          study.data$DUP$grid
        )
    )

    study_grid <- study.data$DUP$grid

    # Call the generic from within the package namespace so that S3
    # dispatch finds the unregistered internal methods.
    result$DUPDEL <- lapply(
      study.data$DUPDEL[cross_fields],
      function(x) {
        .dotHH(
          x,
          grid.study = study_grid,
          grid.meta = meta.grid
        )
      }
    )
  }

  result
}
