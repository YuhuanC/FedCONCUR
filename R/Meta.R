#' Compute the Federated Test Statistic for One CNV Event Type
#'
#' Aggregate aligned fragment-level score statistics across
#' participating studies and compute the federated test statistic
#' using the common genomic fragment lengths.
#'
#' @param meta.data A list containing aligned study-specific summary
#'   statistics for a single CNV event type (DEL or DUP), together
#'   with a \code{meta} element for storing aggregated results.
#'   Each study-specific element must contain \code{SSA} and
#'   \code{SSB}, the aligned score statistics for groups A and B,
#'   respectively.
#' @param meta.grid A numeric vector of common genomic fragment
#'   boundaries across participating studies.
#'
#' @return The updated \code{meta.data} list with the federated
#'   test statistic stored in \code{meta$TS}. Study-specific
#'   \code{SSA} and \code{SSB} are removed after aggregation.
#'   Other summary statistic components are retained.
#'
#' @include Worker.R
#' @noRd
.computeTSMeta <- function(meta.data, meta.grid) {

  meta_obj <- which(names(meta.data) == "meta")
  meta_hold <- meta.data$meta
  meta.data$meta <- NULL

  sum_SSA <- lapply(meta.data, "[[", "SSA") |> do.call(what = cbind)
  sum_SSA <- rowSums(sum_SSA)

  sum_SSB <- lapply(meta.data, "[[", "SSB") |> do.call(what = cbind)
  sum_SSB <- rowSums(sum_SSB)

  meta.data <- lapply(meta.data, function(x) {x$SSA <- NULL; x$SSB <- NULL; x})

  meta_hold$TS <- .computeTS(sum_SSA, meta.grid) + .computeTS(sum_SSB, meta.grid)

  meta.data$meta <- meta_hold
  meta.data

}

#' Eigenvalues of the covariance matrix
#'
#' @noRd
.eigen <- function(phi, ...) {
  UseMethod(".eigen", phi)
}

#' Eigenvalues of a dense matrix
#'
#' @noRd
#' @param phi A matrix. The covariance.
#' @param .force_method Internal: "lowrank" (default) or "base", for tests.
#' @param block.size An integer. Columns per pivoted Cholesky step.
#'
#' @return A numeric vector. The nonzero eigenvalues ("lowrank") or all
#'   eigenvalues ("base"), decreasing.
#' @keywords internal
.eigen.matrix <- function(
    phi,
    .force_method = c("lowrank", "base"),
    block.size = 64L,
    ...) {

  method <- match.arg(.force_method)

  if (method == "base") {
    return(tryCatch(
      eigen(phi, symmetric = TRUE, only.values = TRUE)$values,
      error = function(e) {
        stop("unable to obtain eigenvalues\n\t", e$message, call. = FALSE)
      }
    ))
  }

  .lowRankEigen(
    d = diag(phi),
    get_cols = function(idx) phi[, idx, drop = FALSE],
    block.size = block.size
  )
}

#' Eigenvalues of a Matrix object
#'
#' @noRd
#' @keywords internal
.eigen.Matrix <- function(phi, ...) {
  .eigen.matrix(as.matrix(phi), ...)
}

#' Eigenvalues of an FBM
#'
#' @noRd
#' @param phi An FBM. The covariance.
#' @param block.size An integer. Columns read per pivoted Cholesky step.
#'
#' @return A numeric vector. The nonzero eigenvalues, decreasing.
#'
#' @import bigstatsr
#' @keywords internal
.eigen.FBM <- function(phi, block.size = 64L, ...) {

  .lowRankEigen(
    d = .diagFBM(phi),
    get_cols = function(idx) phi[, idx, drop = FALSE],
    block.size = block.size
  )
}

#' Nonzero eigenvalues of a PSD matrix by blocked pivoted Cholesky
#'
#' Factors \eqn{\Phi = L L^T} greedily from the diagonal and column reads,
#' stopping when every residual diagonal entry is at or below
#' \code{.eigenCutoff()}, and returns the eigenvalues of \eqn{L^T L}.
#'
#' @noRd
#' @param d A numeric vector. The diagonal of \eqn{\Phi}.
#' @param get_cols A function. Returns the requested columns of \eqn{\Phi}
#'   as a dense matrix.
#' @param block.size An integer. Columns per step.
#'
#' @return A numeric vector. The nonzero eigenvalues, decreasing; length
#'   zero if \eqn{\Phi} is numerically zero.
#' @keywords internal
.lowRankEigen <- function(d, get_cols, block.size = 64L) {

  n <- length(d)
  cutoff <- .eigenCutoff(d)

  if (any(d < -cutoff)) {
    warning("Negative diagonal detected in the covariance matrix.")
  }
  d[d < 0] <- 0

  blocks <- list()
  negative <- FALSE

  repeat {

    active <- which(d > cutoff)
    if (length(active) == 0L) break

    # pivots: the largest residual diagonal entries
    P <- active[order(d[active], decreasing = TRUE)]
    P <- P[seq_len(min(block.size, length(P)))]

    # residual columns
    C <- get_cols(P)
    if (!is.matrix(C)) C <- as.matrix(C)
    for (Lk in blocks) {
      C <- C - Lk %*% t(Lk[P, , drop = FALSE])
    }

    S <- C[P, , drop = FALSE]
    S <- (S + t(S)) / 2

    R <- suppressWarnings(chol(S, pivot = TRUE, tol = cutoff))
    rk <- attr(R, "rank")

    if (rk > 0L) {
      piv <- attr(R, "pivot")[seq_len(rk)]
      R11 <- R[seq_len(rk), seq_len(rk), drop = FALSE]

      # L_k = C[, piv] R11^{-1}
      Lk <- t(backsolve(R11, t(C[, piv, drop = FALSE]), transpose = TRUE))

      d <- d - rowSums(Lk * Lk)
      blocks[[length(blocks) + 1L]] <- Lk
    }

    if (any(d < -cutoff)) negative <- TRUE

    d[P] <- 0
    d[d < 0] <- 0
  }

  if (negative) {
    warning("Negative eigenvalues detected in the covariance matrix.")
  }

  if (length(blocks) == 0L) return(numeric(0))

  # Gram matrix L'L, block by block
  widths <- vapply(blocks, ncol, integer(1L))
  ends <- cumsum(widths)
  starts <- ends - widths + 1L
  r <- ends[length(ends)]

  G <- matrix(0, r, r)
  for (i in seq_along(blocks)) {
    ri <- starts[i]:ends[i]
    for (j in i:length(blocks)) {
      rj <- starts[j]:ends[j]
      Gij <- crossprod(blocks[[i]], blocks[[j]])
      G[ri, rj] <- Gij
      if (j > i) G[rj, ri] <- t(Gij)
    }
  }

  eigen(G, symmetric = TRUE, only.values = TRUE)$values
}

#' Cutoff below which an eigenvalue is treated as zero
#'
#' @noRd
#' @param lambda A numeric vector. Eigenvalues.
#' @param rel.tol A numeric. Tolerance relative to \code{max(abs(lambda))}.
#' @param abs.tol A numeric. Absolute floor.
#'
#' @return A non-negative scalar.
#' @keywords internal
.eigenCutoff <- function(lambda, rel.tol = 1e-10, abs.tol = 1e-8) {

  lambda <- lambda[is.finite(lambda)]

  if (length(lambda) == 0L) {
    return(abs.tol)
  }

  max(rel.tol * max(abs(lambda)), abs.tol)
}

#' Calculated Davies and Liu P-values
#'
#' @noRd
#' @param q A numeric vector. The value at which the distribution function is
#'   to be evaluated. Equivalent of `q` input in CompQuadForm::davies() and
#'   CompQuadForm::liu().
#' @param lambda A numeric vector. The eigenvalues.
#' @param method A character. Specifying the name of method.
#'
#' @return A named numeric vector. Element "davies" contains the probability
#'   as estimated by CompQuadForm::davies(); element "liu" contains the
#'   probability as estimated by CompQuadForm::liu().
#'
#' @importFrom CompQuadForm davies liu
#' @keywords internal

.getPValues <- function(q, lambda, method) {

  stopifnot(
    "`q` must be a numeric vector" = !missing(q) && .isNumericVector(q),
    "`lambda` must be a numeric vector" = !missing(lambda) &&
      is.numeric(lambda) && is.vector(lambda, mode = "numeric")
  )

  if (length(lambda) == 0L) stop("all eigenvalues are 0", call. = FALSE)

  cutoff <- .eigenCutoff(lambda)

  if (any(lambda < -cutoff)) {
    warning(
      "Negative eigenvalues detected in the covariance matrix."
    )
  }

  lambda <- lambda[abs(lambda) > cutoff]

  if (length(lambda) == 0L) stop("all eigenvalues are 0", call. = FALSE)

  pv_davies <- tryCatch(davies(q, lambda = lambda)$Qq,
                        error = function(e) {
                          stop("unable to complete davies in ", method, "\n\t",
                               e$message, call. = FALSE)
                        })

  pv_liu <- tryCatch(liu(q, lambda = lambda),
                     error = function(e) {
                       stop("unable to complete liu in ", method, "\n\t",
                            e$message, call. = FALSE)
                     })

  c("davies" = pv_davies, "liu" = pv_liu)

}

#' Collect FBM backing file paths
#' @noRd
.getFBMFiles <- function(x) {

  if (inherits(x, "FBM")) {
    return(normalizePath(
      x$backingfile,
      winslash = "/",
      mustWork = FALSE
    ))
  }

  if (is.list(x)) {
    return(unique(as.character(unlist(
      lapply(x, .getFBMFiles),
      use.names = FALSE
    ))))
  }

  character(0)
}

#' Remove unused temporary FBM backing files
#' @noRd
.removeTempFBMFiles <- function(
    files,
    protected_files = character(0),
    retained_files = character(0)) {

  normalize_files <- function(x) {
    unique(normalizePath(
      as.character(x),
      winslash = "/",
      mustWork = FALSE
    ))
  }

  files <- setdiff(
    normalize_files(files),
    normalize_files(c(protected_files, retained_files))
  )

  if (length(files) == 0L) {
    return(invisible(NULL))
  }

  tmp_root <- normalizePath(
    tempdir(),
    winslash = "/",
    mustWork = TRUE
  )

  files <- files[
    startsWith(files, paste0(tmp_root, "/")) &
      endsWith(files, ".bk")
  ]

  files <- files[file.exists(files)]

  if (length(files) > 0L) {

    status <- unlink(files)

    if (status != 0L) {
      warning(
        "Unable to remove some temporary FBM backing files.",
        call. = FALSE
      )
    }
  }

  invisible(NULL)
}

#' Perform Federated CNV Association Analysis
#'
#' Perform federated CNV association analysis by combining
#' study-specific summary statistics from multiple studies without
#' requiring individual-level data sharing.
#'
#' @details
#' This function is intended for use at the coordinating center
#' of a federated analysis. Study-specific summary statistics can
#' be obtained directly from \code{\link{get_SS}} or retrieved from
#' saved files using \code{\link{load_chr_stats}}.
#'
#' The function constructs a common genomic fragment grid from
#' study-specific fragment boundaries, aligns the summary statistics
#' to the common grid, and aggregates the aligned score statistics
#' and covariance matrix components. Covariate adjustment is performed
#' separately for each study before covariance aggregation, allowing
#' participating studies to have different covariate sets and
#' covariate effects.
#'
#' Participating studies may contain deletion (DEL) statistics,
#' duplication (DUP) statistics, or both. When both event types
#' are present within a study, the corresponding cross-event
#' covariance components (\code{DUPDEL}) must also be provided.
#' These components account for the dependence between deletion
#' and duplication score statistics in the federated association test.
#'
#' Fragment-length weighting is applied using the common genomic
#' fragment grid after alignment and aggregation.
#'
#' Both in-memory and file-backed matrix representations are
#' supported. If any participating study contains file-backed
#' matrices, the remaining in-memory matrix components are
#' automatically converted to file-backed matrices, and the
#' federated analysis is performed using the file-backed
#' implementation.
#'
#' @param ... Two or more chromosome-specific lists of summary
#'   statistics from different studies, as generated by
#'   \code{get_SS()} or retrieved using \code{load_chr_stats()}.
#'   All inputs must correspond to the same chromosome and use
#'   consistent genomic coordinates, phenotype definitions, and
#'   CNV copy number thresholds.
#'
#' @return A named numeric vector containing two p-values for
#'   the federated CNV association test:
#'   \describe{
#'     \item{davies}{The p-value calculated using Davies' method
#'       via \code{CompQuadForm::davies()}.}
#'     \item{liu}{The p-value calculated using Liu's moment-matching
#'       approximation via \code{CompQuadForm::liu()}.}
#'   }
#'   Both methods evaluate the null distribution of the federated
#'   test statistic as a weighted sum of independent chi-squared
#'   random variables. Davies' method is generally recommended for inference,
#'   while Liu's approximation provides an alternative when
#'   numerical difficulties arise with Davies' method.
#'
#' @seealso \code{\link{get_SS}}, \code{\link{save_res}},
#'   \code{\link{load_chr_stats}}
#'
#' @name FedCONCUR
#' @include Align.R Sum.R Phi.R
#'
#' @examples
#' # Example: federated association analysis with two studies
#' data(study1)
#' data(study2)
#'
#' cutoff.dup <- 2
#' cutoff.del <- 2
#' formula_bin <- PHEB ~ SEX + X
#'
#' # Worker site 1: generate study-specific summary statistics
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
#' # Worker site 2: generate study-specific summary statistics
#' s2_SS <- get_SS(
#'   cnvData = study2$cnv,
#'   phenoData = study2$pheno,
#'   cutoff.dup = cutoff.dup,
#'   cutoff.del = cutoff.del,
#'   formula = formula_bin,
#'   covData = study2$cov,
#'   phenoType = "bin",
#'   chr = 1,
#'   use.big.memory = FALSE,
#'   save_dir = NULL
#' )
#'
#' # Coordinating center: perform federated association analysis
#' res_p <- FedCONCUR(s1_SS$chr1, s2_SS$chr1)
#' res_p
#'
#' @export
FedCONCUR <- function(...) {
  meta.data <- list(...)

  required_fields <- c(
    "grid", "SSA", "SSB",
    "HAHA", "HAHB", "HBHB", "HAX", "HBX"
  )

  required_cross_fields <- c(
    "HAHA", "HAHB", "HBHA", "HBHB"
  )

  valid_study <- function(x) {
    if (!is.list(x)) return(FALSE)

    types <- intersect(c("DEL", "DUP"), names(x))
    if (length(types) == 0L) return(FALSE)

    # Validate event-specific summary statistics
    valid_events <- all(vapply(types, function(type) {
      is.list(x[[type]]) &&
        all(required_fields %in% names(x[[type]]))
    }, logical(1)))

    if (!valid_events) return(FALSE)

    # Require cross-event components when both events exist
    if (all(c("DEL", "DUP") %in% types)) {
      return(
        is.list(x$DUPDEL) &&
          all(required_cross_fields %in% names(x$DUPDEL))
      )
    }

    TRUE
  }

  stopifnot(
    "At least two studies are required" =
      length(meta.data) > 1L,
    "Each study must contain valid event-specific and, when required, cross-event summary statistics" =
      all(vapply(meta.data, valid_study, logical(1)))
  )

  use.big.memory <- any(vapply(
    meta.data,
    .hasFBM,
    logical(1)
  ))

  protected_files <- if (use.big.memory) {
    .getFBMFiles(meta.data)
  } else {
    character(0)
  }

  if (use.big.memory) {
    meta.data <- lapply(meta.data, .convertStudyToFBM)
  }

  # Identify available event types across studies
  event_types <- c("DEL", "DUP")

  available_types <- event_types[vapply(
    event_types,
    function(type) {
      any(vapply(meta.data, function(study) {
        !is.null(study[[type]])
      }, logical(1)))
    },
    logical(1)
  )]

  # Construct a common grid from all available event types
  meta_grid <- sort(unique(unlist(
    lapply(meta.data, function(study) {
      types <- intersect(event_types, names(study))
      lapply(study[types], `[[`, "grid")
    })
  )))

  # Align study-specific summary statistics to the federated grid
  aligned.data <- lapply(
    meta.data,
    .alignAllStudyToMeta,
    meta.grid = meta_grid
  )

  if (use.big.memory) {

    unused_files <- .getFBMFiles(meta.data)
    retained_files <- .getFBMFiles(aligned.data)

    rm(meta.data)
    gc()

    .removeTempFBMFiles(
      unused_files,
      protected_files,
      retained_files
    )

  } else {

    rm(meta.data)
  }

  # Aggregate covariate-adjusted cross-event covariance components
  cross_meta <- .sumCrossHH(
    aligned.data,
    use.big.memory = use.big.memory
  )

  if (use.big.memory) {

    unused_files <- .getFBMFiles(
      lapply(aligned.data, `[[`, "DUPDEL")
    )

    aligned.data <- lapply(aligned.data, function(x) {
      x$DUPDEL <- NULL
      x
    })

    gc()

    .removeTempFBMFiles(
      unused_files,
      protected_files,
      .getFBMFiles(list(aligned.data, cross_meta))
    )
  }

  # Regroup aligned summary statistics by event type
  meta <- lapply(available_types, function(type) {
    Filter(
      Negate(is.null),
      lapply(aligned.data, `[[`, type)
    )
  })

  names(meta) <- available_types

  rm(aligned.data)

  # Aggregate within-event summary statistics
  for (type in names(meta)) {

    meta[[type]]$meta <- list()

    meta[[type]] <- .computeTSMeta(
      meta[[type]],
      meta_grid
    )

    if (use.big.memory) {
      unused_files <- .getFBMFiles(meta[[type]])
    }

    meta[[type]] <- .sumHAHA(
      meta[[type]],
      use.big.memory = use.big.memory
    )

    meta[[type]] <- .sumHAHB(
      meta[[type]],
      use.big.memory = use.big.memory
    )

    meta[[type]] <- .sumHBHB(
      meta[[type]],
      use.big.memory = use.big.memory
    )

    meta[[type]] <- .rmStudies(meta[[type]])

    if (use.big.memory) {

      gc()

      .removeTempFBMFiles(
        unused_files,
        protected_files,
        .getFBMFiles(list(meta, cross_meta))
      )
    }
  }

  # Sum event-specific test statistics
  TSmeta <- sum(vapply(
    meta,
    function(x) x$meta$TS,
    numeric(1)
  ))

  # Combine covariance blocks only if both types exist
  if (all(c("DEL", "DUP") %in% names(meta))) {

    combined <- .combineDELDUP(
      meta$DEL,
      meta$DUP,
      cross_meta = cross_meta,
      use.big.memory = use.big.memory
    )

  } else {

    combined <- meta[[1L]]
  }

  if (use.big.memory) {

    unused_files <- .getFBMFiles(
      list(meta, cross_meta)
    )

    rm(meta, cross_meta)
    gc()

    .removeTempFBMFiles(
      unused_files,
      protected_files,
      .getFBMFiles(combined)
    )
  }

  Phi <- .combineBlocks(combined$meta, meta_grid)

  if (use.big.memory) {

    unused_files <- .getFBMFiles(combined)

    rm(combined)
    gc()

    .removeTempFBMFiles(
      unused_files,
      protected_files,
      .getFBMFiles(Phi)
    )
  }

  ee_meta <- .eigen(Phi)

  if (use.big.memory) {

    unused_files <- .getFBMFiles(Phi)

    rm(Phi)
    gc()

    .removeTempFBMFiles(
      unused_files,
      protected_files
    )

  } else {

    rm(Phi)
  }

  .getPValues(
    q = TSmeta,
    lambda = ee_meta,
    method = "meta"
  )
}


#' Retrieve saved study-specific summary statistics
#'
#' @param chr_name A character. Chromosome name, e.g. \code{"chr1"}.
#' @param save_dir A directory path where study-specific summary
#'   statistics were saved.
#' @param use.big.memory Logical. If \code{TRUE}, reattach file-backed
#'   matrices and load the accompanying RDS files, if applicable.
#'   If \code{FALSE}, load summary statistics from \code{SS.rds} files.
#'   The value must match the storage format used when saving the
#'   summary statistics.
#'
#' @return A list of chromosome-specific summary statistics with
#'   elements \code{DUP} and/or \code{DEL}, depending on the available
#'   CNV event types. When both event types are present, the list
#'   also contains \code{DUPDEL}, which stores the cross-event
#'   covariance components. The returned list has the same structure
#'   as the chromosome-specific output from \code{get_SS()} and can
#'   be directly supplied to \code{FedCONCUR()}.
#'
#' @details When both deletion and duplication summary statistics
#'   are present, the corresponding cross-event covariance
#'   components are required.
#'
#' @describeIn Meta Retrieve saved study-specific summary statistics.
#' @importFrom stats setNames
#' @examples
#' # Example: federated meta-analysis with two studies, loading study 1 summary statistics
#' data(study1)
#' data(study2)
#'
#' cutoff.dup <- 2
#' cutoff.del <- 2
#' formula_bin <- PHEB ~ SEX + X
#'
#' # Generate summary statistics for each study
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
#' tmp <- withr::local_tempdir()
#' save_dir <- file.path(tmp, "study1")
#' res_s1 <- save_res(s1_SS, save_dir)
#'
#' loaded_s1 <- load_chr_stats("chr1", save_dir)
#'
#' s2_SS <- get_SS(
#'   cnvData = study2$cnv,
#'   phenoData = study2$pheno,
#'   cutoff.dup = cutoff.dup,
#'   cutoff.del = cutoff.del,
#'   formula = formula_bin,
#'   covData = study2$cov,
#'   phenoType = "bin",
#'   chr = 1,
#'   use.big.memory = FALSE,
#'   save_dir = NULL
#' )
#'
#' # Combine study-specific summary statistics
#' res_p <- FedCONCUR(loaded_s1, s2_SS$chr1)
#' res_p
#' @export
load_chr_stats <- function(chr_name, save_dir, use.big.memory = FALSE) {

  stopifnot(
    "`save_dir` must be provided" =
      !missing(save_dir) && !is.null(save_dir),

    "`chr_name` must be specified" =
      !missing(chr_name)
  )

  chr_dir <- file.path(save_dir, chr_name)

  if (!dir.exists(chr_dir)) {
    stop("Chromosome directory not found: ", chr_dir,
         call. = FALSE)
  }

  load_one_type <- function(type) {

    type_dir <- file.path(chr_dir, type)

    if (!dir.exists(type_dir)) {
      stop("CNV type directory not found: ", type_dir,
           call. = FALSE)
    }

    # Define expected components for each type
    if (type == "DUPDEL") {

      fbm_names <- c("HAHA", "HAHB", "HBHA", "HBHB")
      rds_names <- character(0)

    } else {

      fbm_names <- c("HAHA", "HAHB", "HBHB", "HAX", "HBX")
      rds_names <- c("grid", "SSA", "SSB")
    }

    required_fields <- c(rds_names, fbm_names)

    # List all files in the directory
    files_in_dir <- dir(type_dir)

    fbm_files <- paste0(fbm_names, ".rds")

    found <- fbm_files[fbm_files %in% files_in_dir]
    missing_files <- setdiff(fbm_files, found)

    if (isTRUE(use.big.memory)) {

      # Case 1: big.memory = TRUE

      small_stats <- list()

      # Only DEL and DUP have small statistics
      if (length(rds_names) > 0L) {

        file_name <- "wo_FBM.rds"

        if (file_name %in% files_in_dir) {

          message(
            "Found Small Statistics Bundle: ",
            file_name, " in ", type_dir
          )

        } else {

          stop(
            "Missing Small Statistics Bundle: ",
            file_name, " in ", type_dir,
            call. = FALSE
          )
        }

        small_stats <- readRDS(
          file.path(type_dir, file_name)
        )

        if (!is.list(small_stats) ||
            !all(rds_names %in% names(small_stats))) {

          stop(
            "Invalid Small Statistics Bundle in ",
            type_dir,
            call. = FALSE
          )
        }
      }

      # Check whether all required FBMs exist
      if (length(missing_files) > 0L) {

        stop(
          "Missing FBM files in ", type_dir, ":\n  - ",
          paste(missing_files, collapse = "\n  - "),
          call. = FALSE
        )

      } else {

        message(
          "Found FBM Files in ", type_dir, ": ",
          paste(found, collapse = ", ")
        )
      }

      # Reattach FBMs from their .rds metadata
      fbm_stats <- lapply(fbm_names, function(nm) {

        bigstatsr::big_attach(
          file.path(type_dir, paste0(nm, ".rds"))
        )
      })

      names(fbm_stats) <- fbm_names

      stats <- c(small_stats, fbm_stats)

    } else {

      # Case 2: big.memory = FALSE

      if (length(found) > 0L) {

        message(
          "FBM Files are present in ", type_dir,
          " but will be ignored because ",
          "use.big.memory = FALSE."
        )
      }

      file_name <- "SS.rds"

      if (file_name %in% files_in_dir) {

        message(
          "Found Summary Statistics (Matrices Version): ",
          file_name, " in ", type_dir
        )

      } else {

        stop(
          "Missing Summary Statistics (Matrices Version): ",
          file_name, " in ", type_dir,
          call. = FALSE
        )
      }

      stats <- readRDS(file.path(type_dir, file_name))
    }

    # Validate loaded summary statistics
    if (!is.list(stats) ||
        !all(required_fields %in% names(stats))) {

      stop(
        "Incomplete summary statistics in ", type_dir,
        call. = FALSE
      )
    }

    stats[required_fields]
  }

  # Identify available within-event statistics
  event_types <- c("DUP", "DEL")

  available_types <- event_types[
    dir.exists(file.path(chr_dir, event_types))
  ]

  if (length(available_types) == 0L) {

    stop(
      "No DEL or DUP directories found in: ",
      chr_dir,
      call. = FALSE
    )
  }

  # Check cross-event statistics
  has_cross <- dir.exists(file.path(chr_dir, "DUPDEL"))

  if (all(c("DUP", "DEL") %in% available_types)) {

    if (!has_cross) {

      stop(
        "Missing DUPDEL directory in: ", chr_dir,
        ". Cross-event covariance components are required ",
        "when both DEL and DUP are present.",
        call. = FALSE
      )
    }

    available_types <- c(available_types, "DUPDEL")

  } else if (has_cross) {

    stop(
      "DUPDEL directory found without both DEL and DUP in: ",
      chr_dir,
      call. = FALSE
    )
  }

  stats <- setNames(
    lapply(available_types, load_one_type),
    available_types
  )

  stats
}
