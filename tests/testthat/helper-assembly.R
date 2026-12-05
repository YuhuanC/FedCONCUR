# Shared fixtures for the coordinator assembly tests.

# Studies built from individual-level indicator matrices on grids coarser
# than the common grid, so that every quantity has an independent dense
# reference. The individual-level pieces travel along as an attribute.
make_assembly_studies <- function(seed = 1,
                                  types = list(c("DEL", "DUP"),
                                               c("DEL", "DUP"))) {

  fine <- seq(0, 1000, by = 100)

  grids <- list(
    fine[c(1, 2, 4, 5, 7, 9, 11)],
    fine[c(1, 3, 4, 6, 8, 10, 11)]
  )

  meta <- sort(unique(unlist(grids)))

  sp <- function(x) Matrix::Matrix(x, sparse = TRUE)

  studies <- withr::with_seed(seed, {

    lapply(seq_along(grids), function(s) {

      grid <- grids[[s]]
      L <- length(grid) - 1L
      n <- 12L

      X <- cbind(1, rnorm(n))
      v <- runif(n, 0.5, 2)

      e <- eigen(crossprod(X, X * v), symmetric = TRUE)
      xtx_inv_sqrt <- e$vectors %*% diag(1 / sqrt(e$values)) %*% t(e$vectors)

      HA <- list()
      HB <- list()

      for (type in types[[s]]) {
        H <- matrix(rbinom(n * L, 1, 0.4), n, L)
        # a fragment nobody carries, different per type
        H[, if (type == "DEL") 2L else L] <- 0
        HA[[type]] <- H
        # group B events are a subset of group A events
        HB[[type]] <- H * matrix(rbinom(n * L, 1, 0.6), n, L)
      }

      study <- list()

      for (type in types[[s]]) {
        study[[type]] <- list(
          grid = grid,
          SSA = rnorm(L),
          SSB = rnorm(L),
          HAHA = sp(crossprod(HA[[type]], HA[[type]] * v)),
          HAHB = sp(crossprod(HA[[type]], HB[[type]] * v)),
          HBHB = sp(crossprod(HB[[type]], HB[[type]] * v)),
          HAX = sp(crossprod(HA[[type]], X * v) %*% xtx_inv_sqrt),
          HBX = sp(crossprod(HB[[type]], X * v) %*% xtx_inv_sqrt)
        )
      }

      if (all(c("DEL", "DUP") %in% types[[s]])) {
        study$DUPDEL <- list(
          HAHA = sp(crossprod(HA$DUP, HA$DEL * v)),
          HAHB = sp(crossprod(HA$DUP, HB$DEL * v)),
          HBHA = sp(crossprod(HB$DUP, HA$DEL * v)),
          HBHB = sp(crossprod(HB$DUP, HB$DEL * v))
        )
      }

      attr(study, "individual") <- list(
        HA = HA, HB = HB, X = X, v = v, xtx_inv_sqrt = xtx_inv_sqrt
      )

      study
    })
  })

  list(studies = studies, meta = meta)
}


# Dense reference from the individual-level data: expand each subject's
# indicators to the common grid, form the full covariance of the stacked
# score vector (A-DEL, A-DUP, B-DEL, B-DUP), adjust, weight, drop inactive
reference_assembly <- function(studies, meta, tol = 1e-15) {

  Lm <- length(meta) - 1L

  types_present <- unique(unlist(lapply(studies, function(s) {
    intersect(c("DEL", "DUP"), names(s))
  })))

  sets <- list(c("A", "DEL"), c("A", "DUP"), c("B", "DEL"), c("B", "DUP"))
  sets <- Filter(function(st) st[2L] %in% types_present, sets)

  N <- Lm * length(sets)
  V <- matrix(0, N, N)
  SS <- numeric(N)

  for (study in studies) {

    ind <- attr(study, "individual")
    grid <- study[[intersect(c("DEL", "DUP"), names(study))[1L]]]$grid
    Ls <- length(grid) - 1L

    E <- matrix(0, Lm, Ls)
    E[cbind(seq_len(Lm), findInterval(meta[-length(meta)], grid))] <- 1

    G <- do.call(cbind, lapply(sets, function(st) {
      H <- if (st[1L] == "A") ind$HA[[st[2L]]] else ind$HB[[st[2L]]]
      if (is.null(H)) matrix(0, nrow(ind$X), Lm) else H %*% t(E)
    }))

    GX <- crossprod(G, ind$X * ind$v) %*% ind$xtx_inv_sqrt

    V <- V + crossprod(G, G * ind$v) - tcrossprod(GX)

    SS <- SS + unlist(lapply(sets, function(st) {
      ev <- study[[st[2L]]]
      if (is.null(ev)) numeric(Lm) else drop(E %*% ev[[paste0("SS", st[1L])]])
    }))
  }

  len <- rep(diff(meta), length(sets))
  w <- sqrt(len)

  Phi <- V * tcrossprod(w)
  active <- rowSums(abs(Phi) > tol) > 0L

  list(
    TS = sum(len * SS^2),
    Phi = Phi[active, active, drop = FALSE]
  )
}


# Every matrix component of a study as a file-backed matrix
to_fbm_study <- function(study) {

  for (type in intersect(c("DEL", "DUP", "DUPDEL"), names(study))) {

    study[[type]] <- lapply(study[[type]], function(x) {
      if (inherits(x, "Matrix") || is.matrix(x)) {
        bigstatsr::as_FBM(as.matrix(x))
      } else {
        x
      }
    })
  }

  study
}


# Temporary FBM backing files currently on disk
bk_files <- function() {
  list.files(tempdir(), pattern = "\\.bk$", full.names = TRUE)
}
