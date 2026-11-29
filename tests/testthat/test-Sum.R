make_sum_studies <- function(L = 3L) {

  withr::with_seed(12345, {

    grid <- seq_len(L + 1L) * 100

    make_event <- function(p) {

      A <- matrix(rnorm(L * L), L, L)
      B <- matrix(rnorm(L * L), L, L)

      list(
        grid = grid,
        SSA = rnorm(L),
        SSB = rnorm(L),

        HAHA = Matrix::Matrix(
          tcrossprod(A), sparse = TRUE
        ),

        HAHB = Matrix::Matrix(
          matrix(rnorm(L * L), L, L),
          sparse = TRUE
        ),

        HBHB = Matrix::Matrix(
          tcrossprod(B), sparse = TRUE
        ),

        HAX = Matrix::Matrix(
          matrix(rnorm(L * p), L, p),
          sparse = TRUE
        ),

        HBX = Matrix::Matrix(
          matrix(rnorm(L * p), L, p),
          sparse = TRUE
        )
      )
    }

    make_cross <- function() {

      fields <- c("HAHA", "HAHB", "HBHA", "HBHB")

      out <- lapply(fields, function(nm) {

        Matrix::Matrix(
          matrix(rnorm(L * L), L, L),
          sparse = TRUE
        )
      })

      names(out) <- fields

      out
    }

    study1 <- list(
      DUP = make_event(p = 2L),
      DEL = make_event(p = 2L),
      DUPDEL = make_cross()
    )

    study2 <- list(
      DUP = make_event(p = 3L),
      DEL = make_event(p = 3L),
      DUPDEL = make_cross()
    )

    list(study1, study2)
  })
}


make_sum_meta <- function(studies, type = "DEL") {

  out <- lapply(studies, `[[`, type)

  out <- Filter(Negate(is.null), out)

  out$meta <- list()

  out
}


sum_to_matrix <- function(x) {

  if (inherits(x, "FBM")) {
    x[, , drop = FALSE]
  } else {
    as.matrix(x)
  }
}

reference_sum_within <- function(meta.data, x, y) {

  HH <- paste0("H", x, "H", y)
  HX <- paste0("H", x, "X")
  HY <- paste0("H", y, "X")

  studies <- meta.data
  studies$meta <- NULL

  adjusted <- lapply(studies, function(study) {

    sum_to_matrix(study[[HH]]) -
      tcrossprod(
        sum_to_matrix(study[[HX]]),
        sum_to_matrix(study[[HY]])
      )
  })

  Reduce(`+`, adjusted)
}


reference_sum_cross <- function(studies, x, y) {

  HH <- paste0("H", x, "H", y)
  HX <- paste0("H", x, "X")
  HY <- paste0("H", y, "X")

  studies <- Filter(
    function(study) !is.null(study$DUPDEL),
    studies
  )

  if (length(studies) == 0L) {
    return(NULL)
  }

  adjusted <- lapply(studies, function(study) {

    sum_to_matrix(study$DUPDEL[[HH]]) -
      tcrossprod(
        sum_to_matrix(study$DUP[[HX]]),
        sum_to_matrix(study$DEL[[HY]])
      )
  })

  Reduce(`+`, adjusted)
}

test_that(".sumHxHx.Matrix works", {

  studies <- make_sum_studies()

  for (type in c("DEL", "DUP")) {

    meta.data <- make_sum_meta(studies, type)

    for (x in c("A", "B")) {

      HH <- paste0("H", x, "H", x)

      expected <- reference_sum_within(
        meta.data, x, x
      )

      actual <- .sumHxHx.Matrix(
        meta.data, x
      )

      expect_equal(
        as.matrix(actual$meta[[HH]]),
        expected,
        tolerance = 1e-10
      )

      expect_true(
        isSymmetric(actual$meta[[HH]])
      )

      # Aggregated components are removed from
      # the returned study-specific lists.
      expect_null(actual[[1L]][[HH]])
      expect_null(actual[[2L]][[HH]])

      # All other study components are retained.
      for (i in 1:2) {

        remaining <- setdiff(
          names(meta.data[[i]]), HH
        )

        expect_equal(
          actual[[i]][remaining],
          meta.data[[i]][remaining]
        )
      }
    }
  }
})


test_that(".sumHxHy.Matrix works", {

  studies <- make_sum_studies()

  for (type in c("DEL", "DUP")) {

    meta.data <- make_sum_meta(studies, type)

    expected <- reference_sum_within(
      meta.data, "A", "B"
    )

    actual <- .sumHxHy.Matrix(meta.data)

    expect_equal(
      as.matrix(actual$meta$HAHB),
      expected,
      tolerance = 1e-10
    )

    # HAHB is not necessarily symmetric.
    expect_false(isSymmetric(expected))

    expect_null(actual[[1L]]$HAHB)
    expect_null(actual[[2L]]$HAHB)

    for (i in 1:2) {

      remaining <- setdiff(
        names(meta.data[[i]]), "HAHB"
      )

      expect_equal(
        actual[[i]][remaining],
        meta.data[[i]][remaining]
      )
    }
  }
})

test_that(".sumHxHx.FBM works", {

  skip_if_not_installed("bigstatsr")

  # Multiple blocks and a final single-row block.
  studies <- make_sum_studies(L = 201L)

  studies_fbm <- lapply(
    studies, .convertStudyToFBM
  )

  for (type in c("DEL", "DUP")) {

    meta.data <- make_sum_meta(studies, type)

    meta.fbm <- make_sum_meta(
      studies_fbm, type
    )

    for (x in c("A", "B")) {

      HH <- paste0("H", x, "H", x)
      HX <- paste0("H", x, "X")

      expected <- reference_sum_within(
        meta.data, x, x
      )

      actual <- .sumHxHx.FBM(
        meta.fbm, x
      )

      expect_true(
        inherits(actual$meta[[HH]], "FBM")
      )

      expect_equal(
        actual$meta[[HH]][, , drop = FALSE],
        expected,
        tolerance = 1e-8
      )

      expect_null(actual[[1L]][[HH]])
      expect_null(actual[[2L]][[HH]])

      # Original FBMs must remain unchanged.
      for (i in 1:2) {

        for (nm in c(HH, HX)) {

          expect_equal(
            meta.fbm[[i]][[nm]][, , drop = FALSE],
            as.matrix(meta.data[[i]][[nm]]),
            tolerance = 1e-10
          )

          expect_true(file.exists(
            meta.fbm[[i]][[nm]]$backingfile
          ))
        }
      }
    }
  }
})


test_that(".sumHxHy.FBM works", {

  skip_if_not_installed("bigstatsr")

  studies <- make_sum_studies(L = 201L)

  studies_fbm <- lapply(
    studies, .convertStudyToFBM
  )

  for (type in c("DEL", "DUP")) {

    meta.data <- make_sum_meta(studies, type)

    meta.fbm <- make_sum_meta(
      studies_fbm, type
    )

    expected <- reference_sum_within(
      meta.data, "A", "B"
    )

    actual <- .sumHxHy.FBM(meta.fbm)

    expect_true(
      inherits(actual$meta$HAHB, "FBM")
    )

    expect_equal(
      actual$meta$HAHB[, , drop = FALSE],
      expected,
      tolerance = 1e-8
    )

    expect_null(actual[[1L]]$HAHB)
    expect_null(actual[[2L]]$HAHB)

    for (i in 1:2) {

      for (nm in c("HAHB", "HAX", "HBX")) {

        expect_equal(
          meta.fbm[[i]][[nm]][, , drop = FALSE],
          as.matrix(meta.data[[i]][[nm]]),
          tolerance = 1e-10
        )

        expect_true(file.exists(
          meta.fbm[[i]][[nm]]$backingfile
        ))
      }
    }
  }
})

test_that("within-event aggregation wrappers select Matrix backend", {

  studies <- make_sum_studies()

  meta.data <- make_sum_meta(studies)

  expect_equal(
    .sumHAHA(meta.data, use.big.memory = FALSE),
    .sumHxHx.Matrix(meta.data, "A")
  )

  expect_equal(
    .sumHAHB(meta.data, use.big.memory = FALSE),
    .sumHxHy.Matrix(meta.data)
  )

  expect_equal(
    .sumHBHB(meta.data, use.big.memory = FALSE),
    .sumHxHx.Matrix(meta.data, "B")
  )
})


test_that("within-event aggregation wrappers select FBM backend", {

  skip_if_not_installed("bigstatsr")

  studies <- make_sum_studies()

  studies_fbm <- lapply(
    studies, .convertStudyToFBM
  )

  meta.data <- make_sum_meta(studies)

  meta.fbm <- make_sum_meta(studies_fbm)

  wrappers <- list(
    HAHA = .sumHAHA,
    HAHB = .sumHAHB,
    HBHB = .sumHBHB
  )

  for (nm in names(wrappers)) {

    fun <- wrappers[[nm]]

    expected <- fun(
      meta.data,
      use.big.memory = FALSE
    )

    actual <- fun(
      meta.fbm,
      use.big.memory = TRUE
    )

    expect_true(
      inherits(actual$meta[[nm]], "FBM")
    )

    expect_equal(
      actual$meta[[nm]][, , drop = FALSE],
      as.matrix(expected$meta[[nm]]),
      tolerance = 1e-8
    )
  }
})

test_that(".sumCrossHH.Matrix works", {

  studies <- make_sum_studies()

  for (x in c("A", "B")) {

    for (y in c("A", "B")) {

      expected <- reference_sum_cross(
        studies, x, y
      )

      actual <- .sumCrossHH.Matrix(
        studies, x, y
      )

      expect_equal(
        as.matrix(actual),
        expected,
        tolerance = 1e-10
      )
    }
  }

  # Cross-event components are not necessarily symmetric.
  AA <- .sumCrossHH.Matrix(studies, "A", "A")

  AB <- .sumCrossHH.Matrix(studies, "A", "B")

  BA <- .sumCrossHH.Matrix(studies, "B", "A")

  expect_false(isSymmetric(as.matrix(AA)))

  expect_false(isTRUE(all.equal(
    as.matrix(AB),
    as.matrix(BA)
  )))

  expect_false(isTRUE(all.equal(
    as.matrix(AB),
    t(as.matrix(BA))
  )))
})

test_that(".sumCrossHH.FBM works", {

  skip_if_not_installed("bigstatsr")

  studies <- make_sum_studies(L = 201L)

  studies_fbm <- lapply(
    studies, .convertStudyToFBM
  )

  for (x in c("A", "B")) {

    for (y in c("A", "B")) {

      expected <- reference_sum_cross(
        studies, x, y
      )

      actual <- .sumCrossHH.FBM(
        studies_fbm,
        x,
        y,
        block.size = 100L
      )

      expect_true(inherits(actual, "FBM"))

      expect_equal(
        actual[, , drop = FALSE],
        expected,
        tolerance = 1e-8
      )
    }
  }

  # Verify that aggregation does not modify
  # any original study-specific FBMs.
  for (i in seq_along(studies)) {

    for (type in names(studies[[i]])) {

      for (nm in names(studies[[i]][[type]])) {

        obj <- studies_fbm[[i]][[type]][[nm]]

        if (inherits(obj, "FBM")) {

          expect_equal(
            obj[, , drop = FALSE],
            as.matrix(studies[[i]][[type]][[nm]]),
            tolerance = 1e-10
          )

          expect_true(file.exists(
            obj$backingfile
          ))
        }
      }
    }
  }
})

test_that(".sumCrossHH returns all four covariance components", {

  studies <- make_sum_studies()

  actual <- .sumCrossHH(
    studies,
    use.big.memory = FALSE
  )

  expect_named(
    actual,
    c("HAHA", "HAHB", "HBHA", "HBHB")
  )

  for (x in c("A", "B")) {

    for (y in c("A", "B")) {

      nm <- paste0("H", x, "H", y)

      expect_equal(
        as.matrix(actual[[nm]]),
        reference_sum_cross(studies, x, y),
        tolerance = 1e-10
      )
    }
  }
})


test_that(".sumCrossHH selects FBM backend", {

  skip_if_not_installed("bigstatsr")

  studies <- make_sum_studies()

  studies_fbm <- lapply(
    studies, .convertStudyToFBM
  )

  expected <- .sumCrossHH(
    studies,
    use.big.memory = FALSE
  )

  actual <- .sumCrossHH(
    studies_fbm,
    use.big.memory = TRUE
  )

  expect_named(actual, names(expected))

  for (nm in names(expected)) {

    expect_true(inherits(actual[[nm]], "FBM"))

    expect_equal(
      actual[[nm]][, , drop = FALSE],
      as.matrix(expected[[nm]]),
      tolerance = 1e-8
    )
  }
})

test_that(".sumCrossHH handles missing event types", {

  studies <- make_sum_studies()

  # Study 1 has both events.
  # Study 2 has DEL only.
  missing_dup <- list(
    studies[[1L]],
    studies[[2L]]["DEL"]
  )

  # Study 1 has DUP only.
  # Study 2 has both events.
  missing_del <- list(
    studies[[1L]]["DUP"],
    studies[[2L]]
  )

  for (scenario in list(missing_dup, missing_del)) {

    actual <- .sumCrossHH(
      scenario,
      use.big.memory = FALSE
    )

    expect_named(
      actual,
      c("HAHA", "HAHB", "HBHA", "HBHB")
    )

    for (x in c("A", "B")) {

      for (y in c("A", "B")) {

        nm <- paste0("H", x, "H", y)

        expect_equal(
          as.matrix(actual[[nm]]),
          reference_sum_cross(scenario, x, y),
          tolerance = 1e-10
        )
      }
    }
  }

  # Neither study contains both events.
  separate_events <- list(
    studies[[1L]]["DEL"],
    studies[[2L]]["DUP"]
  )

  expect_null(.sumCrossHH(
    separate_events,
    use.big.memory = FALSE
  ))

  expect_null(.sumCrossHH.Matrix(
    separate_events, "A", "A"
  ))
})


test_that(".sumCrossHH.FBM handles missing event types", {

  skip_if_not_installed("bigstatsr")

  studies <- make_sum_studies()

  scenarios <- list(

    missing_dup = list(
      studies[[1L]],
      studies[[2L]]["DEL"]
    ),

    missing_del = list(
      studies[[1L]]["DUP"],
      studies[[2L]]
    ),

    separate_events = list(
      studies[[1L]]["DEL"],
      studies[[2L]]["DUP"]
    ),

    del_only = list(
      studies[[1L]]["DEL"],
      studies[[2L]]["DEL"]
    ),

    dup_only = list(
      studies[[1L]]["DUP"],
      studies[[2L]]["DUP"]
    )
  )

  for (scenario in names(scenarios)) {

    data <- scenarios[[scenario]]

    data_fbm <- lapply(
      data, .convertStudyToFBM
    )

    expected <- .sumCrossHH(
      data,
      use.big.memory = FALSE
    )

    actual <- .sumCrossHH(
      data_fbm,
      use.big.memory = TRUE
    )

    if (is.null(expected)) {

      expect_null(actual)

      expect_null(.sumCrossHH.FBM(
        data_fbm, "A", "A"
      ))

    } else {

      for (nm in names(expected)) {

        expect_true(
          inherits(actual[[nm]], "FBM")
        )

        expect_equal(
          actual[[nm]][, , drop = FALSE],
          as.matrix(expected[[nm]]),
          tolerance = 1e-8,
          info = paste(scenario, nm)
        )
      }
    }
  }
})

test_that(".as_FBM_if_needed works", {

  skip_if_not_installed("bigstatsr")

  withr::with_seed(12345, {

    x <- matrix(
      rnorm(7L * 201L),
      nrow = 7L,
      ncol = 201L
    )
  })

  sparse_x <- Matrix::Matrix(
    x, sparse = TRUE
  )

  for (input in list(x, sparse_x)) {

    actual <- .as_FBM_if_needed(
      input,
      block.size = 100L
    )

    expect_true(inherits(actual, "FBM"))

    expect_equal(dim(actual), dim(x))

    expect_equal(
      actual[, , drop = FALSE],
      x,
      tolerance = 1e-10
    )

    # An existing FBM should be returned unchanged.
    expect_identical(
      .as_FBM_if_needed(actual),
      actual
    )
  }

  # Single-column matrix.
  single_col <- matrix(1:5, ncol = 1L)

  actual <- .as_FBM_if_needed(single_col)

  expect_equal(
    actual[, , drop = FALSE],
    single_col
  )

  expect_error(
    .as_FBM_if_needed(1:5),
    "Input must be a matrix, Matrix, or FBM"
  )

  expect_error(
    .as_FBM_if_needed(NULL),
    "Input must be a matrix, Matrix, or FBM"
  )
})

test_that(".hasFBM detects FBMs in all event types", {

  skip_if_not_installed("bigstatsr")

  studies <- make_sum_studies()

  study <- studies[[1L]]

  expect_false(.hasFBM(study))

  expect_false(.hasFBM(study["DEL"]))

  expect_false(.hasFBM(study["DUP"]))

  expect_false(.hasFBM(list()))

  for (type in c("DEL", "DUP", "DUPDEL")) {

    mixed <- study

    mixed[[type]]$HAHA <- .as_FBM_if_needed(
      mixed[[type]]$HAHA
    )

    expect_true(.hasFBM(mixed))
  }

  expect_true(.hasFBM(
    .convertStudyToFBM(study["DEL"])
  ))

  expect_true(.hasFBM(
    .convertStudyToFBM(study["DUP"])
  ))

  expect_true(.hasFBM(
    .convertStudyToFBM(study)
  ))
})

test_that(".convertStudyToFBM converts all covariance components", {

  skip_if_not_installed("bigstatsr")

  studies <- make_sum_studies()

  study <- studies[[1L]]

  for (input in list(
    study,
    study["DEL"],
    study["DUP"]
  )) {

    actual <- .convertStudyToFBM(input)

    expect_identical(
      names(actual),
      names(input)
    )

    for (type in names(input)) {

      expect_identical(
        names(actual[[type]]),
        names(input[[type]])
      )

      for (nm in names(input[[type]])) {

        original <- input[[type]][[nm]]

        converted <- actual[[type]][[nm]]

        if (inherits(original, "Matrix") ||
            is.matrix(original)) {

          expect_true(
            inherits(converted, "FBM")
          )

          expect_equal(
            converted[, , drop = FALSE],
            as.matrix(original),
            tolerance = 1e-10
          )

        } else {

          expect_identical(
            converted,
            original
          )
        }
      }
    }

    expect_true(.hasFBM(actual))
  }
})


test_that(".convertStudyToFBM preserves existing FBMs", {

  skip_if_not_installed("bigstatsr")

  studies <- make_sum_studies()

  study <- studies[[1L]]

  # Create a study with mixed Matrix and FBM components.
  study$DEL$HAHA <- .as_FBM_if_needed(
    study$DEL$HAHA
  )

  study$DUPDEL$HAHB <- .as_FBM_if_needed(
    study$DUPDEL$HAHB
  )

  actual <- .convertStudyToFBM(study)

  expect_identical(
    actual$DEL$HAHA,
    study$DEL$HAHA
  )

  expect_identical(
    actual$DUPDEL$HAHB,
    study$DUPDEL$HAHB
  )

  expect_true(
    inherits(actual$DUP$HAX, "FBM")
  )

  expect_true(
    inherits(actual$DEL$HBX, "FBM")
  )

  expect_true(
    inherits(actual$DUPDEL$HBHA, "FBM")
  )

  # Repeated conversion should not allocate new FBMs.
  expect_identical(
    .convertStudyToFBM(actual),
    actual
  )
})

test_that(".rmStudies preserves aggregated statistics", {

  studies <- make_sum_studies()

  meta.data <- make_sum_meta(studies)

  meta.data$meta <- list(
    TS = 10.5,
    HAHA = Matrix::Diagonal(3L),
    HAHB = Matrix::Matrix(
      matrix(1:9, 3L, 3L),
      sparse = TRUE
    ),
    HBHB = Matrix::Diagonal(3L, x = 2)
  )

  expected <- list(meta = meta.data$meta)

  actual <- .rmStudies(meta.data)

  expect_named(actual, "meta")

  expect_identical(actual, expected)

  # Only one contributing study.
  single_study <- list(
    studies[[1L]]$DEL,
    meta = meta.data$meta
  )

  expect_identical(
    .rmStudies(single_study),
    expected
  )
})

test_that("sequential covariance aggregation works", {

  studies <- make_sum_studies()

  for (type in c("DEL", "DUP")) {

    meta.data <- make_sum_meta(studies, type)

    expected <- list(
      HAHA = reference_sum_within(
        meta.data, "A", "A"
      ),
      HAHB = reference_sum_within(
        meta.data, "A", "B"
      ),
      HBHB = reference_sum_within(
        meta.data, "B", "B"
      )
    )

    actual <- meta.data

    actual$meta$TS <- 10.5

    actual <- .sumHAHA(
      actual, use.big.memory = FALSE
    )

    actual <- .sumHAHB(
      actual, use.big.memory = FALSE
    )

    actual <- .sumHBHB(
      actual, use.big.memory = FALSE
    )

    actual <- .rmStudies(actual)

    expect_named(actual, "meta")

    expect_equal(actual$meta$TS, 10.5)

    for (nm in names(expected)) {

      expect_equal(
        as.matrix(actual$meta[[nm]]),
        expected[[nm]],
        tolerance = 1e-10
      )
    }
  }
})


test_that("sequential FBM covariance aggregation works", {

  skip_if_not_installed("bigstatsr")

  studies <- make_sum_studies()

  studies_fbm <- lapply(
    studies, .convertStudyToFBM
  )

  meta.data <- make_sum_meta(studies)

  actual <- make_sum_meta(studies_fbm)

  expected <- list(
    HAHA = reference_sum_within(
      meta.data, "A", "A"
    ),
    HAHB = reference_sum_within(
      meta.data, "A", "B"
    ),
    HBHB = reference_sum_within(
      meta.data, "B", "B"
    )
  )

  actual$meta$TS <- 10.5

  actual <- .sumHAHA(
    actual, use.big.memory = TRUE
  )

  actual <- .sumHAHB(
    actual, use.big.memory = TRUE
  )

  actual <- .sumHBHB(
    actual, use.big.memory = TRUE
  )

  actual <- .rmStudies(actual)

  expect_named(actual, "meta")

  expect_equal(actual$meta$TS, 10.5)

  for (nm in names(expected)) {

    expect_true(
      inherits(actual$meta[[nm]], "FBM")
    )

    expect_equal(
      actual$meta[[nm]][, , drop = FALSE],
      expected[[nm]],
      tolerance = 1e-8
    )
  }
})
