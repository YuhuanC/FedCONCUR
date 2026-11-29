# Regression tests for chromosomes containing DEL, DUP, or both.
# Assumes .scoreProcedure(), .calc_pvalue(), and .calculate_tests_from_SS()
# have been updated to handle missing event types.

make_missing_event_data <- function() {
  ids <- paste0("P", seq_len(12))
  cov <- data.frame(ID = ids, X = seq_len(12) / 12)
  pheno <- data.frame(ID = ids,
                      Y = c(2.1, 1.2, 3.4, 2.7, 4.2, 2.8,
                            5.3, 3.6, 4.7, 6.1, 5.4, 7.2))
  cnv <- data.frame(
    ID = ids[c(1, 2, 4, 5, 7, 8, 10, 11)],
    CHR = c(1L, 1L, 1L, 2L, 2L, 2L, 3L, 3L),
    BP1 = c(100, 150, 200, 100, 150, 200, 100, 200),
    BP2 = c(200, 250, 300, 200, 250, 300, 200, 300),
    TYPE = c(1L, 1L, 1L, 4L, 4L, 4L, 1L, 4L)
  )
  list(cnv = cnv, cov = cov, pheno = pheno)
}

run_missing_event_SS <- function(data, chr, use.big.memory = FALSE,
                                 save_dir = NULL) {
  get_SS(
    cnvData = data$cnv,
    phenoData = data$pheno,
    cutoff.dup = 2,
    cutoff.del = 2,
    formula = Y ~ X,
    covData = data$cov,
    phenoType = "cont",
    chr = chr,
    use.big.memory = use.big.memory,
    save_dir = save_dir
  )
}

reference_worker_ts <- function(chr_ss) {

  events <- intersect(
    names(chr_ss),
    c("DUP", "DEL")
  )

  sum(vapply(
    chr_ss[events],
    function(event_ss) {

      .computeTS(
        event_ss$SSA, event_ss$grid
      ) +
        .computeTS(
          event_ss$SSB, event_ss$grid
        )
    },
    numeric(1)
  ))
}

reference_worker_phi <- function(event_ss, adjust = FALSE) {

  grid <- event_ss$grid
  L <- nrow(event_ss$HAHA)
  base_w <- sqrt(diff(event_ss$grid))

  stopifnot(L %% length(base_w) == 0L)

  w <- rep(base_w, times = L / length(base_w))

  to_matrix <- function(x) {
    if (inherits(x, "FBM")) {
      x[, , drop = FALSE]
    } else {
      as.matrix(x)
    }
  }

  AA <- to_matrix(event_ss$HAHA)
  AB <- to_matrix(event_ss$HAHB)
  BB <- to_matrix(event_ss$HBHB)

  if (adjust) {

    HAX <- to_matrix(event_ss$HAX)
    HBX <- to_matrix(event_ss$HBX)

    AA <- AA - tcrossprod(HAX)

    AB <- AB - tcrossprod(HAX, HBX)

    BB <- BB - tcrossprod(HBX)
  }

  # Independent dense construction of weighted Phi.
  weight <- function(M) {
    sweep(sweep(M, 1L, w, `*`), 2L, w, `*`)
  }

  Phi <- rbind(
    cbind(weight(AA), weight(AB)),
    cbind(t(weight(AB)), weight(BB))
  )

  # Match the zero-coordinate reduction.
  active <- colSums(abs(Phi) > 1e-15) > 0 |
    rowSums(abs(Phi) > 1e-15) > 0

  Phi[active, active, drop = FALSE]
}

reference_worker_pvalues <- function(event_ss) {

  ts <- .computeTS(event_ss$SSA, event_ss$grid) +
    .computeTS(event_ss$SSB, event_ss$grid)

  Phi <- reference_worker_phi(
    event_ss,
    adjust = TRUE
  )

  lambda <- eigen(
    Phi,
    symmetric = TRUE,
    only.values = TRUE
  )$values

  .getPValues(
    q = ts,
    lambda = lambda,
    method = "worker"
  )
}


test_that(".scoreProcedure returns only qualifying event types", {
  d <- make_missing_event_data()
  y <- .getYstar(d$cov, d$pheno, Y ~ X, "cont")

  X <- stats::model.matrix(
    ~ X,
    d$cov[match(y$ID, d$cov$ID), , drop = FALSE]
  )

  for (ch in 1:3) {
    cnv <- d$cnv[d$cnv$CHR == ch, ]
    class(cnv) <- c(class(cnv), "cnvData")
    result <- .scoreProcedure(
      cnv, 2, 2, y, X, "cont", FALSE,
      save_dir.dup = NULL, save_dir.del = NULL
    )
    expected <- switch(
      as.character(ch),
      "1" = "DEL",
      "2" = "DUP",
      "3" = c("DUP", "DEL", "DUPDEL")
    )

    expect_setequal(names(result), expected)
    for (type in intersect(expected, c("DUP", "DEL"))) {

      expect_named(
        result[[type]],
        c("grid", "SSA", "SSB",
          "HAHA", "HAHB", "HBHB",
          "HAX", "HBX")
      )

      expect_length(
        result[[type]]$SSA,
        length(result[[type]]$grid) - 1L
      )
    }

    if (ch == 3L) {

      expect_named(
        result$DUPDEL,
        c("HAHA", "HAHB", "HBHA", "HBHB")
      )

      # No individuals carry both event types in this fixture.
      for (nm in names(result$DUPDEL)) {

        expect_true(
          all(as.matrix(result$DUPDEL[[nm]]) == 0)
        )
      }

    } else {

      expect_null(result$DUPDEL)
    }
  }

  no_event <- d$cnv[d$cnv$CHR == 1L, ]
  no_event$TYPE <- 2L
  class(no_event) <- c(class(no_event), "cnvData")
  expect_error(
    .scoreProcedure(no_event, 2, 2, y, X, "cont", FALSE, NULL, NULL),
    "No DEL or DUP events"
  )
})

test_that("get_SS handles single-event and mixed chromosomes", {
  d <- make_missing_event_data()
  result <- run_missing_event_SS(d, 1:3)

  expect_named(result, c("chr1", "chr2", "chr3"))
  expect_named(result$chr1, "DEL")
  expect_named(result$chr2, "DUP")
  expect_setequal(
    names(result$chr3),
    c("DEL", "DUP", "DUPDEL")
  )

  info <- attr(result, "SS_info")
  expect_true(is.list(info))
  expect_setequal(info$chr_tests$chr, c("chr1", "chr2", "chr3"))
  expect_true(all(is.finite(info$chr_tests$test_stat)))
  expect_true(all(info$chr_tests$test_stat >= 0))

  for (chr_name in names(result)) {
    chr_ss <- result[[chr_name]]
    expected_ts <- reference_worker_ts(chr_ss)
    actual_ts <- info$chr_tests$test_stat[
      info$chr_tests$chr == chr_name
    ]
    expect_equal(actual_ts, expected_ts)
  }
})


test_that("single-event p-values match dense reference", {

  d <- make_missing_event_data()
  result <- run_missing_event_SS(d, 1:2)

  for (chr_name in c("chr1", "chr2")) {

    event <- result[[chr_name]][[1L]]

    ts <- .computeTS(event$SSA, event$grid) +
      .computeTS(event$SSB, event$grid)

    expected <- reference_worker_pvalues(event)

    actual <- .calc_pvalue(
      ts,
      result[[chr_name]]
    )

    expect_equal(
      actual,
      expected,
      tolerance = 1e-6,
      info = chr_name
    )

    expect_true(
      all(is.finite(actual)),
      info = chr_name
    )
  }
})


test_that("in-memory saving writes only present event directories", {
  d <- make_missing_event_data()
  tmp <- withr::local_tempdir()
  result <- run_missing_event_SS(d, 1:2, save_dir = tmp)

  expect_true(file.exists(file.path(tmp, "chr1", "DEL", "SS.rds")))
  expect_false(dir.exists(file.path(tmp, "chr1", "DUP")))
  expect_true(file.exists(file.path(tmp, "chr2", "DUP", "SS.rds")))
  expect_false(dir.exists(file.path(tmp, "chr2", "DEL")))
  expect_true(file.exists(file.path(tmp, "SS_info.rds")))
  expect_equal(readRDS(file.path(tmp, "chr1", "DEL", "SS.rds")), result$chr1$DEL)
  expect_equal(readRDS(file.path(tmp, "chr2", "DUP", "SS.rds")), result$chr2$DUP)
})

test_that("save_res supports single-event lists", {
  d <- make_missing_event_data()
  result <- run_missing_event_SS(d, 1:3)
  tmp <- withr::local_tempdir()
  save_res(result, tmp)

  expect_true(file.exists(file.path(tmp, "chr1", "DEL", "SS.rds")))
  expect_false(dir.exists(file.path(tmp, "chr1", "DUP")))
  expect_true(file.exists(file.path(tmp, "chr2", "DUP", "SS.rds")))
  expect_false(dir.exists(file.path(tmp, "chr2", "DEL")))
  expect_true(file.exists(file.path(tmp, "SS_info.rds")))
  expect_false(dir.exists(
    file.path(tmp, "chr1", "DUPDEL")
  ))

  expect_false(dir.exists(
    file.path(tmp, "chr2", "DUPDEL")
  ))

  expect_true(file.exists(
    file.path(tmp, "chr3", "DUPDEL", "SS.rds")
  ))

  expect_equal(
    readRDS(
      file.path(tmp, "chr3", "DUPDEL", "SS.rds")
    ),
    result$chr3$DUPDEL
  )
})

test_that("file-backed saving writes only available event files", {
  skip_if_not_installed("bigstatsr")
  d <- make_missing_event_data()
  tmp <- withr::local_tempdir()
  result <- run_missing_event_SS(d, 1:3,
                                 use.big.memory = TRUE, save_dir = tmp)

  for (case in list(
    c("chr1", "DEL"),
    c("chr2", "DUP"),
    c("chr3", "DEL"),
    c("chr3", "DUP")
  )) {
    chr <- case[1L]
    type <- case[2L]
    path <- file.path(tmp, chr, type)
    expect_true(file.exists(file.path(path, "wo_FBM.rds")))
    expect_named(readRDS(file.path(path, "wo_FBM.rds")),
                 c("grid", "SSA", "SSB"))

    expect_false(any(file.exists(
      file.path(path, c(
        "HAX2.bk", "HAX2.rds",
        "HBX2.bk", "HBX2.rds"
      ))
    )))

    for (nm in c("HAHA", "HAHB", "HBHB", "HAX", "HBX")) {

      fbm <- result[[chr]][[type]][[nm]]

      expect_true(inherits(fbm, "FBM"))

      # Check backing file
      expect_true(
        file.exists(file.path(path, paste0(nm, ".bk")))
      )

      # Check the actual saved descriptor name
      descriptor <- paste0(nm, ".rds")

      reloaded <- bigstatsr::big_attach(
        file.path(path, descriptor)
      )

      expect_equal(
        reloaded[, , drop = FALSE],
        result[[chr]][[type]][[nm]][, , drop = FALSE],
        tolerance = 1e-8
      )

      expect_true(
        file.exists(file.path(path, descriptor))
      )
    }

  }

  expect_false(dir.exists(file.path(tmp, "chr1", "DUP")))
  expect_false(dir.exists(file.path(tmp, "chr2", "DEL")))
  expect_true(file.exists(file.path(tmp, "SS_info.rds")))

  reloaded <- bigstatsr::big_attach(
    file.path(path, "HAHA.rds")
  )

  expect_equal(
    reloaded[, , drop = FALSE],
    result[[chr]][[type]]$HAHA[, , drop = FALSE],
    tolerance = 1e-8
  )
  cross_dir <- file.path(
    tmp, "chr3", "DUPDEL"
  )

  expect_true(dir.exists(cross_dir))

  expect_false(
    file.exists(file.path(cross_dir, "wo_FBM.rds"))
  )

  for (nm in c("HAHA", "HAHB", "HBHA", "HBHB")) {

    expect_true(file.exists(
      file.path(cross_dir, paste0(nm, ".bk"))
    ))

    expect_true(file.exists(
      file.path(cross_dir, paste0(nm, ".rds"))
    ))

    reloaded <- bigstatsr::big_attach(
      file.path(cross_dir, paste0(nm, ".rds"))
    )

    expect_equal(
      reloaded[, , drop = FALSE],
      result$chr3$DUPDEL[[nm]][, , drop = FALSE],
      tolerance = 1e-10
    )
  }
})


test_that("worker FBM assembly matches dense reference", {

  skip_if_not_installed("bigstatsr")

  d <- make_missing_event_data()
  tmp <- withr::local_tempdir()

  result <- run_missing_event_SS(
    d, 1:2,
    use.big.memory = TRUE,
    save_dir = tmp
  )

  for (chr_name in c("chr1", "chr2")) {

    event <- result[[chr_name]][[1L]]

    expected <- reference_worker_phi(event)

    actual <- .combineBlocksWorkerFBM(
      event,
      event$grid,
      chunk_size = 2L
    )

    expect_true(inherits(actual, "FBM"))

    expect_equal(
      actual[, , drop = FALSE],
      expected,
      tolerance = 1e-8,
      info = chr_name
    )
  }
})


test_that("in-memory and FBM worker p-values agree", {

  skip_if_not_installed("bigstatsr")

  d <- make_missing_event_data()
  tmp <- withr::local_tempdir()

  res_small <- run_missing_event_SS(
    d, 1:3,
    use.big.memory = FALSE
  )

  res_big <- run_missing_event_SS(
    d, 1:3,
    use.big.memory = TRUE,
    save_dir = tmp
  )

  for (chr_name in c("chr1", "chr2", "chr3")) {

    small_ss <- res_small[[chr_name]]
    big_ss <- res_big[[chr_name]]

    expect_setequal(
      names(small_ss),
      names(big_ss)
    )

    ts_small <- reference_worker_ts(small_ss)

    ts_big <- reference_worker_ts(big_ss)

    expect_equal(
      ts_small, ts_big,
      tolerance = 1e-8
    )

    p_small <- .calc_pvalue(ts_small, small_ss)
    p_big <- .calc_pvalue(ts_big, big_ss)

    expect_equal(
      p_small,
      p_big,
      tolerance = 1e-6,
      info = chr_name
    )
  }
})


test_that("worker p-value calculation preserves FBM data", {

  skip_if_not_installed("bigstatsr")

  d <- make_missing_event_data()
  tmp <- withr::local_tempdir()

  result <- run_missing_event_SS(
    d, 1:2,
    use.big.memory = TRUE,
    save_dir = tmp
  )

  for (chr_name in c("chr1", "chr2")) {

    chr_ss <- result[[chr_name]]
    event <- chr_ss[[1L]]

    components <- c("HAHA", "HAHB", "HBHB", "HAX", "HBX")

    original <- lapply(
      event[components],
      function(x) x[, , drop = FALSE]
    )

    backing_files <- vapply(
      event[components],
      function(x) x$backingfile,
      character(1)
    )

    expect_true(all(file.exists(backing_files)))

    ts <- .computeTS(event$SSA, event$grid) +
      .computeTS(event$SSB, event$grid)

    # Recalculate p-values twice.
    p1 <- .calc_pvalue(ts, chr_ss)
    p2 <- .calc_pvalue(ts, chr_ss)

    expect_equal(p1, p2, tolerance = 1e-8)

    # Original FBM data must remain unchanged.
    for (nm in components) {
      expect_equal(
        event[[nm]][, , drop = FALSE],
        original[[nm]],
        tolerance = 1e-8,
        info = paste(chr_name, nm)
      )
    }

    expect_true(all(file.exists(backing_files)))
  }
})


