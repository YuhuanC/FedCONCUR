make_cnv <- function(...) {
  data.frame(..., stringsAsFactors = FALSE)
}

valid_cnv <- make_cnv(
  ID = c("P1", "P1", "P2", "P2", "P3"),
  CHR = c(1L, 1L, 1L, 2L, 1L),
  BP1 = c(100, 300, 150, 100, 100),
  BP2 = c(200, 400, 250, 200, 400),
  TYPE = c(3L, 1L, 3L, 0L, 4L)
)

test_that(".isCNV accepts well-formed records", {
  expect_true(.isCNV(valid_cnv))
})

test_that(".isCNV accepts records that touch but do not overlap", {
  cnv <- valid_cnv
  # P1 second record starts exactly where the first ends
  cnv$BP1[2] <- 200
  expect_true(.isCNV(cnv))
})

test_that(".isCNV accepts overlapping records for different subjects", {
  # P1 [100, 200] and P3 [100, 400] overlap on CHR 1 but belong to
  # different subjects
  expect_true(.isCNV(valid_cnv))
})

test_that(".isCNV accepts overlapping coordinates on different chromosomes", {
  cnv <- valid_cnv
  # P2 has [150, 250] on CHR 1 and [100, 200] on CHR 2
  expect_true(.isCNV(cnv))
  cnv$CHR[4] <- 1L
  expect_error(.isCNV(cnv), "must not overlap")
})

test_that(".isCNV rejects zero-length records", {
  cnv <- valid_cnv
  cnv$BP2[1] <- cnv$BP1[1]
  expect_error(.isCNV(cnv), "`CNV\\$BP2` must be greater than `CNV\\$BP1`")
})

test_that(".isCNV rejects reversed breakpoints", {
  cnv <- valid_cnv
  cnv$BP2[1] <- cnv$BP1[1] - 10
  expect_error(.isCNV(cnv), "`CNV\\$BP2` must be greater than `CNV\\$BP1`")
})

test_that(".isCNV rejects overlapping records for one subject", {
  cnv <- valid_cnv
  # P1 second record now starts inside the first
  cnv$BP1[2] <- 150
  expect_error(.isCNV(cnv), "must not overlap.*P1 \\(CHR 1\\)")
})

test_that(".isCNV rejects nested records for one subject", {
  cnv <- rbind(
    valid_cnv,
    make_cnv(ID = "P3", CHR = 1L, BP1 = 200, BP2 = 300, TYPE = 4L)
  )
  expect_error(.isCNV(cnv), "must not overlap.*P3 \\(CHR 1\\)")
})

test_that(".isCNV rejects exact duplicate records", {
  cnv <- rbind(valid_cnv, valid_cnv[1, ])
  expect_error(.isCNV(cnv), "must not overlap.*P1 \\(CHR 1\\)")
})

test_that(".isCNV detects overlap regardless of input row order", {
  cnv <- valid_cnv
  cnv$BP1[2] <- 150
  cnv <- cnv[rev(seq_len(nrow(cnv))), ]
  expect_error(.isCNV(cnv), "must not overlap")
})

test_that(".isCNV reports multiple offending subjects", {
  cnv <- valid_cnv
  cnv$BP1[2] <- 150
  cnv <- rbind(cnv, make_cnv(ID = "P3", CHR = 1L, BP1 = 350, BP2 = 500, TYPE = 3L))
  expect_error(.isCNV(cnv), "P1 \\(CHR 1\\), P3 \\(CHR 1\\)")
})

test_that("get_SS surfaces the overlap error", {
  data(study1)
  cnv <- study1$cnv
  first <- which(cnv$ID == cnv$ID[1] & cnv$CHR == cnv$CHR[1])[1]
  extra <- cnv[first, ]
  extra$BP1 <- extra$BP1 + 1
  extra$BP2 <- extra$BP2 + 1
  cnv <- rbind(cnv, extra)
  expect_error(
    get_SS(cnv, study1$pheno, 2, 2, PHEB ~ SEX + X, study1$cov, "bin", 1,
           FALSE, NULL),
    "must not overlap"
  )
})

test_that("bundled example data pass the checks", {
  data(study1)
  data(study2)
  expect_true(.isCNV(study1$cnv))
  expect_true(.isCNV(study2$cnv))
})
