## code to prepare `DATASET` dataset goes here
## data-raw/make-example-data.R

# data(cnvData)
# data(phenoData)
# data(covData)

# get_id_num <- function(x) as.numeric(sub("P", "", x))

# cnv_id   <- get_id_num(cnvData$ID)
# pheno_id <- get_id_num(phenoData$ID)
# cov_id   <- get_id_num(covData$ID)

#study1 <- list(
#  cnv = cnvData[cnv_id >= 1 & cnv_id <= 150, ],
#  pheno = phenoData[
#    (pheno_id >= 1 & pheno_id <= 150) |
#      (pheno_id >= 301 & pheno_id <= 450), ],
#  cov = covData[
#    (cov_id >= 1 & cov_id <= 150) |
#      (cov_id >= 301 & cov_id <= 450), ]
#)

#study2 <- list(
#  cnv = cnvData[cnv_id >= 151 & cnv_id <= 300, ],
#  pheno = phenoData[
#    (pheno_id >= 151 & pheno_id <= 300) |
#      (pheno_id >= 451 & pheno_id <= 600), ],
#  cov = covData[
#    (cov_id >= 151 & cov_id <= 300) |
#      (cov_id >= 451 & cov_id <= 600), ]
#)

#usethis::use_data(study1, study2, overwrite = TRUE)

data(study1)
data(study2)

s1 <- study1
s2 <- study2

#set.seed(123)
#s1$pheno$PHEC <- rnorm(nrow(s1$pheno))
#s2$pheno$PHEC <- rnorm(nrow(s2$pheno))

# remove old columns if they exist
s1$pheno$PHE_CONT <- NULL
s2$pheno$PHE_CONT <- NULL
s1$cov$COV_CONT <- NULL
s2$cov$COV_CONT <- NULL

# add renamed variables
set.seed(123)
s1$pheno$PHEC <- rnorm(nrow(s1$pheno))
s2$pheno$PHEC <- rnorm(nrow(s2$pheno))

set.seed(456)
s1$cov$X <- rnorm(nrow(s1$cov), mean = 5, sd = 2)
s2$cov$X <- rnorm(nrow(s2$cov), mean = 5, sd = 2)

study1 <- s1
study2 <- s2

usethis::use_data(study1, study2, overwrite = TRUE)
