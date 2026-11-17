#' Example study 1 dataset
#'
#' A study-specific simulated dataset for demonstrating federated CNV meta-analysis.
#' The dataset represents one participating study and is provided as a list
#' containing CNV, phenotype, and covariate data.
#'
#' @format A list with three components:
#' \describe{
#'   \item{cnv}{
#'     A data frame containing CNV calls in PLINK CNV format with 393 observations
#'     and 5 variables:
#'     \describe{
#'       \item{ID}{Character vector of subject identifiers.}
#'       \item{CHR}{Chromosome number.}
#'       \item{BP1}{Start position in base pairs.}
#'       \item{BP2}{End position in base pairs.}
#'       \item{TYPE}{Copy number state (e.g., 0, 1, 3, or 4, representing deletions and duplications).}
#'     }
#'   }
#'   \item{pheno}{
#'     A data frame with 300 observations and 2 variables:
#'     \describe{
#'       \item{ID}{Character vector of subject identifiers.}
#'       \item{PHEB}{Binary phenotype.}
#'     }
#'   }
#'   \item{cov}{
#'     A data frame with 300 observations and 2 variables:
#'     \describe{
#'       \item{ID}{Character vector of subject identifiers.}
#'       \item{SEX}{Binary indicator of sex.}
#'     }
#'   }
#' }
#' @details
#' The CNV data include both deletions and duplications represented in PLINK CNV format.
#' This dataset corresponds to a single study in a federated analysis setting.
#'
#' @source Simulated data generated for package examples
#' @usage data(study1)
"study1"


#' Example study 2 dataset
#'
#' A second study-specific simulated dataset for demonstrating federated CNV meta-analysis.
#' This dataset represents an additional participating study and is structured
#' identically to \code{study1}.
#'
#' @format A list with three components:
#' \describe{
#'   \item{cnv}{
#'     A data frame containing CNV calls in PLINK CNV format with 410 observations
#'     and 5 variables:
#'     \describe{
#'       \item{ID}{Character vector of subject identifiers.}
#'       \item{CHR}{Chromosome number.}
#'       \item{BP1}{Start position in base pairs.}
#'       \item{BP2}{End position in base pairs.}
#'       \item{TYPE}{Copy number state (e.g., 0, 1, 3, or 4, representing deletions and duplications).}
#'     }
#'   }
#'   \item{pheno}{
#'     A data frame with 300 observations and 2 variables:
#'     \describe{
#'       \item{ID}{Character vector of subject identifiers.}
#'       \item{PHEB}{Binary phenotype.}
#'     }
#'   }
#'   \item{cov}{
#'     A data frame with 300 observations and 2 variables:
#'     \describe{
#'       \item{ID}{Character vector of subject identifiers.}
#'       \item{SEX}{Binary indicator of sex.}
#'     }
#'   }
#' }
#' @details
#' This dataset is designed to be used jointly with \code{study1} to illustrate
#' cross-study aggregation in a federated meta-analysis framework.
#'
#' @source Simulated data generated for package examples
#' @usage data(study2)
"study2"
