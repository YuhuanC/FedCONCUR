
<!-- README.md is generated from README.Rmd. Please edit that file -->

# FedCONCUR

**FedCONCUR** is an R package for federated meta-analysis of copy number
variant (CNV) associations using study-specific summary statistics.

The package enables CNV association testing across multiple studies
without requiring the sharing of individual-level genetic or phenotypic
data.

## Overview

FedCONCUR implements a two-step federated analysis framework:

1.  **Study-level analysis (`get_SS()`)**: Each participating study
    independently computes fragment-level score statistics and variance
    components from individual-level CNV, phenotype, and covariate data.

2.  **Federated meta-analysis (`FedCONCUR()`)**: Study-specific summary
    statistics are aligned to a common set of CNV fragments and combined
    to perform association testing.

FedCONCUR builds upon the original
[MetaCONCUR](https://github.com/YuhuanC/MetaCONCUR) implementation, with
updates to the statistical methodology and computational framework.

## Installation

The development version of FedCONCUR can be installed from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("YuhuanC/FedCONCUR")
```

Load the package:

``` r
library(FedCONCUR)
```

## Example

The following example demonstrates federated CNV association testing
using two simulated studies included in the package.

### Step 1: Generate study-specific summary statistics

Each study independently computes summary statistics using `get_SS()`.

``` r
# Load example datasets
data(study1)
data(study2)

# Set CNV thresholds and phenotype model
cutoff.dup <- 2
cutoff.del <- 2
formula_bin <- PHEB ~ SEX + X

# Study 1
s1_SS <- get_SS(
  cnvData = study1$cnv,
  phenoData = study1$pheno,
  cutoff.dup = cutoff.dup,
  cutoff.del = cutoff.del,
  formula = formula_bin,
  covData = study1$cov,
  phenoType = "bin",
  chr = 1,
  use.big.memory = FALSE,
  save_dir = NULL
)
```

    ## No save_dir provided, summary statistics not saved
    ## No save_dir provided, summary statistics not saved

``` r
# Study 2
s2_SS <- get_SS(
  cnvData = study2$cnv,
  phenoData = study2$pheno,
  cutoff.dup = cutoff.dup,
  cutoff.del = cutoff.del,
  formula = formula_bin,
  covData = study2$cov,
  phenoType = "bin",
  chr = 1,
  use.big.memory = FALSE,
  save_dir = NULL
)
```

    ## No save_dir provided, summary statistics not saved
    ## No save_dir provided, summary statistics not saved

### Step 2: Perform federated meta-analysis

The study-specific summary statistics are aligned and combined using
`FedCONCUR()`.

``` r
res_p <- FedCONCUR(s1_SS$chr1, s2_SS$chr1)

# Display association test p-values
print(res_p)
```

    ##    davies       liu 
    ## 0.5252683 0.5135346

The output contains p-values calculated using the Davies and Liu
approximations.

## Documentation

For detailed descriptions of the package functions, see:

``` r
?get_SS
?FedCONCUR
?save_res
?load_chr_stats
```

## Development status

FedCONCUR is under active development. The accompanying manuscripts are
currently in preparation.
