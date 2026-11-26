
<!-- README.md is generated from README.Rmd. Please edit that file -->

# FILEST <img src="man/figures/filest_logo.png" align="right"/>

<!-- badges: start -->

[![R-CMD-check](https://github.com/kridsadakorn/filest/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/kridsadakorn/filest/actions/workflows/R-CMD-check.yaml)
[![CRAN
status](https://www.r-pkg.org/badges/version/FILEST)](https://CRAN.R-project.org/package=FILEST)
[![License:
MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Lifecycle:
maturing](https://img.shields.io/badge/lifecycle-maturing-blue.svg)](https://lifecycle.r-lib.org/articles/stages.html)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.4499544.svg)](https://doi.org/10.5281/zenodo.4499544)
[![FOSSA
Status](https://app.fossa.com/api/projects/git%2Bgithub.com%2Fkridsadakorn%2Ffilest.svg?type=shield)](https://app.fossa.com/projects/git%2Bgithub.com%2Fkridsadakorn%2Ffilest?ref=badge_shield)
<!-- badges: end -->

`FILEST` (Fine-Level Structure Simulator) is a population genetic
simulator. It generates synthetic single-nucleotide polymorphism (SNP)
datasets for multiple populations. The genetic distances among
populations can be set according to the Fixation Index (Fst). It can
also simulate outlying individuals and missing genotypes. For
genome-wide association studies (GWAS), disease status can be set at the
desired level according to a risk ratio.

## Installation

You can install the released version of FILEST from
[CRAN](https://CRAN.R-project.org) with:

``` r
install.packages("FILEST")
```

Alternatively, you can install the development version of FILEST from
[GitHub](https://github.com/kridsadakorn/filest) with:

``` r
install.packages("remotes")
remotes::install_github("kridsadakorn/filest", dependencies = TRUE)
```

## Documentation

The reference manual is at <https://www.biostatgen.org/filest/>.

## Example

The best way to understand the package is to run the demo function and
then edit the parameters in the setting file:

``` r
library(FILEST)

output_dir <- demo.filest()
#> Creating a setting file ... /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpF6XJLC/example1.txt
#> Generating the simulated data in ... /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpF6XJLC
#> Start [S0] at 2026-11-26 10:19:55
#> Setting file: /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpF6XJLC/example1.txt
#> The simulated files will be saved in this directory: /var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpF6XJLC/example1
#> Creating data file setting #1 - rep #1
#> Done - 0.0308110713958740234 secs
#> Writing data files setting #1 - rep #1
#> Done - 0.149091005325317383 secs
#> Creating status file setting #1 - rep #1
#> Done - 0.14989018440246582 secs
#> Estimating Fst setting #1 - rep #1
#> Done - 0.162003040313720703 secs
#> Creating marker information setting #1 - rep #1
#> Done - 0.315765142440795898 secs
#> Generating PC scores #1 - rep #1
#> Generating eigenvectors #1 - rep #1
#> Done - 0.679439067840576172 secs
```

The demo function writes the setting file `example1.txt` to a temporary
directory. You can use it as a template:

``` r
print(file.path(output_dir,"example1.txt"))
#> [1] "/var/folders/k6/3_1zxcc90dgd495vv1432wf40000gn/T//RtmpF6XJLC/example1.txt"
```

The simulated files are saved in the folder `example1` in the same
temporary directory:

``` r
dir(file.path(output_dir,"example1"))
#>  [1] "simSNP_rep1_data_numMark_rowInd_colVar.txt"
#>  [2] "simSNP_rep1_data_numMark_rowVar_colInd.txt"
#>  [3] "simSNP_rep1_eigenvector10.txt"             
#>  [4] "simSNP_rep1_estimated_Fst.txt"             
#>  [5] "simSNP_rep1_individuals_with_header.txt"   
#>  [6] "simSNP_rep1_individuals.txt"               
#>  [7] "simSNP_rep1_PC.pdf"                        
#>  [8] "simSNP_rep1_PC10.txt"                      
#>  [9] "simSNP_rep1.bed"                           
#> [10] "simSNP_rep1.bim"                           
#> [11] "simSNP_rep1.fam"                           
#> [12] "simSNP_rep1.RData"
```

## License

[![FOSSA
Status](https://app.fossa.com/api/projects/git%2Bgithub.com%2Fkridsadakorn%2Ffilest.svg?type=large)](https://app.fossa.com/projects/git%2Bgithub.com%2Fkridsadakorn%2Ffilest?ref=badge_large)

## About

- Prof. Kristel Van Steen
  <img src="man/figures/bio3_logo.png" width="40px" align="center"/><br />
- Kridsadakorn Chaichoompu, visit
  <a href="https://www.biostatgen.org/" border=0 style="border:0; text-decoration:none; outline:none"><img src="man/figures/biostatgen_logo.png" width="110px" align="center"/></a><br />
