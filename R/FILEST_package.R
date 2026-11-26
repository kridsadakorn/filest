#' Fine-Level Structure Simulator
#'
#' FILEST simulates single-nucleotide polymorphism (SNP) data for several
#' populations at once. You control how far apart the populations are by
#' setting the fixation index (Fst) between them. You can also add outlying
#' individuals, missing genotypes, and cases with disease-associated SNPs for
#' genome-wide association studies (GWAS).
#'
#' To get started, run \code{\link{demo.filest}}. The main functions are:
#' \describe{
#' \item{\code{\link{filest}}}{Run a simulation from a setting file.}
#' \item{\code{\link{create.template.setting}}}{Create a setting file to edit.}
#' \item{\code{\link{demo.filest}}}{Run a demo simulation.}
#' }
#' The helpers \code{\link{rbind_bigmatrix}} and \code{\link{cbind_bigmatrix}}
#' combine large matrices.
#'
#' @keywords internal
#' @import KRIS
"_PACKAGE"

NULL
