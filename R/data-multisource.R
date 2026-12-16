#' Simulated data set: Multiple source populations
#'
#' This data set contains simulated data in two source populations and a
#' target population where the underlying latent spaces are the same across
#' the populations but the noise levels differ.
#'
#' @docType data
#'
#' @format A list containing the observed and true matrices in the source and
#' target populations. The list contains the following components:
#' \describe{
#'   \item{\code{Y_source}}{A list of two matrices of size \eqn{100 \times 50}
#'   representing the observed matrices in source populations A and B.}
#'   \item{\code{Y_target}}{A matrix of size \eqn{100 \times 50}
#'   representing the observed target population matrix.}
#'   \item{\code{Theta_source}}{A list of two identical matrices of size
#'   \eqn{100 \times 50} (rank 3) representing the true source population
#'   matrices.}
#'   \item{\code{Theta_target}}{A matrix of size \eqn{100 \times 50}
#'   (rank 3) representing the true target population matrix.}
#' }
#' @details
#' In this data set, the underlying latent spaces are the same across the
#' populations, but the noise levels differ. Specifically, the true source
#' population matrices were obtained by reversing the order of the nonzero
#' singular values of the true target population matrix.
#' The observed population matrices were obtained by adding independent and
#' identically distributed noise to the entries of the respective true
#' population matrices. Within each population, the noise was generated
#' from a normal distribution with mean 0. The variances of the noise were
#' 0.10, 0.01, and 0.50 in the target population and source populations A
#' and B, respectively.
#'
#' @seealso \code{\link{dat_highsim}}, \code{\link{dat_modsim}}
#'
#' @keywords datasets
"dat_multisource"
