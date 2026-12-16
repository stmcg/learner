#' Simulated data set: Same column spaces but different row spaces
#'
#' This data set contains simulated data in the source and target
#' populations where the underlying column spaces are the same but
#' the underlying row spaces differ between these populations.
#'
#' @docType data
#'
#' @format A list containing the observed and true matrices in the source
#' and target populations. The list contains the following components:
#' \describe{
#'   \item{\code{Y_source}}{A matrix of size \eqn{100 \times 50}
#'   representing the observed source population matrix.}
#'   \item{\code{Y_target}}{A matrix of size \eqn{100 \times 50}
#'   representing the observed target population matrix.}
#'   \item{\code{Theta_source}}{A matrix of size \eqn{100 \times 50}
#'   (rank 3) representing the true source population matrix.}
#'   \item{\code{Theta_target}}{A matrix of size \eqn{100 \times 50}
#'   (rank 3) representing the true target population matrix.}
#' }
#' @details
#' In this data set, the underlying column spaces are the same but the
#' underlying row spaces differ between the source and target populations.
#' Specifically, the true source population matrix was obtained by (i)
#' reversing the order of the nonzero singular values of the true target
#' population matrix and (ii) adding perturbations to the right singular
#' vectors of the true target population matrix and orthonormalizing
#' the resulting vectors.
#'
#' The observed population matrices were obtained by adding independent
#' and identically distributed noise to the entries of the respective
#' true population matrices. Within each population, the noise was
#' generated from a normal distribution with mean 0. The variances of
#' the noise were 0.10 and 0.01 in the target and source populations,
#' respectively.
#'
#' The data-generating mechanism is based on the setting described in
#' Section 2.4.1 of the Supporting Information of McGrath et al. (2026).
#'
#' @references
#' McGrath, S., Zhu, C., O'Dea, R., Guo, M. and Duan, R. (2026).
#' LEARNER: A transfer learning method for low-rank matrix estimation.
#' Statistics in Medicine, 45, e70669. doi:10.1002/sim.70669.
#'
#' @seealso \code{\link{dat_highsim}}, \code{\link{dat_modsim}},
#'   \code{\link{dat_multisource}}
#'
#' @keywords datasets
"dat_asymmetric"
