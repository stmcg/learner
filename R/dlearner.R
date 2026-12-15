#' Direct projection transfer learning
#'
#' @description
#' This function applies the direct projection LEARNER (D-LEARNER) method
#' (McGrath et al. 2026) to leverage data from one or more source
#' populations to improve estimation of a low-rank matrix in an
#' underrepresented target population.
#'
#' @param Y_source Matrix or list of matrices containing the source
#' population data, as in \code{\link{learner}}.
#' @param Y_target Matrix containing the target population data, as in \code{\link{learner}}.
#' @param r Rank of the knowledge graphs, as in \code{\link{learner}}.
#' @param source_weights Vector of numerics specifying the weights for
#' the source populations, as in \code{\link{learner}}.
#'
#' @details
#' \strong{Data and notation:}
#'
#' Let \eqn{Y_0 \in \mathbb{R}^{p \times q}} and
#' \eqn{Y_k \in \mathbb{R}^{p \times q}}, \eqn{k=1,\ldots,K}, denote the
#' observed matrices in the target population and the \eqn{K} source
#' populations, respectively. Let
#' \eqn{\hat{U}_k\hat{\Lambda}_k\hat{V}_k^\top} denote the rank-\eqn{r}
#' truncated singular value decomposition (SVD) of \eqn{Y_k}, for
#' \eqn{k=0,\ldots,K}.
#' One can view \eqn{Y_k} as a noisy version of \eqn{\Theta_k}, referred
#' to as the knowledge graph. The target of inference is the target
#' population knowledge graph, \eqn{\Theta_0}.
#'
#' \strong{Estimation:}
#'
#' For a single source population, this method estimates \eqn{\Theta_0}
#' by
#' \deqn{
#' \hat{U}_1\hat{U}_1^\top Y_0\hat{V}_1\hat{V}_1^\top.
#' }
#' That is, the target population data are projected onto the estimated
#' latent spaces in the source population.
#'
#' \strong{Multiple source populations:}
#'
#' When there are \eqn{K>1} source populations, the projection matrices
#' \eqn{\hat{U}_1\hat{U}_1^\top} and
#' \eqn{\hat{V}_1\hat{V}_1^\top} are replaced by weighted averages of
#' the corresponding projection matrices in the source populations.
#' That is, this method estimates \eqn{\Theta_0} by
#' \deqn{
#' \bar{P}_U Y_0 \bar{P}_V,
#' }
#' where
#' \deqn{
#' \bar{P}_U = \sum_{k=1}^K w_k\hat{U}_k\hat{U}_k^\top,
#' \qquad
#' \bar{P}_V = \sum_{k=1}^K w_k\hat{V}_k\hat{V}_k^\top,
#' }
#' with \eqn{w_k \geq 0} and \eqn{\sum_{k=1}^K w_k = 1}.
#' The source weights are estimated or specified in the same manner
#' as in \code{\link{learner}}.
#'
#' @return A list with the following elements:
#' \item{dlearner_estimate}{Matrix containing the D-LEARNER estimate of
#' the target population knowledge graph.}
#' \item{r}{Rank value used.}
#' \item{source_weights}{Numeric vector containing the weights used for
#' the source populations.}
#' \item{source_weight_method}{Character string indicating the method
#' used to select the source weights, as in \code{\link{learner}}.}
#'
#' @references
#' McGrath, S., Zhu, C., O'Dea, R., Guo, M. and Duan, R. (2026).
#' LEARNER: A transfer learning method for low-rank matrix estimation.
#' Statistics in Medicine, 45, e70669. doi:10.1002/sim.70669.
#'
#' Donoho, D., Gavish, M. and Romanov, E. (2023). \emph{ScreeNOT: Exact MSE-optimal singular value thresholding in correlated noise}. The Annals of Statistics, 51(1), pp.122-148.
#'
#' @seealso \code{\link{learner}}
#'
#' @examples
#' ## Single source population
#' res <- dlearner(Y_source = dat_highsim$Y_source,
#'                 Y_target = dat_highsim$Y_target)
#'
#' ## Multiple source populations
#' res <- dlearner(Y_source = dat_multisource$Y_source,
#'                 Y_target = dat_multisource$Y_target, r = 3)
#'
#' @export

dlearner <- function(Y_source, Y_target, r, source_weights = NULL) {
  sources <- prepare_sources(Y_source, Y_target, source_weights,
                             allow_missing_target = FALSE)
  r <- resolve_rank(if (missing(r)) NULL else r, sources$matrices[[1]])
  bases <- lapply(sources$matrices, svd, nu = r, nv = r)
  sources$weights <- resolve_source_weights(sources, Y_target, r, bases)
  if (length(bases) == 1L) {
    # Preserve the original single-source multiplication order.
    s <- bases[[1]]
    estimate <- s$u %*% (t(s$u) %*% Y_target %*% s$v) %*% t(s$v)
  } else {
    # Average source projectors, not raw source matrices.
    middle <- matrix(0, nrow(Y_target), ncol(Y_target))
    for (k in seq_along(bases)) {
      u <- bases[[k]]$u
      middle <- middle + sources$weights[k] * (u %*% crossprod(u, Y_target))
    }
    estimate <- matrix(0, nrow(Y_target), ncol(Y_target))
    for (k in seq_along(bases)) {
      v <- bases[[k]]$v
      estimate <- estimate + sources$weights[k] * ((middle %*% v) %*% t(v))
    }
  }
  dimnames(estimate) <- dimnames(sources$matrices[[1]])
  list(dlearner_estimate = estimate, r = r, source_weights = sources$weights,
       source_weight_method = sources$mode)
}
