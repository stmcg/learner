#' Cross-validation for LEARNER
#'
#' @description
#' This function performs k-fold cross-validation to select the penalty
#' parameters for \code{\link{learner}}.
#'
#' @param Y_source Matrix or list of matrices containing the source
#' population data, as in \code{\link{learner}}.
#' @param Y_target Matrix containing the target population data, as in
#' \code{\link{learner}}.
#' @param r Rank of the knowledge graphs, as in \code{\link{learner}}.
#' @param lambda_1_all Vector of numerics specifying the candidate values
#' of \eqn{\lambda_1}. This argument is not applicable when
#' \code{lambda_1_row_all} and \code{lambda_1_col_all} are specified.
#' @param lambda_2_all Vector of numerics specifying the candidate values
#' of \eqn{\lambda_2}.
#' @param step_size Numeric scalar specifying the step size in the
#' numerical optimization algorithm, as in \code{\link{learner}}.
#' @param n_folds Integer specifying the number of cross-validation
#' folds. The default is \code{4}.
#' @param n_cores Integer specifying the number of CPU cores in OpenMP
#' parallelization. Parallelization is performed across the different
#' candidate combinations of the penalty parameters. The default is
#' \code{1}, i.e., no parallelization.
#' @param control List of parameters for controlling the stopping criteria
#' for the numerical optimization algorithm, as in \code{\link{learner}}.
#' @param lambda_1_row_all,lambda_1_col_all Vectors of numerics specifying
#' the candidate values of \eqn{\lambda_{1,\mathrm{row}}} and
#' \eqn{\lambda_{1,\mathrm{col}}}, respectively (see Details of
#' \code{\link{learner}}). If one of these arguments is specified,
#' the other must also be specified.
#' @param source_weights Vector of numerics specifying the weights for
#' the source populations, as in \code{\link{learner}}.
#'
#' @details
#' Given sets of candidate values of the penalty parameters, this function
#' performs k-fold cross-validation to select the combination of penalty
#' parameters with the smallest held-out error. This function randomly
#' partitions the observed entries of \code{Y_target} into \eqn{k}
#' (approximately) equally sized subsamples. The training data sets are
#' obtained by removing one of the \eqn{k} subsamples and the corresponding
#' test data sets are based on the held-out subsamples. For each candidate
#' combination of the penalty parameters, the \code{\link{learner}} function
#' is applied to each training data set. The held-out error is computed
#' as the sum of squared differences between the entries in the test data
#' sets and the corresponding entries of the LEARNER estimates.
#' See McGrath et al. (2026) for further details.
#'
#' When the source weights are estimated rather than specified, the
#' weights are estimated separately in each training data set.
#'
#' @return A list with the following elements:
#' \item{lambda_1_min}{Value of \eqn{\lambda_1} corresponding to the
#' smallest held-out error. This is \code{NA} when separate penalty
#' parameters are used.}
#' \item{lambda_2_min}{Value of \eqn{\lambda_2} corresponding to the
#' smallest held-out error.}
#' \item{lambda_1_row_min, lambda_1_col_min}{Values of
#' \eqn{\lambda_{1,\mathrm{row}}} and \eqn{\lambda_{1,\mathrm{col}}}
#' corresponding to the smallest held-out error (only returned when
#' separate penalty parameters are used).}
#' \item{mse_all}{Matrix containing the sums of squared held-out errors
#' for each candidate combination of the penalty parameters.
#' The rows correspond to the values of \eqn{\lambda_1} and the
#' columns correspond to the values of \eqn{\lambda_2}.
#' When separate penalty parameters are used, this is a three-dimensional
#' array with dimensions corresponding to \code{lambda_1_row_all},
#' \code{lambda_1_col_all}, and \code{lambda_2_all}, respectively.
#' The mean squared errors can be obtained by dividing by
#' \code{n_observed}.}
#' \item{r}{Rank value used.}
#' \item{lambda_1_all, lambda_2_all, lambda_1_row_all, lambda_1_col_all}{
#' Numeric vectors containing the candidate values of the penalty
#' parameters (only the applicable vectors are returned).}
#' \item{cv_diagnostics}{Data frame containing information on the
#' numerical optimization algorithm for each candidate combination
#' of the penalty parameters and each cross-validation fold.
#' The columns include the candidate index (\code{candidate}),
#' fold index (\code{fold}), penalty parameters
#' (\code{lambda_1_row}, \code{lambda_1_col}, and \code{lambda_2}),
#' number of iterations (\code{updates}), criterion used to terminate
#' the algorithm (\code{stop_code}, as in the
#' \code{convergence_criterion} component of the output of
#' \code{\link{learner}}), and an indicator of whether the combination
#' of penalty parameters was selected (\code{selected}).
#' When a common penalty parameter is used for the two latent spaces,
#' \code{lambda_1_row} and \code{lambda_1_col} are equal.
#' For fits that were not performed due to non-finite values encountered
#' in earlier folds, \code{updates} and \code{stop_code} are \code{NA}.}
#' \item{source_weights}{Numeric vector containing the source weights.
#' When the weights are estimated, these are estimated using all
#' observed entries of the target population matrix.}
#' \item{fold_source_weights}{Matrix containing the source weights
#' used in each cross-validation fold. The rows correspond to the
#' folds and the columns correspond to the source populations.}
#' \item{source_weight_method}{Character string indicating the method
#' used to select the source weights, as in \code{\link{learner}}.}
#' \item{n_observed}{Number of observed entries in the target
#' population matrix.}
#'
#' @references
#' McGrath, S., Zhu, C., O'Dea, R., Guo, M. and Duan, R. (2026).
#' LEARNER: A transfer learning method for low-rank matrix estimation.
#' Statistics in Medicine, 45, e70669. doi:10.1002/sim.70669.
#'
#' @seealso
#' \code{\link{learner}} for fitting with the selected penalties.
#'
#' @examples
#' ## Common penalty parameters
#' res <- cv.learner(Y_source = dat_highsim$Y_source,
#'                   Y_target = dat_highsim$Y_target,
#'                   lambda_1_all = c(1, 10, 100),
#'                   lambda_2_all = c(1, 10, 100),
#'                   step_size = 0.003)
#'
#' # Selected penalties
#' res$lambda_1_min
#' res$lambda_2_min
#'
#' ## Separate penalty parameters
#' res <- cv.learner(Y_source = dat_highsim$Y_source,
#'                   Y_target = dat_highsim$Y_target,
#'                   r = 3, lambda_1_row_all = c(1, 10),
#'                   lambda_1_col_all = c(1, 3),
#'                   lambda_2_all = c(0.1, 1), step_size = 0.003,
#'                   n_folds = 2)
#'
#' # Selected penalties
#' res$lambda_1_row_min
#' res$lambda_1_col_min
#' res$lambda_2_min
#'
#' @export
cv.learner <- function(Y_source, Y_target, r, lambda_1_all = NULL, lambda_2_all,
                       step_size, n_folds = 4, n_cores = 1, control = list(),
                       lambda_1_row_all = NULL, lambda_1_col_all = NULL,
                       source_weights = NULL) {
  sources <- prepare_sources(Y_source, Y_target, source_weights)
  r <- resolve_rank(if (missing(r)) NULL else r, sources$matrices[[1]])
  control <- prepare_control(control, step_size)
  validate_penalty_grid(lambda_2_all, 'lambda_2_all')

  # A common penalty uses a 2D grid; independent penalties use a 3D grid.
  separate <- !is.null(lambda_1_row_all) || !is.null(lambda_1_col_all)
  if (separate) {
    if (!is.null(lambda_1_all)) {
      stop('Provide either lambda_1_all or both separate grids, not both modes.')
    }
    if (is.null(lambda_1_row_all) || is.null(lambda_1_col_all)) {
      stop('Both lambda_1_row_all and lambda_1_col_all must be provided together.')
    }
    validate_penalty_grid(lambda_1_row_all, 'lambda_1_row_all')
    validate_penalty_grid(lambda_1_col_all, 'lambda_1_col_all')
    grid <- expand.grid(row = lambda_1_row_all, col = lambda_1_col_all,
                        balance = lambda_2_all)
    grid_dim <- c(length(lambda_1_row_all), length(lambda_1_col_all), length(lambda_2_all))
  } else {
    validate_penalty_grid(lambda_1_all, 'lambda_1_all')
    grid <- expand.grid(row = lambda_1_all, balance = lambda_2_all)
    grid$col <- grid$row
    grid_dim <- c(length(lambda_1_all), length(lambda_2_all))
  }

  # Only observed target entries can be validation entries.
  available_indices <- which(!is.na(Y_target))
  n_indices <- length(available_indices)
  validate_count(n_folds, 'n_folds', lower = 2, upper = n_indices)
  validate_count(n_cores, 'n_cores')
  indices <- sample(available_indices, size = n_indices, replace = FALSE) - 1L
  index_set <- vector('list', n_folds)
  for (fold in seq_len(n_folds)) {
    start <- floor((fold - 1) * n_indices / n_folds) + 1L
    end <- floor(fold * n_indices / n_folds)
    index_set[[fold]] <- indices[seq.int(start, end)]
  }

  bases <- if (sources$mode == "auto" && length(sources$matrices) > 1L)
    lapply(sources$matrices, svd, nu = r, nv = r) else NULL
  fold_weights <- t(matrix(vapply(index_set, function(held_out) {
    training <- Y_target
    training[held_out + 1L] <- NA_real_
    resolve_source_weights(sources, training, r, bases)
  }, numeric(length(sources$matrices))), nrow = length(sources$matrices)))
  final_weights <- resolve_source_weights(sources, Y_target, r, bases)

  cv_result <- cv_learner_cpp(sources$matrices, Y_target, sources$weights,
                           grid$row, grid$col, grid$balance, step_size,
                           control$max_iter, control$threshold, n_cores, r,
                           control$max_value, index_set, control$stopping_rule == "relative", control$window,
                           fold_weights)
  scores <- cv_result$scores
  if (!any(is.finite(scores))) stop('No candidate produced finite validation errors.')
  if (any(!is.finite(scores))) warning('Some candidates produced non-finite validation errors and were excluded.')
  scores[!is.finite(scores)] <- Inf
  best <- which.min(scores)
  # Keep the historical mse_all scale: summed held-out squared errors.
  mse_all <- array(scores, dim = grid_dim)
  candidate <- rep(seq_len(nrow(grid)), each = n_folds)
  cv_diagnostics <- data.frame(
    candidate = candidate, fold = rep(seq_len(n_folds), times = nrow(grid)),
    lambda_1_row = grid$row[candidate], lambda_1_col = grid$col[candidate],
    lambda_2 = grid$balance[candidate], updates = cv_result$updates,
    stop_code = cv_result$stop_code, selected = candidate == best)
  if (!separate) {
    return(list(lambda_1_min = grid$row[best], lambda_2_min = grid$balance[best],
                mse_all = mse_all, r = r, lambda_1_all = lambda_1_all,
                lambda_2_all = lambda_2_all, n_observed = n_indices,
                cv_diagnostics = cv_diagnostics, source_weights = final_weights,
                fold_source_weights = fold_weights, source_weight_method = sources$mode))
  }
  list(lambda_1_min = NA_real_, lambda_2_min = grid$balance[best],
       lambda_1_row_min = grid$row[best], lambda_1_col_min = grid$col[best],
       mse_all = mse_all, r = r, lambda_1_row_all = lambda_1_row_all,
       lambda_1_col_all = lambda_1_col_all, lambda_2_all = lambda_2_all,
       n_observed = n_indices, cv_diagnostics = cv_diagnostics,
       source_weights = final_weights, fold_source_weights = fold_weights,
       source_weight_method = sources$mode)
}

#' Latent space-based transfer learning
#'
#' @description
#' This function applies the LatEnt spAce-based tRaNsfer lEaRning (LEARNER)
#' method (McGrath et al. 2026) to leverage data from one or more source
#' populations to improve estimation of a low-rank matrix in an
#' underrepresented target population.
#'
#' @param Y_source Matrix containing the source population data (or a list of
#' such matrices for multiple source populations). The matrices must have
#' the same dimensions and ordering of rows and columns as \code{Y_target}.
#' Missing entries are not allowed.
#' @param Y_target Matrix containing the target population data. Missing entries
#' are allowed.
#' @param r Rank of the knowledge graphs. If omitted, ScreeNOT (Donoho et al. 2023)
#' is applied to the source population data to select the rank. When there are
#' multiple source populations, the rank is selected from the first source population.
#' @param lambda_1 Numeric scalar specifying the value of \eqn{\lambda_1}
#' (see Details). This argument is not applicable when \code{lambda_1_row}
#' and \code{lambda_1_col} are specified.
#' @param lambda_2 Numeric scalar specifying the value of \eqn{\lambda_2}
#' (see Details).
#' @param step_size Numeric scalar specifying the step size in the
#' numerical optimization algorithm.
#' @param control List of parameters for controlling the stopping criteria
#' for the numerical optimization algorithm. The list may include the
#' following components:
#' \describe{
#'   \item{\code{max_iter}}{Integer specifying the maximum number of
#'   iterations. The default is \code{100}.}
#'   \item{\code{stopping_rule}}{Character string specifying whether the
#'   convergence threshold is based on the absolute (\code{"absolute"})
#'   or relative (\code{"relative"}) change in the objective function.
#'   The default is \code{"absolute"}.}
#'   \item{\code{window}}{Integer specifying the number of consecutive
#'   iterations for which the change in the objective function must be
#'   less than the convergence threshold. The defaults are \code{1}
#'   and \code{5} for the absolute and relative stopping rules,
#'   respectively. Can also be specified as \code{k}.}
#'   \item{\code{threshold}}{Numeric scalar specifying the convergence
#'   threshold. The defaults are \code{0.001} and \code{1e-6} for the
#'   absolute and relative stopping rules, respectively. Can also be
#'   specified as \code{epsilon}.}
#'   \item{\code{max_value}}{Numeric scalar specifying the maximum
#'   multiplicative increase in the objective function between successive
#'   iterations before terminating the algorithm. The default is \code{10}.}
#' }
#' @param lambda_1_row,lambda_1_col Numeric scalars specifying the penalty
#' parameters for \eqn{U} and \eqn{V}, respectively (see Details). If one
#' of these arguments is specified, the other must also be specified.
#' @param source_weights Vector of numerics specifying
#' the weights for the source populations, in the order of \code{Y_source}.
#' By default (\code{NULL}), the
#' weights are estimated based on the approach in McGrath et al. (2026)
#' (see Details). The weights are normalized to sum to 1.
#'
#' @details
#'
#' \strong{Data and notation:}
#'
#' Let \eqn{Y_0 \in \mathbb{R}^{p \times q}} and
#' \eqn{Y_k \in \mathbb{R}^{p \times q}}, \eqn{k=1,\ldots,K}, denote the
#' observed matrices in the target population and the \eqn{K} source
#' populations, respectively. Let
#' \eqn{\hat{U}_k\hat{Lambda}_k\hat{V}_k^\top} denote the rank-\eqn{r}
#' truncated singular value decomposition (SVD) of \eqn{Y_k}, for
#' \eqn{k=0,\ldots,K}.
#' One can view \eqn{Y_k} as a noisy version of \eqn{\Theta_k}, referred
#' to as the knowledge graph. The target of inference is the target
#' population knowledge graph, \eqn{\Theta_0}.
#'
#' \strong{Estimation:}
#'
#' For a single source population, this method estimates \eqn{\Theta_0}
#' by \eqn{\tilde{U}\tilde{V}^\top}, where
#' \eqn{(\tilde{U},\tilde{V})} is obtained by numerically minimizing
#' the following objective function:
#' \deqn{
#' \|UV^\top-Y_0\|_F^2+
#' \lambda_1\|(I_p-\hat{U}_1\hat{U}_1^\top)U\|_F^2+
#' \lambda_1\|(I_q-\hat{V}_1\hat{V}_1^\top)V\|_F^2+
#' \lambda_2\|U^\top U-V^\top V\|_F^2,
#' }
#' where \eqn{U\in\mathbb{R}^{p\times r}} and
#' \eqn{V\in\mathbb{R}^{q\times r}}, and \eqn{I_p} and \eqn{I_q} are
#' identity matrices.
#' The second and third terms penalize differences in the latent spaces
#' between populations, and the last term penalizes differences between
#' \eqn{U^\top U} and \eqn{V^\top V}.
#' The penalty parameters must be nonnegative and can be selected via
#' \code{\link{cv.learner}}.
#'
#' If there are missing entries in \eqn{Y_0}, the first term in the
#' objective function is evaluated over the observed entries and divided
#' by the proportion of entries that are observed.
#'
#' \strong{Separate penalty parameters:}
#'
#' To allow for different degrees of information borrowing for the two
#' latent spaces, one can consider the following more general objective
#' function:
#' \deqn{
#' \|UV^\top-Y_0\|_F^2+
#' \lambda_{1,\mathrm{row}}\|(I_p-\hat{U}_1\hat{U}_1^\top)U\|_F^2+
#' \lambda_{1,\mathrm{col}}\|(I_q-\hat{V}_1\hat{V}_1^\top)V\|_F^2+
#' \lambda_2\|U^\top U-V^\top V\|_F^2.
#' }
#' The values of \eqn{\lambda_{1,\mathrm{row}}} and
#' \eqn{\lambda_{1,\mathrm{col}}} are specified via the arguments
#' \code{lambda_1_row} and \code{lambda_1_col}, respectively.
#' See Remark 1 of McGrath et al. (2026) for further details.
#'
#' \strong{Multiple source populations:}
#'
#' When there are \eqn{K>1} source populations, the projection matrices
#' \eqn{\hat{U}_1\hat{U}_1^\top} and
#' \eqn{\hat{V}_1\hat{V}_1^\top} in the objective function are replaced
#' by weighted averages of the corresponding projection matrices
#' in the source populations:
#' \deqn{
#' \bar{P}_U = \sum_{k=1}^K w_k\hat{U}_k\hat{U}_k^\top,
#' \qquad
#' \bar{P}_V = \sum_{k=1}^K w_k\hat{V}_k\hat{V}_k^\top,
#' }
#' respectively, where \eqn{w_k \geq 0} and
#' \eqn{\sum_{k=1}^K w_k = 1}.
#'
#' By default, the weights are estimated based on Equation (3) of
#' McGrath et al. (2026), with a small constant added to the
#' denominator to avoid division by zero:
#' \deqn{
#' w_k \propto
#' \left(
#' \|\hat{U}_k\hat{U}_k^\top-\hat{U}_0\hat{U}_0^\top\|_F^2+
#' \|\hat{V}_k\hat{V}_k^\top-\hat{V}_0\hat{V}_0^\top\|_F^2+
#' 10^{-12}
#' \right)^{-1}.
#' }
#' If there are missing entries in \eqn{Y_0}, they are imputed by 0
#' prior to computing the SVD used to estimate the weights.
#' Alternatively, one can specify the weights via the
#' \code{source_weights} argument.
#'
#' \strong{Numerical optimization:}
#'
#' The function initializes \eqn{U} and \eqn{V} using the truncated SVD
#' of the observed matrix in the first source population and updates
#' them via gradient descent. At each iteration, the gradients with
#' respect to \eqn{U} and \eqn{V} are evaluated at the current pair.
#' The algorithm terminates if a stopping criterion specified via
#' \code{control} is satisfied.
#' Let \eqn{L_t} denote the value of the objective function after
#' iteration \eqn{t}. The absolute and relative convergence criteria
#' are based on \eqn{|L_t-L_{t-1}|} and
#' \eqn{|L_t-L_{t-1}|/|L_{t-1}|}, respectively. The convergence
#' threshold must be satisfied for \code{window} consecutive changes
#' after initialization (at least \code{window + 1} iterations).
#' For the relative criterion, a change from 0 to 0 is treated as zero
#' and a change from 0 to a nonzero value as infinite.
#' A threshold of 0 disables termination based on convergence.
#' Specify at most one of \code{window} and \code{k}, and at most one
#' of \code{threshold} and \code{epsilon}.
#'
#' The estimate is based on the smallest value of the objective function
#' attained by the algorithm, including the initial point.
#' One can use \code{\link{plot_objective}} to assess the convergence
#' of the algorithm. If necessary, one can increase the maximum number
#' of iterations or decrease the step size.
#'
#' @return A list with the following elements:
#' \item{learner_estimate}{Matrix containing the LEARNER estimate of the
#' target population knowledge graph.}
#' \item{objective_values}{Numeric vector containing the values of the
#' objective function at each iteration (excluding the initial point).}
#' \item{convergence_criterion}{Integer specifying the criterion for
#' terminating the numerical optimization algorithm. A value of 1 indicates
#' that the convergence threshold was satisfied; a value of 2 indicates that
#' the maximum number of iterations was reached; a value of 3 indicates
#' that the objective function exceeded the specified limit or non-finite
#' values were encountered.}
#' \item{r}{Rank value used.}
#' \item{source_weights}{Numeric vector containing the weights used for
#' the source populations.}
#' \item{source_weight_method}{Character string indicating the method used
#' to select the source weights: \code{"auto"} (estimated weights),
#' \code{"equal"} (equal weights), or \code{"manual"} (user-specified numeric
#' weights).}
#'
#' @references
#' McGrath, S., Zhu, C., O'Dea, R., Guo, M. and Duan, R. (2026).
#' LEARNER: A transfer learning method for low-rank matrix estimation.
#' Statistics in Medicine, 45, e70669. doi:10.1002/sim.70669.
#'
#' Donoho, D., Gavish, M. and Romanov, E. (2023). \emph{ScreeNOT: Exact MSE-optimal singular value thresholding in correlated noise}. The Annals of Statistics, 51(1), pp.122-148.
#'
#' @seealso
#' \code{\link{cv.learner}} for penalty selection;
#' \code{\link{dlearner}} for direct projection onto source spaces.
#'
#' @examples
#' ## Single source population
#' res <- learner(Y_source = dat_highsim$Y_source,
#'                Y_target = dat_highsim$Y_target,
#'                lambda_1 = 1, lambda_2 = 1,
#'                step_size = 0.003)
#'
#' ## Separate penalty parameters
#' res <- learner(Y_source = dat_highsim$Y_source,
#'                Y_target = dat_highsim$Y_target,
#'                lambda_1_row = 10, lambda_1_col = 1,
#'                lambda_2 = 1, step_size = 0.003)
#'
#' ## Multiple source populations
#' res <- learner(Y_source = dat_multisource$Y_source,
#'                Y_target = dat_multisource$Y_target, r = 3,
#'                lambda_1 = 1, lambda_2 = 1,
#'                step_size = 0.0003)
#'
#' @export
learner <- function(Y_source, Y_target, r, lambda_1 = NULL, lambda_2, step_size,
                    control = list(), lambda_1_row = NULL, lambda_1_col = NULL,
                    source_weights = NULL) {
  sources <- prepare_sources(Y_source, Y_target, source_weights)
  r <- resolve_rank(if (missing(r)) NULL else r, sources$matrices[[1]])
  control <- prepare_control(control, step_size)
  # Resolve the original common penalty or the two independent penalties.
  separate <- !is.null(lambda_1_row) || !is.null(lambda_1_col)
  if (separate){
    if (!is.null(lambda_1)){
      stop('Provide either lambda_1 or both lambda_1_row and lambda_1_col, not both modes.')
    }
    if (is.null(lambda_1_row) || is.null(lambda_1_col)){
      stop('Both lambda_1_row and lambda_1_col must be provided together.')
    }
    validate_space_penalty(lambda_1_row, 'lambda_1_row')
    validate_space_penalty(lambda_1_col, 'lambda_1_col')
  } else {
    if (is.null(lambda_1)){
      stop('Provide lambda_1 or both lambda_1_row and lambda_1_col.')
    }
    validate_space_penalty(lambda_1, 'lambda_1')
    lambda_1_row <- lambda_1
    lambda_1_col <- lambda_1
  }
  validate_space_penalty(lambda_2, 'lambda_2')

  sources$weights <- resolve_source_weights(sources, Y_target, r)
  result <- learner_cpp(sources$matrices, Y_target, sources$weights, r,
                        lambda_1_row, lambda_1_col, lambda_2, step_size,
                        control$max_iter, control$threshold, control$max_value,
                        control$stopping_rule == "relative", control$window)
  result$source_weights <- sources$weights
  result$source_weight_method <- sources$mode
  return(result)
}

validate_space_penalty <- function(value, name) {
  if (!is.numeric(value) || length(value) != 1L ||
      !is.finite(value) || value < 0){
    stop(name, ' must be a finite nonnegative numeric scalar.', call. = FALSE)
  }
}
