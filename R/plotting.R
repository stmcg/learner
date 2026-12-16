#' Plot the objective function values
#'
#' This function plots the values of the objective function at each iteration
#' of the numerical optimization algorithm in \code{\link{learner}}.
#'
#' @param x Object returned by \code{\link{learner}}.
#' @param iterations Character string or vector of integers specifying the
#' iterations to plot. The options \code{"all"} (the default) and
#' \code{"near_optimum"} correspond to plotting all iterations and up to 41
#' iterations in the vicinity of the smallest recorded objective function
#' value, respectively. Alternatively, one can specify the iteration numbers.
#' @param main Character string specifying the title of the plot.
#' By default, the title is \code{"Objective function"} (or
#' \code{"Objective function (near optimum)"} when
#' \code{iterations = "near_optimum"}).
#'
#' @details
#' The red point denotes the iteration with the smallest recorded value of
#' the objective function, if included in the plot. The value of the objective
#' function at the initial point is not included.
#'
#' @return A data frame containing the iteration numbers (\code{iteration})
#' and the corresponding values of the objective function (\code{objective}).
#' The data frame is returned invisibly.
#'
#' @seealso \code{\link{learner}}
#'
#' @examples
#' res <- learner(Y_source = dat_highsim$Y_source,
#'                Y_target = dat_highsim$Y_target,
#'                r = 3, lambda_1 = 1, lambda_2 = 1,
#'                step_size = 0.003, control = list(max_iter = 1000))
#' plot_objective(res)
#' plot_objective(res, iterations = "near_optimum")
#' plot_objective(res, iterations = 1:100)
#'
#' @export
plot_objective <- function(x, iterations = "all", main = NULL) {
  objective <- x$objective_values
  if (!is.numeric(objective) || length(objective) == 0L ||
      !any(is.finite(objective))) {
    stop('x must be a result returned by learner().')
  }
  n <- length(objective)
  finite <- is.finite(objective)
  minimum <- which.min(replace(objective, !finite, Inf))
  near <- identical(iterations, 'near_optimum')
  if (identical(iterations, 'all')) {
    shown <- seq_len(n)
  } else if (near) {
    width <- min(n, 41L)
    start <- max(1L, min(minimum - 20L, n - width + 1L))
    shown <- seq.int(start, length.out = width)
  } else if (is.numeric(iterations) && !is.complex(iterations) &&
             length(iterations) > 0L && all(is.finite(iterations)) &&
             all(iterations >= 1 & iterations == floor(iterations))) {
    shown <- sort(unique(as.integer(iterations[iterations <= n])))
    if (length(shown) == 0L) {
      stop('None of the requested iterations were recorded; the history contains ', n, ' iterations.')
    }
  } else {
    stop("iterations must be 'all', 'near_optimum', or positive integer iteration numbers.")
  }
  if (!any(finite[shown])) {
    stop('The selected iterations contain no finite objective values; choose a different range.')
  }
  if (is.null(main)) {
    main <- if (near) 'Objective function (near optimum)' else 'Objective function'
  }
  values <- replace(objective[shown], !finite[shown], NA_real_)

  # Use the current margins without recording explicit par() changes.
  xlim <- range(shown)
  graphics::plot(shown, values, type = 'n', xlim = xlim, xlab = 'Iteration',
                 ylab = 'Objective value', bty = 'l')
  graphics::title(main, line = 2)
  graphics::mtext(paste0('Minimum: ', format(objective[minimum], digits = 6),
                         ' at iteration ', minimum),
                  side = 3, line = 0.6, cex = 0.8, col = 'gray30')
  graphics::lines(shown, values, col = '#2166AC')
  # Mark the individual iterations when few are shown, so that values that
  # alternate from one iteration to the next can be told apart.
  if (length(shown) <= 100L) {
    graphics::points(shown, values, pch = 16, cex = 0.6, col = '#2166AC')
  }
  if (minimum %in% shown) {
    graphics::points(minimum, objective[minimum], pch = 16, cex = 1.1, col = '#B2182B')
  }
  invisible(data.frame(iteration = shown, objective = objective[shown]))
}

#' Plot the results of cross-validation
#'
#' This function constructs a heatmap of the cross-validation errors for
#' the candidate combinations of the penalty parameters in
#' \code{\link{cv.learner}}.
#'
#' @param x Object returned by \code{\link{cv.learner}}.
#' @param lambda_1_all Vector of numerics specifying the candidate values of
#' \eqn{\lambda_1}, as in \code{\link{cv.learner}}. By default, these values
#' are obtained from \code{x}. This argument is not applicable when
#' separate penalty parameters are used.
#' @param lambda_2_all Vector of numerics specifying the candidate values of
#' \eqn{\lambda_2}, as in \code{\link{cv.learner}}. By default, these values
#' are obtained from \code{x}.
#' @param lambda_1_row_all,lambda_1_col_all Vectors of numerics specifying
#' the candidate values of \eqn{\lambda_{1,\mathrm{row}}} and
#' \eqn{\lambda_{1,\mathrm{col}}}, respectively, as in
#' \code{\link{cv.learner}}. By default, these values are obtained from
#' \code{x} when separate penalty parameters are used.
#' @param n_observed Integer specifying the number of observed entries in
#' the target population matrix. By default, this value is obtained from
#' \code{x}. If it is not available, the sums of squared errors are used
#' instead of the mean squared errors.
#' @param lambda_2_index Vector of integers specifying the indices of
#' \code{lambda_2_all} for which to construct heatmaps. This argument is
#' only applicable when separate penalty parameters are used. By default,
#' heatmaps are constructed for all values of \eqn{\lambda_2}.
#' @param log_labels Logical scalar indicating whether the axis labels
#' correspond to the base-10 logarithms of the penalty parameters. If
#' \code{TRUE}, the
#' candidate values of the penalty parameters displayed on the axes must
#' be positive. The default is \code{FALSE}.
#' @param relative_limit Positive numeric scalar specifying the maximum
#' relative increase in the cross-validation error above the smallest error
#' to display on the color scale. Values exceeding this limit are displayed
#' in gray. The default is \code{0.3}. If set to \code{NULL}, no limit
#' is imposed.
#' @param show_values Logical scalar indicating whether labels corresponding
#' to the cross-validation errors are displayed in the heatmap. The default
#' is \code{TRUE}.
#' @param main Character string specifying the title of the plot.
#' The default is \code{"Cross-validation error"}.
#'
#' @details
#' When a common penalty parameter is used for the two latent spaces,
#' the values of \eqn{\lambda_1} and \eqn{\lambda_2} are displayed on the
#' axes. When separate penalty parameters are used, the values of
#' \eqn{\lambda_{1,\mathrm{row}}} and \eqn{\lambda_{1,\mathrm{col}}}
#' are displayed on the axes, with a separate heatmap for each value of
#' \eqn{\lambda_2}. A common color scale is used across the heatmaps.
#'
#' The colors and labels indicate the percentage increase in the
#' cross-validation error relative to the smallest cross-validation error.
#' If the smallest error is 0, the absolute errors are displayed and
#' \code{relative_limit} is not applicable. The selected combination of
#' penalty parameters is outlined in black. Non-finite errors are displayed
#' in gray.
#'
#' This function requires the ggplot2 package (version 3.4.0 or later).
#'
#' @return A list returned invisibly, which includes the following elements:
#' \item{scores}{Matrix or array containing the cross-validation errors
#' (mean squared errors or sums of squared errors).}
#' \item{scale}{Character string indicating the measure of error.}
#' \item{grids}{List containing the candidate values of the penalty
#' parameters.}
#' \item{best_index}{Vector containing the indices of the selected values
#' of the penalty parameters.}
#' \item{boundary}{Logical vector indicating whether the selected values
#' are at the boundaries of the corresponding sets of candidate values
#' (only when the set contains more than one distinct value).}
#' \item{plot}{First ggplot object.}
#' \item{plots}{List containing the ggplot objects.}
#'
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   set.seed(42)
#'   res <- cv.learner(Y_source = dat_highsim$Y_source,
#'                     Y_target = dat_highsim$Y_target,
#'                     lambda_1_all = c(1, 10, 100),
#'                     lambda_2_all = c(1, 10, 100),
#'                     step_size = 0.003)
#'   plot_cv(res)
#' }
#'
#' @export
plot_cv <- function(x, lambda_1_all = NULL, lambda_2_all = NULL,
                    lambda_1_row_all = NULL, lambda_1_col_all = NULL,
                    n_observed = NULL, lambda_2_index = NULL, log_labels = FALSE,
                    relative_limit = 0.3, show_values = TRUE,
                    main = 'Cross-validation error') {
  d <- prepare_cv_plot(x, lambda_1_all, lambda_2_all, lambda_1_row_all,
                       lambda_1_col_all, n_observed, lambda_2_index, log_labels)
  if (!is.null(relative_limit) && (!is.numeric(relative_limit) ||
      is.complex(relative_limit) || length(relative_limit) != 1L ||
      !is.finite(relative_limit) || relative_limit <= 0)) {
    stop('relative_limit must be NULL or a finite positive number.')
  }
  if (!is.logical(show_values) || length(show_values) != 1L || is.na(show_values)) {
    stop('show_values must be TRUE or FALSE.')
  }
  if (!is.character(main) || length(main) != 1L || is.na(main)) {
    stop('main must be one nonmissing character string.')
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop('plot_cv() requires the optional ggplot2 package. Install it with install.packages("ggplot2").',
         call. = FALSE)
  }
  if (utils::packageVersion("ggplot2") < "3.4.0") {
    stop('plot_cv() requires ggplot2 >= 3.4.0. Update it with install.packages("ggplot2").',
         call. = FALSE)
  }
  separate <- length(dim(d$scores)) == 3L
  indices <- as.data.frame(arrayInd(seq_along(d$scores), dim(d$scores)))
  names(indices) <- if (separate) c('x_index', 'y_index', 'slice') else c('x_index', 'y_index')
  if (!separate) indices$slice <- 1L
  indices$score <- as.vector(d$scores)
  indices$available <- is.finite(indices$score)
  # Relative increases are undefined when the best score is zero.
  relative <- d$minimum > 0
  indices$display <- if (relative) indices$score / d$minimum - 1 else indices$score
  indices$above_limit <- indices$available & relative & !is.null(relative_limit)
  if (!is.null(relative_limit)) indices$above_limit <- indices$above_limit & indices$display > relative_limit + 8 * .Machine$double.eps * max(1, relative_limit)
  indices$fill_value <- indices$display
  indices$fill_value[!indices$available | indices$above_limit] <- NA_real_
  finite_fill <- indices$fill_value[is.finite(indices$fill_value)]
  upper <- max(finite_fill)
  limits <- c(0, if (upper > 0) upper else if (relative) 0.01 else 1e-8)
  # One global scale across all slices, even if only a subset is displayed.
  label_digits <- if (limits[2] <= 0.05) 2L else 1L
  indices$label <- if (relative) sprintf(paste0('%.', label_digits, 'f%%'), 100 * indices$display) else
    formatC(indices$display, digits = 4, format = 'g')
  indices$label[!indices$available] <- 'NA'
  if (any(indices$above_limit)) indices$label[indices$above_limit] <-
    paste0('>', format(100 * relative_limit, trim = TRUE), '%')
  indices$text_color <- ifelse(is.finite(indices$fill_value) &
                                indices$fill_value > limits[2] * 0.55, 'white', '#202020')
  best_slice <- if (separate) d$best_index[3] else 1L
  indices$selected <- indices$x_index == d$best_index[1] &
    indices$y_index == d$best_index[2] & indices$slice == best_slice
  panels <- if (separate) d$shown_lambda_2_index else 1L
  labels_x <- if (separate) d$grids$row else d$grids$common
  labels_y <- if (separate) d$grids$col else d$grids$balance
  xlab <- if (separate) expression(lambda[1*','*plain(row)]) else expression(lambda[1])
  ylab <- if (separate) expression(lambda[1*','*plain(col)]) else expression(lambda[2])
  if (log_labels) {
    labels_x <- round(log10(labels_x), 2)
    labels_y <- round(log10(labels_y), 2)
    xlab <- bquote(log[10](.(xlab[[1]])))
    ylab <- bquote(log[10](.(ylab[[1]])))
  }
  metric <- if (d$scale == 'Validation MSE') 'MSE' else 'SSE'
  selected_values <- vapply(seq_along(d$grids), function(i) d$grids[[i]][d$best_index[i]], numeric(1))
  selected_names <- if (separate) c('row', 'col', 'balance') else c('lambda1', 'lambda2')
  subtitle <- paste0('Selected ', paste(paste0(selected_names, ' = ',
                    trimws(formatC(selected_values, digits = 4, format = 'g'))), collapse = ', '),
                    '  |  Minimum ', metric, ' = ', formatC(d$minimum, digits = 6, format = 'g'))
  caption <- paste0('Black box: selected parameters. Cell labels rounded.\n', metric, ' range: ',
                    formatC(d$score_range[1], digits = 6, format = 'g'), ' to ',
                    formatC(d$score_range[2], digits = 6, format = 'g'), '.')
  if (any(d$boundary)) caption <- paste0(caption, ' Selection on grid boundary.')
  if (d$exact_minima > 1) caption <- paste0(caption, '\n', d$exact_minima,
                               ' exact minima; first in CV order selected.')
  if (any(indices$above_limit)) caption <- paste0(caption, '\nGray >',
       format(100 * relative_limit, trim = TRUE), '%: high error, not a divergence diagnosis.')
  if (d$unavailable_count > 0) caption <- paste0(caption, '\nGray NA: unavailable score.')
  if (!relative) caption <- paste0(caption, '\nMinimum is zero; colors and labels show absolute ', metric, '.')
  breaks <- seq(0, limits[2], length.out = 5L)
  key_labels <- if (relative) sprintf(paste0('%.', label_digits, 'f%%'), 100 * breaks) else
    formatC(breaks, digits = 4, format = 'g')
  # Declare aesthetic bindings for package checks; ggplot evaluates them in data.
  x_index <- y_index <- fill_value <- label <- text_color <- NULL
  plots <- list()
  for (page in split(panels, ceiling(seq_along(panels) / 6))) {
    data <- indices[indices$slice %in% page, , drop = FALSE]
    facet_labels <- paste0('lambda[2] == ', format(d$grids$balance[page], digits = 4, trim = TRUE))
    if (anyDuplicated(facet_labels)) {
      facet_labels <- paste0('lambda[2] == ', format(d$grids$balance[page], digits = 17, trim = TRUE))
    }
    # Grid indices identify panels; rounded display labels must not merge them.
    data$panel <- factor(data$slice, levels = page)
    panel_labels <- stats::setNames(facet_labels, as.character(page))
    plot <- ggplot2::ggplot(data, ggplot2::aes(x = x_index, y = y_index, fill = fill_value)) +
      ggplot2::geom_tile(color = 'white', linewidth = 0.35, width = 1, height = 1) +
      ggplot2::scale_fill_gradient(low = '#EFF3FF', high = '#08519C',
          na.value = 'grey85', limits = limits, breaks = breaks, labels = key_labels,
          name = if (relative) paste0('CV ', metric, '\nabove minimum') else paste('CV', metric)) +
      ggplot2::scale_x_continuous(breaks = seq_along(labels_x), labels = labels_x,
                                 expand = ggplot2::expansion(mult = 0)) +
      ggplot2::scale_y_continuous(breaks = seq_along(labels_y), labels = labels_y,
                                 expand = ggplot2::expansion(mult = 0)) +
      ggplot2::labs(title = main, subtitle = subtitle, x = xlab, y = ylab, caption = caption) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(panel.grid = ggplot2::element_blank(),
          plot.title = ggplot2::element_text(face = 'bold', size = 14),
          plot.subtitle = ggplot2::element_text(size = 10, margin = ggplot2::margin(b = 10)),
          plot.caption = ggplot2::element_text(size = 9, hjust = 0, margin = ggplot2::margin(t = 10)),
          legend.title = ggplot2::element_text(size = 10),
          legend.text = ggplot2::element_text(size = 9),
          axis.text = ggplot2::element_text(color = '#303030', size = 10),
          strip.text = ggplot2::element_text(size = 11),
          plot.margin = ggplot2::margin(12, 18, 10, 12))
    if (show_values) plot <- plot +
      ggplot2::geom_text(ggplot2::aes(label = label, color = text_color), size = 2.8) +
      ggplot2::scale_color_identity()
    plot <- plot + ggplot2::geom_tile(data = data[data$selected, , drop = FALSE],
                       fill = NA, color = 'black', linewidth = 0.9, width = 0.94, height = 0.94)
    if (separate) plot <- plot + ggplot2::facet_wrap(~panel, ncol = min(3L, length(page)),
                                                    labeller = ggplot2::as_labeller(panel_labels, default = ggplot2::label_parsed))
    print(plot)
    plots[[length(plots) + 1L]] <- plot
  }
  d$display_data <- indices
  d$display_limits <- limits
  d$relative <- relative
  d$above_limit_count <- sum(indices$above_limit)
  d$plots <- plots
  d$plot <- plots[[1L]]
  invisible(d)
}

prepare_cv_plot <- function(x, lambda_1_all = NULL, lambda_2_all = NULL,
                    lambda_1_row_all = NULL, lambda_1_col_all = NULL,
                    n_observed = NULL, lambda_2_index = NULL, log_labels = FALSE) {
  if (!is.list(x) || !is.numeric(x$mse_all) || is.complex(x$mse_all) ||
      !(length(dim(x$mse_all)) %in% c(2L, 3L)) || any(dim(x$mse_all) < 1L)) {
    stop('x must contain a nonempty two- or three-dimensional mse_all array.')
  }
  if (!is.logical(log_labels) || length(log_labels) != 1L || is.na(log_labels)) {
    stop('log_labels must be TRUE or FALSE.')
  }
  # Explicit arguments override metadata; older CV objects remain supported.
  if (is.null(lambda_1_all)) lambda_1_all <- x[['lambda_1_all']]
  if (is.null(lambda_2_all)) lambda_2_all <- x[['lambda_2_all']]
  if (is.null(lambda_1_row_all)) lambda_1_row_all <- x[['lambda_1_row_all']]
  if (is.null(lambda_1_col_all)) lambda_1_col_all <- x[['lambda_1_col_all']]
  if (is.null(n_observed)) n_observed <- x[['n_observed']]
  scores <- x$mse_all
  finite <- is.finite(scores)
  if (!any(finite)) stop('No finite validation scores are available to plot.')
  if (any(scores[finite] < 0)) stop('Validation squared-error scores cannot be negative.')
  separate <- length(dim(scores)) == 3L
  check_grid <- function(values, size, name) {
    validate_penalty_grid(values, name)
    if (!is.null(dim(values)) || length(values) != size) {
      stop(name, ' must match its score-array dimension in the original CV order.')
    }
  }
  if (separate) {
    if (!is.null(lambda_1_all)) stop('Do not supply lambda_1_all for separate penalties.')
    check_grid(lambda_1_row_all, dim(scores)[1], 'lambda_1_row_all')
    check_grid(lambda_1_col_all, dim(scores)[2], 'lambda_1_col_all')
    check_grid(lambda_2_all, dim(scores)[3], 'lambda_2_all')
    grids <- list(row = lambda_1_row_all, col = lambda_1_col_all,
                  balance = lambda_2_all)
    panels <- if (is.null(lambda_2_index)) seq_along(lambda_2_all) else lambda_2_index
    if (!is.numeric(panels) || length(panels) == 0L || any(!is.finite(panels)) ||
        any(panels != floor(panels)) || any(panels < 1 | panels > length(lambda_2_all)) ||
        anyDuplicated(panels)) {
      stop('lambda_2_index must contain distinct valid balance-grid indices.')
    }
  } else {
    if (!is.null(lambda_1_row_all) || !is.null(lambda_1_col_all) ||
        !is.null(lambda_2_index)) stop('Separate-penalty arguments require a 3D score array.')
    check_grid(lambda_1_all, dim(scores)[1], 'lambda_1_all')
    check_grid(lambda_2_all, dim(scores)[2], 'lambda_2_all')
    grids <- list(common = lambda_1_all, balance = lambda_2_all)
    panels <- 1L
  }
  axis_grids <- if (separate) c(grids$row, grids$col) else c(grids$common, grids$balance)
  if (log_labels && any(axis_grids <= 0)) {
    stop('log_labels requires strictly positive candidates on both heatmap axes.')
  }
  selectable <- scores
  selectable[!finite] <- Inf
  best <- as.integer(arrayInd(which.min(selectable), dim(scores)))
  expected <- if (separate) {
    c(lambda_1_row_min = grids$row[best[1]], lambda_1_col_min = grids$col[best[2]],
      lambda_2_min = grids$balance[best[3]])
  } else c(lambda_1_min = grids$common[best[1]], lambda_2_min = grids$balance[best[2]])
  for (name in names(expected)) {
    if (!is.numeric(x[[name]]) || length(x[[name]]) != 1L ||
        !isTRUE(all.equal(unname(x[[name]]), unname(expected[[name]]), tolerance = 1e-12))) {
      stop('Supplied grids do not match the selected penalties stored in x: ', name)
    }
  }
  scale <- 'Validation SSE'
  if (!is.null(n_observed)) {
    validate_count(n_observed, 'n_observed', upper = Inf)
    scores <- scores / n_observed
    scale <- 'Validation MSE'
  }
  limits <- range(scores[finite])
  if (diff(limits) == 0) {
    pad <- max(abs(limits[1]) * 0.01, 1e-8)
    limits <- c(max(0, limits[1] - pad), limits[2] + pad)
  }
  score_range <- range(scores[finite])
  minimum <- min(scores[finite])
  boundary <- vapply(seq_along(grids), function(i) {
    g <- grids[[i]]
    length(unique(g)) > 1L && g[best[i]] %in% range(g)
  }, logical(1))
  names(boundary) <- names(grids)
  slice <- if (separate) scores[best[1], best[2], ] else scores[best[1], ]
  list(scores = scores, scale = scale, grids = grids, best_index = best,
       shown_lambda_2_index = if (separate) panels else NULL,
       color_limits = limits, unavailable_count = sum(!finite), log_labels = log_labels,
       score_range = score_range, minimum = minimum, exact_minima = sum(scores[finite] == minimum),
       boundary = boundary, lambda_2_slice_range = range(slice[is.finite(slice)]))
}

# Five ticks include the numerical endpoints even for a narrow score range.
draw_color_key <- function(left, right, bottom, top, limits, colors) {
  edges <- seq(bottom, top, length.out=length(colors)+1L)
  graphics::rect(left,edges[-length(edges)],right,edges[-1],col=colors,border=NA)
  ticks <- seq(limits[1],limits[2],length.out=5)
  graphics::axis(4,pos=right,at=seq(bottom,top,length.out=5),
                 labels=formatC(ticks,format='g',digits=5),las=1,cex.axis=0.9,tck=-0.015)
}
