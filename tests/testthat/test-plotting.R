test_that("objective plots display the requested iterations", {
  path <- plot_device()
  on.exit({grDevices::dev.off(); unlink(path)}, add = TRUE)

  fit <- list(objective_values = (seq_len(100) - 50)^2)
  result <- withVisible(plot_objective(fit))
  expect_false(result$visible)
  expect_equal(result$value$iteration, 1:100)
  expect_equal(result$value$objective, fit$objective_values)
  expect_equal(plot_objective(fit, iterations = 2:4)$iteration, 2:4)
  expect_equal(plot_objective(fit, iterations = 1:200)$iteration, 1:100)
  expect_equal(plot_objective(fit, iterations = "near_optimum")$iteration, 30:70)

  fit$objective_values <- 100:1
  expect_equal(plot_objective(fit, iterations = "near_optimum")$iteration, 60:100)
  fit$objective_values <- 1:100
  expect_equal(plot_objective(fit, iterations = "near_optimum")$iteration, 1:41)
})

test_that("objective plots handle short, constant and non-finite histories", {
  path <- plot_device()
  on.exit({grDevices::dev.off(); unlink(path)}, add = TRUE)
  old <- graphics::par(c("mfrow", "mar"))

  for (values in list(4, c(4, 4, 4), c(5, NA, 3, Inf))) {
    fit <- list(objective_values = values)
    expect_equal(plot_objective(fit)$objective, values)
    expect_equal(plot_objective(fit, iterations = "near_optimum")$objective,
                 values)
  }
  expect_equal(graphics::par(c("mfrow", "mar")), old)
  expect_error(plot_objective(list(objective_values = c(NA, Inf))), "learner")
  expect_error(plot_objective(fit, iterations = 0), "iterations")
  expect_error(plot_objective(fit, iterations = 5), "iterations")
  expect_error(plot_objective(fit, iterations = 2), "no finite")
})

test_that("CV plots preserve candidate order, errors and selected penalties", {
  skip_if_not_installed("ggplot2", minimum_version = "3.4.0")
  path <- plot_device()
  on.exit({grDevices::dev.off(); unlink(path)}, add = TRUE)

  x <- cv_plot_example(FALSE)
  common <- plot_cv(x, lambda_1_all = c(10, 0), lambda_2_all = c(0, 1))
  expect_equal(common$scores, x$mse_all)
  expect_equal(common$grids$common, c(10, 0))
  expect_equal(common$best_index, c(2L, 2L))
  expect_equal(common$boundary, c(common = TRUE, balance = TRUE))
  expect_equal(which(common$display_data$selected), which.min(x$mse_all))

  x <- cv_plot_example()
  result <- plot_cv(x, lambda_1_row_all = c(10, 0),
                    lambda_1_col_all = c(0.2, 3), lambda_2_all = c(0, 1),
                    n_observed = 40)
  expect_equal(result$grids$row, c(10, 0))
  expect_equal(result$scores, x$mse_all / 40)
  expect_equal(result$best_index, c(2L, 2L, 2L))
  expect_equal(result$display_data$display,
               as.vector(x$mse_all) / min(x$mse_all) - 1)
  expect_equal(which(result$display_data$selected), which.min(x$mse_all))

  partial <- plot_cv(x, lambda_1_row_all = c(10, 0),
                     lambda_1_col_all = c(0.2, 3), lambda_2_all = c(0, 1),
                     n_observed = 40, lambda_2_index = 1)
  expect_equal(partial$display_limits, result$display_limits)
})

test_that("CV plots handle ties, unavailable scores and zero minima", {
  skip_if_not_installed("ggplot2", minimum_version = "3.4.0")
  path <- plot_device()
  on.exit({grDevices::dev.off(); unlink(path)}, add = TRUE)

  x <- list(mse_all = array(c(5, 5, Inf, NA), c(1, 2, 2)),
            lambda_1_row_min = 0, lambda_1_col_min = 2, lambda_2_min = 1)
  result <- plot_cv(x, lambda_1_row_all = 0, lambda_1_col_all = c(2, 3),
                    lambda_2_all = c(1, 10))
  expect_equal(result$best_index, c(1L, 1L, 1L))
  expect_equal(result$unavailable_count, 2)
  expect_equal(result$exact_minima, 2)

  x <- list(mse_all = matrix(0, 1, 1), lambda_1_min = 0, lambda_2_min = 0)
  result <- plot_cv(x, lambda_1_all = 0, lambda_2_all = 0)
  expect_false(result$relative)
  expect_equal(result$display_data$display, 0)
  expect_equal(result$boundary, c(common = FALSE, balance = FALSE))

  x <- list(mse_all = matrix(c(100, 110, 140, NA_real_), 2),
            lambda_1_min = 1, lambda_2_min = 0.1)
  result <- plot_cv(x, lambda_1_all = c(1, 2), lambda_2_all = c(0.1, 1))
  expect_equal(result$above_limit_count, 1)
  expect_equal(result$unavailable_count, 1)
  expect_equal(result$display_data$display, c(0, 0.1, 0.4, NA))
})

test_that("CV plots reject invalid grids and scores", {
  x <- cv_plot_example()
  args <- list(x = x, lambda_1_row_all = c(10, 0),
               lambda_1_col_all = c(0.2, 3), lambda_2_all = c(0, 1))

  expect_error(plot_cv(x), "lambda_1_row_all")
  bad <- args
  bad$lambda_1_row_all <- 0
  expect_error(do.call(plot_cv, bad), "dimension")
  bad$lambda_1_row_all <- c(0, 10)
  expect_error(do.call(plot_cv, bad), "selected penalties")
  expect_error(do.call(plot_cv, c(args, list(lambda_1_all = 1))), "Do not supply")
  expect_error(do.call(plot_cv, c(args, list(lambda_2_index = 3))), "indices")
  x$mse_all[] <- Inf
  expect_error(plot_cv(x), "No finite")
  expect_error(plot_cv(cv_plot_example(FALSE), lambda_1_all = c(10, 0),
                       lambda_2_all = c(0, 1), lambda_2_index = 1),
               "Separate-penalty arguments")
})

test_that("plot functions accept outputs from learner and cv.learner", {
  skip_if_not_installed("ggplot2", minimum_version = "3.4.0")
  path <- plot_device()
  on.exit({grDevices::dev.off(); unlink(path)}, add = TRUE)

  set.seed(623)
  source <- matrix(rnorm(48), 8, 6)
  target <- matrix(rnorm(48), 8, 6)
  target[c(1, 3)] <- NA_real_
  fit <- learner(source, target, r = 2, lambda_1 = 1, lambda_2 = 1,
                 step_size = 0.001, control = list(max_iter = 6))
  expect_equal(plot_objective(fit)$objective, fit$objective_values)

  for (separate in c(FALSE, TRUE)) {
    grid <- if (separate) {
      list(lambda_1_row_all = c(1, 0), lambda_1_col_all = c(2, 0.5))
    } else list(lambda_1_all = c(1, 0))

    cv <- do.call(cv.learner, c(list(Y_source = list(source, source * 0.9),
                                     Y_target = target, r = 2,
                                     source_weights = c(0.7, 0.3),
                                     lambda_2_all = c(0, 1),
                                     step_size = 0.001, n_folds = 2,
                                     control = list(max_iter = 6)), grid))
    expect_equal(cv$n_observed, sum(!is.na(target)))
    expect_equal(cv$lambda_2_all, c(0, 1))
    for (name in names(grid)) expect_identical(cv[[name]], grid[[name]])
    result <- plot_cv(cv)
    expect_equal(result$scores, cv$mse_all / cv$n_observed)
    expect_equal(which(result$display_data$selected), which.min(cv$mse_all))
  }
})

test_that("plot_cv permits log labels without changing candidate selection", {
  skip_if_not_installed("ggplot2", minimum_version = "3.4.0")
  path <- plot_device()
  on.exit({grDevices::dev.off(); unlink(path)}, add = TRUE)

  x <- list(mse_all = matrix(c(4, 3, 2, 1), 2), lambda_1_min = 100,
            lambda_2_min = 1, lambda_1_all = c(10, 100),
            lambda_2_all = c(0.01, 1))
  raw <- plot_cv(x)
  log <- plot_cv(x, log_labels = TRUE)
  expect_equal(log$scores, raw$scores)
  expect_equal(log$best_index, raw$best_index)
  expect_error(plot_cv(x, lambda_1_all = c(0, 100), log_labels = TRUE),
               "strictly positive")
})

test_that("plot_objective preserves the preceding CV plot", {
  skip_if_not_installed("ggplot2", minimum_version = "3.4.0")
  path <- plot_device()
  on.exit({grDevices::dev.off(); unlink(path)}, add = TRUE)
  grDevices::dev.control("enable")
  cv <- list(mse_all = matrix(c(4, 3, 2, 1), 2),
             lambda_1_all = c(0, 1), lambda_2_all = c(0.1, 1),
             lambda_1_min = 1, lambda_2_min = 1, n_observed = 10)
  plot_cv(cv)
  plot_cv(cv)
  before <- grDevices::recordPlot()
  saved <- NULL
  old_hooks <- getHook("before.plot.new")
  on.exit(setHook("before.plot.new", old_hooks, "replace"), add = TRUE)
  setHook("before.plot.new", function(...) {
    if (is.null(saved)) saved <<- grDevices::recordPlot()
  }, "append")
  plot_objective(list(objective_values = c(5, 4, 3)))
  expect_identical(saved, before)
  expect_no_error(grDevices::replayPlot(saved))
})
