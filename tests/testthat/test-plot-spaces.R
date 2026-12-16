test_that("projection matrices are computed from the full population matrices", {
  path <- plot_device()
  on.exit({grDevices::dev.off(); unlink(path)}, add = TRUE)
  old <- graphics::par(c("mfrow", "mar"))

  u <- c(1, 2, 3)
  v <- c(2, 1)
  u_source <- c(3, 1, 2)
  v_source <- c(1, 2)
  target <- outer(u, v)
  sources <- list(A = 2 * target, B = outer(u_source, v_source))
  ri <- c(3, 1)
  ci <- 2:1

  result <- plot_source_spaces(target, sources, r = 1,
                               row_index = ri, column_index = ci)
  expect_equal(result$row_projectors[[1]], outer(u, u)[ri, ri] / sum(u^2))
  expect_equal(result$column_projectors[[1]], outer(v, v)[ci, ci] / sum(v^2))
  expect_equal(result$row_projectors[[2]], result$row_projectors[[1]])
  expect_equal(result$column_projectors[[2]], result$column_projectors[[1]])
  expect_equal(result$row_projectors[[3]],
               outer(u_source, u_source)[ri, ri] / sum(u_source^2))
  expect_equal(result$column_projectors[[3]],
               outer(v_source, v_source)[ci, ci] / sum(v_source^2))
  expect_equal(result$limits, c(row = 9/14, column = 4/5))
  expect_equal(graphics::par(c("mfrow", "mar")), old)

  clipped <- plot_source_spaces(target, sources, r = 1, limits = c(0.1, 0.1))
  expect_gt(sum(unlist(clipped$clipped_count)), 0)
  expect_equal(clipped$row_projectors[[1]], outer(u, u) / sum(u^2))

  expect_error(plot_source_spaces(target, sources, r = 1, row_index = c(1, 1)),
               "distinct")
  expect_error(plot_source_spaces(target, sources, r = 2), "zero singular")
  target[1] <- NA_real_
  expect_error(plot_source_spaces(target, sources, r = 1), "complete finite")
})

test_that("contribution scores are squared normalized singular vector entries", {
  path <- plot_device()
  on.exit({grDevices::dev.off(); unlink(path)}, add = TRUE)
  old <- graphics::par(c("mfrow", "mar"))

  u <- c(1, 2, 3)
  v <- c(2, 1)
  y <- outer(u, v)
  result <- plot_contributions(y, r = 1, row_index = c(3, 1), column_index = 2)
  expect_equal(drop(result$row_scores), u^2 / sum(u^2))
  expect_equal(drop(result$column_scores), v^2 / sum(v^2))
  expect_equal(result$row_index, c(3L, 1L))
  expect_equal(plot_contributions(list(learner_estimate = y, r = 1))$row_scores,
               result$row_scores)
  expect_equal(plot_contributions(list(dlearner_estimate = y, r = 1))$column_scores,
               result$column_scores)
  expect_equal(graphics::par(c("mfrow", "mar")), old)
  expect_error(plot_contributions(y), "Supply r")
  expect_error(plot_contributions(y, r = 2), "zero singular")
})
