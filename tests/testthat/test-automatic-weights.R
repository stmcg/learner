auto_fixture <- function() {
  set.seed(191)
  list(sources = list(matrix(rnorm(48), 8, 6), matrix(rnorm(48), 8, 6)),
       target = matrix(rnorm(48), 8, 6))
}

# Independent reference: construct full projectors as in the paper/helper.
reference_weights <- function(sources, target, r) {
  target[is.na(target)] <- 0
  b0 <- svd(target, nu = r, nv = r)
  d <- vapply(sources, function(x) {
    b <- svd(x, nu = r, nv = r)
    sum((tcrossprod(b$u) - tcrossprod(b0$u))^2) +
      sum((tcrossprod(b$v) - tcrossprod(b0$v))^2)
  }, numeric(1))
  w <- 1 / (d + 1e-12)
  unname(w / sum(w))
}

test_that('automatic weights match Equation 3 with complete and missing targets', {
  d <- auto_fixture()
  for (missing in c(FALSE, TRUE)) {
    y <- d$target
    if (missing) y[c(1, 9, 35)] <- NA
    expected <- reference_weights(d$sources, y, 2)
    fit <- learner(d$sources, y, 2, 1, 1, 0.01, control = list(max_iter = 4))
    expect_equal(fit$source_weights, expected, tolerance = 1e-12)
    expect_equal(fit$source_weight_method, 'auto')
    fixed <- learner(d$sources, y, 2, 1, 1, 0.01, source_weights = expected,
                     control = list(max_iter = 4))
    expect_equal(fit$learner_estimate, fixed$learner_estimate, tolerance = 1e-12)
  }
  direct <- dlearner(d$sources, d$target, 2)
  expected <- reference_weights(d$sources, d$target, 2)
  expect_equal(direct$source_weights, expected, tolerance = 1e-12)
  expect_equal(direct$dlearner_estimate,
               dlearner(d$sources, d$target, 2, expected)$dlearner_estimate,
               tolerance = 1e-12)
})

test_that('weights handle coincident, orthogonal, and full-rank spaces', {
  a <- diag(c(4, 0, 0, 0)); b <- diag(c(0, 3, 0, 0))
  fit <- dlearner(list(a, b), a, r = 1)
  expect_gt(fit$source_weights[1], 1 - 1e-10)
  expect_true(all(is.finite(fit$source_weights)))
  expect_equal(sum(fit$source_weights), 1)
  expect_equal(dlearner(list(a, 2*a), a, 1)$source_weights, c(.5, .5))
  expect_equal(dlearner(list(a, b), a, 4)$source_weights, c(.5, .5))
  expect_equal(dlearner(a, a, 1)$source_weights, 1)
  expect_equal(dlearner(list(a, b), a, 1, 'equal')$source_weights, c(.5, .5))
  expect_equal(dlearner(list(a, b), a, 1, NULL)$source_weights, fit$source_weights)
  expect_equal(dlearner(list(a, b), a, 1, c(2, 1))$source_weights, c(2/3, 1/3))
  expect_equal(dlearner(list(b, a), a, 1)$source_weights, rev(fit$source_weights))
})

test_that('automatic CV uses weights estimated from the full target data', {
  d <- auto_fixture()

  for (missing in c(FALSE, TRUE)) {
    y <- d$target
    if (missing) y[c(1, 10)] <- NA_real_

    weights <- reference_weights(d$sources, y, 2)

    set.seed(92)
    cv <- cv.learner(d$sources, y, r = 2,
                     lambda_1_row_all = c(0, 2),
                     lambda_1_col_all = c(1, 3),
                     lambda_2_all = c(0, .1),
                     step_size = .01, n_folds = 3,
                     control = list(max_iter = 9, threshold = 0))

    expected <- manual_cv_scores(d$sources, y, c(0, 2), c(1, 3),
                                 c(0, .1), weights = weights)

    expect_equal(cv$source_weights, weights, tolerance = 1e-12)
    expect_equal(cv$mse_all, expected, tolerance = 1e-10)
  }
})

test_that('automatic weighting does not change RNG and rejects invalid modes', {
  d <- auto_fixture(); seed <- .Random.seed
  dlearner(d$sources, d$target, 2)
  expect_identical(.Random.seed, seed)
  for (mode in list('automatic', NA_character_, c('auto','equal'), character())) {
    expect_error(dlearner(d$sources, d$target, 2, mode), 'source_weights')
  }
})

test_that('single-source weighting helper needs no target decomposition', {
  d <- auto_fixture()
  bases <- list(svd(d$sources[[1]], nu = 2, nv = 2))
  # A single source must receive weight one even without observed target data;
  # the helper should return before attempting a target SVD.
  expect_identical(source_subspace_weights(bases, d$target * NA_real_, 2), 1)
})

test_that('NULL and omitted weights use the empirical rule in all entry points', {
  d <- auto_fixture()
  for (fun in list(learner, dlearner, cv.learner)) {
    expect_null(formals(fun)$source_weights)
  }
  for (missing in c(FALSE, TRUE)) {
    y <- d$target
    if (missing) y[c(1, 9, 35)] <- NA
    fit <- function(...) learner(d$sources, y, 2, 1, 1, .01,
                                  control = list(max_iter = 4), ...)
    expect_equal(fit(source_weights = NULL), fit())
    expect_equal(fit(source_weights = NULL), fit(source_weights = 'auto'))
    cv <- function(...) {
      set.seed(92)
      cv.learner(d$sources, y, 2, c(0, 1), c(.1, 1), .01,
                  n_folds = 3, control = list(max_iter = 4), ...)
    }
    expect_equal(cv(source_weights = NULL), cv())
    expect_equal(cv(source_weights = NULL), cv(source_weights = 'auto'))
    expected <- reference_weights(d$sources, y, 2)
    expect_equal(cv(source_weights = NULL)$source_weights, expected)
    expect_equal(cv()$mse_all,
                 cv(source_weights = expected)$mse_all,
                 tolerance = 1e-10)
    equal <- cv(source_weights = c(1, 1))
    expect_equal(equal$source_weights, c(.5, .5))
    expect_equal(equal$mse_all, cv(source_weights = 'equal')$mse_all)
    expect_equal(fit(source_weights = c(1, 1))$learner_estimate,
                 fit(source_weights = 'equal')$learner_estimate)
  }
  direct <- function(...) dlearner(d$sources, d$target, 2, ...)
  expect_equal(direct(source_weights = NULL), direct())
  expect_equal(direct(source_weights = NULL), direct(source_weights = 'auto'))
  expect_equal(direct(source_weights = c(1, 1))$dlearner_estimate,
               direct(source_weights = 'equal')$dlearner_estimate)
})
