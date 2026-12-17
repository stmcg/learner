### learner version 2.0.0 (2026-12-16)

* Added support for multiple source populations in `learner` (and `cv.learner`) and `dlearner`
* Added support for separate penalty parameters for the two latent spaces in `learner` (and `cv.learner`)
* Added a relative convergence criterion in the numerical optimization algorithm in `learner`
* Added functions for plotting the objective function values, cross-validation results, projection matrices for the latent spaces, and contribution scores
* Added the `dat_multisource` and `dat_asymmetric` simulated data sets 
* Added a vignette illustrating more advanced applications of `learner` and  `dlearner`
* Fixed a compilation warning with recent versions of RcppEigen

### learner version 1.0.0 (2025-03-02)

* Re-implemented most of `learner` and `cv.learner` in Rcpp, resulting in significant speed-ups
* Re-ordered matrix computations in `dlearner`, resulting in significant speed-ups for large matrices
* Fixed a bug in `cv.learner` when `Y_target` has missing entries
* Expanded unit testing

### learner version 0.1.0 (2025-01-08)

* First version released on GitHub (https://github.com/stmcg/learner) and CRAN (https://CRAN.R-project.org/package=learner)
