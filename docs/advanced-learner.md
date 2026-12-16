Overview and extensions of the LEARNER and D-LEARNER methods
================

In this vignette, we first briefly review the LEARNER and D-LEARNER
methods. We then expand on the example in the README file by
illustrating two extensions of the methods: (i) specifying separate
penalty parameters for the two latent spaces in the LEARNER method and
(ii) applying the LEARNER and D-LEARNER methods with multiple source
populations. See McGrath et al. (2026) for further details on the
methods.

We assume that the reader has installed and loaded the package as
illustrated in the README file.

## LEARNER and D-LEARNER methods with a single source population

Let $Y_0$ and $Y_1$ denote the observed matrices of size $p\times q$ in
the target and source populations, respectively. For $k=0,1$, we view
$Y_k$ as a noisy version of a rank-$r$ matrix $\Theta_k$, which we refer
to as the knowledge graph. The target of inference is the target
population knowledge graph, $\Theta_0$.

Let $\hat U_1\hat\Lambda_1\hat V_1^\top$ denote the rank-$r$ truncated
singular value decomposition (SVD) of $Y_1$. We denote the projection
matrices for the estimated column and row spaces of the source
population knowledge graph by

$$P_U = \hat U_1\hat U_1^\top,\qquad
P_V = \hat V_1\hat V_1^\top.$$

### LEARNER method

The LEARNER method estimates $\Theta_0$ by $\tilde U\tilde V^\top$,
where $(\tilde U,\tilde V)$ are obtained by numerically solving the
following optimization problem:

$$\begin{aligned}
\underset{U\in\mathbb{R}^{p\times r},\,V\in\mathbb{R}^{q\times r}}{\operatorname{arg\,min}}
\big\{&\|UV^\top-Y_0\|_F^2 \\
&+\lambda_1\|(I_p-P_U)U\|_F^2 \\
&+\lambda_1\|(I_q-P_V)V\|_F^2 \\
&+\lambda_2\|U^\top U-V^\top V\|_F^2\big\},
\end{aligned}$$

where $\lambda_1$ and $\lambda_2$ are nonnegative penalty parameters,
$I_p$ and $I_q$ denote the identity matrices of size $p\times p$ and
$q\times q$, respectively, and $\|\cdot\|_F$ denotes the Frobenius norm.
The first term is the sum of squared differences between the entries of
$UV^\top$ and $Y_0$. The second and third terms penalize differences
between the estimated column and row spaces, respectively, in the source
and target populations. Hence, $\lambda_1$ controls the degree of
transfer learning between the populations. The fourth term serves to
balance the scales of $U$ and $V$. The penalty parameters $\lambda_1$
and $\lambda_2$ can be selected via cross-validation, as illustrated in
the README file.

When there are missing entries in $Y_0$, the first term in the objective
function is computed over the observed entries of $Y_0$ and divided by
the proportion of entries that are observed. The same adjustment is made
in the extensions of LEARNER described below.

### D-LEARNER method

The D-LEARNER method is based on the assumption that the underlying
column and row spaces of the source and target population knowledge
graphs are the same. The D-LEARNER estimate of $\Theta_0$ is given by

$$P_UY_0P_V.$$

That is, the target population data are projected onto the estimated
latent spaces of the source population. Unlike LEARNER, D-LEARNER does
not require specifying penalty parameters. The method requires that
there be no missing entries in $Y_0$.

## Separate penalty parameters

The LEARNER method allows for separate penalty parameters for the two
latent spaces. This may be particularly useful when the degree of
similarity between the source and target populations differs across the
two latent spaces.

In this case, the objective function in the LEARNER method takes the
form

$$\begin{aligned}
&\|UV^\top-Y_0\|_F^2 \\
&\quad+\lambda_{1,\mathrm{row}}\|(I_p-P_U)U\|_F^2 \\
&\quad+\lambda_{1,\mathrm{col}}\|(I_q-P_V)V\|_F^2 \\
&\quad+\lambda_2\|U^\top U-V^\top V\|_F^2.
\end{aligned}$$

The penalty parameters $\lambda_{1,\mathrm{row}}$ and
$\lambda_{1,\mathrm{col}}$ are specified via the arguments
`lambda_1_row` and `lambda_1_col`, respectively, of the `learner`
function, instead of the common penalty parameter `lambda_1`. Setting
$\lambda_{1,\mathrm{row}}=\lambda_{1,\mathrm{col}}$ yields the objective
function with a common penalty parameter for the two latent spaces.

### Example

We illustrate the LEARNER method with separate penalty parameters using
the simulated data set `dat_asymmetric`. In this data set, the
underlying column spaces are the same but the underlying row spaces
differ between the source and target populations. The true population
matrices have rank 3.

We can visualize the estimated latent spaces in the two populations by
plotting the corresponding projection matrices via the
`plot_source_spaces` function.

``` r
plot_source_spaces(Y_target = dat_asymmetric$Y_target,
                   Y_source = dat_asymmetric$Y_source,
                   r = 3, max_display = 20)
```

![](/Users/Sean/Documents/R%20Packages/learner/docs/advanced-learner_files/figure-gfm/asymmetric-spaces-1.png)<!-- -->

As in the README file, we can select the penalty parameters via the
`cv.learner` function. In this example, we consider three candidate
values (0, 10, and 100) for each of `lambda_1_row` and `lambda_1_col`
and four candidate values for `lambda_2`. We specify a rank of 3 and
perform three-fold cross-validation. We also increase the maximum number
of iterations in the numerical optimization algorithm to 2000 via the
`control` argument.

``` r
set.seed(815)
res_cv.learner <- cv.learner(Y_source = dat_asymmetric$Y_source,
                             Y_target = dat_asymmetric$Y_target,
                             r = 3,
                             lambda_1_row_all = c(0, 10, 100),
                             lambda_1_col_all = c(0, 10, 100),
                             lambda_2_all = c(0.001, 0.01, 0.1, 1),
                             n_folds = 3, step_size = 0.003,
                             control = list(max_iter = 2000))
res_cv.learner$lambda_1_row_min
#> [1] 100
res_cv.learner$lambda_1_col_min
#> [1] 10
res_cv.learner$lambda_2_min
#> [1] 0.01
```

We can visualize the results of the cross-validation procedure via the
`plot_cv` function. When separate penalty parameters are specified, a
heatmap of the cross-validation errors across the candidate values of
`lambda_1_row` and `lambda_1_col` is constructed for each value of
`lambda_2`. As in the README file, the selected combination of penalty
parameters is outlined in black. Note that this function requires the
`ggplot2` package (version 3.4.0 or later).

``` r
plot_cv(res_cv.learner)
```

![](/Users/Sean/Documents/R%20Packages/learner/docs/advanced-learner_files/figure-gfm/asymmetric-cv-plot-1.png)<!-- -->

If a selected penalty parameter is at the boundary of the set of
candidate values, one can consider a wider set of candidate values.
Next, we apply the LEARNER method with the selected values of the three
penalty parameters.

``` r
res_learner <- learner(Y_source = dat_asymmetric$Y_source,
                       Y_target = dat_asymmetric$Y_target,
                       r = res_cv.learner$r,
                       lambda_1_row = res_cv.learner$lambda_1_row_min,
                       lambda_1_col = res_cv.learner$lambda_1_col_min,
                       lambda_2 = res_cv.learner$lambda_2_min,
                       step_size = 0.003,
                       control = list(max_iter = 2000))
res_learner$learner_estimate[1:5, 1:5]
#>             [,1]        [,2]        [,3]          [,4]      [,5]
#> [1,] -0.27332607  0.06932260  0.26994728 -6.320585e-02 0.2812772
#> [2,]  0.13002113  0.04322287  0.54072786  4.055780e-01 0.6472533
#> [3,]  0.01116249  0.34314430  0.33811655  1.596209e-01 0.9284686
#> [4,] -0.15494937 -0.08370227  0.46997296  1.622356e-01 0.2527878
#> [5,]  0.04148959  0.07746720 -0.03821693  7.426165e-06 0.1129672
```

## Multiple source populations

When applying the LEARNER or D-LEARNER method with multiple source
populations, we replace the projection matrices $P_U$ and $P_V$ with
weighted averages of the corresponding projection matrices in the source
populations. Specifically, let $\hat U_k\hat\Lambda_k\hat V_k^\top$
denote the rank-$r$ truncated singular value decomposition of the
observed matrix in source population $k$, for $k=1,\ldots,K$. Then, the
weighted averages are given by

$$\bar P_U = \sum_{k=1}^K w_k\hat U_k\hat U_k^\top,\qquad
\bar P_V = \sum_{k=1}^K w_k\hat V_k\hat V_k^\top,$$

where $w_k$ is the weight assigned to source population $k$, with
$w_k\geq 0$ and $\sum_{k=1}^K w_k=1$.

By default, the weights are estimated based on the degree of similarity
in the estimated latent spaces between each source population and the
target population (see Equation (3) of McGrath et al. 2026). Let
$\hat U_0\hat\Lambda_0\hat V_0^\top$ denote the rank-$r$ truncated SVD
of $Y_0$. The weights are given by

$$w_k=\frac{(d_k+\epsilon)^{-1}}
{\sum_{j=1}^K(d_j+\epsilon)^{-1}},$$

where

$$d_k=\|\hat U_k\hat U_k^\top-\hat U_0\hat U_0^\top\|_F^2
+\|\hat V_k\hat V_k^\top-\hat V_0\hat V_0^\top\|_F^2$$

and $\epsilon=10^{-12}$ is a small constant used to avoid division by
zero. If there are missing entries in $Y_0$, they are set to 0 when
estimating the weights. Alternatively, the weights can be specified via
the `source_weights` argument.

We illustrate the use of both methods with multiple source populations
using the simulated data set `dat_multisource`. In this data set, the
underlying latent spaces are the same across the two source populations
and the target population, but the noise levels differ across the
populations. The observed source population matrices are contained in a
list, `dat_multisource$Y_source`.

### D-LEARNER method

We can apply the D-LEARNER method as in the README file, except that we
specify a list of matrices (rather than a single matrix) for the
`Y_source` argument. The rows and columns of each source population
matrix must correspond to those of the target population matrix.

``` r
res_dlearner <- dlearner(Y_source = dat_multisource$Y_source,
                         Y_target = dat_multisource$Y_target,
                         r = 3)
res_dlearner$source_weights
#> [1] 0.8644896 0.1355104
res_dlearner$dlearner_estimate[1:5, 1:5]
#>             [,1]       [,2]      [,3]       [,4]       [,5]
#> [1,] -0.02532873 -0.9827158 -3.211712  2.3135340  5.4522298
#> [2,] -0.75431739  0.7586517  1.385052  3.0761327 -0.2010805
#> [3,]  1.00911423 -1.7178842 -4.129368 -2.5774267  4.0856261
#> [4,] -0.45719636  1.5561571  1.542120 -2.5851419  0.2450782
#> [5,] -1.51005731  3.2770263  5.881019  0.4491493 -4.2109803
```

The estimated weights are given by the `source_weights` component of the
output. Alternatively, we can specify the weights ourselves. For
example, to assign weights of 0.7 and 0.3 to source populations A and B,
respectively, we can apply the D-LEARNER method as follows:

``` r
res_dlearner_fixed <- dlearner(Y_source = dat_multisource$Y_source,
                               Y_target = dat_multisource$Y_target,
                               r = 3, source_weights = c(0.7, 0.3))
```

### LEARNER method

To apply the LEARNER method with multiple source populations, we first
select the penalty parameters via cross-validation. In this example, we
use a common penalty parameter for the two latent spaces.

``` r
set.seed(815)
res_cv.learner_multi <- cv.learner(Y_source = dat_multisource$Y_source,
                                   Y_target = dat_multisource$Y_target,
                                   r = 3,
                                   lambda_1_all = c(0, 1, 10),
                                   lambda_2_all = c(0.1, 1),
                                   n_folds = 3, step_size = 0.0003,
                                   control = list(max_iter = 2000))
res_cv.learner_multi$lambda_1_min
#> [1] 10
res_cv.learner_multi$lambda_2_min
#> [1] 1
```

The estimated weights are given by the `source_weights` component of the
output.

``` r
res_cv.learner_multi$source_weights
#> [1] 0.8644896 0.1355104
```

Next, we apply the LEARNER method with the selected penalty parameters.

``` r
res_learner_multi <- learner(Y_source = dat_multisource$Y_source,
                             Y_target = dat_multisource$Y_target,
                             r = res_cv.learner_multi$r,
                             lambda_1 = res_cv.learner_multi$lambda_1_min,
                             lambda_2 = res_cv.learner_multi$lambda_2_min,
                             step_size = 0.0003,
                             control = list(max_iter = 2000))
res_learner_multi$learner_estimate[1:5, 1:5]
#>              [,1]       [,2]      [,3]       [,4]       [,5]
#> [1,]  0.001910638 -0.9927089 -3.170513  2.2799046  5.3708500
#> [2,] -0.740650529  0.7441019  1.384267  3.1140660 -0.3210770
#> [3,]  1.045991979 -1.7913102 -4.122540 -2.5303125  4.0324277
#> [4,] -0.541554381  1.6414092  1.606404 -2.5642522  0.1691601
#> [5,] -1.587292704  3.3584545  5.856390  0.4245657 -4.2566700
res_learner_multi$source_weights
#> [1] 0.8644896 0.1355104
```

To specify the source weights rather than estimate them, one can specify
the same vector of weights for the `source_weights` argument of both the
`cv.learner` and `learner` functions. One can also use separate penalty
parameters with multiple source populations, by specifying the candidate
values of the three penalty parameters as in the first example.

## Numerical optimization

The `control` argument of the `learner` and `cv.learner` functions can
be used to modify the stopping criteria of the numerical optimization
algorithm. By default, the convergence criterion is based on the
absolute difference between successive values of the objective function.
Alternatively, one can use a criterion based on the relative difference
between these values by setting `stopping_rule = "relative"`. With the
relative criterion, by default, the algorithm terminates if the relative
difference is less than $10^{-6}$ for five consecutive updates (or if
another stopping criterion is met).

For illustration, we apply the LEARNER method using the penalty
parameters selected in the first example, but with the relative
convergence criterion.

``` r
res_learner_relative <- learner(Y_source = dat_asymmetric$Y_source,
                                Y_target = dat_asymmetric$Y_target,
                                r = res_cv.learner$r,
                                lambda_1_row = res_cv.learner$lambda_1_row_min,
                                lambda_1_col = res_cv.learner$lambda_1_col_min,
                                lambda_2 = res_cv.learner$lambda_2_min,
                                step_size = 0.003,
                                control = list(stopping_rule = "relative",
                                               max_iter = 2000))
```

We can examine the convergence of the numerical optimization algorithm
by plotting the values of the objective function at each iteration via
the `plot_objective` function. The criterion used to terminate the
algorithm is given by the `convergence_criterion` component of the
output.

``` r
plot_objective(res_learner_relative)
```

![](/Users/Sean/Documents/R%20Packages/learner/docs/advanced-learner_files/figure-gfm/relative-objective-1.png)<!-- -->

``` r
res_learner_relative$convergence_criterion
#> [1] 1
```

The relative convergence criterion can similarly be specified via the
`control` argument of `cv.learner`. In practice, we recommend using the
same numerical optimization settings when selecting the penalty
parameters and obtaining the final estimate.

In addition to examining the convergence criterion for the final
estimate, we can examine the criteria used to terminate the numerical
optimization algorithm for the fits performed during cross-validation.
For example, for the selected combination of penalty parameters in the
first example, we can obtain the number of iterations and the stopping
criterion for each fold from the `cv_diagnostics` component of the
output of `cv.learner`:

``` r
subset(res_cv.learner$cv_diagnostics, selected,
       select = c(fold, updates, stop_code))
#>    fold updates stop_code
#> 43    1     719         1
#> 44    2     710         1
#> 45    3     669         1
```

A stopping code of 1 indicates that the specified convergence threshold
was satisfied, whereas a stopping code of 2 indicates that the maximum
number of iterations was reached. A stopping code of 3 indicates
excessive growth in the objective function or non-finite values.

## References

McGrath, S., Zhu, C., O’Dea, R., Guo, M. and Duan, R. (2026). LEARNER: A
transfer learning method for low-rank matrix estimation. *Statistics in
Medicine*, 45, e70669.
[doi:10.1002/sim.70669](https://doi.org/10.1002/sim.70669).
