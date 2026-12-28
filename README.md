# Structured estimation of high-dimensional spatio-temporal VAR models

R code of the estimator proposed in

> Peiliang Bai, **High-Dimensional Multivariate VAR Estimation with
> Spatio-Temporal Structure**

and an example that applies it to simulated data. The code needs only base R; it
was tested with R 4.4.3.

## Model

`m` variables are observed at `p` locations. The stacked process of dimension
`mp` is a vector autoregression whose transition matrix `B` consists of `p x p`
blocks

```
B_ij = gamma_ij * Theta_ij ,    1 <= i, j <= m .
```

`gamma_ij >= 0` measures how strongly variable `i` depends on the past of variable
`j`, and `Theta_ij` describes how this dependence is distributed over the
locations. The nonzero entries of every `Theta_ij` belong to a given set of
admissible location pairs, for example the pairs with a small distance. The
estimator minimises

```
(1/T) ||Y - X B'||_F^2 + lambda ||Gamma||_1 + mu sum_ij ||W o Theta_ij||_1
```

with spatial weights `W >= 1`. It starts from a weighted Lasso and alternates
between the two convex problems in `Theta` and in `Gamma`. The tuning parameters
are selected by the BIC.

## Simulation example

```bash
Rscript simulation_example.R           # design A.1, replication 1
Rscript simulation_example.R D.1 5     # design D.1, replication 5
```

The script generates a data set of the simulation study in the paper, fits the
model and compares the estimates with the true transition matrix. The designs A.1
to D.3 are available under their names, with the seeds that were used in the
paper. Design A.1 (100 series, 500 time points) takes a few seconds and prints

```
Design A.1, replication 1: 1380 of 10000 coefficients are nonzero

Structured spatio-temporal VAR fit
  m = 5 variables, p = 20 locations, 1 lag, T = 500 time points
  kappa = 0.1761, block threshold = 0.3343
  nonzero blocks: 15 / 25
  nonzero entries in B-hat: 1365 / 10000
  BIC: 6596.83
  rounds of the alternating search: 2 (converged: TRUE)
  searches converged on the grid: 80 / 80

                                 rel_error F1_pairs F1_coef forecast
proposed, tuned by BIC               0.204     1.00   0.995    0.490
proposed, tuned by GCV               0.201     1.00   0.999    0.490
proposed, refit by least squares     0.211     1.00   0.975    0.491
initial value (weighted Lasso)       0.245     0.75   0.811    0.495
true transition matrix               0.000     1.00   1.000    0.472
```

as well as the computing time and the true and the estimated coefficients
`gamma_ij`. Here `rel_error` is the Frobenius norm of the error divided by that of
the true matrix, `F1_pairs` and `F1_coef` evaluate the selection of the variable
pairs and of the single coefficients, and `forecast` is the mean squared error of
one-step forecasts for 100 new time points divided by that of the forecast zero.
A data set with 400 series (design A.4) takes about two minutes; the designs with
800 and 1200 series take considerably longer.

## Use with other data

```r
for (f in list.files("R", full.names = TRUE)) source(f)

# X       a list with one matrix for each variable; the rows are the time points
#         and the columns the locations.  The model has no intercept, so the
#         series should have mean zero.
# coords  a matrix with the coordinates of the locations in its rows
graph <- build_spatial_graph(coords, q = 0.15)   # pairs closer than 15% of the
                                                 # largest distance
fit <- stvar_fit(X, graph$Omega, weights_distance(graph$D))
fit
```

`graph$Omega` can be replaced by any `p x p` matrix whose nonzero entries mark the
admissible location pairs.

| Element of `fit` | Meaning |
|---|---|
| `Bmat` | the estimated transition matrix |
| `Gamma`, `Theta` | its factors, with `gamma_ij = ‖B_ij‖_F` and `‖Theta_ij‖_F = 1`, or both zero |
| `Bmat_gcv` | the estimate if generalized cross-validation is used instead of the BIC |
| `Bmat_refit` | the least-squares refit with the smallest BIC among the selected models |
| `path` | all pairs of tuning parameters with their criteria |

`predict(fit, newdata)` gives one-step forecasts. The argument `lag` of
`stvar_fit()` fits a model with several lags.

## Files

| File | Contents |
|---|---|
| `simulation_example.R` | the example |
| `R/stvar.R` | the estimator: initial value, alternating search, selection of the tuning parameters |
| `R/solvers.R` | solvers for the two convex problems |
| `R/refit.R` | least-squares refit |
| `R/spatial.R` | admissible location pairs and spatial weights |
| `R/utils.R` | block matrices and design matrices |
| `R/simulate.R` | data of the simulation study |
