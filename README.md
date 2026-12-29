# Structured estimation of high-dimensional spatio-temporal VAR models

R code for

> Peiliang Bai, **High-Dimensional Multivariate VAR Estimation with
> Spatio-Temporal Structure**

The repository contains the proposed estimator, the competing methods and the
complete code of the simulation study in the paper. A separate example applies
the estimator to one simulated data set. The code of the application to real data
is not included.

The estimator and the example need only base R. The simulation study also needs
R 4.0.0 or later and the package `glmnet` (`install.packages("glmnet")`). The code
was tested with R 4.4.3 and glmnet 5.0. Nothing has to be installed from this
repository; all commands below are run from its root folder. On Windows, `Rscript`
is in the folder `bin` of the R installation, which may have to be added to the
search path.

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
estimator minimizes

```
(1/T) ||Y - X B'||_F^2 + lambda ||Gamma||_1 + mu sum_ij ||W o Theta_ij||_1
```

where the rows of `Y` contain the process at `T` time points and those of `X` the
process one time point earlier. `W >= 1` is a matrix of spatial weights, and `o`
denotes the entrywise product. The two penalties matter only through
`kappa = 2 sqrt(lambda mu)`. The initial value is a weighted Lasso estimate, whose
blocks are set to zero if their Frobenius norm is not larger than a threshold.
The algorithm then alternates between the two convex problems in `Theta` and in
`Gamma`. The threshold and `kappa` are selected by the BIC or by generalized
cross-validation (GCV).

## Example

```bash
Rscript simulation_example.R
Rscript simulation_example.R D.1 5
```

The script generates a data set of the simulation study, fits the model and
compares the estimates with the true transition matrix. The first command uses
replication 1 of design A.1, the second one replication 5 of design D.1. Design
A.1 (100 series, 500 time points) takes a few seconds and prints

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
A data set with 400 series (design A.4) takes about one minute; the designs with
800 and 1200 series take considerably longer.

## Simulation study

```bash
Rscript simulations/run_simulation.R
Rscript simulations/longer_grids.R
Rscript simulations/longer_grids.R --designs F.2 --nuclear
Rscript simulations/collect.R
Rscript simulations/run_timing.R
Rscript simulations/make_tables.R
Rscript simulations/make_figures.R
Rscript simulations/additional_checks.R
```

| Script | Purpose |
|---|---|
| `run_simulation.R` | computes all replications |
| `longer_grids.R` | repeats the replications whose penalty grids are too short; with `--nuclear`, repeats the low-rank-plus-sparse estimator in design F.2 with a longer grid of the nuclear norm penalty |
| `collect.R` | writes one result file per design |
| `run_timing.R` | measures the computing times |
| `make_tables.R` | writes the LaTeX tables to `simulations/tables` |
| `make_figures.R` | writes the figure to `simulations/figures` |
| `additional_checks.R` | repeats three small computations that the text of the paper mentions and that are in no table |

The complete study has 983 replications. It took 325 hours of computing time,
added up over many processes that ran at the same time on a desktop computer. Under
these conditions a replication with all methods took about 3 minutes in design A.1,
half an hour in A.4 and more than four hours in A.6; a process that runs alone is
three to five times faster. `run_simulation.R` uses several processes, by default
two fewer than the number of cores that R detects (`--workers 8` sets their
number). It can be interrupted at any time; the same command continues the study
and skips the finished replications. `run_timing.R` takes about one hour, during
which the computer should do nothing else, and `additional_checks.R` about 20
minutes with twelve processes.

The results are stored in `simulations/results`. After a change of the code this
folder has to be deleted, because finished replications are not computed again.
The options of a script and the contents of its files are described at its top.

A part of the study is computed in a few minutes, for example by

```bash
Rscript simulations/run_simulation.R --designs A.1,D.1 --reps 2 --methods stVAR,graph_group,lasso
Rscript simulations/collect.R
Rscript simulations/run_timing.R --designs A.1 --reps 1 --methods stVAR,graph_group,lasso
Rscript simulations/make_tables.R
```

Tables without results are left out.

Every replication has its own seed, which does not depend on the number of
processes. The seeds are those of the paper, so that the scripts reproduce its
results up to small numerical differences between computers and software versions.

### Designs

`simulations/settings.R` defines the designs, the numbers of replications and the
seeds.

| Designs | Contents |
|---|---|
| A.1 to A.6 | different numbers of variables and locations, 100 to 1200 series |
| B.1 to B.4 | different sample sizes |
| C.1, C.2 | weaker dependence |
| D.1 to D.3 | only a part of the admissible location pairs is active |
| E.1 to E.4 | data of A.4, but the graph given to the methods is wrong |
| F.1 to F.4 | matrix autoregression, low rank plus sparse, sparse without block structure, spatially correlated innovations |
| W.1 to W.3 | data of A.1, A.4 and D.1 with spatial weights from the Jaccard index |
| L.1, L.2 | two lags |

In the designs E and W only the methods whose input changes are computed. Their
tables therefore also need the results of the designs with the same data.

### Methods

`simulations/methods.R` contains the calls of the methods and the evaluation of
the estimates. The estimators themselves are in the folder `R`, except for the
adaptive group Lasso, which is in `simulations/adaptive_group_lasso.R`.

| Name | Method | Function | Uses the graph |
|---|---|---|---|
| `stVAR` | proposed estimator | `stvar_fit` | yes |
| `graph_lasso` | Lasso restricted to the graph (Schweinberger, Babkin and Ensor, 2017) | `fit_graph_lasso_var` | yes |
| `graph_wlasso` | the same with spatial weights | `fit_graph_weighted_lasso_var` | yes |
| `graph_group`, `group` | group Lasso, one group per variable pair (Yuan and Lin, 2006) | `fit_group_lasso_var` | yes, no |
| `graph_sgl`, `sgl` | sparse group Lasso (Simon et al., 2013; Melnyk and Banerjee, 2016) | `fit_sparse_group_lasso_var` | yes, no |
| `graph_agroup` | adaptive group Lasso (Wang and Leng, 2008), weights from the initial value of the proposed estimator | `fit_adaptive_group_lasso_var` | yes |
| `matrix_ar` | matrix autoregression (Chen, Xiao and Yang, 2021) with l1 penalties | `fit_matrix_ar` | yes |
| `lasso` | Lasso (Basu and Michailidis, 2015) | `fit_lasso_var` | no |
| `wlasso` | spatially weighted Lasso (Wang, Safikhani, Zhu and Matteson, 2023) | `fit_weighted_lasso_var` | no |
| `lowrank_sparse` | low rank plus sparse (Basu, Li and Michailidis, 2019) | `fit_lowrank_sparse_var` | no |
| `ridge` | ridge regression | `fit_ridge_var` | no |
| `oracle` | least squares on the true support | `fit_oracle_ls` | no |

`stVAR_t0`, `stVAR_nograph`, `stVAR_start`, `stVAR_bic_start` and
`stVAR_mean_init` are variants of the proposed estimator.
`graph_agroup_count` is the adaptive group Lasso with the number of nonzero
coefficients as the degrees of freedom.

Every method except the oracle is tuned by the BIC and by GCV, ridge regression
only by GCV. The degrees of freedom are stated at the top of `R/competitors.R` and
in the comments on the functions. `glmnet` computes the Lasso and the weighted
Lasso with and without the graph, the fits of the low-rank-plus-sparse estimator
without a low-rank part, and the fit from which one of the two starting values of
the matrix autoregression is obtained. Everything else is implemented in this
repository.

### Tables and figure

`make_tables.R` writes the tables of the paper (`table-designs`, `table-main-A`,
`table-main-CD`, `table-main-F`, `table-robustness`, `table-ablation`,
`table-conditions`) and those of the Supplement (`table-cmp-*`, with standard
errors, `table-path`, `table-agroup`, `table-weights`, `table-lag2`,
`table-timing`). The adaptive group Lasso is only in `table-agroup`; its computing
times are in the output of `run_timing.R`. `summary.csv` contains the averages of
all scores.

`make_figures.R` draws the figure with the errors against the sample size. It
needs the results of the designs A.4, A.5 and B.1 to B.4 for the methods
`stVAR`, `graph_group`, `graph_lasso`, `wlasso`, `lowrank_sparse` and `oracle`.

## Use with other data

```r
for (f in list.files("R", full.names = TRUE)) source(f)

# X       a list with one matrix for each variable; the rows are the time points
#         and the columns the locations.  The matrices have the same size and no
#         missing values.
# coords  a matrix with the coordinates of the locations in its rows
X <- lapply(X, scale)
graph <- build_spatial_graph(coords, q = 0.15)
fit <- stvar_fit(X, graph$Omega, weights_distance(graph$D))
fit
```

The model has no intercept and the same penalty for all variables. The series
should therefore be centered and scaled, as in this example.

With `q = 0.15`, `build_spatial_graph()` joins the locations whose distance is at
most 15% of the largest distance. The distances are Euclidean, so longitudes and
latitudes should be projected first. `graph$Omega` can be replaced by any `p x p`
matrix whose nonzero entries mark the admissible location pairs; a nonzero entry
`(s, s')` means that location `s` can depend on the past of location `s'`. The
weights can be left out or computed from the graph by `weights_jaccard()`.

| Element of `fit` | Meaning |
|---|---|
| `Bmat` | the estimated transition matrix |
| `Gamma`, `Theta` | its factors, with `gamma_ij = ‖B_ij‖_F` and `‖Theta_ij‖_F = 1`, or both zero |
| `Bmat_gcv` | the estimate if generalized cross-validation is used instead of the BIC |
| `Bmat_refit` | the least-squares fit with the smallest BIC among the refits on the supports of all models in `path`; its support can differ from that of `Bmat` |
| `path` | all pairs of the threshold and `kappa` with their criteria |

The argument `lag = L` of `stvar_fit()` fits a model with `L` lags. `Bmat` is then an
`mp x mpL` matrix and `Gamma` an `m x mL` matrix, whose first columns belong to the
first lag. `fit$Theta[[i, j]]` is a single block.

`predict(fit, newdata)` gives one-step forecasts. `newdata` is a list like `X`, and
the result has one matrix for each variable with the forecasts for the rows
`L + 1, ..., n` of `newdata`, each from the `L` rows before it. For a forecast of
the time point after the last observation, add a row of zeros to every matrix of
`newdata`. The new series have to be on the scale of those in the fit, in the example
above `scale(x, attr(X[[j]], "scaled:center"), attr(X[[j]], "scaled:scale"))` for
new observations `x` of variable `j`, and the forecasts are on this scale, too.

## Files

| File | Contents |
|---|---|
| `simulation_example.R` | the example |
| `R/stvar.R` | the estimator: initial value, alternating search, selection of the tuning parameters |
| `R/solvers.R` | solvers for the two convex problems |
| `R/refit.R` | least-squares refit |
| `R/spatial.R` | locations, admissible location pairs and spatial weights |
| `R/utils.R` | block matrices and design matrices |
| `R/competitors.R` | the competing methods |
| `R/simulate.R` | simulated processes |
| `R/metrics.R` | evaluation of estimates and forecasts |
| `simulations/settings.R` | designs, seeds and data of a replication |
| `simulations/methods.R` | methods, scores and the computation of a replication |
| `simulations/adaptive_group_lasso.R` | the adaptive group Lasso |
| `simulations/functions.R` | options, result files and parallel computation |
| `simulations/run_simulation.R` | runs the study |
| `simulations/longer_grids.R` | repeats single replications with longer grids of the penalties |
| `simulations/collect.R` | merges the results |
| `simulations/run_timing.R` | measures the computing times |
| `simulations/additional_checks.R` | three small computations that the text of the paper mentions |
| `simulations/labels.R` | names of the methods in the tables and the figure |
| `simulations/make_tables.R`, `simulations/make_figures.R` | tables and figure |
