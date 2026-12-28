## simulation_example.R -----------------------------------------------------
## Generates one data set of the simulation study, fits the model and compares
## the estimates with the true transition matrix.  Only base R is needed.
##
##   Rscript simulation_example.R             design A.1, replication 1
##   Rscript simulation_example.R D.1 5       design D.1, replication 5
##
## The working directory has to be the folder of this file.  In an interactive
## session, change `design` and `replication` below and use
## source("simulation_example.R").
## ---------------------------------------------------------------------------

for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(f)

## The designs A to D of the paper: number of variables m, number of locations p,
## sample size T, spectral radius rho of the transition matrix, and the share of
## the admissible location pairs that is active in a block.  Designs with the
## same stream of random numbers have the same locations, the same transition
## matrix up to a constant, and the same innovations.
designs <- read.table(header = TRUE, row.names = 1, text = "
  design   m   p    T  rho  share  stream
  A.1      5  20  500  0.8    1.0       1
  A.2      5  40  500  0.8    1.0       2
  A.3      5  60  500  0.8    1.0       3
  A.4     20  20  500  0.8    1.0       4
  A.5     20  40  500  0.8    1.0       5
  A.6     20  60  500  0.8    1.0       6
  B.1     20  20  300  0.8    1.0       4
  B.2     20  40  300  0.8    1.0       5
  B.3     20  20  800  0.8    1.0       4
  B.4     20  40  800  0.8    1.0       5
  C.1     20  20  500  0.5    1.0       4
  C.2     20  40  500  0.5    1.0       5
  D.1      5  20  500  0.8    0.5      13
  D.2     20  20  500  0.8    0.5      14
  D.3     20  40  500  0.8    0.3      15")

design <- "A.1"
replication <- 1

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) design <- args[1]
if (length(args) >= 2) replication <- as.integer(args[2])
stopifnot(design %in% rownames(designs), replication >= 1)

## --- data --------------------------------------------------------------------
d <- designs[design, ]
data <- make_scenario(m = d$m, p = d$p, Tn = d$T, rho = d$rho,
                      theta_density = d$share, T_test = 100,
                      seed = 20260101 + 1000 * d$stream + replication)
B_true <- data$params$Bmat
cat(sprintf("Design %s, replication %d: %d of %d coefficients are nonzero\n\n",
            design, replication, sum(B_true != 0), length(B_true)))

## --- estimation ----------------------------------------------------------------
time <- system.time(fit <- stvar_fit(data$X, data$Omega, data$W))
print(fit)
cat(sprintf("  computing time: %.0f seconds\n\n", time[["elapsed"]]))

## --- comparison with the truth -----------------------------------------------
f1 <- function(selected, true) {
  2 * sum(selected & true) / (sum(selected) + sum(true))
}
active_pairs <- function(B) block_fnorm(matrix_to_blocks(B, d$m, d$p)) > 0
new <- stack_design(make_design(data$X_test))
forecast_error <- function(B) sum((new$Y - new$X %*% t(B))^2) / sum(new$Y^2)

## rel_error   Frobenius norm of the error divided by that of the true matrix
## F1_pairs    selection of the variable pairs (i, j)
## F1_coef     selection of the single coefficients
## forecast    mean squared error of the one-step forecasts for 100 new time
##             points, divided by that of the forecast zero
scores <- function(B) {
  c(rel_error = sqrt(sum((B - B_true)^2) / sum(B_true^2)),
    F1_pairs = f1(active_pairs(B), active_pairs(B_true)),
    F1_coef = f1(B != 0, B_true != 0),
    forecast = forecast_error(B))
}
estimates <- list(
  "proposed, tuned by BIC" = fit$Bmat,
  "proposed, tuned by GCV" = fit$Bmat_gcv,
  "proposed, refit by least squares" = fit$Bmat_refit,
  "initial value (weighted Lasso)" = fit$start$Bmat,
  "true transition matrix" = B_true)
print(round(t(sapply(estimates, scores)), 3))

if (d$m <= 10) {
  cat("\nTrue coefficients gamma_ij of the variable pairs:\n")
  print(round(data$params$Gamma, 2))
  cat("\nEstimated coefficients:\n")
  print(round(fit$Gamma, 2))
}
