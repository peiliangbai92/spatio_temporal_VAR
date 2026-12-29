## simulation_example.R -----------------------------------------------------
## Generates one data set of the simulation study, fits the model and compares
## the estimates with the true transition matrix.  Only base R is needed.
##
##   Rscript simulation_example.R             design A.1, replication 1
##   Rscript simulation_example.R D.1 5       design D.1, replication 5
##
## The designs are those of the paper, see simulations/settings.R.  The working
## directory has to be the folder of this file.  In an interactive session,
## change `design` and `replication` below and use
## source("simulation_example.R").
## ---------------------------------------------------------------------------

for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(f)
source(file.path("simulations", "settings.R"))

design <- "A.1"
replication <- 1

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) design <- args[1]
if (length(args) >= 2) replication <- as.integer(args[2])

## --- data --------------------------------------------------------------------
data <- design_data(design, replication)
m <- data$cfg$m
p <- data$cfg$p
B_true <- data$params$Bmat
cat(sprintf("Design %s, replication %d: %d of %d coefficients are nonzero\n\n",
            design, replication, sum(B_true != 0), length(B_true)))

## --- estimation ----------------------------------------------------------------
time <- system.time(fit <- stvar_fit(data$X, data$Omega, data$W, lag = data$lag))
print(fit)
cat(sprintf("  computing time: %.0f seconds\n\n", time[["elapsed"]]))

## --- comparison with the truth -----------------------------------------------
f1 <- function(selected, true) {
  2 * sum(selected & true) / (sum(selected) + sum(true))
}
active_pairs <- function(B) block_fnorm(matrix_to_blocks(B, m, p)) > 0

## rel_error   Frobenius norm of the error divided by that of the true matrix
## F1_pairs    selection of the variable pairs (i, j)
## F1_coef     selection of the single coefficients
## forecast    mean squared error of the one-step forecasts for 100 new time
##             points, divided by that of the forecast zero
scores <- function(B) {
  c(rel_error = sqrt(sum((B - B_true)^2) / sum(B_true^2)),
    F1_pairs = f1(active_pairs(B), active_pairs(B_true)),
    F1_coef = f1(B != 0, B_true != 0),
    forecast = eval_forecast(B, data$X_test)[["MSFE_ratio"]])
}
estimates <- list(
  "proposed, tuned by BIC" = fit$Bmat,
  "proposed, tuned by GCV" = fit$Bmat_gcv,
  "proposed, refit by least squares" = fit$Bmat_refit,
  "initial value (weighted Lasso)" = fit$start$Bmat,
  "true transition matrix" = B_true)
print(round(t(sapply(estimates, scores)), 3))

if (m <= 10) {
  cat("\nTrue coefficients gamma_ij of the variable pairs:\n")
  print(round(data$params$Gamma, 2))
  cat("\nEstimated coefficients:\n")
  print(round(fit$Gamma, 2))
}
