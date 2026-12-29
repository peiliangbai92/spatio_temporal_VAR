## metrics.R ----------------------------------------------------------------
## Performance measures: support recovery, estimation error of the transition
## matrix and of its factors, and out-of-sample forecast error.
##
## The evaluation of the support counts the exact nonzeros (`tol = 0`), since the
## methods that select coefficients set the others exactly to zero.  The
## estimate of ridge regression is dense, and the tables do not evaluate its
## support.  For the low-rank-plus-sparse estimator the support is that of the
## sparse part.
## ---------------------------------------------------------------------------

#' Support-recovery and estimation-accuracy measures
#'
#' @param B_hat estimated transition matrix (`mp x mp`, or `mp x (mx p)` with
#'   more than one lag), or a list matrix of blocks.
#' @param B_true true transition matrix, same shape.
#' @param tol coefficients with `abs(.) > tol` are declared nonzero.  Applied
#'   identically to both arguments so that the comparison is symmetric.
#' @param domain optional logical matrix, of the same shape as `B_hat`,
#'   restricting the entries over which the confusion counts are formed.  The
#'   default counts every one of the `(mp)^2` entries.  Supplying the mask of
#'   the admissible spatial support removes the free true negatives that a
#'   graph-aware method would otherwise be credited with; both versions should
#'   be reported.  See [admissible_domain()].
#' @param op_norm if `FALSE`, `RelErrOp` is not computed and returned as `NA`.
#'   Its two singular value decompositions take nearly all of the time when the
#'   matrices are large.
#' @return a named numeric vector with `SEN`, `SPE`, `ACC`, `F1`, `MCC`,
#'   `RelErr` (relative Frobenius error), `RelErrOp` (relative operator-norm
#'   error), `MaxErr`, and the numbers of true/estimated nonzeros.
eval_support <- function(B_hat, B_true, tol = 0, domain = NULL,
                         op_norm = TRUE) {
  if (is.list(B_hat)) B_hat <- blocks_to_matrix(B_hat)
  if (is.list(B_true)) B_true <- blocks_to_matrix(B_true)
  est <- abs(B_hat) > tol
  tru <- abs(B_true) > tol
  ## Restricting the domain over which true negatives are counted.  A method
  ## that is handed the admissible spatial graph gets m^2 (p^2 - s_Omega) free
  ## true negatives that a method without the graph has to earn, so scoring on
  ## the full (mp)^2 domain credits the graph twice.  Passing `domain` as the
  ## logical mask of the admissible entries restricts every count to the
  ## coefficients that any method could plausibly select, which is the
  ## comparison that isolates what the estimator itself contributes.
  keep_all <- is.null(domain)
  if (!keep_all) {
    ## `domain` must be LOGICAL.  A 0/1 numeric mask has the right dimensions
    ## and would pass a dimension-only check, but `est[domain]` would then index
    ## by position rather than by mask: the zeros select nothing and the ones
    ## select the first element repeatedly, which yields a degenerate but
    ## entirely plausible-looking score (sensitivity and F1 of exactly one).
    stopifnot(identical(dim(domain), dim(est)), is.logical(domain))
    est <- est[domain]; tru <- tru[domain]
  }
  ## as.numeric guards against integer overflow: in the largest settings
  ## TN is of order (mp)^2 = 1.4e6 and TP * TN exceeds .Machine$integer.max.
  TP <- as.numeric(sum(est & tru)); TN <- as.numeric(sum(!est & !tru))
  FP <- as.numeric(sum(est & !tru)); FN <- as.numeric(sum(!est & tru))
  sen <- if (TP + FN > 0) TP / (TP + FN) else NA_real_
  spe <- if (TN + FP > 0) TN / (TN + FP) else NA_real_
  acc <- (TP + TN) / (TP + TN + FP + FN)
  f1 <- if (2 * TP + FP + FN > 0) 2 * TP / (2 * TP + FP + FN) else NA_real_
  den <- sqrt(TP + FP) * sqrt(TP + FN) * sqrt(TN + FP) * sqrt(TN + FN)
  mcc <- if (den > 0) (TP * TN - FP * FN) / den else 0
  ## Estimation error is always computed on the full, un-thresholded matrices:
  ## applying the threshold first would improve the relative error artificially,
  ## because thresholding is shrinkage towards a sparse truth.
  fro <- sqrt(sum(B_true^2))
  spectral_norm <- function(M) max(svd(M, nu = 0, nv = 0)$d)
  c(SEN = sen, SPE = spe, ACC = acc, F1 = f1, MCC = mcc,
    RelErr = sqrt(sum((B_hat - B_true)^2)) / fro,
    RelErrOp = if (op_norm) {
      spectral_norm(B_hat - B_true) / spectral_norm(B_true)
    } else NA_real_,
    MaxErr = max(abs(B_hat - B_true)),
    nnz_hat = sum(est), nnz_true = sum(tru))
}

#' One-step-ahead out-of-sample mean squared forecast error
#'
#' @param B_hat estimated transition matrix (`mp x (m L p)` for `L` lags) or
#'   list matrix of blocks.
#' @param X_test length-`m` list of `(n + L) x p` matrices holding the held-out
#'   continuation; the first `L` rows supply the initial lags.
#' @return a named vector with the MSFE, the MSFE of the zero forecast (which
#'   is the unconditional mean of a centered series), and their ratio.
eval_forecast <- function(B_hat, X_test) {
  if (is.list(B_hat)) B_hat <- blocks_to_matrix(B_hat)
  st <- stack_design(make_design(X_test, ncol(B_hat) %/% nrow(B_hat)))
  msfe <- mean((st$Y - st$X %*% t(B_hat))^2)
  msfe0 <- mean(st$Y^2)
  c(MSFE = msfe, MSFE_zero = msfe0, MSFE_ratio = msfe / msfe0)
}

#' Monte Carlo standard error of a mean
#'
#' @param x numeric vector of replicate values.
#' @return the standard error.
mc_se <- function(x) {
  x <- x[is.finite(x)]
  stats::sd(x) / sqrt(length(x))
}

#' Mask of the entries admitted by a spatial graph
#'
#' The logical matrix that is `TRUE` wherever the Kronecker expansion of the
#' admissible spatial edge set allows a nonzero coefficient.  Use it as the
#' `domain` argument of [eval_support()] to score support recovery only over
#' the coefficients that a graph-restricted method is allowed to select.
#'
#' @param Omega `p x p` 0/1 admissible-edge indicator.
#' @param m number of variables.
#' @param lag number of lags of the autoregression.
#' @return an `mp x (m lag p)` logical matrix.
admissible_domain <- function(Omega, m, lag = 1) {
  kronecker(matrix(1, m, m * lag), Omega) != 0
}

#' Estimation error of the factors in the identifiable parameterization
#'
#' Computes `||Gamma_hat - Gamma*||_F` and
#' `(sum_ij ||Theta_hat_ij - Theta*_ij||_F^2)^(1/2)` after converting both
#' arguments to the parameterization of [normalize_identifiability()],
#' `gamma_ij = ||B_ij||_F` and `Theta_ij = B_ij / ||B_ij||_F` with zeros for
#' zero blocks.  The result therefore depends on the factors only through their
#' products.  A block that is missed, or selected although it is zero in the
#' truth, contributes one to the squared error of `Theta`.
#'
#' These quantities refer to the factorization, so they are defined only for
#' estimators that produce one.  The result is `NA` for the others.
#'
#' @param Gamma_hat,Theta_hat the estimated factors; `Theta_hat` is an
#'   `m x mx` list matrix of `p x p` blocks, or a single `p x p` matrix when
#'   all variable pairs share one spatial pattern.
#' @param Gamma_true,Theta_true the true factors, in the same form.
#' @return a named numeric vector with `Gamma_fro` and `Theta_fro`.
eval_factors <- function(Gamma_hat, Theta_hat, Gamma_true, Theta_true) {
  if (is.null(Gamma_hat) || is.null(Theta_hat)) {
    return(c(Gamma_fro = NA_real_, Theta_fro = NA_real_))
  }
  identifiable <- function(Gamma, Theta) {
    if (!is.list(Theta)) {
      Theta <- matrix(rep(list(Theta), length(Gamma)), nrow(Gamma), ncol(Gamma))
    }
    normalize_identifiability(Gamma, Theta)
  }
  est <- identifiable(Gamma_hat, Theta_hat)
  tru <- identifiable(Gamma_true, Theta_true)
  sq <- mapply(function(a, b) sum((a - b)^2), est$Theta, tru$Theta)
  c(Gamma_fro = sqrt(sum((est$Gamma - tru$Gamma)^2)), Theta_fro = sqrt(sum(sq)))
}
