## utils.R -------------------------------------------------------------------
## Low-level helpers shared by the estimator, the competitors and the
## simulation harness.
##
## Notation follows the paper:
##   m  = number of variables,  p = number of spatial locations,
##   T  = number of time points, so the stacked VAR has dimension q = m * p.
##   mx = number of block columns of the design, m times the number of lags;
##        mx = m for a VAR(1).
##   B  = m x mx array of p x p blocks; B[[i, j]] is the transition block from
##        variable j to variable i.  With more than one lag the columns
##        1..m hold lag 1, the columns m + 1..2m hold lag 2, and so on.
##   W  = p x p spatial penalty weights, N(C) = sum(abs(W * C)).
## ---------------------------------------------------------------------------

#' Entrywise soft-thresholding operator
#'
#' `soft_threshold(x, a)` returns `sign(x) * pmax(abs(x) - a, 0)`.  The
#' threshold `a` may be a scalar or a vector of the same length as `x`, which
#' is what the weighted penalty requires.
#'
#' @param x numeric vector or matrix.
#' @param a non-negative scalar or vector of coordinate-specific thresholds.
#' @return object of the same shape as `x`.
soft_threshold <- function(x, a) {
  ## `pmax(z, 0)` is avoided because it carries the attributes of its argument
  ## along, which is slow when the function is called on short vectors many
  ## times.  The arithmetic below is identical for finite inputs.
  d <- abs(x) - a
  sign(x) * d * (d > 0)
}

#' Convert an array of blocks to the stacked matrix
#'
#' @param blocks an `m x mx` list matrix of `p x p` blocks (`mx = m` for one
#'   lag).
#' @return the `mp x (mx p)` matrix whose `(i, j)` block is `blocks[[i, j]]`.
blocks_to_matrix <- function(blocks) {
  m <- nrow(blocks)
  mx <- ncol(blocks)
  p <- nrow(blocks[[1, 1]])
  out <- matrix(0, m * p, mx * p)
  for (i in seq_len(m)) {
    for (j in seq_len(mx)) {
      out[((i - 1) * p + 1):(i * p), ((j - 1) * p + 1):(j * p)] <- blocks[[i, j]]
    }
  }
  out
}

#' Split a stacked matrix into an array of p x p blocks
#'
#' @param M an `mp x (mx p)` matrix.
#' @param m number of variables, i.e. of block rows.
#' @param p number of locations.
#' @param mx number of block columns; the default reads it off `M`, which
#'   gives `m` for a VAR(1).
#' @return an `m x mx` list matrix of `p x p` blocks.
matrix_to_blocks <- function(M, m, p, mx = ncol(M) %/% p) {
  stopifnot(nrow(M) == m * p, ncol(M) == mx * p)
  blocks <- matrix(vector("list", m * mx), nrow = m, ncol = mx)
  for (i in seq_len(m)) {
    for (j in seq_len(mx)) {
      blocks[[i, j]] <- M[((i - 1) * p + 1):(i * p), ((j - 1) * p + 1):(j * p),
                          drop = FALSE]
    }
  }
  blocks
}

#' Assemble B from the factorized parameters
#'
#' Builds the `m x mx` array of blocks `B[[i, j]] = Gamma[i, j] * Theta[[i, j]]`.
#'
#' @param Gamma `m x mx` matrix of cross-variable coefficients.
#' @param Theta `m x mx` list matrix of `p x p` spatial transition matrices.
#' @return an `m x mx` list matrix of `p x p` blocks.
assemble_B <- function(Gamma, Theta) {
  m <- nrow(Gamma)
  mx <- ncol(Gamma)
  out <- matrix(vector("list", m * mx), nrow = m, ncol = mx)
  for (i in seq_len(m)) {
    for (j in seq_len(mx)) {
      out[[i, j]] <- Gamma[i, j] * Theta[[i, j]]
    }
  }
  out
}

#' Frobenius norm of every block
#'
#' @param B `m x mx` list matrix of `p x p` blocks.
#' @return the `m x mx` matrix with entries `||B_ij||_F`.
block_fnorm <- function(B) {
  matrix(vapply(B, function(b) sqrt(sum(b^2)), numeric(1)), nrow(B), ncol(B))
}

#' Weighted l1 norm of every block
#'
#' @param B `m x mx` list matrix of `p x p` blocks.
#' @param W `p x p` spatial weights.
#' @return the `m x mx` matrix with entries `N(B_ij) = sum(abs(W * B_ij))`.
block_wnorm <- function(B, W) {
  matrix(vapply(B, function(b) sum(abs(W * b)), numeric(1)), nrow(B), ncol(B))
}

#' Balanced split of the transition blocks
#'
#' Among all factorizations `B_ij = gamma_ij Theta_ij` of a fixed `B`, the
#' penalty `lambda ||Gamma||_1 + mu sum_ij N(Theta_ij)` is smallest at
#' `gamma_ij = sqrt(mu N(B_ij) / lambda)`, where it equals
#' `kappa sum_ij sqrt(N(B_ij))` with `kappa = 2 sqrt(lambda mu)`.  A zero block
#' is split into `gamma_ij = 0` and `Theta_ij = 0`.
#'
#' @param B `m x mx` list matrix of `p x p` blocks.
#' @param W `p x p` spatial weights.
#' @param ratio the ratio `mu / lambda`.  The default of one corresponds to
#'   `lambda = mu = kappa / 2`, which is what [theta_step()] and
#'   [gamma_step()] use.
#' @return a list with the matrix `Gamma` and the list matrix `Theta`.
balance_split <- function(B, W, ratio = 1) {
  Gamma <- sqrt(ratio * block_wnorm(B, W))
  Theta <- B
  for (z in seq_along(B)) {
    if (Gamma[z] > 0) Theta[[z]] <- B[[z]] / Gamma[z] else Theta[[z]][] <- 0
  }
  list(Gamma = Gamma, Theta = Theta)
}

#' Set small blocks to zero
#'
#' @param B `m x mx` list matrix of `p x p` blocks.
#' @param t threshold; blocks with `||B_ij||_F <= t` are set to zero and the
#'   other blocks are returned unchanged.
#' @return an `m x mx` list matrix of blocks.
threshold_blocks <- function(B, t) {
  for (z in which(block_fnorm(B) <= t)) B[[z]][] <- 0
  B
}

#' Spectral radius of a transition matrix
#'
#' @param M square numeric matrix, or the `q x (q L)` matrix of the `L` lags of
#'   a VAR(L), for which the companion matrix is used.
#' @return the modulus of the largest eigenvalue.
spectral_radius <- function(M) {
  q <- nrow(M)
  extra <- ncol(M) - q
  if (extra > 0L) M <- rbind(M, cbind(diag(extra), matrix(0, extra, q)))
  max(Mod(eigen(M, only.values = TRUE)$values))
}

#' Identifiable parameterization of the transition blocks
#'
#' The product `B_ij = gamma_ij * Theta_ij` is invariant to the rescaling
#' `(gamma, Theta) -> (c * gamma, Theta / c)` for any `c != 0`.  The
#' parameters that are reported and compared are
#' `gamma_ij = ||B_ij||_F >= 0` and `Theta_ij = B_ij / ||B_ij||_F`, with
#' `gamma_ij = 0` and `Theta_ij = 0` for a zero block.  The sign of a block is
#' thus carried by `Theta_ij`.
#'
#' The conversion is applied to *report* estimates.  It is not applied inside
#' the alternating search, which uses the balanced split of [balance_split()]:
#' the penalty is not scale invariant, and the balanced split is the one that
#' minimizes it for given blocks.
#'
#' @param Gamma `m x mx` matrix.
#' @param Theta `m x mx` list matrix of `p x p` matrices.
#' @param tol blocks with `||gamma_ij Theta_ij||_F <= tol` are treated as
#'   zero.
#' @return a list with the converted `Gamma` and `Theta`, leaving the products
#'   `Gamma[i, j] * Theta[[i, j]]` unchanged up to floating point.
normalize_identifiability <- function(Gamma, Theta, tol = 1e-10) {
  norms <- block_fnorm(Theta)
  for (z in seq_along(Theta)) {
    g <- abs(Gamma[z]) * norms[z]
    if (g <= tol) {
      Gamma[z] <- 0
      Theta[[z]][] <- 0
    } else {
      Theta[[z]] <- Theta[[z]] / (sign(Gamma[z]) * norms[z])
      Gamma[z] <- g
    }
  }
  list(Gamma = Gamma, Theta = Theta)
}

#' Build the (Y, X) design pair from a multivariate spatio-temporal series
#'
#' @param X_list length-`m` list of `n x p` matrices; the rows are the
#'   observations of one variable in time order.
#' @param lag number of lags `L` of the autoregression.
#' @return a list with `Y`, a length-`m` list of `T x p` matrices, `Xd`, a list
#'   of `mx = m L` matrices of the same size, and the dimensions `T = n - L`,
#'   `m`, `p`, `mx` and `lag`.  `Y[[i]]` has rows `X_t^i` for
#'   `t = L + 1, ..., n`; `Xd[[(l - 1) m + j]]` has rows `X_{t-l}^j` for the
#'   same `t`, so the lag-1 blocks of all variables come first.  For one lag
#'   these are the matrices written Y_i and X_j (calligraphic) in the paper.
make_design <- function(X_list, lag = 1) {
  if (length(unique(lapply(X_list, dim))) != 1L) {
    stop("the matrices of all variables must have the same size")
  }
  if (any(vapply(X_list, anyNA, NA))) stop("the data must not have missing values")
  lag <- as.integer(lag)
  m <- length(X_list)
  n_all <- nrow(X_list[[1]])
  stopifnot(length(lag) == 1L, lag >= 1L, n_all > lag)
  Tn <- n_all - lag
  Y <- vector("list", m)
  Xd <- vector("list", m * lag)
  for (j in seq_len(m)) {
    Y[[j]] <- X_list[[j]][(lag + 1L):n_all, , drop = FALSE]
    for (l in seq_len(lag)) {
      Xd[[(l - 1L) * m + j]] <-
        X_list[[j]][(lag + 1L - l):(n_all - l), , drop = FALSE]
    }
  }
  list(Y = Y, Xd = Xd, T = Tn, m = m, p = ncol(X_list[[1]]),
       mx = m * lag, lag = lag)
}

#' Flatten the per-variable design lists into stacked matrices
#'
#' @param design output of [make_design()].
#' @return list with `Y` (`T x mp`) and `X` (`T x (mx p)`), with block `j`
#'   occupying columns `((j - 1) * p + 1):(j * p)`.
stack_design <- function(design) {
  list(Y = do.call(cbind, design$Y), X = do.call(cbind, design$Xd))
}

## Passes an estimate on a tuning path to the function in the option
## `stVAR.on_fit`, if there is one.  The simulation study records the smallest
## error on the path in this way.  The value of the function is ignored, so it
## cannot influence the estimates.
report_fit <- function(Bmat) {
  f <- getOption("stVAR.on_fit")
  if (is.function(f)) f(Bmat)
  invisible(NULL)
}
