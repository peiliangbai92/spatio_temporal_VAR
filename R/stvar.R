## stvar.R ------------------------------------------------------------------
## The proposed estimator: the convex start, the alternating search, and the
## selection of the tuning parameters.
##
## The estimator factorizes B_ij = gamma_ij Theta_ij and minimizes
##
##   f(Gamma, Theta) = L(B) + lambda ||Gamma||_1 + mu sum_ij N(Theta_ij),
##   L(B) = (1/T) ||Y - X B'||_F^2,    N(C) = sum(abs(W * C)),
##
## over Theta and over Gamma in turn.  For fixed blocks the penalty is smallest
## at the balanced split gamma_ij = sqrt(mu N(B_ij) / lambda), where it equals
## kappa sum_ij sqrt(N(B_ij)) with kappa = 2 sqrt(lambda mu).  The balanced
## split is recomputed before every half-step.  Each half-step is then a map
## from B to B that depends on (lambda, mu) only through kappa, and the
## computations use lambda = mu = kappa / 2.  The profile objective
##
##   L(B) + kappa sum_ij sqrt(N(B_ij))
##
## does not increase in any half-step: the half-step decreases f from its value
## at the balanced split, which is the profile objective at the old blocks, and
## the profile objective at the new blocks is at most the new value of f.
## ---------------------------------------------------------------------------

#' Averaged-process start
#'
#' Forms the scalar averages `x_t^j = p^{-1} 1_p' X_t^j`, stacks them into an
#' `m`-dimensional series and fits a Lasso VAR to obtain an initial `Gamma`.
#'
#' The averages follow a VAR of their own if, within every spatial block, all
#' column sums are equal.  In general this is not the case.  The fitted model is
#' then misspecified, and the result has a bias that does not vanish as `T`
#' grows.  [init_convex()] avoids this and is the default start of
#' [stvar_fit()].
#'
#' @param design output of [make_design()].
#' @param lambda0 penalty; if `NULL`, chosen by BIC over an automatic grid.
#' @return the `m x mx` initial matrix.
init_mean_process <- function(design, lambda0 = NULL) {
  m <- design$m; mx <- length(design$Xd); Tn <- design$T
  Yt <- vapply(design$Y, function(z) rowMeans(z), numeric(Tn))   # T x m
  Xt <- vapply(design$Xd, function(z) rowMeans(z), numeric(Tn))  # T x mx
  G <- crossprod(Xt); C <- crossprod(Xt, Yt)
  lam_max <- 2 * max(abs(C)) / Tn
  grid <- if (is.null(lambda0)) {
    exp(seq(log(lam_max), log(lam_max * 1e-4), length.out = 30))
  } else lambda0
  best <- NULL; best_bic <- Inf
  for (lam in grid) {
    Gam <- matrix(0, m, mx)
    for (i in seq_len(m)) {
      Gam[i, ] <- cd_quadratic(G, C[, i], rep(lam, mx), Tn)
    }
    rss <- sum((Yt - Xt %*% t(Gam))^2)
    bic <- Tn * m * log(max(rss, .Machine$double.eps) / (Tn * m)) +
      sum(Gam != 0) * log(Tn)
    if (bic < best_bic) { best_bic <- bic; best <- Gam }
  }
  best
}

## For every block, the largest weighted entry of the gradient of L at B = 0
## over the admissible edge set: max |2 X_j'Y_i / T| / W.  A weighted lasso
## with penalty pen_ij N(B_ij) is solved by zero exactly when pen_ij is at least
## this value for every block.
null_gradient <- function(gram, Omega, W) {
  p <- gram$p
  adm <- Omega != 0
  out <- matrix(0, gram$m, gram$mx)
  for (i in seq_len(gram$m)) {
    ci <- block_index(i, p)
    for (j in seq_len(gram$mx)) {
      g <- t(gram$XtY[block_index(j, p), ci, drop = FALSE])
      out[i, j] <- 2 * max(abs(g[adm]) / W[adm]) / gram$T
    }
  }
  out
}

#' Convex start: graph-restricted weighted Lasso
#'
#' Fits the convex program `min (1/T)||Y - X B'||_F^2 + tau sum_ij N(B_ij)`
#' subject to `supp(B_ij)` contained in the admissible edge set.  This is the
#' start of the alternating search in [stvar_fit()].  It is an estimator of `B*`
#' in its own right; the identifiable parameters are read off its blocks.
#'
#' @details
#' The search can remove blocks of the start but cannot add any.  The start
#' therefore has to contain all active blocks, whereas a superfluous block does
#' little harm.  By default `tau` minimizes the generalized cross-validation
#' criterion `(RSS / N) / (1 - s / N)^2` with `N = T m p` and `s` the number of
#' nonzero coefficients.  It aims at a small prediction error and selects a
#' larger model than the BIC.  With weak signals the BIC can prefer the zero
#' matrix, after which no search is possible.
#'
#' @param gram output of [precompute_grams()].
#' @param Omega,W admissible-edge indicator and spatial weights.
#' @param tau penalty values; if `NULL`, `n_tau` log-spaced values from the
#'   smallest value at which the solution is zero down to `tau_ratio` times
#'   that value.
#' @param nbrs,cache optional precomputed [neighbour_list()] and
#'   [build_theta_cache()].
#' @param n_tau,tau_ratio size and extent of the automatic grid.
#' @param criterion `"gcv"` (default) or `"bic"`, the criterion that selects
#'   `tau`.
#' @return a list with `Gamma` and `Theta` (in the parameterization of
#'   [normalize_identifiability()]), the fitted blocks `B`, the selected `tau`,
#'   its position `index` on the grid, and `path`, a data frame with the values
#'   of `tau` and the `df`, `rss`, `gcv` and `bic` of their solutions.
init_convex <- function(gram, Omega, W, tau = NULL, nbrs = NULL, cache = NULL,
                        n_tau = 30, tau_ratio = 1e-3,
                        criterion = c("gcv", "bic")) {
  criterion <- match.arg(criterion)
  if (is.null(nbrs)) nbrs <- neighbour_list(Omega)
  if (is.null(cache)) cache <- build_theta_cache(gram, nbrs)
  ones <- matrix(1, gram$m, gram$mx)
  if (is.null(tau)) {
    tau_max <- max(null_gradient(gram, Omega, W))
    tau <- tau_max * exp(seq(0, log(tau_ratio), length.out = n_tau))
  }
  path <- data.frame(tau = tau, df = NA_real_, rss = NA_real_, gcv = NA_real_,
                     bic = NA_real_)
  best <- NULL; best_value <- Inf; index <- NA_integer_
  B <- NULL
  ## the program is convex, so the previous solution is a safe warm start
  for (k in seq_along(tau)) {
    B <- theta_update(gram, ones, Omega, W, tau[k], Theta0 = B, nbrs = nbrs,
                      cache = cache, retain_inactive = FALSE)
    path[k, -1] <- bic_value(gram, B)[c("df", "rss", "gcv", "bic")]
    value <- path[k, criterion]
    if (is.null(best) || value < best_value) {
      best <- B; best_value <- value; index <- k
    }
  }
  nrm <- normalize_identifiability(ones, best, tol = 0)
  list(Gamma = nrm$Gamma, Theta = nrm$Theta, B = best, tau = tau[index],
       index = index, path = path)
}

## Residual sum of squares ||Y||^2 - 2 tr(B X'Y) + tr(B X'X B') from the
## cross-products.  Only the nonzero blocks of each row enter.
rss_from_gram <- function(gram, B) {
  p <- gram$p
  rss <- sum(gram$YtY_diag)
  for (i in seq_len(gram$m)) {
    act <- nonzero_blocks(B[i, ])
    if (length(act) == 0L) next
    Bi <- do.call(cbind, B[i, act])
    idx <- block_index(act, p)
    rss <- rss - 2 * sum(Bi * t(gram$XtY[idx, block_index(i, p), drop = FALSE])) +
      sum((Bi %*% gram$XtX[idx, idx, drop = FALSE]) * Bi)
  }
  rss
}

#' BIC and GCV for a fitted set of transition blocks
#'
#' With `N = T m p` residuals and `s = ||B_hat||_0` nonzero coefficients,
#' `BIC = N log(RSS / N) + s log T` and `GCV = (RSS / N) / (1 - s / N)^2`.
#' Models with more than `N / 2` coefficients get infinite values.
#'
#' @param gram output of [precompute_grams()].
#' @param B `m x mx` list matrix of fitted blocks.
#' @return a list with `bic`, `gcv`, `rss` and `df`.
bic_value <- function(gram, B) {
  rss <- rss_from_gram(gram, B)
  df <- sum(vapply(B, function(b) sum(b != 0), numeric(1)))
  n_eff <- gram$T * gram$m * gram$p
  ## Close to interpolation RSS tends to zero and the BIC to minus infinity.
  ## Models with more than N / 2 coefficients are therefore excluded, as in
  ## bic_from_Bmat() for the competing methods.
  if (df > n_eff / 2) {
    return(list(bic = Inf, gcv = Inf, rss = rss, df = df))
  }
  rss1 <- max(rss, .Machine$double.eps) / n_eff
  list(bic = n_eff * log(rss1) + df * log(gram$T),
       gcv = rss1 / (1 - df / n_eff)^2, rss = rss, df = df)
}

#' Profile objective of the alternating search
#'
#' `L(B) + kappa sum_ij sqrt(N(B_ij))` with `L(B) = (1/T) ||Y - X B'||_F^2` and
#' `N(C) = sum(abs(W * C))`: the smallest value of the penalized objective over
#' all factorizations `B_ij = gamma_ij Theta_ij` of the given blocks, for any
#' `(lambda, mu)` with `kappa = 2 sqrt(lambda mu)`.
#'
#' @param gram output of [precompute_grams()].
#' @param B `m x mx` list matrix of blocks.
#' @param W `p x p` spatial weights.
#' @param kappa penalty level.
#' @return scalar objective value.
profile_objective <- function(gram, B, W, kappa) {
  rss_from_gram(gram, B) / gram$T + kappa * sum(sqrt(block_wnorm(B, W)))
}

#' Theta half-step of the alternating search
#'
#' Replaces `B` by its balanced split, minimizes the penalized objective with
#' `lambda = mu = kappa / 2` over the spatial blocks with `Gamma` held fixed,
#' and returns the product blocks.  A block that is zero in `B` is zero in the
#' result.
#'
#' @param gram output of [precompute_grams()].
#' @param B `m x mx` list matrix of current blocks.
#' @param Omega `p x p` admissible-edge indicator.
#' @param W `p x p` spatial weights.
#' @param kappa penalty level.
#' @param nbrs,cache optional precomputed [neighbour_list()] and
#'   [build_theta_cache()].
#' @param ... further arguments of [theta_update()].
#' @return the new `m x mx` list matrix of blocks.
theta_step <- function(gram, B, Omega, W, kappa, nbrs = NULL, cache = NULL,
                       ...) {
  sp <- balance_split(B, W)
  Theta <- theta_update(gram, sp$Gamma, Omega, W, kappa / 2, Theta0 = sp$Theta,
                        nbrs = nbrs, cache = cache, retain_inactive = FALSE,
                        ...)
  assemble_B(sp$Gamma, Theta)
}

#' Gamma half-step of the alternating search
#'
#' Replaces `B` by its balanced split, minimizes the penalized objective with
#' `lambda = mu = kappa / 2` over `Gamma` with the spatial blocks held fixed,
#' and returns the product blocks.  Every block is thus multiplied by a scalar,
#' which may be zero.
#'
#' @param gram output of [precompute_grams()].
#' @param B `m x mx` list matrix of current blocks.
#' @param W `p x p` spatial weights.
#' @param kappa penalty level.
#' @param ... further arguments of [gamma_update()].
#' @return the new `m x mx` list matrix of blocks.
gamma_step <- function(gram, B, W, kappa, ...) {
  sp <- balance_split(B, W)
  Gamma <- gamma_update(gram, sp$Theta, kappa / 2, Gamma0 = sp$Gamma, ...)
  assemble_B(Gamma, sp$Theta)
}

#' Smallest penalty level at which the first Theta half-step is zero
#'
#' With `gamma_ij = sqrt(N(B_ij))` held fixed, the Theta half-step returns zero
#' exactly when `kappa / 2 >= gamma_ij max |2 X_j'Y_i / T| / W` for every
#' block, the maximum being over the admissible edge set.
#'
#' @param gram output of [precompute_grams()].
#' @param B `m x mx` list matrix of blocks from which the search starts.
#' @param Omega `p x p` admissible-edge indicator.
#' @param W `p x p` spatial weights.
#' @return the scalar `kappa_max`; zero if all blocks are zero.
kappa_max_value <- function(gram, B, Omega, W) {
  max(2 * sqrt(block_wnorm(B, W)) * null_gradient(gram, Omega, W))
}

#' Alternating convex search for the structured spatio-temporal VAR
#'
#' Runs the alternating search for one penalty level.  The first step is a
#' [theta_step()] from `B0`; each following round is a [gamma_step()] and a
#' [theta_step()].  The search stops when the blocks change by at most `tol`
#' relative to their size, `||B^(k+1) - B^(k)||_F <= tol ||B^(k)||_F`.
#'
#' The identifiable parameters of [normalize_identifiability()] are computed
#' for the returned estimates only; inside the loop the balanced split is used.
#'
#' A block that is zero at some step stays zero, because its design columns
#' vanish in both subproblems.  The search can therefore remove blocks of `B0`
#' but not add any.
#'
#' @param gram output of [precompute_grams()].
#' @param Omega `p x p` admissible-edge indicator.
#' @param W `p x p` spatial weights.
#' @param kappa penalty level, `2 sqrt(lambda mu)`.
#' @param B0 `m x mx` list matrix of blocks from which the search starts.
#' @param nbrs,cache optional output of [neighbour_list()] and
#'   [build_theta_cache()].
#' @param max_iter maximum number of rounds.
#' @param tol relative tolerance on the change of `B` in one round.
#' @return an object of class `"stvar"`: a list with `Gamma` and `Theta` (the
#'   identifiable parameters), the blocks `B`, the stacked matrix `Bmat`
#'   (`mp x (mx p)`), `kappa`, `objective` (the profile objective after every
#'   half-step, i.e. after the first Theta half-step and after both half-steps
#'   of each round), `objective_start` (its value at `B0`), `iterations` (the
#'   number of rounds), `converged`, and the problem dimensions.
stvar_acs <- function(gram, Omega, W, kappa, B0, nbrs = NULL, cache = NULL,
                      max_iter = 200, tol = 1e-4) {
  if (is.null(nbrs)) nbrs <- neighbour_list(Omega)
  if (is.null(cache)) cache <- build_theta_cache(gram, nbrs)

  B <- theta_step(gram, B0, Omega, W, kappa, nbrs, cache)
  objective <- profile_objective(gram, B, W, kappa)
  converged <- FALSE
  k <- 0L
  while (k < max_iter && !converged) {
    k <- k + 1L
    B_half <- gamma_step(gram, B, W, kappa)
    B_new <- theta_step(gram, B_half, Omega, W, kappa, nbrs, cache)
    objective <- c(objective, profile_objective(gram, B_half, W, kappa),
                   profile_objective(gram, B_new, W, kappa))
    change <- sqrt(sum(mapply(function(a, b) sum((a - b)^2), B_new, B)))
    converged <- change <= tol * sqrt(sum(block_fnorm(B)^2))
    B <- B_new
  }

  id <- normalize_identifiability(matrix(1, gram$m, gram$mx), B, tol = 0)
  structure(list(Gamma = id$Gamma, Theta = id$Theta, B = B,
                 Bmat = blocks_to_matrix(B), kappa = kappa,
                 objective = objective,
                 objective_start = profile_objective(gram, B0, W, kappa),
                 iterations = k, converged = converged, Omega = Omega, W = W,
                 m = gram$m, p = gram$p, T = gram$T, lag = gram$mx %/% gram$m),
            class = "stvar")
}

#' Penalty that zeroes the Theta-update given Gamma
#'
#' An upper bound that does not use the spatial graph.
#'
#' @param gram output of [precompute_grams()].
#' @param Gamma `m x mx` matrix.
#' @param W spatial weights.
#' @return the scalar `mu_max`.
mu_max_value <- function(gram, Gamma, W) {
  max(2 * max(abs(Gamma)) * max(abs(gram$XtY)) /
        (gram$T * min(W[W > 0])), .Machine$double.eps)
}

## Thresholds for the block norms of the start.  Values that keep the same
## blocks give the same search, so only the smallest of them is kept, and
## values that remove every block are dropped.
threshold_grid <- function(norms, thresholds, n_threshold, threshold_ratio) {
  if (is.null(thresholds)) {
    thresholds <- c(0, max(norms) * threshold_ratio^(-seq_len(n_threshold)))
  }
  thresholds <- sort(unique(thresholds))
  kept <- vapply(thresholds, function(t) sum(norms > t), numeric(1))
  thresholds[!duplicated(kept) & kept > 0]
}

## Whether two fits for the same penalty level are the same estimate up to the
## stopping rule: equal supports and a small difference.
same_estimate <- function(a, b, tol) {
  a$kappa == b$kappa && identical(a$Bmat != 0, b$Bmat != 0) &&
    sum((a$Bmat - b$Bmat)^2) <= tol^2 * sum(b$Bmat^2)
}

#' Fit the structured spatio-temporal VAR
#'
#' The start is the graph-restricted weighted Lasso of [init_convex()], with its
#' penalty chosen by generalized cross-validation.  Blocks of the start with
#' Frobenius norm at most `t` are set to zero, and [stvar_acs()] is run from the
#' result at penalty level `kappa`.  The pair `(t, kappa)` is chosen by the BIC
#' of [bic_value()].
#'
#' @details
#' Searches from different thresholds often lead to the same estimate, because
#' the first half-step removes the superfluous blocks as well.  The threshold is
#' then not determined, and the values of the criterion differ only through the
#' stopping rule.  The largest of these thresholds is reported, for both
#' criteria.  The elements `iterations`, `objective` and `objective_start`
#' belong to the search with the smallest BIC, which can start from a smaller
#' threshold.
#'
#' The BIC presupposes more observations than free coefficients in each
#' equation.  An equation has `m * lag * |N(s)|` admissible coefficients, where
#' `N(s)` is the neighborhood of its location `s`.  If this number exceeds
#' `T`, the models at the end of the penalty grids nearly interpolate the data.
#' Their residual sum of squares tends to zero and the BIC to minus infinity,
#' and its minimum is not meaningful any more.  A warning is given if the
#' selected model has an equation with more than `T / 2` nonzero coefficients,
#' which is the limit that [refit_ls()] uses.
#'
#' @param X_list length-`m` list of `n x p` observation matrices, in time
#'   order; `T = n - lag` observations enter the regression.  The model has no
#'   intercept and the same penalty for all variables, so the series should be
#'   centered and have similar variances.
#' @param Omega `p x p` admissible-edge indicator.
#' @param W `p x p` spatial weights; defaults to a matrix of ones (unweighted).
#' @param lag number of lags of the autoregression.
#' @param n_kappa,kappa_ratio the penalty levels are `n_kappa` log-spaced
#'   values from [kappa_max_value()], evaluated at the unthresholded start,
#'   down to `kappa_ratio` times that value.
#' @param thresholds block thresholds; if `NULL`, zero and
#'   `max_ij ||B_ij||_F * threshold_ratio^-(1:n_threshold)` with `B` the
#'   unthresholded start.  Thresholds that keep the same blocks as a smaller
#'   one, or none, are dropped.
#' @param n_threshold,threshold_ratio size and spacing of the automatic
#'   threshold grid.
#' @param init `"convex"` (default) or `"mean"`.  The latter starts from the
#'   averaged process of [init_mean_process()] followed by an update of the
#'   spatial blocks at a light penalty, and uses no threshold.  It is provided
#'   for comparison.
#' @param refit if `TRUE`, the least-squares fits on the supports found along
#'   the path are computed as well, and the one with the smallest BIC is
#'   returned as `Bmat_refit`.
#' @param max_iter,tol passed to [stvar_acs()].
#' @param verbose print progress.
#' @param n_tau number of penalty values for the convex start.
#' @param start_criterion criterion that selects the penalty of the convex
#'   start, see [init_convex()].
#' @return the `"stvar"` object of [stvar_acs()] for the selected pair, with
#'   the additional elements
#'   * `threshold`, `bic`: the selected threshold and the BIC of the fit;
#'   * `path`: a data frame with one row per pair: `threshold`, `kappa`, `bic`,
#'     `gcv`, `df`, `rss`, `iterations`, `converged`;
#'   * `Bmat_gcv`, `threshold_gcv`, `kappa_gcv`: the estimate that the
#'     generalized cross-validation criterion selects on the same grid, and its
#'     tuning parameters;
#'   * `start`: a list with the unthresholded start `Bmat`, its penalty `tau`,
#'     the position `index` of `tau` on its grid, the data frame `path` of
#'     [init_convex()], and `block_norms`, the `m x mx` matrix of its block
#'     norms;
#'   * `Bmat_start`, `Bmat_start_gcv`: the start thresholded at `threshold` and
#'     at `threshold_gcv`;
#'   * `Bmat_refit`, `refit_bic`: the refitted model with the smallest BIC and
#'     its BIC, if `refit = TRUE`;
#'   * `n_converged`, `n_grid`: the number of pairs whose search converged and
#'     the number of pairs;
#'   * `init`: the type of start.
stvar_fit <- function(X_list, Omega, W = NULL, lag = 1, n_kappa = 20,
                      kappa_ratio = 1e-3, thresholds = NULL, n_threshold = 8,
                      threshold_ratio = 1.6, init = c("convex", "mean"),
                      refit = TRUE, max_iter = 200, tol = 1e-4,
                      verbose = FALSE, n_tau = 30,
                      start_criterion = c("gcv", "bic")) {
  init <- match.arg(init)
  start_criterion <- match.arg(start_criterion)
  design <- make_design(X_list, lag)
  p <- design$p
  if (is.null(W)) W <- matrix(1, p, p)
  stopifnot(all(dim(Omega) == p), all(dim(W) == p), all(W[Omega != 0] > 0))
  gram <- precompute_grams(design)
  nbrs <- neighbour_list(Omega)
  cache <- build_theta_cache(gram, nbrs)

  if (init == "convex") {
    ini <- init_convex(gram, Omega, W, nbrs = nbrs, cache = cache,
                       n_tau = n_tau, criterion = start_criterion)
  } else {
    G0 <- init_mean_process(design)
    T0 <- theta_update(gram, G0, Omega, W, mu_max_value(gram, G0, W) * 1e-3,
                       nbrs = nbrs, cache = cache, retain_inactive = FALSE)
    B <- assemble_B(G0, T0)
    ini <- list(B = B, tau = NA_real_, index = NA_integer_, path = NULL)
    thresholds <- 0
  }
  norms <- block_fnorm(ini$B)
  kappa_max <- kappa_max_value(gram, ini$B, Omega, W)
  if (kappa_max > 0) {
    t_grid <- threshold_grid(norms, thresholds, n_threshold, threshold_ratio)
    if (length(t_grid) == 0L) {
      stop("every threshold removes all blocks of the start; ",
           "the largest block norm is ", format(max(norms)))
    }
    k_grid <- kappa_max * exp(seq(0, log(kappa_ratio), length.out = n_kappa))
  } else {
    ## a zero start can only give the zero model
    t_grid <- 0
    k_grid <- 0
  }

  ## Every pair is started from the thresholded start and not from the previous
  ## fit.  A block that has become zero stays zero, so along a chain of warm
  ## starts the set of nonzero blocks could only shrink, and one very sparse fit
  ## would limit all fits after it.
  path <- data.frame(threshold = rep(t_grid, each = length(k_grid)),
                     kappa = rep(k_grid, times = length(t_grid)),
                     bic = NA_real_, gcv = NA_real_, df = NA_real_,
                     rss = NA_real_, iterations = NA_integer_, converged = NA)
  tracker <- if (refit) refit_tracker(gram) else NULL
  best <- NULL; best_bic <- Inf; best_row <- NA_integer_
  best_g <- NULL; best_gcv <- Inf; row_g <- NA_integer_
  for (r in seq_len(nrow(path))) {
    B0 <- threshold_blocks(ini$B, path$threshold[r])
    fit <- stvar_acs(gram, Omega, W, path$kappa[r], B0, nbrs, cache,
                     max_iter = max_iter, tol = tol)
    report_fit(fit$Bmat)
    bv <- bic_value(gram, fit$B)
    path$bic[r] <- bv$bic; path$gcv[r] <- bv$gcv
    path$df[r] <- bv$df; path$rss[r] <- bv$rss
    path$iterations[r] <- fit$iterations
    path$converged[r] <- fit$converged
    if (refit) tracker$add(fit$Bmat)
    if (verbose) {
      message(sprintf("threshold = %.4g  kappa = %.4g  df = %d  BIC = %.2f  (%d rounds, %s)",
                      path$threshold[r], path$kappa[r], as.integer(bv$df),
                      bv$bic, fit$iterations,
                      if (fit$converged) "converged" else "max_iter reached"))
    }
    ## The thresholds are visited in increasing order, so the last one that gives
    ## the same estimate is the largest.
    if (is.null(best) || bv$bic < best_bic) {
      best <- fit; best_bic <- bv$bic; best_row <- r
    } else if (same_estimate(fit, best, 100 * tol)) {
      best_row <- r
    }
    if (is.null(best_g) || bv$gcv < best_gcv) {
      best_g <- fit[c("Bmat", "kappa")]; best_gcv <- bv$gcv; row_g <- r
    } else if (same_estimate(fit, best_g, 100 * tol)) {
      row_g <- r
    }
  }

  best$threshold <- path$threshold[best_row]
  best$bic <- best_bic
  best$Bmat_gcv <- best_g$Bmat
  best$threshold_gcv <- path$threshold[row_g]
  best$kappa_gcv <- best_g$kappa
  best$path <- path
  best$start <- list(Bmat = blocks_to_matrix(ini$B), tau = ini$tau,
                     index = ini$index, path = ini$path, block_norms = norms)
  best$Bmat_start <- blocks_to_matrix(threshold_blocks(ini$B, best$threshold))
  best$Bmat_start_gcv <- blocks_to_matrix(threshold_blocks(ini$B, best$threshold_gcv))
  if (refit) {
    rf <- tracker$get()
    best$Bmat_refit <- rf$Bmat
    best$refit_bic <- rf$bic
  }
  best$n_converged <- sum(path$converged)
  best$n_grid <- nrow(path)
  best$init <- init
  if (max(rowSums(best$Bmat != 0)) > gram$T / 2) {
    warning("the selected model has an equation with more than T / 2 nonzero ",
            "coefficients; the BIC is not reliable for models this close to ",
            "interpolation", call. = FALSE)
  }
  best
}

#' Print the main results of a fit
#'
#' @param x an `"stvar"` fit.
#' @param ... ignored.
print.stvar <- function(x, ...) {
  cat("Structured spatio-temporal VAR fit\n")
  cat(sprintf("  m = %d variables, p = %d locations, %d lag%s, T = %d time points\n",
              x$m, x$p, x$lag, if (x$lag > 1) "s" else "", x$T))
  cat(sprintf("  kappa = %.4g", x$kappa))
  if (!is.null(x$threshold)) cat(sprintf(", block threshold = %.4g", x$threshold))
  cat("\n")
  cat(sprintf("  nonzero blocks: %d / %d\n", sum(x$Gamma != 0), length(x$Gamma)))
  cat(sprintf("  nonzero entries in B-hat: %d / %d\n",
              sum(x$Bmat != 0), length(x$Bmat)))
  if (!is.null(x$bic)) cat(sprintf("  BIC: %.2f\n", x$bic))
  cat(sprintf("  rounds of the alternating search: %d (converged: %s)\n",
              x$iterations, x$converged))
  if (!is.null(x$n_grid)) {
    cat(sprintf("  searches converged on the grid: %d / %d\n",
                x$n_converged, x$n_grid))
  }
  invisible(x)
}

#' One-step-ahead prediction from a fitted model
#'
#' @param object an `"stvar"` fit with `L` lags.
#' @param newdata length-`m` list of `n x p` matrices, in time order, centered
#'   and scaled with the constants that were used for the data of the fit;
#'   predictions are formed for rows `(L + 1):n`, each from the `L` rows before
#'   it.
#' @param ... ignored.
#' @return a length-`m` list of `(n - L) x p` matrices of predictions, on the
#'   scale of `newdata`.
predict.stvar <- function(object, newdata, ...) {
  X <- stack_design(make_design(newdata, object$lag))$X
  pred <- X %*% t(object$Bmat)
  lapply(seq_len(object$m), function(j) {
    pred[, block_index(j, object$p), drop = FALSE]
  })
}
