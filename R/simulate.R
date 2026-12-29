## simulate.R ---------------------------------------------------------------
## Data-generating process for the simulation study.
## ---------------------------------------------------------------------------

#' Generate the true parameters (Gamma*, Theta*, B*)
#'
#' The simulation design of the paper:
#' * each off-diagonal entry of `Gamma*` is nonzero with probability `2 / m`,
#'   and all diagonal entries are nonzero; before rescaling, the nonzero values
#'   are drawn from `Unif(0.5, 1)`;
#' * the support of each `Theta*_ij` is contained in the admissible edge set
#'   `Omega`; the absolute values of its nonzero entries are drawn from
#'   `Unif(0.1, 0.5)`, and the block is then scaled to unit Frobenius norm;
#' * the assembled transition matrix is rescaled to have spectral radius
#'   exactly `rho`, which guarantees a stable VAR(1).
#'
#' The factors are returned in the parameterization of
#' [normalize_identifiability()], `Gamma*_ij = ||B*_ij||_F >= 0` and
#' `Theta*_ij = B*_ij / ||B*_ij||_F`, so the signs are carried by `Theta*`.
#' The rescaling is by a single global scalar and enters `Gamma*` only.
#'
#' @param m number of variables.
#' @param p number of locations.
#' @param Omega `p x p` 0/1 admissible-edge indicator.
#' @param rho target spectral radius of `B*`.
#' @param gamma_prob probability that an off-diagonal entry of `Gamma*` is
#'   active; defaults to `2 / m` as in the paper.
#' @param gamma_range range of the nonzero entries of `Gamma*` before
#'   rescaling.
#' @param theta_range range of the absolute values of the nonzero entries of
#'   `Theta*_ij` before scaling to unit norm.
#' @param theta_density fraction of the admissible edges that are active in
#'   each `Theta*_ij`.  With the default `1` every admissible edge is active, as
#'   in the designs A to C of the paper.  Values below one, as in the designs D,
#'   make support recovery *within* the admissible graph a nontrivial problem.
#' @param sign_flip if `TRUE` (the default), nonzero entries receive random
#'   signs.  This matters a great deal and is worth stating explicitly.  If all
#'   coefficients are positive, the spectral radius of the assembled matrix is
#'   usually of the order of its average row sum, and the coefficients that remain
#'   after rescaling to a fixed spectral radius are typically two to six times
#'   smaller than with random signs.  In the designs of the simulation study
#'   with radius 0.8 the median of the predictive `R^2` over the replications
#'   would be between 0.02 and 0.2 instead of 0.38 to 0.59.
#'   See [process_snr()] for the diagnostic.
#' @param shared_theta if `TRUE`, all active pairs have the same spatial matrix
#'   up to the sign of the pair, so that `B*` is the Kronecker product of an
#'   `m x m` matrix of signed coefficients and one `p x p` matrix.  This is the
#'   model of [fit_matrix_ar()].
#' @return a list with `Gamma`, `Theta` (an `m x m` list matrix), `B` (list of
#'   blocks), `Bmat` (the stacked `mp x mp` matrix) and the sparsity levels.
generate_parameters <- function(m, p, Omega, rho = 0.8,
                                gamma_prob = 2 / m,
                                gamma_range = c(0.5, 1),
                                theta_range = c(0.1, 0.5),
                                theta_density = 1,
                                sign_flip = TRUE,
                                shared_theta = FALSE) {
  ## --- cross-variable dependence matrix -----------------------------------
  Gamma <- matrix(0, m, m)
  active <- matrix(stats::runif(m * m) < gamma_prob, m, m)
  diag(active) <- TRUE
  n_act <- sum(active)
  vals <- stats::runif(n_act, gamma_range[1], gamma_range[2])
  if (sign_flip) vals <- vals * sample(c(-1, 1), n_act, replace = TRUE)
  Gamma[active] <- vals

  ## --- spatial transition blocks ------------------------------------------
  edges <- which(Omega != 0)
  Theta <- matrix(vector("list", m * m), nrow = m, ncol = m)
  common <- NULL                            # the matrix that the pairs share
  for (i in seq_len(m)) {
    for (j in seq_len(m)) {
      Th <- matrix(0, p, p)
      if (Gamma[i, j] != 0) {
        if (is.null(common)) {
          keep <- if (theta_density >= 1) {
            edges
          } else {
            sample(edges, max(1L, round(theta_density * length(edges))))
          }
          v <- stats::runif(length(keep), theta_range[1], theta_range[2])
          if (sign_flip) v <- v * sample(c(-1, 1), length(keep), replace = TRUE)
          Th[keep] <- v
          Th <- Th / sqrt(sum(Th^2))        # ||Theta_ij||_F = 1
          if (shared_theta) common <- Th
        } else {
          Th <- common
        }
        ## The sign is carried by Theta_ij.  The whole block is negated, zeros
        ## included: eigen() reacts to the sign of a zero in the last digits,
        ## so B* would otherwise depend on where the sign is stored.
        if (Gamma[i, j] < 0) {
          Th <- -Th
          Gamma[i, j] <- -Gamma[i, j]
        }
      }
      Theta[[i, j]] <- Th
    }
  }

  ## --- rescale to the target spectral radius ------------------------------
  Btilde <- blocks_to_matrix(assemble_B(Gamma, Theta))
  sr <- spectral_radius(Btilde)
  scale <- rho / sr
  Gamma <- Gamma * scale                    # absorbed into Gamma; ||Theta||_F = 1 kept
  B <- assemble_B(Gamma, Theta)
  Bmat <- blocks_to_matrix(B)

  list(Gamma = Gamma, Theta = Theta, B = B, Bmat = Bmat,
       s_Gamma = sum(Gamma != 0),
       s_Theta = sum(vapply(seq_len(m * m),
                            function(k) sum(Theta[[k]] != 0), numeric(1))),
       s_B = sum(Bmat != 0),
       spectral_radius = spectral_radius(Bmat))
}

## The list returned by generate_parameters() for an arbitrary transition matrix.
## Every matrix has the factors gamma_ij = ||B_ij||_F and Theta_ij = B_ij /
## gamma_ij; they have no structure unless the matrix has one.
parameters_of <- function(Bmat, m, p) {
  B <- matrix_to_blocks(Bmat, m, p)
  id <- normalize_identifiability(matrix(1, m, ncol(B)), B, tol = 0)
  nnz <- sum(Bmat != 0)
  list(Gamma = id$Gamma, Theta = id$Theta, B = B, Bmat = Bmat,
       s_Gamma = sum(id$Gamma != 0), s_Theta = nnz, s_B = nnz,
       spectral_radius = spectral_radius(Bmat))
}

#' Transition matrices that do not follow the structured model
#'
#' Two modifications of a transition matrix of [generate_parameters()], under
#' which the spatial graph and the division into variable pairs do not describe
#' the truth any more.  The result is rescaled to spectral radius `rho`.
#'
#' `add_low_rank()` adds a dense matrix `L` of rank `rank` with the same
#' Frobenius norm as the given matrix, which becomes the sparse part `S`.  `L`
#' is proportional to the product of two `mp x rank` matrices with independent
#' `Unif(-1, 1)` entries.  Bounded factors keep the largest entry of `L` small,
#' which [fit_lowrank_sparse_var()] assumes.
#'
#' `scatter_support()` moves the nonzero entries to positions drawn at random,
#' without replacement, from all entries of the matrix.
#'
#' @param params output of [generate_parameters()].
#' @param rank rank of the added matrix.
#' @param rho target spectral radius.
#' @return a list with the elements of [generate_parameters()] for the new
#'   matrix; `add_low_rank()` returns its two parts `S` and `L` as well.  The
#'   factors `Gamma` and `Theta` are those of [normalize_identifiability()],
#'   which exist for every matrix.
add_low_rank <- function(params, rank = 2, rho = 0.8) {
  S <- params$Bmat
  q <- nrow(S); m <- nrow(params$Gamma)
  draw <- function() matrix(stats::runif(q * rank, -1, 1), q, rank)
  L <- tcrossprod(draw(), draw())
  L <- L * sqrt(sum(S^2) / sum(L^2))
  scale <- rho / spectral_radius(S + L)
  out <- parameters_of(scale * (S + L), m, q / m)
  out$S <- scale * S
  out$L <- scale * L
  out
}

## see the comment on add_low_rank()
scatter_support <- function(params, rho = 0.8) {
  v <- params$Bmat[params$Bmat != 0]
  q <- nrow(params$Bmat); m <- nrow(params$Gamma)
  B <- matrix(0, q, q)
  B[sample(q^2, length(v))] <- v
  parameters_of(B * (rho / spectral_radius(B)), m, q / m)
}

#' Covariance matrix of spatially correlated innovations
#'
#' The innovations of one variable at two locations with distance `d` have
#' correlation `exp(-d / r)` and variance one, and those of different variables
#' are independent.  The range `r` is chosen such that the median correlation
#' over the pairs of different locations that are joined in the graph is
#' `neighbour_cor`.
#'
#' @param D `p x p` distance matrix.
#' @param Omega `p x p` admissible-edge indicator.
#' @param m number of variables.
#' @param neighbour_cor median correlation between neighbors, between 0 and 1.
#' @return the `mp x mp` covariance matrix, for the argument `Sigma` of
#'   [simulate_var()].
spatial_innovation_cov <- function(D, Omega, m, neighbour_cor = 0.5) {
  stopifnot(neighbour_cor > 0, neighbour_cor < 1)
  d <- D[Omega != 0 & row(D) != col(D)]
  if (length(d) == 0L) stop("no two locations are joined in the graph")
  r <- stats::median(d) / -log(neighbour_cor)
  kronecker(diag(m), exp(-unname(D) / r))
}

## Symmetric square root of a positive semidefinite matrix.
symmetric_root <- function(S) {
  ev <- eigen(S, symmetric = TRUE)
  ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), nrow(S)) %*% t(ev$vectors)
}

check_innovation_cov <- function(Sigma, d) {
  if (!is.matrix(Sigma) || any(dim(Sigma) != d) ||
      !isSymmetric(unname(Sigma))) {
    stop("'Sigma' must be a symmetric ", d, " x ", d, " matrix")
  }
  ev <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) < -1e-8 * max(abs(ev))) {
    stop("'Sigma' must be positive semidefinite")
  }
}

## Function that draws one innovation vector of length d.  A covariance matrix
## changes only the transformation of the standard normal draws and not their
## number, so the random stream is the same with and without it.
innovation_sampler <- function(d, sigma, Sigma) {
  if (is.null(Sigma)) return(function() stats::rnorm(d, 0, sigma))
  check_innovation_cov(Sigma, d)
  root <- symmetric_root(Sigma)
  function() as.vector(root %*% stats::rnorm(d))
}

#' Simulate a stationary VAR(1) path from the factorized model
#'
#' @param params output of [generate_parameters()].
#' @param Tn number of usable time points; the returned series has `Tn + 1`
#'   rows per variable, indexed `t = 0, 1, ..., Tn`.
#' @param sigma noise standard deviation; the innovations are
#'   `N(0, sigma^2 I_mp)` unless `Sigma` is given.
#' @param stationary_start if `TRUE` (the default) the initial state is drawn
#'   from the exact stationary distribution `N(0, S)`, where `S` solves the
#'   discrete Lyapunov equation `S = B S B' + Cov(noise)`.  The generated path
#'   is then exactly stationary and no burn-in is required.  Starting instead
#'   from the origin needs some discarded steps: in the designs of the
#'   simulation study with spectral radius 0.8, the variance after 50 steps
#'   differs from the stationary one by less than 1e-5 in relative terms.
#' @param burnin number of discarded initial steps; used only when
#'   `stationary_start` is `FALSE`.
#' @param Sigma optional `mp x mp` innovation covariance matrix, with the
#'   coordinates ordered as in the stacked process (all locations of variable
#'   1, then of variable 2, ...).  `sigma` is ignored when it is given.
#' @return a length-`m` list of `(Tn + 1) x p` matrices.
simulate_var <- function(params, Tn, sigma = 1, stationary_start = TRUE,
                         burnin = 1000, Sigma = NULL) {
  Bmat <- params$Bmat
  d <- nrow(Bmat)
  m <- nrow(params$Gamma)
  p <- d / m
  draw <- innovation_sampler(d, sigma, Sigma)
  if (stationary_start) {
    root <- symmetric_root(stationary_covariance(Bmat, sigma, Sigma = Sigma))
    x <- as.vector(root %*% stats::rnorm(d))
    total <- Tn + 1L
    path <- matrix(0, total, d)
    path[1, ] <- x
    for (t in 2:total) {
      x <- as.vector(Bmat %*% x) + draw()
      path[t, ] <- x
    }
  } else {
    total <- burnin + Tn + 1L
    path <- matrix(0, total, d)
    x <- rep(0, d)
    for (t in seq_len(total)) {
      x <- as.vector(Bmat %*% x) + draw()
      path[t, ] <- x
    }
    path <- path[(burnin + 1L):total, , drop = FALSE]
  }
  lapply(seq_len(m), function(j) path[, ((j - 1) * p + 1):(j * p), drop = FALSE])
}

#' Stationary covariance of a stable VAR(1)
#'
#' Solves `S = B S B' + Cov(noise)` by the doubling recursion, which converges
#' quadratically and is far more accurate than truncating the power series when
#' the spectral radius is close to one.
#'
#' @param Bmat stacked transition matrix.
#' @param sigma innovation standard deviation.
#' @param tol,max_iter convergence controls.
#' @param Sigma optional innovation covariance matrix; the default is
#'   `sigma^2 I`.
#' @return the stationary covariance matrix.
stationary_covariance <- function(Bmat, sigma = 1, tol = 1e-12,
                                  max_iter = 100, Sigma = NULL) {
  d <- nrow(Bmat)
  if (is.null(Sigma)) {
    S <- sigma^2 * diag(d)
  } else {
    check_innovation_cov(Sigma, d)
    S <- unname(Sigma)
  }
  A <- Bmat
  for (k in seq_len(max_iter)) {
    S_new <- S + A %*% tcrossprod(S, A)
    A <- A %*% A
    if (max(abs(S_new - S)) < tol) { S <- S_new; break }
    S <- S_new
  }
  (S + t(S)) / 2
}

#' Simulate a stationary VAR(2) path
#'
#' Two parameter sets of [generate_parameters()] supply the lag-1 and the
#' lag-2 transition matrices up to scale.  Multiplying the first by `c` and the
#' second by `c^2` multiplies every eigenvalue of the companion matrix by `c`,
#' and `c` is chosen such that its spectral radius is `rho`.
#'
#' @param params1,params2 outputs of [generate_parameters()] for lag 1 and 2.
#' @param Tn number of time points after the first; the returned series has
#'   `Tn + 1` rows per variable.
#' @param rho target spectral radius of the companion matrix.
#' @param sigma noise standard deviation.
#' @param burnin number of discarded initial steps.
#' @param T_test number of further time points returned as `X_test`.
#' @return a list with the series `X` (a length-`m` list of `(Tn + 1) x p`
#'   matrices), the continuation `X_test` of the same path (`NULL` if
#'   `T_test = 0`; its first two rows repeat the last two rows of `X` and supply
#'   the initial lags), the stacked `mp x 2mp` matrix `Bmat = [B1, B2]` with its
#'   factors `Gamma` (`m x 2m`) and `Theta` (`m x 2m` list matrix), and the same
#'   quantities for each lag as `B1`, `B2`, `Gamma1`, `Theta1`, `Gamma2`,
#'   `Theta2`.
simulate_var2 <- function(params1, params2, Tn, rho = 0.8, sigma = 1,
                          burnin = 200, T_test = 0) {
  d <- nrow(params1$Bmat)
  m <- nrow(params1$Gamma)
  p <- d / m
  scale <- rho / spectral_radius(cbind(params1$Bmat, params2$Bmat))
  B1 <- params1$Bmat * scale
  B2 <- params2$Bmat * scale^2
  Gamma1 <- params1$Gamma * scale
  Gamma2 <- params2$Gamma * scale^2
  total <- burnin + Tn + T_test + 2L
  path <- matrix(0, total, d)
  for (t in 3:total) {
    path[t, ] <- as.vector(B1 %*% path[t - 1, ] + B2 %*% path[t - 2, ]) +
      stats::rnorm(d, 0, sigma)
  }
  path <- path[(burnin + 2L):total, , drop = FALSE]
  by_variable <- function(rows) {
    lapply(seq_len(m), function(j) {
      path[rows, ((j - 1) * p + 1):(j * p), drop = FALSE]
    })
  }
  list(X = by_variable(1:(Tn + 1L)),
       X_test = if (T_test > 0) by_variable(Tn:(Tn + T_test + 1L)) else NULL,
       Bmat = cbind(B1, B2), Gamma = cbind(Gamma1, Gamma2),
       Theta = cbind(params1$Theta, params2$Theta),
       B1 = B1, B2 = B2, Gamma1 = Gamma1, Theta1 = params1$Theta,
       Gamma2 = Gamma2, Theta2 = params2$Theta)
}

#' One complete simulation scenario
#'
#' Convenience wrapper drawing locations, the admissible graph, the true
#' parameters and one realization of the process.
#'
#' With `truth = "blocks"` the transition matrix follows the structured model of
#' [generate_parameters()].  The other values give data for which a competing
#' model is correct: `"shared"` uses one spatial matrix for all variable pairs
#' (matrix autoregression), `"lowrank_sparse"` adds a matrix of rank two
#' ([add_low_rank()]), and `"unstructured"` places the nonzero coefficients
#' anywhere in the transition matrix ([scatter_support()]).
#'
#' With `lag = 2` the process is a VAR(2) of [simulate_var2()].  The matrix of
#' the second lag is drawn like the first one and multiplied by one half before
#' both are rescaled.
#'
#' @param m,p,Tn,rho model dimensions and stability level.
#' @param n_clusters number of spatial clusters.
#' @param graph_q distance threshold for the admissible graph.
#' @param weight_type `"distance"` for [weights_distance()] or `"jaccard"` for
#'   [weights_jaccard()].
#' @param c_w constant in the weight function.
#' @param theta_density see [generate_parameters()].
#' @param sign_flip see [generate_parameters()].
#' @param sigma noise standard deviation.
#' @param T_test extra time points held out for out-of-sample forecast
#'   evaluation; the returned `X_test` continues the same path.
#' @param seed optional integer seed.
#' @param Sigma optional `mp x mp` innovation covariance matrix, see
#'   [simulate_var()].  The locations, the graph and the parameters are drawn
#'   before the noise and do not depend on it.  A covariance that is a function
#'   of the distances `D` can therefore be built from a first call with the same
#'   seed.
#' @param truth type of the transition matrix, see the details.
#' @param lag order of the process, 1 or 2; a second lag is available for
#'   `truth = "blocks"` and uncorrelated innovations.
#' @param neighbour_cor if given, the innovations have the covariance matrix of
#'   [spatial_innovation_cov()] with this median correlation between neighbors.
#' @return a list holding the coordinates, graph, weights, true parameters,
#'   training series, (optionally) a held-out continuation, and `Sigma` if the
#'   innovations are correlated.  With two lags `Gamma` and `Theta` are
#'   `m x 2m` and `Bmat` is `mp x 2mp`, with the blocks of the first lag first.
make_scenario <- function(m, p, Tn, rho = 0.8, n_clusters = 4, graph_q = 0.15,
                          weight_type = c("distance", "jaccard"), c_w = 1,
                          theta_density = 1, sign_flip = TRUE, sigma = 1,
                          T_test = 0, seed = NULL, Sigma = NULL,
                          truth = c("blocks", "shared", "lowrank_sparse",
                                    "unstructured"),
                          lag = 1, neighbour_cor = NULL) {
  weight_type <- match.arg(weight_type)
  truth <- match.arg(truth)
  if (!is.null(seed)) set.seed(seed)
  coords <- generate_locations(p, n_clusters = n_clusters)
  g <- build_spatial_graph(coords, q = graph_q)
  W <- if (weight_type == "distance") {
    weights_distance(g$D, c1 = c_w)
  } else {
    weights_jaccard(g$Omega, c2 = c_w)
  }
  if (!is.null(neighbour_cor)) {
    if (!is.null(Sigma)) stop("give either 'Sigma' or 'neighbour_cor'")
    Sigma <- spatial_innovation_cov(g$D, g$Omega, m, neighbour_cor)
  }
  draw <- function() {
    generate_parameters(m, p, g$Omega, rho = rho, theta_density = theta_density,
                        sign_flip = sign_flip, shared_theta = truth == "shared")
  }
  params <- draw()
  if (truth == "lowrank_sparse") params <- add_low_rank(params, rho = rho)
  if (truth == "unstructured") params <- scatter_support(params, rho = rho)
  if (lag != 1) {
    if (lag != 2 || truth != "blocks" || !is.null(Sigma)) {
      stop("two lags are available for truth = \"blocks\" and uncorrelated ",
           "innovations only")
    }
    second <- draw()
    second$Gamma <- second$Gamma / 2
    second$Bmat <- second$Bmat / 2
    sim <- simulate_var2(params, second, Tn, rho = rho, sigma = sigma,
                         T_test = T_test)
    return(list(coords = coords, Omega = g$Omega, D = g$D, W = W,
                params = parameters_of(sim$Bmat, m, p), X = sim$X,
                X_test = sim$X_test, m = m, p = p, T = Tn, rho = rho,
                snr = process_snr(sim$Bmat, sigma)))
  }
  X_all <- simulate_var(params, Tn + T_test, sigma = sigma, Sigma = Sigma)
  X_train <- lapply(X_all, function(z) z[1:(Tn + 1L), , drop = FALSE])
  X_test <- if (T_test > 0) {
    ## keep the last observed training point as the first lag of the test path
    lapply(X_all, function(z) z[(Tn + 1L):(Tn + T_test + 1L), , drop = FALSE])
  } else NULL
  out <- list(coords = coords, Omega = g$Omega, D = g$D, W = W, params = params,
              X = X_train, X_test = X_test, m = m, p = p, T = Tn, rho = rho,
              snr = process_snr(params$Bmat, sigma, Sigma = Sigma))
  if (!is.null(Sigma)) out$Sigma <- Sigma
  out
}

#' Signal-to-noise diagnostics of a simulated process
#'
#' Computes the stationary covariance `S` of the process and returns the
#' average per-coordinate variance together with the population one-step
#' predictive `R^2 = tr(B S B') / (tr(B S B') + tr(Cov(noise)))`.  This is the
#' quantity that determines how hard the estimation problem really is, and it
#' is worth reporting alongside the nominal spectral radius: two designs with
#' the same spectral radius can differ by an order of magnitude in `R^2`.
#'
#' With `L` lags the predictable part of the variance is `tr(S) - tr(Cov(noise))`,
#' where `S`, the covariance matrix of one observation, is taken from the
#' stationary covariance of the companion form.
#'
#' @param Bmat stacked `mp x mp` transition matrix, or `mp x (mp L)` with `L`
#'   lags.
#' @param sigma innovation standard deviation.
#' @param n_terms number of terms in the truncated series
#'   `sigma^2 sum_k B^k (B^k)'` used for uncorrelated noise.
#' @param Sigma optional innovation covariance matrix; `S` is then computed by
#'   [stationary_covariance()].
#' @return a named vector with `var_per_coord` and `R2`.
process_snr <- function(Bmat, sigma = 1, n_terms = 400, Sigma = NULL) {
  d <- nrow(Bmat)
  extra <- ncol(Bmat) - d
  if (extra > 0L) {
    companion <- rbind(Bmat, cbind(diag(extra), matrix(0, extra, d)))
    noise_cov <- matrix(0, d + extra, d + extra)
    noise_cov[seq_len(d), seq_len(d)] <- if (is.null(Sigma)) sigma^2 * diag(d) else Sigma
    S <- stationary_covariance(companion, Sigma = noise_cov)
    total <- sum(diag(S)[seq_len(d)])
    return(c(var_per_coord = total / d, R2 = 1 - sum(diag(noise_cov)) / total))
  }
  if (is.null(Sigma)) {
    S <- diag(d); Bk <- diag(d)
    for (k in seq_len(n_terms)) {
      Bk <- Bk %*% Bmat
      S <- S + tcrossprod(Bk)
      if (max(abs(Bk)) < 1e-12) break
    }
    S <- sigma^2 * S
    noise <- d * sigma^2
  } else {
    S <- stationary_covariance(Bmat, Sigma = Sigma)
    noise <- sum(diag(Sigma))
  }
  sig <- sum(diag(Bmat %*% S %*% t(Bmat)))
  c(var_per_coord = sum(diag(S)) / d, R2 = sig / (sig + noise))
}
