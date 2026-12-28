## simulate.R ---------------------------------------------------------------
## Data of the simulation study: locations, transition matrix and series.
## ---------------------------------------------------------------------------

#' Clustered locations
#'
#' Draws `n_clusters` centres uniformly on the square `[-lim, lim]^2` and
#' distributes the locations evenly over them.  The coordinates of a location
#' are those of its centre plus independent normal deviations.
#'
#' @param p number of locations.
#' @param n_clusters number of centres.
#' @param lim half of the side length of the square.
#' @param sd standard deviation of the coordinates around a centre.
#' @return a `p x 2` matrix of coordinates.
generate_locations <- function(p, n_clusters = 4, lim = 3, sd = 0.4) {
  stopifnot(p >= n_clusters)
  centres <- cbind(stats::runif(n_clusters, -lim, lim),
                   stats::runif(n_clusters, -lim, lim))
  per <- rep(p %/% n_clusters, n_clusters)
  rem <- p - sum(per)
  if (rem > 0) per[seq_len(rem)] <- per[seq_len(rem)] + 1L
  coords <- do.call(rbind, lapply(seq_len(n_clusters), function(k) {
    cbind(stats::rnorm(per[k], centres[k, 1], sd),
          stats::rnorm(per[k], centres[k, 2], sd))
  }))
  colnames(coords) <- c("x", "y")
  coords
}

#' True parameters
#'
#' * The diagonal variable pairs are active, and an off-diagonal pair is active
#'   with probability `gamma_prob`.  The coefficients `gamma_ij` of the active
#'   pairs are drawn from the uniform distribution on `gamma_range`.
#' * `Theta_ij` has nonzero entries at a random share `theta_density` of the
#'   admissible location pairs, with absolute values from the uniform
#'   distribution on `theta_range` and random signs, and is scaled to Frobenius
#'   norm one.
#' * All `gamma_ij` are multiplied by the constant for which the transition
#'   matrix has the spectral radius `rho`.
#'
#' @param m number of variables.
#' @param p number of locations.
#' @param Omega `p x p` 0/1 indicator of the admissible location pairs.
#' @param rho spectral radius of the transition matrix.
#' @param gamma_prob,gamma_range,theta_range,theta_density see above.
#' @return a list with `Gamma` (`m x m`), `Theta` (`m x m` list matrix of
#'   `p x p` matrices) and the `mp x mp` transition matrix `Bmat`.
generate_parameters <- function(m, p, Omega, rho = 0.8, gamma_prob = 2 / m,
                                gamma_range = c(0.5, 1),
                                theta_range = c(0.1, 0.5), theta_density = 1) {
  random_signs <- function(x) x * sample(c(-1, 1), length(x), replace = TRUE)

  Gamma <- matrix(0, m, m)
  active <- matrix(stats::runif(m * m) < gamma_prob, m, m)
  diag(active) <- TRUE
  Gamma[active] <- random_signs(stats::runif(sum(active), gamma_range[1],
                                             gamma_range[2]))

  edges <- which(Omega != 0)
  Theta <- matrix(rep(list(matrix(0, p, p)), m * m), m, m)
  for (i in seq_len(m)) {
    for (j in which(active[i, ])) {
      keep <- if (theta_density >= 1) edges else {
        sample(edges, max(1L, round(theta_density * length(edges))))
      }
      Th <- matrix(0, p, p)
      Th[keep] <- random_signs(stats::runif(length(keep), theta_range[1],
                                            theta_range[2]))
      ## the sign of the pair is carried by Theta_ij, so that gamma_ij >= 0
      Theta[[i, j]] <- sign(Gamma[i, j]) * Th / sqrt(sum(Th^2))
    }
  }
  Gamma <- abs(Gamma)

  radius <- spectral_radius(blocks_to_matrix(assemble_B(Gamma, Theta)))
  Gamma <- Gamma * (rho / radius)
  list(Gamma = Gamma, Theta = Theta,
       Bmat = blocks_to_matrix(assemble_B(Gamma, Theta)))
}

#' Stationary covariance matrix of a VAR(1) with innovations `N(0, I)`
#'
#' Solves `S = B S B' + I` by the doubling recursion.
#'
#' @param Bmat transition matrix with spectral radius less than one.
#' @param tol,max_iter controls of the recursion.
#' @return the covariance matrix.
stationary_covariance <- function(Bmat, tol = 1e-12, max_iter = 100) {
  S <- diag(nrow(Bmat))
  A <- Bmat
  for (k in seq_len(max_iter)) {
    S_new <- S + A %*% tcrossprod(S, A)
    A <- A %*% A
    done <- max(abs(S_new - S)) < tol
    S <- S_new
    if (done) break
  }
  (S + t(S)) / 2
}

#' Path of a VAR(1) with innovations `N(0, I)`
#'
#' The process starts in its stationary distribution.
#'
#' @param params output of `generate_parameters()`.
#' @param n number of time points.
#' @return a list with one `n x p` matrix for each variable.
simulate_var <- function(params, n) {
  B <- params$Bmat
  d <- nrow(B)
  p <- d / nrow(params$Gamma)
  ev <- eigen(stationary_covariance(B), symmetric = TRUE)
  root <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), d) %*% t(ev$vectors)
  path <- matrix(0, n, d)
  path[1, ] <- root %*% stats::rnorm(d)
  for (t in seq_len(n)[-1]) path[t, ] <- B %*% path[t - 1, ] + stats::rnorm(d)
  lapply(seq_len(d / p), function(j) path[, block_index(j, p), drop = FALSE])
}

#' One data set of the simulation study
#'
#' @param m,p number of variables and of locations.
#' @param Tn number of time points for the estimation, after the first one.
#' @param rho,theta_density see `generate_parameters()`.
#' @param T_test number of further time points, for the evaluation of forecasts.
#' @param seed seed of the random number generator.
#' @return a list with the locations `coords`, the graph `Omega`, the weights
#'   `W`, the true parameters `params`, the series `X` (for each variable a
#'   matrix with `Tn + 1` rows) and their continuation `X_test`, which starts
#'   with the last row of `X`.
make_scenario <- function(m, p, Tn, rho = 0.8, theta_density = 1, T_test = 100,
                          seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  coords <- generate_locations(p)
  graph <- build_spatial_graph(coords)
  params <- generate_parameters(m, p, graph$Omega, rho = rho,
                                theta_density = theta_density)
  X <- simulate_var(params, Tn + T_test + 1L)
  rows <- function(r) lapply(X, function(x) x[r, , drop = FALSE])
  list(coords = coords, Omega = graph$Omega, W = weights_distance(graph$D),
       params = params, X = rows(seq_len(Tn + 1L)),
       X_test = rows(Tn + 1L + 0:T_test))
}
