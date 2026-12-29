## solvers.R ----------------------------------------------------------------
## Solvers for the two convex subproblems of the alternating search: the
## update of Gamma with the spatial blocks held fixed, and the update of the
## spatial blocks with Gamma held fixed.
##
## Both subproblems are small weighted lassos in Gram form.  Two
## interchangeable solvers are provided for them:
##   * "cd"   -- the default.  An active-set method that solves one linear
##               system per step and ends at the exact minimizer, with cyclic
##               coordinate descent as a safeguard against numerical breakdown.
##   * "admm" -- the scaled-form ADMM updates stated in the Supplement of the
##               paper, kept so that the default can be checked against them.
##
## The implementation uses that the loss separates.  For response variable i it is
##
##   || Y_i - sum_j gamma_ij X_j Theta_ij' ||_F^2
##       = sum_{s=1}^{p} || Y_i[, s] - sum_j gamma_ij X_j Theta_ij[s, ] ||_2^2 .
##
## For fixed Gamma the Theta-subproblem therefore separates over the mp pairs
## (i, s).  Each part is a weighted lasso with T observations and mx * |N(s)|
## free coefficients, where N(s) is the set of admissible neighbors of location s
## and mx the number of block columns (m times the number of lags).
## ---------------------------------------------------------------------------

#' Precompute the cross-product matrices used by every block update
#'
#' `XtX` and `XtY` do not depend on the parameters, so they are formed once
#' and reused across all iterations and across the whole tuning grid.
#'
#' @param design output of [make_design()].
#' @return a list with `XtX` (`(mx p) x (mx p)`), `XtY` (`(mx p) x mp`),
#'   `YtY_diag` (length `mp`), and the dimensions `T`, `m`, `mx` and `p`.
precompute_grams <- function(design) {
  st <- stack_design(design)
  list(XtX = crossprod(st$X), XtY = crossprod(st$X, st$Y),
       YtY_diag = colSums(st$Y^2),
       T = design$T, m = design$m, mx = length(design$Xd), p = design$p)
}

## Columns of the stacked matrices that belong to the blocks `j`.
block_index <- function(j, p) {
  rep.int(seq_len(p), length(j)) + rep((j - 1L) * p, each = p)
}

## Which blocks of a list of matrices have a nonzero entry.
nonzero_blocks <- function(blocks) {
  which(vapply(blocks, function(b) any(b != 0), logical(1)))
}

## Weighted lasso in Gram form:
##   min_b (1/T)(b' G b - 2 b' c) + sum_k pen_k |b_k|,
## where `pen` holds coordinate-specific penalties (tuning parameter times
## spatial weight); `Inf` excludes a coordinate.  With thresh_k = pen_k T / 2
## and g = c - G b, b is a minimizer exactly when
##   g_k = thresh_k sign(b_k)  if b_k != 0,    |g_k| <= thresh_k  if b_k = 0.
##
## The active-set method below returns the exact minimizer.  From a warm start
## with the right active set it needs a single linear solve, which is the usual
## case inside the alternating search.  Coordinate descent, with its controls
## `max_iter`, `tol` and `max_sweeps`, is used only if that method gives up.
cd_quadratic <- function(G, c_vec, pen, Tn, b0 = NULL, max_iter = 200,
                         tol = 1e-7, max_sweeps = 50) {
  n <- length(c_vec)
  if (n == 0L) return(numeric(0))
  b <- if (is.null(b0)) numeric(n) else b0
  diagG <- G[seq.int(1L, n * n, by = n + 1L)]
  thresh <- pen * Tn / 2
  ## coordinates that are excluded, or whose design column vanishes and which
  ## therefore have no effect on the loss
  void <- diagG <= 0 | thresh == Inf
  if (any(void)) {
    thresh[void] <- Inf
    b[void] <- 0
  }
  ## the optimality conditions are checked up to rounding error, which is
  ## proportional to the size of the cross-products
  slack <- 1e-11 * max(abs(c_vec))
  x <- active_set_solve(G, c_vec, thresh, b, slack)
  ## a warm start with linearly dependent columns cannot be used; zero can
  if (is.null(x)) x <- active_set_solve(G, c_vec, thresh, numeric(n), slack)
  if (is.null(x)) {
    x <- cd_active_set(G, c_vec, thresh, b, diagG, slack, max_iter, tol,
                       max_sweeps)
  }
  x
}

## Active-set method for the problem above, along the lines of the feature-sign
## search of Lee, Battle, Raina and Ng (2007), Advances in Neural Information
## Processing Systems 19.  It keeps a set A of coordinates with signs s and
## alternates between two operations.
##
## (1) Minimize over the coordinates in A for the given signs, i.e. solve
##       G_AA y = c_A - thresh_A s_A.
##     If every y_k has the sign s_k, then y is accepted.  Otherwise the
##     coordinates with a wrong sign are set to zero and leave A, provided this
##     lowers the objective.  If it does not, x moves towards y until the first
##     coordinate reaches zero, and that coordinate leaves A.
## (2) When y has been accepted, the coordinates outside A that violate their
##     optimality condition enter at zero, with the sign of g.  If there are
##     none, the minimizer has been found.
##
## Each accepted y has a lower objective than the one before, so that no pair
## (A, s) is accepted twice and the number of steps is finite.
##
## The linear system can be singular, for instance if there are more
## coordinates than observations.  In this case fewer coordinates enter.  If a
## single entering column is a linear combination of the columns in A, see
## null_direction_step().  `NULL` is returned if the columns of the start are
## linearly dependent or if rounding errors prevent a step.
active_set_solve <- function(G, c_vec, thresh, b, slack,
                             max_steps = 100L + 10L * length(b)) {
  A <- which(b != 0)
  x <- b[A]
  s <- sign(x)
  n_new <- 0L                    # the last n_new coordinates of A just entered
  for (step in seq_len(max_steps)) {
    nA <- length(A)
    if (nA > 0L) {
      GA <- G[A, A, drop = FALSE]
      y <- solve_or_null(GA, c_vec[A] - thresh[A] * s)
      if (is.null(y)) {
        if (n_new == 0L) return(NULL)
        if (n_new > 1L) {
          half <- n_new %/% 2L
          keep <- seq_len(nA - n_new + half)
          n_new <- half
        } else {
          x <- null_direction_step(GA, x, s)
          if (is.null(x)) return(NULL)
          keep <- x != 0
          n_new <- 0L
        }
        A <- A[keep]; x <- x[keep]; s <- s[keep]
        next
      }
      keep <- s * y > 0
      if (!all(keep)) {
        z <- y
        z[!keep] <- 0
        stuck <- !keep & x == 0
        objective <- function(u) {
          sum(u * (GA %*% u)) - 2 * sum(u * c_vec[A]) + 2 * sum(thresh[A] * abs(u))
        }
        if (objective(z) < objective(x)) {
          x <- z
          n_new <- 0L
        } else if (any(stuck)) {
          ## entering coordinates that would move against their sign; in exact
          ## arithmetic at least one of those that entered does not
          n_new <- n_new - sum(stuck)
          if (n_new == 0L) return(NULL)
          keep <- !stuck
        } else {
          x <- step_to_zero(x, y - x, !keep)
          keep <- x != 0
          n_new <- 0L
        }
        A <- A[keep]; x <- x[keep]; s <- s[keep]
        next
      }
      x <- y
    }
    g <- if (nA > 0L) {
      c_vec - as.vector(G[, A, drop = FALSE] %*% x)
    } else c_vec
    excess <- abs(g) - thresh
    excess[A] <- -Inf
    new <- which(excess > slack)
    n_new <- length(new)
    if (n_new == 0L) {
      b <- numeric(length(b))
      b[A] <- x
      return(b)
    }
    if (n_new > 1L) new <- new[order(-excess[new])]    # largest violation first
    A <- c(A, new)
    x <- c(x, numeric(n_new))
    s <- c(s, sign(g[new]))
  }
  NULL
}

## Solution of M y = r, or `NULL` if M is numerically singular.
solve_or_null <- function(M, r) {
  tryCatch(solve.default(M, r, tol = 1e-13), error = function(e) NULL)
}

## Moves x along d until the first of the coordinates marked in `towards_zero`
## reaches zero, and sets that coordinate to zero exactly.
step_to_zero <- function(x, d, towards_zero) {
  hit <- which(towards_zero)
  ratio <- -x[hit] / d[hit]
  a <- min(ratio)
  x <- x + a * d
  x[hit[ratio <= a]] <- 0
  x
}

## Step of the active-set method when the last column of the active set is a
## linear combination of the others, X_k = X_A w.  Raising b_k by s_k and
## lowering b_A by s_k w does not change the fit.  The other coordinates satisfy
## their optimality conditions, so the penalty decreases along this direction at
## the rate |g_k| - thresh_k > 0.  The step ends where a coordinate reaches
## zero; the remaining columns are linearly independent again.
null_direction_step <- function(GA, x, s) {
  k <- length(x)
  if (k == 1L) return(NULL)
  w <- solve_or_null(GA[-k, -k, drop = FALSE], GA[-k, k])
  if (is.null(w)) return(NULL)
  d <- s[k] * c(-w, 1)
  if (!any(s * d < 0)) return(NULL)
  step_to_zero(x, d, s * d < 0)
}

## Cyclic coordinate descent for the same problem.  Cycling over all n
## coordinates is wasteful once the solution is sparse, so the routine cycles
## only over an active set, then verifies the stationarity condition on the
## complement and grows the set with any violators, as in the active-set
## strategy of Friedman, Hastie and Tibshirani (2010).
cd_active_set <- function(G, c_vec, thresh, b, diagG, slack, max_iter, tol,
                          max_sweeps) {
  n <- length(c_vec)
  in_A <- b != 0
  for (sweep in seq_len(max_sweeps)) {
    A <- which(in_A)
    b_new <- numeric(n)
    Gb <- numeric(n)
    if (length(A) > 0L) {
      GA <- G[A, A, drop = FALSE]
      cA <- c_vec[A]; dA <- diagG[A]; tA <- thresh[A]
      bA <- b[A]
      GbA <- as.vector(GA %*% bA)
      for (it in seq_len(max_iter)) {
        dmax <- 0
        for (k in seq_along(A)) {
          r_k <- cA[k] - (GbA[k] - dA[k] * bA[k])
          ## soft_threshold() is written out here because this is the innermost
          ## loop and a function call per coordinate would dominate its cost
          a_k <- abs(r_k) - tA[k]
          new <- if (a_k > 0) sign(r_k) * a_k / dA[k] else 0
          d <- new - bA[k]
          if (d != 0) {
            bA[k] <- new
            GbA <- GbA + d * GA[, k]
            ad <- abs(d)
            if (ad > dmax) dmax <- ad
          }
        }
        if (dmax < tol) break
      }
      b_new[A] <- bA
      Gb <- as.vector(G[, A, drop = FALSE] %*% bA)
    }
    b <- b_new
    ## stationarity check on the coordinates currently held at zero
    viol <- !in_A & (abs(c_vec - Gb) > thresh + slack)
    if (!any(viol)) break
    in_A <- in_A | viol
  }
  b
}

#' Update Gamma with Theta held fixed
#'
#' Solves, for each response variable `i` independently,
#' `min (1/T) || Y_i - sum_j gamma_ij X_j Theta_ij' ||_F^2 + lambda ||gamma_i||_1`.
#' A zero block `Theta_ij` has a vanishing design column, so its `gamma_ij` is
#' zero in every minimizer of the penalized problem; only the nonzero blocks
#' enter the computation.
#'
#' @param gram output of [precompute_grams()].
#' @param Theta current `m x mx` list matrix of spatial blocks.
#' @param lambda penalty on `Gamma`.
#' @param Gamma0 warm start.
#' @param solver `"cd"` (exact active-set method) or `"admm"`.
#' @param rho ADMM step size (ignored by `"cd"`).
#' @param max_iter,tol controls of the iterative solvers.
#' @return the updated `m x mx` matrix `Gamma`.
gamma_update <- function(gram, Theta, lambda, Gamma0 = NULL,
                         solver = c("cd", "admm"), rho = 1,
                         max_iter = 500, tol = 1e-8) {
  solver <- match.arg(solver)
  m <- gram$m; mx <- gram$mx; p <- gram$p; Tn <- gram$T
  Gamma <- matrix(0, m, mx)

  for (i in seq_len(m)) {
    act <- nonzero_blocks(Theta[i, ])
    nk <- length(act)
    if (nk == 0L) next
    ## G[a, b] = tr(Theta_ia  X_a'X_b  Theta_ib')  and  c[a] = tr(Theta_ia X_a'Y_i)
    ## for the active blocks a, b.  With the active blocks side by side in Ti,
    ## one matrix product gives a whole row of G.
    Ti <- do.call(cbind, Theta[i, act])
    idx <- block_index(act, p)
    XtXi <- if (nk == mx) gram$XtX else gram$XtX[idx, idx, drop = FALSE]
    cv <- .colSums(Ti * t(gram$XtY[idx, block_index(i, p), drop = FALSE]),
                   p * p, nk)
    G <- matrix(0, nk, nk)
    for (a in seq_len(nk)) {
      ka <- block_index(a, p)
      G[a, ] <- .colSums((Ti[, ka, drop = FALSE] %*%
                            XtXi[ka, , drop = FALSE]) * Ti, p * p, nk)
    }
    b0 <- if (is.null(Gamma0)) numeric(nk) else Gamma0[i, act]
    Gamma[i, act] <- if (solver == "cd") {
      cd_quadratic(G, cv, rep(lambda, nk), Tn, b0 = b0,
                   max_iter = max_iter, tol = tol)
    } else {
      admm_quadratic(G, cv, rep(lambda, nk), Tn, rho = rho, b0 = b0,
                     max_iter = max_iter, tol = tol)
    }
  }
  Gamma
}

## Scaled-form ADMM for min (1/T)(b'Gb - 2b'c) + sum_k pen_k |b_k|, the common form
## of both subproblems in the Supplement of the paper, written with the Gram
## matrix G and with the residual-balancing rule for the step size rho.
admm_quadratic <- function(G, c_vec, pen, Tn, rho = 1, b0 = NULL,
                           max_iter = 1000, tol = 1e-7, alpha = 10) {
  n <- length(c_vec)
  if (n == 0L) return(numeric(0))
  b <- if (is.null(b0)) numeric(n) else b0
  z <- b; u <- numeric(n)
  A <- 2 * G / Tn
  ct <- 2 * c_vec / Tn
  ch <- chol(A + rho * diag(n))
  for (r in seq_len(max_iter)) {
    b <- backsolve(ch, backsolve(ch, ct + rho * (z - u), transpose = TRUE))
    z_old <- z
    z <- soft_threshold(b + u, pen / rho)
    u <- u + b - z
    pri <- sqrt(sum((b - z)^2))
    dua <- rho * sqrt(sum((z - z_old)^2))
    if (pri < tol && dua < tol) break
    if (pri > alpha * dua) {
      rho <- 2 * rho; u <- u / 2; ch <- chol(A + rho * diag(n))
    } else if (dua > alpha * pri) {
      rho <- rho / 2; u <- u * 2; ch <- chol(A + rho * diag(n))
    }
  }
  z
}

#' Update the spatial blocks with Gamma held fixed
#'
#' Solves
#' `min (1/T) sum_i || Y_i - sum_j gamma_ij X_j Theta_ij' ||_F^2 + mu sum_ij ||W o Theta_ij||_1`
#' over `{Theta : supp(Theta_ij) subset of the admissible edge set}`, exploiting
#' the exact separation over `(i, s)` described at the top of this file.
#'
#' Setting `Gamma` to a matrix of ones turns this routine into the
#' graph-restricted weighted-lasso VAR estimator, which is used both as the
#' convex start and as a competitor (see `R/competitors.R`).
#'
#' @param gram output of [precompute_grams()].
#' @param Gamma current `m x mx` matrix.
#' @param Omega `p x p` 0/1 admissible-edge indicator.
#' @param W `p x p` spatial weights.
#' @param mu penalty on the spatial blocks.
#' @param Theta0 warm start (`m x mx` list matrix).
#' @param nbrs optional precomputed [neighbour_list()] of `Omega`.
#' @param solver `"cd"` (exact active-set method) or `"admm"`.
#' @param rho ADMM step size (ignored by `"cd"`).
#' @param retain_inactive if `TRUE`, blocks whose `gamma_ij` is exactly zero
#'   keep their previous value instead of being reset to zero.  The subproblem
#'   is degenerate for such blocks because their design columns vanish.  The
#'   alternating search uses `FALSE`, under which a block that has become zero
#'   stays zero.
#' @param cache optional output of [build_theta_cache()]; supplying it avoids
#'   re-extracting the same Gram submatrices at every iteration and at every
#'   point of the tuning grid.
#' @param max_iter,tol controls of the iterative solvers.
#' @return the updated `m x mx` list matrix `Theta`.
theta_update <- function(gram, Gamma, Omega, W, mu, Theta0 = NULL, nbrs = NULL,
                         solver = c("cd", "admm"), rho = 1,
                         retain_inactive = TRUE, cache = NULL,
                         max_iter = 200, tol = 1e-7) {
  solver <- match.arg(solver)
  m <- gram$m; mx <- gram$mx; p <- gram$p; Tn <- gram$T
  if (is.null(nbrs)) nbrs <- neighbour_list(Omega)
  if (is.null(cache)) cache <- build_theta_cache(gram, nbrs)
  zero <- matrix(0, p, p)
  Theta <- if (is.null(Theta0)) {
    matrix(rep(list(zero), m * mx), nrow = m, ncol = mx)
  } else Theta0

  for (i in seq_len(m)) {
    gi <- Gamma[i, ]
    act <- which(gi != 0)
    nk <- length(act)
    if (!retain_inactive && nk < mx) Theta[i, gi == 0] <- list(zero)
    if (nk == 0L) next
    ## active blocks of row i side by side: p x (nk p)
    old <- do.call(cbind, Theta[i, act])
    new <- matrix(0, p, nk * p)
    for (s in seq_len(p)) {
      cs <- cache[[s]]
      ns <- cs$ns
      nn <- length(ns)
      if (nn == 0L) next
      ## positions of the free coefficients in row s of `old` and `new`
      pos <- rep.int(ns, nk) + rep((seq_len(nk) - 1L) * p, each = nn)
      if (nk == mx) {
        G <- cs$G
        cv <- cs$C[, i]
      } else {
        ## positions of the active blocks inside the cached Gram matrix
        sub <- rep.int(seq_len(nn), nk) + rep((act - 1L) * nn, each = nn)
        G <- cs$G[sub, sub, drop = FALSE]
        cv <- cs$C[sub, i]
      }
      g <- rep(gi[act], each = nn)
      pen <- mu * rep.int(W[s, ns], nk)
      new[s, pos] <- if (solver == "cd") {
        ## In the products b = gamma * theta the Gram matrix does not depend on
        ## Gamma; only the penalty does.
        cd_quadratic(G, cv, pen / abs(g), Tn, b0 = g * old[s, pos],
                     max_iter = max_iter, tol = tol) / g
      } else {
        admm_quadratic(G * tcrossprod(g), g * cv, pen, Tn, rho = rho,
                       b0 = old[s, pos], max_iter = max_iter, tol = tol)
      }
    }
    for (a in seq_len(nk)) {
      Theta[[i, act[a]]] <- new[, ((a - 1L) * p + 1L):(a * p), drop = FALSE]
    }
  }
  Theta
}

#' Cache the per-location Gram blocks used by the spatial update
#'
#' For each location `s`, the coordinates active in the `(i, s)` subproblem are
#' `{(j, s') : j = 1..mx, s' in N(s)}`.  The corresponding submatrix of `X'X`
#' does not depend on `i`, on the parameters, or on the tuning parameters, so
#' it is extracted once.  Memory is `sum_s (mx |N(s)|)^2`, which for a sparse
#' spatial graph is a small multiple of `p mx^2` times the squared mean degree.
#'
#' @param gram output of [precompute_grams()].
#' @param nbrs output of [neighbour_list()].
#' @return a length-`p` list; element `s` holds `ns` (the neighborhood), `G`
#'   (the Gram submatrix) and `C` (an `mx|N(s)| x m` matrix whose column `i` is
#'   the cross-product of those predictors with response `(i, s)`).
build_theta_cache <- function(gram, nbrs) {
  m <- gram$m; mx <- gram$mx; p <- gram$p
  lapply(seq_len(p), function(s) {
    ns <- nbrs[[s]]
    if (length(ns) == 0L) return(list(ns = ns, G = matrix(0, 0, 0),
                                      C = matrix(0, 0, m)))
    idx <- as.vector(outer(ns, (seq_len(mx) - 1L) * p, "+"))
    list(ns = ns,
         G = gram$XtX[idx, idx, drop = FALSE],
         C = gram$XtY[idx, (seq_len(m) - 1L) * p + s, drop = FALSE])
  })
}
