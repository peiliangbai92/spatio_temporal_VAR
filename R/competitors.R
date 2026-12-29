## competitors.R ------------------------------------------------------------
## Competing estimators used in the comparison study.
##
## Every routine takes the data in the form of `stvar_fit()` and returns an object
## of class "varfit" with, at minimum, a `Bmat` field holding the estimated
## transition matrix, so that the evaluation code in `R/metrics.R` treats all
## methods identically.
##
## Conventions shared by the methods:
##   * the loss is L(B) = (1/T) ||Y - X B'||_F^2, and penalties are stated on
##     that scale; only the low-rank-plus-sparse estimator keeps the scaling
##     0.5 ||Y - X B'||_F^2 of its source;
##   * a path of penalties starts at the smallest value that gives the zero
##     solution (see fit_matrix_ar() and fit_ridge_var() for the exceptions) and
##     is log-spaced downwards.  The Lasso versions and the group Lasso have 30
##     values, down to 1e-3 times the first.  The paths of the Lasso versions
##     and of the group and sparse group Lasso end at the first model with more
##     than T q / 2 degrees of freedom, q = m p;
##   * the model on the path is chosen by BIC = T q log(RSS / (T q)) + df log T
##     among the models with at most T q / 2 degrees of freedom, and is returned
##     as `Bmat`.  `Bmat_gcv` is the model with the smallest value of the
##     generalized cross-validation criterion
##     GCV = (RSS / (T q)) / (1 - df / (T q))^2 among the same models.  `df` is
##     the number of nonzero coefficients for the Lasso versions, and is defined
##     where it is used for the other methods.  Ridge selects no support and is
##     tuned by GCV only;
##   * every method with a path of supports also returns `Bmat_refit`, the
##     least-squares refit with the smallest BIC among all supports of the path
##     (see R/refit.R), so that selection and shrinkage can be told apart;
##   * methods that receive the spatial graph are documented as such, and the
##     others do not receive it;
##   * `converged` refers to the selected fit.  It is TRUE or FALSE for an
##     iterative solver, decided by the optimality conditions of its problem
##     (for the matrix autoregression, by the change of the fitted matrix), and
##     NA for estimators available in closed form.  `index` is the position of
##     the selected penalty on its path; a choice at the last position may mean
##     that the grid ends too early;
##   * the support is evaluated by `eval_support()`, which counts the exact
##     nonzeros.
## ---------------------------------------------------------------------------

## Shared helper: BIC and GCV of a stacked coefficient matrix.
bic_from_Bmat <- function(gram, Bmat, df = sum(Bmat != 0)) {
  rss <- sum(gram$YtY_diag) - 2 * sum(Bmat * t(gram$XtY)) +
    sum((Bmat %*% gram$XtX) * Bmat)
  n_eff <- gram$T * gram$m * gram$p
  ## `n_eff * log(RSS / n_eff)` is a log-likelihood surrogate only while
  ## RSS / n_eff is a meaningful variance estimate.  When mp > T, RSS goes to
  ## zero along the path as the number of coefficients approaches n_eff.  The
  ## criterion then turns down again, and close to interpolation it falls below
  ## its proper minimum, so that the densest model would be selected.  Models
  ## with more than n_eff / 2 degrees of freedom are therefore not selectable
  ## and get an infinite criterion; refit_ls() has the same limit for a single
  ## equation.
  if (df > n_eff / 2) {
    return(list(bic = Inf, gcv = Inf, rss = rss, df = df))
  }
  rss1 <- max(rss, .Machine$double.eps) / n_eff
  list(bic = n_eff * log(rss1) + df * log(gram$T),
       gcv = rss1 / (1 - df / n_eff)^2, rss = rss, df = df)
}

## Bookkeeping along a path of fitted models.  add() records the BIC and the GCV
## criterion of a model and keeps the best model of each, and passes the model on
## to report_fit() and its support to refit_tracker(); get() returns the fields
## common to the path-based methods.
path_collector <- function(gram) {
  trk <- refit_tracker(gram)
  best <- NULL; best_bic <- Inf; pos <- NA_integer_
  best_g <- NULL; best_gcv <- Inf; pos_g <- NA_integer_
  ref_bic <- Inf; ref_pos <- NA_integer_
  bic <- gcv <- df <- nnz <- kkt <- iter <- numeric(0)
  list(
    add = function(Bmat, df_model = sum(Bmat != 0), residual = NA_real_,
                   iterations = NA_real_) {
      z <- length(bic) + 1L
      report_fit(Bmat)
      bv <- bic_from_Bmat(gram, Bmat, df_model)
      bic[z] <<- bv$bic; gcv[z] <<- bv$gcv
      df[z] <<- bv$df; nnz[z] <<- sum(Bmat != 0)
      kkt[z] <<- residual; iter[z] <<- iterations
      if (is.finite(bv$bic) && bv$bic < best_bic) {
        best_bic <<- bv$bic; best <<- Bmat; pos <<- z
      }
      if (is.finite(bv$gcv) && bv$gcv < best_gcv) {
        best_gcv <<- bv$gcv; best_g <<- Bmat; pos_g <<- z
      }
      trk$add(Bmat)
      rb <- trk$get()$bic
      if (rb < ref_bic) { ref_bic <<- rb; ref_pos <<- z }
      invisible(NULL)
    },
    get = function() {
      ref <- trk$get()
      list(Bmat = best, index = pos, bic = best_bic, bic_path = bic,
           Bmat_gcv = best_g, index_gcv = pos_g, gcv_path = gcv,
           df_path = df, nnz_path = nnz, kkt_path = kkt, iter_path = iter,
           Bmat_refit = ref$Bmat, refit_bic = ref$bic, refit_index = ref_pos)
    }
  )
}

## ---------------------------------------------------------------------------
## l1-penalized estimators
## ---------------------------------------------------------------------------

## One glmnet path without intercept and without standardization.  glmnet 5
## takes the convergence settings through `control`; earlier versions take them
## as arguments.
glmnet_l1 <- function(x, y, lambda, pf, thresh, maxit = 1e7) {
  ## the covariance updates pay off only when there are few predictors
  type <- if (ncol(x) < nrow(x) / 2) "covariance" else "naive"
  if ("control" %in% names(formals(glmnet::glmnet))) {
    glmnet::glmnet(x, y, alpha = 1, lambda = lambda, penalty.factor = pf,
                   standardize = FALSE, intercept = FALSE,
                   type.gaussian = type,
                   control = list(thresh = thresh, maxit = maxit))
  } else {
    glmnet::glmnet(x, y, alpha = 1, lambda = lambda, penalty.factor = pf,
                   standardize = FALSE, intercept = FALSE,
                   type.gaussian = type, thresh = thresh, maxit = maxit)
  }
}

## Solution path, equation by equation, of
##   min_B (1/T) ||Y - X B'||_F^2 + lambda sum_{k,l} pf_kl |B_kl|
## with B_kl = 0 where `keep` is FALSE.  Two solvers give the same solution:
## glmnet, and the exact active-set method cd_quadratic() of R/solvers.R applied
## to the normal equations of each response coordinate.
##
## Two conventions of glmnet have to be undone for a value of `path` to be the
## same penalty in every equation.  Its loss is 1 / (2T) times the residual sum
## of squares, so the penalty is halved; and it rescales the penalty factors of
## each call to average one, which is compensated by multiplying the path by
## their mean.
##
## The path ends at the first model with more than T q / 2 nonzero coefficients in
## all equations together.  Such a model can be neither selected nor refitted, but
## the computation of the dense models would take most of the time when mp exceeds
## T.  It is assumed that the later models are not sparser again, which can fail
## only in very small problems.  If an equation has more than T / 2 predictors,
## the path is computed in sections: the first `first` penalties, and then five at
## a time.
##
## Returns the list `coefs` with one matrix per penalty, `complete`, which is FALSE
## if glmnet reached its iteration limit and returned a shorter path, and
## `passes`, the number of glmnet passes over the data for all equations together
## (NA for the other solver).
l1_path <- function(st, gram, path, pf = NULL, keep = NULL,
                    solver = "glmnet", thresh = 1e-10, first = 15L) {
  qy <- ncol(gram$XtY); qx <- nrow(gram$XtY)
  admissible <- lapply(seq_len(qy), function(k) {
    if (is.null(keep)) seq_len(qx) else which(keep[k, ])
  })
  step <- seq_along(path)
  sections <- if (max(lengths(admissible)) <= gram$T / 2) list(step) else
    split(step, pmax(0, ceiling((step - first) / 5)))
  coefs <- list(); passes <- 0; complete <- TRUE
  for (now in sections) {
    part <- array(0, dim = c(qy, qx, length(now)))
    n_done <- length(now)
    for (k in seq_len(qy)) {
      A <- admissible[[k]]
      if (length(A) == 0L) next
      w <- if (is.null(pf)) rep(1, length(A)) else pf[k, A]
      ## glmnet needs at least two predictors
      if (solver == "cd" || length(A) == 1L) {
        G <- gram$XtX[A, A, drop = FALSE]
        b <- if (length(coefs) > 0L) coefs[[length(coefs)]][k, A] else
          numeric(length(A))
        for (z in seq_along(now)) {
          b <- cd_quadratic(G, gram$XtY[A, k], path[now[z]] * w, gram$T, b0 = b,
                            max_iter = 1000, tol = 1e-8)
          part[k, A, z] <- b
        }
        next
      }
      fit <- glmnet_l1(st$X[, A, drop = FALSE], st$Y[, k],
                       lambda = path[now] / 2 * mean(w), pf = w, thresh = thresh)
      cf <- as.matrix(fit$beta)
      ## `cf` is (|A| x nc), which is exactly the shape of the target slice.
      ## Transposing it here would still satisfy R's length check and would be
      ## filled in column-major order, silently permuting every coefficient.
      nc <- ncol(cf)
      part[k, A, seq_len(nc)] <- cf
      ## When glmnet reaches its iteration limit at the k-th penalty, `jerr` is
      ## -k and the path is shorter.  For k = 1 it returns a column of zeros,
      ## which is not a solution.
      if (fit$jerr < 0) nc <- min(nc, -fit$jerr - 1L)
      n_done <- min(n_done, nc)
      passes <- passes + fit$npasses
    }
    part <- lapply(seq_len(n_done), function(z) matrix(part[, , z], qy))
    dense <- which(vapply(part, function(B) sum(B != 0), 1) > gram$T * qy / 2)
    coefs <- c(coefs, if (length(dense) > 0L) part[seq_len(dense[1])] else part)
    if (n_done < length(now)) complete <- FALSE
    if (length(dense) > 0L || !complete) break
  }
  list(coefs = coefs, complete = complete,
       passes = if (solver == "cd") NA_real_ else passes)
}

## Largest violation of the stationarity conditions of the joint problem solved
## by l1_path(), relative to the penalty of the coefficient concerned.  With g
## the gradient of the loss the conditions are
##   g + lambda pf sign(b) = 0  where b != 0,   |g| <= lambda pf  where b = 0.
l1_kkt <- function(gram, Bmat, lambda, pf = NULL, keep = NULL) {
  G <- 2 * (Bmat %*% gram$XtX - t(gram$XtY)) / gram$T
  pen <- if (is.null(pf)) matrix(lambda, nrow(G), ncol(G)) else lambda * pf
  on <- Bmat != 0
  v <- abs(G) - pen
  v[on] <- abs(G[on] + pen[on] * sign(Bmat[on]))
  v <- v / pen
  if (!is.null(keep)) v <- v[keep]
  max(v, 0)
}

## An l1 fit counts as converged when no stationarity condition of the joint
## problem is violated by more than two per cent of the penalty.
L1_KKT_TOL <- 0.02

## Common body of the four Lasso versions.
l1_fit <- function(X_list, method, nlambda, lambda_min_ratio, pf = NULL,
                   keep = NULL, lag = 1L, solver = "glmnet", thresh = 1e-10) {
  design <- make_design(X_list, lag)
  st <- stack_design(design)
  gram <- precompute_grams(design)
  if (!is.null(keep)) stopifnot(identical(dim(keep), rev(dim(gram$XtY))))
  if (!is.null(pf)) {
    stopifnot(identical(dim(pf), rev(dim(gram$XtY))),
              all(if (is.null(keep)) pf > 0 else pf[keep] > 0))
  }
  ## the zero matrix is the solution as soon as lambda pf_kl exceeds the
  ## gradient of the loss at zero for every admissible coefficient
  score <- 2 * abs(t(gram$XtY)) / gram$T
  if (!is.null(pf)) score <- score / pf
  if (!is.null(keep)) score <- score[keep]
  ## the small factor keeps rounding from admitting a coefficient of order
  ## 1e-16 at the first value of the path
  lam_max <- max(score, .Machine$double.eps) * (1 + 1e-8)
  path <- lam_max * exp(seq(0, log(lambda_min_ratio), length.out = nlambda))
  sol <- l1_path(st, gram, path, pf, keep, solver, thresh)
  path <- path[seq_along(sol$coefs)]
  if (!sol$complete) {
    warning("glmnet stopped early; only the first ", length(path),
            " penalties of the path are used")
  }
  col <- path_collector(gram)
  for (z in seq_along(path)) {
    col$add(sol$coefs[[z]],
            residual = l1_kkt(gram, sol$coefs[[z]], path[z], pf, keep))
  }
  out <- col$get()
  ok <- out$kkt_path <= L1_KKT_TOL
  structure(c(out[c("Bmat", "index", "bic", "bic_path", "Bmat_gcv", "index_gcv",
                    "gcv_path", "df_path", "nnz_path", "kkt_path", "Bmat_refit",
                    "refit_bic", "refit_index")],
              list(lambda = path[out$index], path = path,
                   converged = ok[out$index],
                   n_converged = sum(ok), n_path = length(path),
                   iterations = sol$passes, lag = as.integer(lag),
                   method = method)),
            class = "varfit")
}

#' Lasso VAR (Basu and Michailidis, 2015)
#'
#' The `l1`-penalized least-squares estimator of the full transition matrix,
#' `min_B (1/T) ||Y - X B'||_F^2 + lambda sum_kl |B_kl|`, fitted equation by
#' equation on a common penalty path and selected by the system BIC.  This
#' method does **not** receive the spatial graph; it is the generic sparse-VAR
#' benchmark.
#'
#' The path ends at the first model with more than `T q / 2` nonzero
#' coefficients, `q = mp`.  Such models, and the denser ones that follow, can be
#' neither selected nor refitted.
#'
#' The equations are solved by `glmnet` with a convergence threshold of 1e-10.
#' At its default of 1e-7 the stationarity conditions at the small end of the
#' path are violated by up to a third of the penalty in designs A.1 and A.4 of
#' the simulation study.  At 1e-10 the largest violation in designs A.1, A.4,
#' A.5 and D.1 is below two per cent, and below 1e-3 at the penalties that the
#' BIC selects.  The violation for the joint problem is returned for every point
#' of the path.
#'
#' @param X_list length-`m` list of `n x p` observation matrices.
#' @param nlambda number of penalty values.
#' @param lambda_min_ratio smallest penalty as a fraction of the largest.
#' @param penalty_factor optional matrix of positive per-coefficient penalty
#'   multipliers, `mp x (m lag p)`; entry `(k, l)` multiplies the penalty on the
#'   coefficient of predictor `l` in equation `k`.
#' @param exclude optional logical matrix of the same shape; `TRUE` forces the
#'   corresponding coefficient to zero.
#' @param lag order of the autoregression.  For `lag > 1` the coefficient
#'   matrix is `mp x (m lag p)`, with the columns ordered by lag, then
#'   variable, then location.
#' @param thresh convergence threshold of `glmnet`.
#' @return a list of class `"varfit"` with the selected `Bmat`, its `lambda`,
#'   `index` and `bic`; the model with the smallest GCV criterion (`Bmat_gcv`,
#'   `index_gcv`); the path (`path`, `bic_path`, `gcv_path`, `df_path`,
#'   `nnz_path`, and in `kkt_path` the largest relative violation of the
#'   stationarity conditions); the BIC-best least-squares refit (`Bmat_refit`,
#'   `refit_bic`, `refit_index`); `converged`, `n_converged` out of `n_path`, and
#'   `iterations`, the number of `glmnet` passes over all equations.
#' @references Basu and Michailidis (2015), Annals of Statistics 43(4),
#'   1535-1567.
fit_lasso_var <- function(X_list, nlambda = 30, lambda_min_ratio = 1e-3,
                          penalty_factor = NULL, exclude = NULL, lag = 1,
                          thresh = 1e-10) {
  l1_fit(X_list, "lasso_var", nlambda, lambda_min_ratio, pf = penalty_factor,
         keep = if (is.null(exclude)) NULL else !exclude, lag = lag,
         thresh = thresh)
}

#' Spatially weighted Lasso VAR (Wang, Safikhani, Zhu and Matteson, 2023)
#'
#' A weighted `l1` estimator in which the penalty on the coefficient linking
#' locations `s'` and `s` increases with their distance.  Unlike the proposed
#' method, the spatial information enters only through the weights: there is no
#' hard restriction to an admissible graph and no factorization into a
#' cross-variable coefficient and a spatial pattern.
#'
#' The weights are those of equation (2.3) of the reference, in the version
#' `(1 + (l / L) d / d_max)^c` for the coefficients at lag `l` of `L` and two
#' locations with distance `d`.  The authors select the constant `c` from the
#' data together with the penalty, and so does this function.  The default
#' values of `c` are those of the reference and the value one.
#'
#' @param X_list length-`m` list of `n x p` observation matrices.
#' @param W `p x p` matrix with entries `1 + d / d_max`, as returned by
#'   [weights_distance()] with the constant one.  Another weight matrix with
#'   entries of at least one can be used in the same way.
#' @param lag order of the autoregression, see [fit_lasso_var()].
#' @param powers values of the constant `c`.
#' @param ... passed to [fit_lasso_var()].
#' @return an object of class `"varfit"` with the fields of [fit_lasso_var()]
#'   and the selected constant `power`, `power_gcv` and `refit_power` of the
#'   three estimates.  `path` is a data frame with one row per fit; the positions
#'   `index`, `index_gcv` and `refit_index` refer to the values of `lambda` for
#'   the selected constant.
#' @references Wang, Safikhani, Zhu and Matteson (2023), Statistica Sinica 33,
#'   1271-1294.
fit_weighted_lasso_var <- function(X_list, W, lag = 1,
                                   powers = c(0.5, 1, 5, 10, 15, 20, 25, 30),
                                   ...) {
  stopifnot(all(W >= 1), length(powers) > 0L)
  m <- length(X_list)
  ## the penalty on the coefficient of predictor (j, s') at lag l in equation
  ## (i, s) is W_l[s, s'], for every variable pair (i, j)
  by_lag <- lapply(seq_len(lag), function(l) {
    kronecker(matrix(1, m, m), 1 + (l / lag) * (W - 1))
  })
  W_all <- do.call(cbind, by_lag)
  ## of all fits only the best ones are kept
  out <- NULL; best <- c(bic = Inf, gcv = Inf, refit_bic = Inf)
  for (a in powers) {
    fit <- fit_lasso_var(X_list, penalty_factor = W_all^a, lag = lag, ...)
    n <- fit$n_path
    if (is.null(out)) {
      out <- fit
      out$path <- NULL
      for (x in c("bic_path", "gcv_path", "df_path", "nnz_path", "kkt_path")) {
        out[[x]] <- numeric(0)
      }
      out$n_converged <- out$n_path <- out$iterations <- 0
    }
    if (fit$bic < best[["bic"]]) {
      best[["bic"]] <- fit$bic
      out[c("Bmat", "index", "bic", "lambda", "converged")] <-
        fit[c("Bmat", "index", "bic", "lambda", "converged")]
      out$power <- a
    }
    gcv <- min(fit$gcv_path)
    if (gcv < best[["gcv"]]) {
      best[["gcv"]] <- gcv
      out[c("Bmat_gcv", "index_gcv")] <- fit[c("Bmat_gcv", "index_gcv")]
      out$power_gcv <- a
    }
    if (fit$refit_bic < best[["refit_bic"]]) {
      best[["refit_bic"]] <- fit$refit_bic
      out[c("Bmat_refit", "refit_bic", "refit_index")] <-
        fit[c("Bmat_refit", "refit_bic", "refit_index")]
      out$refit_power <- a
    }
    for (x in c("bic_path", "gcv_path", "df_path", "nnz_path", "kkt_path")) {
      out[[x]] <- c(out[[x]], fit[[x]])
    }
    out$path <- rbind(out$path, data.frame(power = a, lambda = fit$path,
                                           index = seq_len(n)))
    for (x in c("n_converged", "n_path", "iterations")) {
      out[[x]] <- out[[x]] + fit[[x]]
    }
  }
  out$method <- "weighted_lasso_var"
  out
}

#' Graph-restricted Lasso VAR (Schweinberger, Babkin and Ensor, 2017)
#'
#' The `l1`-penalized estimator restricted to a pre-specified set of admissible
#' spatial pairs: coefficients linking locations that are not joined in the
#' spatial graph are forced to zero, and an unweighted `l1` penalty is applied
#' to the remainder.  It receives exactly the same graph as the proposed
#' method.
#'
#' The problem separates into one weighted Lasso per response variable and
#' location, in the `m |N(s)|` coefficients of the admissible predictors.
#' These are solved by `glmnet` or by the active-set method that the proposed
#' estimator uses.  The two agree up to their tolerances.
#'
#' @param X_list length-`m` list of `n x p` observation matrices.
#' @param Omega `p x p` 0/1 admissible-edge indicator, applied at every lag.
#' @param W optional `p x p` weight matrix; the default of all ones gives the
#'   unweighted restricted estimator.
#' @param n_mu number of penalty values.
#' @param mu_min_ratio smallest penalty as a fraction of the largest.
#' @param lag order of the autoregression, see [fit_lasso_var()].
#' @param solver `"glmnet"` (default) or `"cd"`, the active-set method of
#'   [theta_update()] on the normal equations of each response coordinate.
#' @param thresh convergence threshold of `glmnet`.
#' @return an object of class `"varfit"` with the fields of [fit_lasso_var()].
#' @references Schweinberger, Babkin and Ensor (2017), Journal of Computational
#'   and Graphical Statistics 26(3), 610-622.
fit_graph_lasso_var <- function(X_list, Omega, W = NULL, n_mu = 30,
                                mu_min_ratio = 1e-3, lag = 1,
                                solver = c("glmnet", "cd"), thresh = 1e-10) {
  solver <- match.arg(solver)
  ones <- matrix(1, length(X_list), length(X_list) * lag)
  l1_fit(X_list, "graph_lasso_var", n_mu, mu_min_ratio,
         pf = if (is.null(W)) NULL else kronecker(ones, W),
         keep = kronecker(ones, Omega) != 0, lag = lag, solver = solver,
         thresh = thresh)
}

#' Graph-restricted *weighted* Lasso VAR
#'
#' As [fit_graph_lasso_var()] but with the spatial weight matrix of the
#' proposed method.  It uses the same graph and the same weights, but it does not
#' factorize the blocks into a coefficient of the variable pair and a spatial
#' pattern.  With the penalty selected by generalized cross-validation it is the
#' initial value of the proposed method, see [init_convex()].
#'
#' @param X_list,Omega,W,n_mu,mu_min_ratio,lag as in [fit_graph_lasso_var()].
#' @param ... passed to [fit_graph_lasso_var()].
#' @return an object of class `"varfit"` with the fields of [fit_lasso_var()].
fit_graph_weighted_lasso_var <- function(X_list, Omega, W, n_mu = 30,
                                         mu_min_ratio = 1e-3, lag = 1, ...) {
  out <- fit_graph_lasso_var(X_list, Omega, W, n_mu, mu_min_ratio, lag, ...)
  out$method <- "graph_weighted_lasso_var"
  out
}

## ---------------------------------------------------------------------------
## Ridge and the oracle
## ---------------------------------------------------------------------------

#' Ridge VAR
#'
#' Least squares with a squared `l2` penalty,
#' `min_B (1/T) ||Y - X B'||_F^2 + lambda ||B||_F^2`, with `lambda` chosen by
#' generalized cross-validation.  The degrees of freedom are the trace of the
#' matrix that maps `Y` to the fitted values, that is, `m p` times the sum of
#' `v / (v + lambda)` over the eigenvalues `v` of `X'X / T`.  The estimator is
#' dense, so its support is not evaluated in the tables.
#'
#' The penalties are log-spaced from 10 times to 1e-4 times the largest
#' eigenvalue of `X'X / T`, that is, from nearly complete shrinkage to nearly
#' none.  A grid that starts at a multiple of `max |X'Y| / T`, as for the Lasso,
#' can start too low: in designs with weak dependence or few observations the
#' minimizer of the criterion is larger.
#'
#' @param X_list length-`m` list of `n x p` observation matrices.
#' @param nlambda grid size.
#' @return an object of class `"varfit"` with `Bmat`, `lambda`, `index`, `gcv`
#'   and the path (`path`, `gcv_path`).  `converged` is `NA`: the solution is
#'   available in closed form.
fit_ridge_var <- function(X_list, nlambda = 30) {
  gram <- precompute_grams(make_design(X_list))
  Tn <- gram$T; d <- gram$m * gram$p; n_eff <- Tn * d
  ## one eigendecomposition of X'X / T serves the whole path: in its basis the
  ## coefficients of every equation are C / (ev + lambda)
  e <- eigen(gram$XtX / Tn, symmetric = TRUE)
  ev <- pmax(e$values, 0)
  C <- crossprod(gram$XtY, e$vectors) / Tn            # equations x eigenvectors
  path <- max(ev[1L], .Machine$double.eps) *
    exp(seq(log(10), log(1e-4), length.out = nlambda))
  gcv <- vapply(path, function(lam) {
    K <- C * rep(1 / (ev + lam), each = d)
    rss <- sum(gram$YtY_diag) - 2 * Tn * sum(K * C) +
      Tn * sum(K^2 * rep(ev, each = d))
    ## effective degrees of freedom, the same for each of the d equations
    edf <- d * sum(ev / (ev + lam))
    ## The BIC cannot be used here.  If mp > T, the fit interpolates as lam -> 0,
    ## so that n_eff * log(RSS / n_eff) tends to minus infinity, while
    ## edf * log(T) stays below n_eff * log(T).  In the same limit RSS and
    ## (1 - edf / n_eff)^2 both vanish like lam^2, so that the criterion of
    ## generalized cross-validation tends to a finite positive value.
    if (edf >= n_eff) Inf else (rss / n_eff) / (1 - edf / n_eff)^2
  }, numeric(1))
  z <- which.min(gcv)
  estimate <- function(lam) tcrossprod(C * rep(1 / (ev + lam), each = d), e$vectors)
  if (!is.null(getOption("stVAR.on_fit"))) {
    for (lam in path) report_fit(estimate(lam))
  }
  Bmat <- estimate(path[z])
  structure(list(Bmat = Bmat, lambda = path[z], index = z, gcv = gcv[z],
                 path = path, gcv_path = gcv, converged = NA,
                 method = "ridge"), class = "varfit")
}

#' Oracle least squares on the true support
#'
#' Regresses each response coordinate on only the predictors that are truly
#' active, which gives a reference value for the methods that have to select
#' the support.  It is not a strict bound: shrinkage, or a model with fewer
#' parameters than nonzero coefficients, can have a smaller error.  When an
#' equation has at least as many active predictors as time points the normal
#' equations are singular or the fit interpolates, and a small ridge term
#' (`1e-6` times the mean diagonal of the Gram matrix) is added; the number of
#' such equations is returned in `n_singular`.
#'
#' @param X_list length-`m` list of `n x p` observation matrices.
#' @param B_true the true transition matrix, `mp x (m lag p)`.
#' @param lag order of the autoregression, see [fit_lasso_var()].
#' @return an object of class `"varfit"`, with `n_singular`; `converged` is
#'   `NA`, since the solution is available in closed form.
fit_oracle_ls <- function(X_list, B_true, lag = 1) {
  design <- make_design(X_list, lag)
  gram <- precompute_grams(design)
  Tn <- design$T
  stopifnot(nrow(B_true) == ncol(gram$XtY), ncol(B_true) == nrow(gram$XtY))
  Bhat <- matrix(0, nrow(B_true), ncol(B_true))
  n_sing <- 0L
  ridge_base <- 1e-6 * mean(diag(gram$XtX))
  for (k in seq_len(nrow(B_true))) {
    act <- which(B_true[k, ] != 0)
    if (length(act) == 0L) next
    G <- gram$XtX[act, act, drop = FALSE]
    cvec <- gram$XtY[act, k]
    sol <- tryCatch(solve(G, cvec), error = function(e) NULL)
    if (is.null(sol) || length(act) >= Tn) {
      n_sing <- n_sing + 1L
      sol <- solve(G + ridge_base * diag(length(act)), cvec)
    }
    Bhat[k, act] <- sol
  }
  structure(list(Bmat = Bhat, n_singular = n_sing, converged = NA,
                 lag = as.integer(lag), method = "oracle_ls"),
            class = "varfit")
}

## ---------------------------------------------------------------------------
## Group Lasso and sparse group Lasso
## ---------------------------------------------------------------------------
## Both estimators solve
##   min_B (1/T) ||Y - X B'||_F^2 + lam1 ||B||_1 + lam2 sum_ij ||B_ij||_F
## over supp(B_ij) contained in Omega, the group Lasso with lam1 = 0.  The
## problem separates over the response variables i.  For each of them the
## blocks B_i1, ..., B_im are visited in turn.  A visit replaces the loss by
## its quadratic majorizer in that block, which has the exact minimizer
##   soft-threshold at lam1 / h, then multiply by (1 - lam2 / (h ||.||_F))_+ ,
## where h bounds the curvature of the loss in the block.  A block that is not
## needed is therefore set to zero exactly and not merely to a small value.
## The cycles run over an active set of blocks.  Once the optimality
## conditions hold there they are checked for all m blocks, and the blocks that
## violate them are added.

## Sums of the entries of every p x p block, as an m x m matrix.
block_sums <- function(M, m, p) {
  g <- rep(seq_len(m), each = p)
  unname(t(rowsum(t(rowsum(M, g, reorder = FALSE)), g, reorder = FALSE)))
}

## Quantities that do not depend on the penalties.  XX and YX are scaled so
## that the gradient of the loss is B XX - YX.
sgl_setup <- function(gram, Omega = NULL) {
  m <- gram$m; p <- gram$p
  mask <- if (is.null(Omega)) matrix(1, p, p) else (Omega != 0) * 1
  XX <- 2 * gram$XtX / gram$T
  blk <- lapply(seq_len(m), function(j) ((j - 1) * p + 1):(j * p))
  ## The Hessian of the loss in block (i, j) is block diagonal over the rows s
  ## of the block, and row s involves only the predictors in N(s).  Its largest
  ## eigenvalue is therefore the largest one of these submatrices, which is
  ## smaller than that of the full p x p matrix when a graph is given.
  nbrs <- unique(lapply(seq_len(p), function(s) which(mask[s, ] != 0)))
  nbrs <- nbrs[lengths(nbrs) > 0L]
  curv <- vapply(blk, function(cj) {
    max(vapply(nbrs, function(ns) {
      max(eigen(XX[cj[ns], cj[ns], drop = FALSE], symmetric = TRUE,
                only.values = TRUE)$values)
    }, numeric(1)), .Machine$double.eps)
  }, numeric(1))
  list(XX = XX, YX = 2 * t(gram$XtY) / gram$T, mask = mask, p_g = sum(mask),
       curv = curv, blk = blk, m = m, p = p)
}

## Frobenius norm of the smallest subgradient of the objective in one block,
## given the block `b` and the gradient `g` of the loss.  It is zero exactly
## when the block satisfies its optimality condition.
sgl_residual <- function(b, g, lam1, lam2) {
  nb <- sqrt(sum(b^2))
  if (nb == 0) {
    if (lam1 > 0) g <- soft_threshold(g, lam1)
    return(max(0, sqrt(sum(g^2)) - lam2))
  }
  r <- g + lam2 * b / nb
  if (lam1 > 0) {
    on <- b != 0
    r[on] <- r[on] + lam1 * sign(b[on])
    r[!on] <- soft_threshold(r[!on], lam1)
  }
  sqrt(sum(r^2))
}

## Proximal operator of t1 ||.||_1 + t2 ||.||_F: soft-thresholding followed by
## shrinkage of the norm (Simon et al., 2013).
sgl_prox <- function(v, t1, t2) {
  if (t1 > 0) v <- soft_threshold(v, t1)
  nv <- sqrt(sum(v^2))
  if (nv > t2) v * (1 - t2 / nv) else 0 * v
}

## Extrapolation of a cyclic iteration from its last iterates, the columns of
## H: the combination with weights summing to one for which the differences of
## successive iterates have the smallest norm (Anderson acceleration, see
## Bertrand and Massias, 2021).  NULL if the weights are not determined.
sgl_extrapolate <- function(H) {
  k <- ncol(H) - 1L
  U <- H[, -1L, drop = FALSE] - H[, -(k + 1L), drop = FALSE]
  M <- crossprod(U)
  z <- tryCatch(solve(M + 1e-10 * sum(diag(M)) * diag(k), rep(1, k)),
                error = function(e) NULL)
  if (is.null(z) || !all(is.finite(z)) || sum(z) == 0) return(NULL)
  H[, -1L, drop = FALSE] %*% (z / sum(z))
}

## Block coordinate descent from the starting value B.  Stops when the
## residual of every block is at most `tol` times lam1 sqrt(p_g) + lam2, the
## scale of the penalty of a block.  `inner` is the number of majorization
## steps per visit; they cost little, because only the gradient of the block
## itself has to be updated between them.  After every `depth` cycles the
## extrapolated point is taken if it lowers the objective.  This matters at the
## small end of the path, where the plain iteration needs hundreds of cycles
## when mp is close to T.  The last cycle is never extrapolated, so the zeros
## produced by the proximal step are exact in the returned value.
sgl_solve <- function(su, lam1, lam2, B, tol = 1e-4, max_cycles = 5000L,
                      inner = 5L, depth = 5L) {
  m <- su$m; p <- su$p
  unit <- lam1 * sqrt(su$p_g) + lam2
  worst_kkt <- 0; cycles <- 0L
  for (i in seq_len(m)) {
    ri <- su$blk[[i]]
    Yi <- su$YX[ri, , drop = FALSE]
    Bi <- B[ri, , drop = FALSE]
    active <- which(vapply(su$blk, function(cj) any(Bi[, cj] != 0), logical(1)))
    n_cyc <- 0L
    repeat {
      G <- -Yi
      if (length(active) > 0L) {
        ca <- unlist(su$blk[active])
        Xa <- su$XX[ca, ca, drop = FALSE]
        Ya <- Yi[, ca, drop = FALSE]
        Ba <- Bi[, ca, drop = FALSE]
        Ga <- Ba %*% Xa - Ya
        ## objective up to a constant, for B with gradient G of the loss
        group <- rep(seq_along(active), each = p)
        value <- function(B, G) {
          0.5 * sum(B * (G - Ya)) + lam1 * sum(abs(B)) +
            lam2 * sum(sqrt(rowsum(colSums(B^2), group, reorder = FALSE)))
        }
        H <- matrix(0, length(Ba), depth + 1L)
        H[, 1L] <- Ba; nh <- 1L
        repeat {
          n_cyc <- n_cyc + 1L
          worst <- 0
          for (l in seq_along(active)) {
            cl <- su$blk[[l]]; h <- su$curv[active[l]]
            b0 <- Ba[, cl, drop = FALSE]
            g <- Ga[, cl, drop = FALSE] * su$mask
            worst <- max(worst, sgl_residual(b0, g, lam1, lam2))
            b <- b0
            for (r in seq_len(inner)) {
              bn <- sgl_prox(b - g / h, lam1 / h, lam2 / h)
              if (r < inner) {
                g <- g + ((bn - b) %*% Xa[cl, cl, drop = FALSE]) * su$mask
              }
              b <- bn
            }
            D <- b - b0
            if (any(D != 0)) {
              Ba[, cl] <- b
              Ga <- Ga + D %*% Xa[cl, , drop = FALSE]
            }
          }
          if (worst <= tol * unit || n_cyc >= max_cycles) break
          nh <- nh + 1L; H[, nh] <- Ba
          if (nh == depth + 1L) {
            Be <- sgl_extrapolate(H)
            if (!is.null(Be)) {
              Be <- matrix(Be, p)
              Ge <- Be %*% Xa - Ya
              if (value(Be, Ge) < value(Ba, Ga)) { Ba <- Be; Ga <- Ge }
            }
            H[, 1L] <- Ba; nh <- 1L
          }
        }
        Bi[, ca] <- Ba
        G <- Ba %*% su$XX[ca, , drop = FALSE] - Yi
      }
      res <- vapply(su$blk, function(cj) {
        sgl_residual(Bi[, cj, drop = FALSE], G[, cj, drop = FALSE] * su$mask,
                     lam1, lam2)
      }, numeric(1))
      bad <- which(res > tol * unit)
      if (length(bad) == 0L || n_cyc >= max_cycles) break
      active <- sort(union(active, bad))
    }
    B[ri, ] <- Bi
    worst_kkt <- max(worst_kkt, res / unit)
    cycles <- max(cycles, n_cyc)
  }
  list(B = B, kkt = worst_kkt, cycles = cycles)
}

## Divergence of the fitted values of a (sparse) group Lasso fit with respect
## to Y, the unbiased estimate of its degrees of freedom for Gaussian noise and
## a fixed design (Vaiter et al., 2017).  For one response variable it is the
## trace of
##   (G + lam2 K)^-1 G
## over the nonzero coefficients, where G is the Hessian of the loss and K that
## of the block norms.  G is block diagonal over the p equations, and K is
## diag(1 / ||b_g||) minus the term b_g b_g' / ||b_g||^3 of rank one for every
## active block g.  One linear system per equation and one of the size of the
## number of active blocks are therefore sufficient.  Equations with the same
## nonzero positions have the same system; without a graph and an l1 penalty
## these are all equations of a variable.  With lam2 = 0 the result is the number
## of nonzero coefficients.
sgl_df <- function(su, B, lam2) {
  if (lam2 == 0) return(sum(B != 0))
  m <- su$m; p <- su$p
  block <- rep(seq_len(m), each = p)
  total <- 0
  for (i in seq_len(m)) {
    Bi <- B[su$blk[[i]], , drop = FALSE]
    nb <- sqrt(as.vector(rowsum(colSums(Bi^2), block, reorder = FALSE)))
    act <- which(nb > 0)
    if (length(act) == 0L) next
    inner <- diag(length(act)); outer_part <- 0 * inner
    rows <- which(rowSums(Bi != 0) > 0)
    positions <- vapply(rows, function(s) paste(which(Bi[s, ] != 0), collapse = " "), "")
    for (same in split(rows, positions)) {
      a <- which(Bi[same[1L], ] != 0); g <- block[a]
      ## M = G + diag(d) without the rank-one terms, so M^-1 G = I - M^-1 diag(d)
      d <- lam2 / nb[g]
      M <- su$XX[a, a, drop = FALSE]
      diag(M) <- diag(M) + d
      Mi <- chol2inv(chol(M))
      total <- total + length(same) * (length(a) - sum(diag(Mi) * d))
      for (s in same) {
        U <- matrix(0, length(a), length(act))
        U[cbind(seq_along(a), match(g, act))] <- Bi[s, a] * sqrt(lam2 / nb[g]^3)
        V <- Mi %*% U
        inner <- inner - crossprod(U, V)
        outer_part <- outer_part + crossprod(V, U - d * V)
      }
    }
    ## contribution of the rank-one terms (Woodbury formula)
    total <- total + sum(diag(solve(inner, outer_part)))
  }
  total
}

#' Group Lasso VAR
#'
#' Penalizes the Frobenius norm of each `p x p` block,
#' `min_B (1/T) ||Y - X B'||_F^2 + lambda sum_ij ||B_ij||_F`,
#' so that a whole variable pair is switched on or off together.  This is the
#' group-structured benchmark of the sparse-VAR literature.  It captures the
#' block structure that the proposed `Gamma` encodes but not the pattern within
#' a block.  With `Omega` the blocks are restricted to the admissible spatial
#' pairs, which gives the method the same graph as the proposed estimator.  All
#' groups have the same number of coefficients, so no group weights are needed.
#'
#' Solved by block coordinate descent with an active set and warm starts along
#' the path, accelerated by extrapolation; a fit is accepted when its
#' optimality conditions hold for every block, active or not.  Blocks that are
#' not selected are exactly zero.
#'
#' The degrees of freedom are the unbiased estimate of Vaiter et al. (2017).
#' Because the penalty shrinks the coefficients of a block jointly, they are
#' much smaller than the number of nonzero coefficients.  Unlike the
#' approximation of Yuan and Lin (2006) they do not need the least-squares fit on
#' the active groups, which does not exist or is dominated by noise when an
#' equation has almost as many active coefficients as time points.
#'
#' The path ends at the first model with more than `T q / 2` degrees of freedom,
#' because such models are not selected.
#'
#' @param X_list length-`m` list of `n x p` observation matrices.
#' @param Omega optional `p x p` 0/1 admissible-edge indicator; `NULL` leaves
#'   the blocks unrestricted.
#' @param n_lambda number of penalty values.
#' @param lambda_min_ratio smallest penalty as a fraction of the largest.
#' @param tol tolerance on the optimality conditions, relative to the penalty.
#' @param max_cycles limit on the number of cycles over the active blocks.
#' @return an object of class `"varfit"` with the fields of [fit_lasso_var()];
#'   `iterations` is the number of cycles of the selected fit, and `n_path` the
#'   number of penalties that were used.
#' @references Yuan and Lin (2006), Journal of the Royal Statistical Society
#'   Series B 68(1), 49-67.
#'
#'   Vaiter, Deledalle, Fadili, Peyre and Dossal (2017), Annals of the Institute
#'   of Statistical Mathematics 69(4), 791-832.
#'
#'   Bertrand and Massias (2021), Proceedings of Machine Learning Research 130
#'   (AISTATS).
fit_group_lasso_var <- function(X_list, Omega = NULL, n_lambda = 30,
                                lambda_min_ratio = 1e-3, tol = 1e-4,
                                max_cycles = 5000) {
  gram <- precompute_grams(make_design(X_list))
  su <- sgl_setup(gram, Omega)
  full_mask <- kronecker(matrix(1, su$m, su$m), su$mask)
  ## at zero the gradient of block (i, j) is minus the block of YX, so zero is
  ## optimal from the largest block norm upwards
  lam_max <- sqrt(max(block_sums((su$YX * full_mask)^2, su$m, su$p))) *
    (1 + 1e-8)
  path <- max(lam_max, .Machine$double.eps) *
    exp(seq(0, log(lambda_min_ratio), length.out = n_lambda))
  col <- path_collector(gram)
  B <- matrix(0, su$m * su$p, su$m * su$p)
  for (lam in path) {
    fit <- sgl_solve(su, 0, lam, B, tol, max_cycles)
    B <- fit$B
    df <- sgl_df(su, B, lam)
    col$add(B, df, fit$kkt, fit$cycles)
    if (df > gram$T * nrow(B) / 2) break
  }
  out <- col$get()
  path <- path[seq_along(out$bic_path)]
  ok <- out$kkt_path <= tol
  structure(c(out[c("Bmat", "index", "bic", "bic_path", "Bmat_gcv", "index_gcv",
                    "gcv_path", "df_path", "nnz_path", "kkt_path", "Bmat_refit",
                    "refit_bic", "refit_index")],
              list(lambda = path[out$index], path = path,
                   converged = ok[out$index], n_converged = sum(ok),
                   n_path = length(path),
                   iterations = out$iter_path[out$index],
                   method = "group_lasso_var")),
            class = "varfit")
}

## Smallest lambda for which the sparse group Lasso gives the zero matrix: the
## root of the decreasing function
##   max_ij ||soft(YX_ij, alpha lambda)||_F - (1 - alpha) sqrt(p_g) lambda.
sgl_lambda_max <- function(su, alpha) {
  G <- abs(su$YX * kronecker(matrix(1, su$m, su$m), su$mask))
  excess <- function(lam) {
    sqrt(max(block_sums(soft_threshold(G, alpha * lam)^2, su$m, su$p))) -
      (1 - alpha) * sqrt(su$p_g) * lam
  }
  if (max(G) == 0) return(.Machine$double.eps)
  if (alpha == 1) return(max(G))
  if (alpha == 0) return(excess(0) / sqrt(su$p_g))
  lo <- 0; hi <- max(G) / alpha
  while (hi - lo > 1e-10 * hi) {
    mid <- (lo + hi) / 2
    if (excess(mid) > 0) lo <- mid else hi <- mid
  }
  hi
}

#' Sparse group Lasso VAR
#'
#' Combines the block penalty of [fit_group_lasso_var()] with an entrywise
#' `l1` penalty,
#' `min_B (1/T) ||Y - X B'||_F^2 +
#' lambda { (1 - alpha) sqrt(p_g) sum_ij ||B_ij||_F + alpha ||B||_1 }`,
#' and so selects variable pairs as well as spatial links within a pair, the
#' two kinds of sparsity that the proposed estimator targets.  `p_g` is the
#' number of admissible coefficients of a block.  `alpha = 1` is the Lasso and
#' `alpha = 0` the group Lasso with penalty `lambda sqrt(p_g)`.
#'
#' Solved like the group Lasso, with the proximal operator of the combined
#' penalty.  The pair `(alpha, lambda)` is chosen by the BIC.  Its degrees of
#' freedom are the unbiased estimate of Vaiter et al. (2017), or with
#' `df = "nonzero"` the number of nonzero coefficients.  The latter ignores that
#' the block penalty shrinks the coefficients jointly.  It counts too many
#' degrees of freedom unless `alpha` is close to one, and with weak signals the
#' BIC can then prefer the zero matrix to every other model.
#'
#' For each `alpha` the path ends at the first model with more than `T q / 2`
#' degrees of freedom, as in [fit_group_lasso_var()].
#'
#' @param X_list,Omega,lambda_min_ratio,tol,max_cycles as in
#'   [fit_group_lasso_var()].
#' @param alphas values of the mixing parameter, in `[0, 1]`.
#' @param n_lambda number of values of `lambda` for each `alpha`.
#' @param df degrees of freedom in the BIC: `"divergence"` or `"nonzero"`.
#' @return an object of class `"varfit"` with the fields of
#'   [fit_group_lasso_var()] and the selected `alpha`.  `path` is a data frame
#'   with one row per fit; `index` is the position of the selected `lambda`
#'   among the values for the selected `alpha`.
#' @references Simon, Friedman, Hastie and Tibshirani (2013), Journal of
#'   Computational and Graphical Statistics 22(2), 231-245.
#'
#'   Melnyk and Banerjee (2016), International Conference on Machine Learning,
#'   830-839.
#'
#'   Vaiter, Deledalle, Fadili, Peyre and Dossal (2017), Annals of the Institute
#'   of Statistical Mathematics 69(4), 791-832.
fit_sparse_group_lasso_var <- function(X_list, Omega = NULL,
                                       alphas = c(0.05, 0.25, 0.5, 0.75, 0.95),
                                       n_lambda = 20, lambda_min_ratio = 1e-3,
                                       tol = 1e-4, max_cycles = 5000,
                                       df = c("divergence", "nonzero")) {
  df <- match.arg(df)
  stopifnot(all(alphas >= 0), all(alphas <= 1))
  gram <- precompute_grams(make_design(X_list))
  su <- sgl_setup(gram, Omega)
  col <- path_collector(gram)
  path <- NULL
  for (al in alphas) {
    grid <- sgl_lambda_max(su, al) * (1 + 1e-8) *
      exp(seq(0, log(lambda_min_ratio), length.out = n_lambda))
    B <- matrix(0, su$m * su$p, su$m * su$p)
    for (z in seq_along(grid)) {
      lam2 <- (1 - al) * sqrt(su$p_g) * grid[z]
      fit <- sgl_solve(su, al * grid[z], lam2, B, tol, max_cycles)
      B <- fit$B
      df_model <- if (df == "nonzero") sum(B != 0) else sgl_df(su, B, lam2)
      col$add(B, df_model, fit$kkt, fit$cycles)
      path <- rbind(path, data.frame(alpha = al, lambda = grid[z], index = z))
      if (df_model > gram$T * nrow(B) / 2) break
    }
  }
  out <- col$get()
  z <- out$index
  ok <- out$kkt_path <= tol
  structure(c(out[c("Bmat", "bic", "bic_path", "Bmat_gcv", "gcv_path",
                    "df_path", "nnz_path", "kkt_path", "Bmat_refit",
                    "refit_bic")],
              list(alpha = path$alpha[z], lambda = path$lambda[z],
                   index = path$index[z],
                   index_gcv = path$index[out$index_gcv],
                   alpha_gcv = path$alpha[out$index_gcv],
                   refit_index = path$index[out$refit_index],
                   refit_alpha = path$alpha[out$refit_index], path = path,
                   converged = ok[z], n_converged = sum(ok),
                   n_path = nrow(path), iterations = out$iter_path[z],
                   method = "sparse_group_lasso_var")),
            class = "varfit")
}

## ---------------------------------------------------------------------------
## Low rank plus sparse
## ---------------------------------------------------------------------------
## Solver for
##   min_{L,S} 0.5 ||Y - X (L + S)'||_F^2 + lambda_L ||L||_* + lambda_S ||S||_1
## subject to max |L| <= alpha_L.  It is a proximal gradient method in (L, S)
## with Nesterov extrapolation, restarted whenever the last step points against
## the extrapolation (O'Donoghue and Candes, 2015).  The gradient is the same in
## L and in S, and its Lipschitz constant in the pair is 2 lambda_max(X'X).

## Entrywise projection onto [-a, a].  Z - clip_abs(Z, a) is the soft-thresholding
## of Z at a, and faster for large matrices than soft_threshold().
clip_abs <- function(Z, a) pmin(pmax(Z, -a), a)

## Singular value thresholding, U diag((d - tau)_+) V', of a square matrix.
## `V` holds approximate leading right singular vectors, normally those of the
## previous call.  One step of subspace iteration then replaces the full
## decomposition.  Its result is used only if the smallest singular value found
## lies below `tau`, so that the subspace reaches into the part of the spectrum
## that is discarded; otherwise, and when the subspace would exceed a quarter
## of the dimension, the full decomposition is computed from Z'Z.
lrs_svt <- function(Z, tau, V = NULL, buffer = 10L) {
  q <- ncol(Z)
  if (!is.null(V) && ncol(V) < q / 4) {
    ## K = Q'Z, where W = Z V = Q R and Q has orthonormal columns
    W <- Z %*% V
    R <- tryCatch(chol(crossprod(W)), error = function(e) NULL)
    if (!is.null(R)) {
      K <- backsolve(R, crossprod(W, Z), transpose = TRUE)
      e <- eigen(tcrossprod(K), symmetric = TRUE)
      d <- sqrt(pmax(e$values, 0))
      if (d[length(d)] <= tau) {
        vec <- crossprod(K, e$vectors) *
          rep(1 / pmax(d, .Machine$double.xmin), each = q)
        return(lrs_svt_out(Z, d, vec, tau, buffer))
      }
    }
  }
  e <- eigen(crossprod(Z), symmetric = TRUE)
  lrs_svt_out(Z, sqrt(pmax(e$values, 0)), e$vectors, tau, buffer)
}

lrs_svt_out <- function(Z, d, vec, tau, buffer) {
  r <- sum(d > tau); a <- seq_len(r); q <- ncol(Z)
  Vr <- vec[, a, drop = FALSE]
  L <- if (r > 0L) {
    ## Z v_k = d_k u_k, so the k-th term is (1 - tau / d_k) Z v_k v_k'
    (Z %*% Vr) %*% ((1 - tau / d[a]) * t(Vr))
  } else matrix(0, q, q)
  list(L = L, rank = r, nuclear = sum(d[a] - tau),
       V = vec[, seq_len(min(ncol(vec), r + buffer)), drop = FALSE])
}

## Proximal operator of tau ||.||_* plus the constraint |L_kl| <= alpha.
## Clipping the thresholded matrix is not this operator once the constraint
## binds.  The multiplier N of the constraint satisfies
##   L = svt(Z - N),   N = (L + N) - clip(L + N),
## and is found by iterating the two equations, a gradient ascent with unit
## step on the dual of the strongly convex proximal problem.  `N` is NULL while
## the constraint is inactive, and is passed on as a warm start otherwise.
lrs_prox <- function(Z, tau, alpha, V = NULL, N = NULL, eps = 1e-8,
                     max_inner = 500L) {
  out <- lrs_svt(if (is.null(N)) Z else Z - N, tau, V)
  if (is.null(N)) {
    if (max(abs(range(out$L))) <= alpha) return(out)
    N <- 0
  }
  for (k in seq_len(max_inner)) {
    P <- out$L + N
    N_new <- P - clip_abs(P, alpha)
    change <- max(abs(range(N_new - N)))
    N <- N_new
    if (change <= eps) break
    out <- lrs_svt(Z - N, tau, if (is.null(V)) NULL else out$V)
  }
  if (any(N != 0)) out$N <- N
  out
}

## One fit from the starting value `start`, a list with L and S and optionally
## the subspace V and the multiplier N.  `A` and `C` are X'X and Y'X times
## `step`, the reciprocal of the Lipschitz constant.  Every `check` iterations
## the relative change of the last step is examined.  When it is small, a
## proximal step with a full decomposition is taken from the current point, and
## the length of that step divided by step * lambda is the optimality residual.
## The fit is accepted only if the residual is at most `tol` in both components,
## so singular values missed by the subspace iteration would be noticed here.
lrs_solve <- function(A, C, step, lambda_S, lambda_L, alpha, start,
                      tol = 1e-3, max_iter = 2000L, check = 10L) {
  tS <- step * lambda_S; tL <- step * lambda_L
  L <- start$L; S <- start$S; V <- start$V; N <- start$N
  eps <- 0.1 * tol * tL
  H <- (L + S) %*% A
  theta <- 1; b <- 0; residual <- Inf
  for (it in seq_len(max_iter)) {
    G <- H - C
    if (b > 0) {
      ## the gradient is affine, so it can be extrapolated like L and S
      G <- G + b * dH
      YL <- L + b * dL; YS <- S + b * dS
    } else {
      YL <- L; YS <- S
    }
    W <- YS - G
    S_new <- W - clip_abs(W, tS)
    P <- lrs_prox(YL - G, tL, alpha, V, N, eps)
    V <- P$V; N <- P$N
    dL <- P$L - L; dS <- S_new - S
    against <- sum((YL - P$L) * dL) + sum((YS - S_new) * dS) > 0
    L <- P$L; S <- S_new; rank <- P$rank; nuclear <- P$nuclear
    H_new <- (L + S) %*% A
    dH <- H_new - H; H <- H_new
    if (against) {
      theta <- 1; b <- 0
    } else {
      theta_new <- (1 + sqrt(1 + 4 * theta^2)) / 2
      b <- (theta - 1) / theta_new
      theta <- theta_new
    }
    ## the residual of the last iterate is always computed, so that a fit that
    ## runs into the iteration limit reports how far it is from the optimum
    last <- it == max_iter
    if (it %% check != 0L && !last) next
    change <- sqrt(sum(dL^2) + sum(dS^2))
    if (change > 10 * tol * max(sqrt(sum(L^2) + sum(S^2)), 1e-10) && !last) next
    G <- H - C
    W <- S - G
    rS <- max(abs(S - W + clip_abs(W, tS))) / tS
    if (rS > tol && !last) next
    P <- lrs_prox(L - G, tL, alpha, NULL, N, eps)
    residual <- max(rS, sqrt(sum((L - P$L)^2)) / tL)
    if (residual <= tol) break
    V <- P$V
  }
  M <- L + S
  list(L = L, S = S, V = V, N = N, rank = rank, nuclear = nuclear,
       l1 = sum(abs(S)), fit = (0.5 * sum(M * H) - sum(M * C)) / step,
       residual = residual, iterations = it)
}

#' Low-rank plus sparse VAR (Basu, Li and Michailidis, 2019)
#'
#' Decomposes the transition matrix as `B = L + S` with `L` low rank and `S`
#' sparse, and minimizes
#' `0.5 ||Y - X (L + S)'||_F^2 + lambda_L ||L||_* + lambda_S ||S||_1`
#' subject to `max |L_kl| <= alpha_L`.
#'
#' The solver is an accelerated proximal gradient method with restarts and warm
#' starts.  The constraint enters the proximal operator exactly, and each fit
#' is accepted only after its optimality residual has been verified with a full
#' singular value decomposition.
#'
#' The path has two parts.
#'   * The pure Lasso, `L = 0`, for the `n_lambda_S` values of `lambda_S` that
#'     [fit_lasso_var()] uses, log-spaced from `max |X'Y|` down to
#'     `lambda_S_min_ratio` times it.  If the selected rank is zero, the estimate
#'     is therefore the Lasso.
#'   * The combinations of the values of `lambda_S` at the positions `index_S`
#'     with `n_lambda_L` values of `lambda_L`, log-spaced from the spectral norm
#'     of `X'Y` downwards.  A coarser grid of `lambda_S` in this part than for
#'     `L = 0` would favor `L = 0`, because the BIC changes a lot with
#'     `lambda_S`.  At the spectral norm itself `L` is zero, which repeats the
#'     pure Lasso, so the grid starts one step below.  It ends at a quarter of
#'     `sigma (||X||_F + sqrt(q) ||X||_2)`.  This expression without the factor
#'     one quarter bounds the expected spectral norm of `X'E` when `X` is fixed
#'     and the noise `E` has independent Gaussian entries with standard deviation
#'     `sigma`; `sigma` is taken from the pure Lasso fit with the smallest BIC.
#'     For the design F.2 of the simulation study smaller values are added, see
#'     simulations/longer_grids.R.
#'
#' The criteria use `r (2 q - r) + ||S||_0` degrees of freedom, with `r` the rank
#' of `L` and `q = m p`.  This is the number of parameters of the model.  It does
#' not take into account that the nuclear norm shrinks the singular values.
#'
#' Support recovery is reported for the sparse component `S`, which is the
#' object this method selects; the low-rank component is dense by construction,
#' so scoring the support of `B = L + S` would penalize the method for something
#' it does not claim.  Estimation error and forecasts use the full `B`.
#'
#' @param X_list length-`m` list of `n x p` observation matrices.
#' @param n_lambda_S,n_lambda_L grid sizes of the two penalties.
#' @param lambda_S_min_ratio smallest `lambda_S` as a fraction of the largest.
#' @param index_S positions of the values of `lambda_S` that are combined with
#'   the values of `lambda_L`; the default leaves out the five smallest values.
#'   Positions after the end of the path of the pure Lasso, see
#'   [fit_lasso_var()], are left out as well.
#' @param lambda_L_min smallest `lambda_L`; `NULL` for the noise level described
#'   above.
#' @param alpha_L bound on the entries of `L`; `Inf` removes the constraint.
#' @param tol tolerance on the optimality residual, relative to the penalties.
#' @param max_iter iteration limit per fit.
#' @return an object of class `"varfit"` with `Bmat`, `Bsupp` (equal to `S`),
#'   `L`, `S`, `rank`, `box_active` (whether the bound on `L` is attained),
#'   `lambda_S`, `lambda_L` (`Inf` for the pure Lasso), `index` (positions on
#'   the two grids, 0 for the pure Lasso), `bic`, `converged`, `iterations` (of
#'   the low-rank solver, 0 where the pure Lasso solution is optimal) and the
#'   table `path` with one row per fit.  `Bmat_gcv`, `Bsupp_gcv`, `rank_gcv` and
#'   `index_gcv` belong to the fit with the smallest GCV criterion.  `converged`
#'   applies `tol`, and for the
#'   pure Lasso the criterion of [fit_lasso_var()].  `Bmat_refit` and
#'   `refit_bic` give the BIC-best least-squares refit on the supports with
#'   `L = 0`; they are `NULL` when the selected rank is positive, since a refit
#'   of the sparse part alone would then drop the low-rank part.
#' @references Basu, Li and Michailidis (2019), IEEE Transactions on Signal
#'   Processing 67(5), 1207-1222; erratum ibid. 67(7), 1960.
#'
#'   O'Donoghue and Candes (2015), Foundations of Computational Mathematics
#'   15(3), 715-732.
fit_lowrank_sparse_var <- function(X_list, n_lambda_S = 30, n_lambda_L = 6,
                                   lambda_S_min_ratio = 1e-3,
                                   index_S = 1:25,
                                   lambda_L_min = NULL, alpha_L = 0.25,
                                   tol = 1e-3, max_iter = 2000) {
  design <- make_design(X_list)
  st <- stack_design(design)
  gram <- precompute_grams(design)
  q <- gram$m * gram$p; Tn <- gram$T
  A <- gram$XtX; C <- t(gram$XtY)
  op_norm <- function(M) svd(M, nu = 0, nv = 0)$d[1L]
  eig_max <- eigen(A, symmetric = TRUE, only.values = TRUE)$values[1L]
  step <- 1 / (2 * eig_max)

  ## ---- pure Lasso, L = 0 -------------------------------------------------
  grid_S <- max(abs(C)) * (1 + 1e-8) *
    exp(seq(0, log(lambda_S_min_ratio), length.out = n_lambda_S))
  ## 0.5 ||.||^2 + lambda_S ||.||_1 is T / 2 times the criterion of l1_path()
  ## with penalty 2 lambda_S / T
  sol <- l1_path(st, gram, 2 * grid_S / Tn)
  if (!sol$complete) {
    warning("glmnet stopped early; only the first ", length(sol$coefs),
            " values of lambda_S are used")
  }
  n_lambda_S <- length(sol$coefs)
  path <- NULL; best <- NULL; best_bic <- Inf; best_g <- NULL; best_gcv <- Inf
  record <- function(fit, iS, iL, lS, lL, ok) {
    B <- fit$L + fit$S
    report_fit(B)
    bv <- bic_from_Bmat(gram, B, fit$rank * (2 * q - fit$rank) + sum(fit$S != 0))
    box <- max(abs(range(fit$L))) >= alpha_L - 1e-6
    path <<- rbind(path, data.frame(
      index_S = iS, index_L = iL, lambda_S = lS, lambda_L = lL,
      rank = fit$rank, nnz = sum(fit$S != 0), df = bv$df, bic = bv$bic,
      gcv = bv$gcv,
      residual = fit$residual, converged = ok, iterations = fit$iterations,
      box_active = box))
    if (is.finite(bv$bic) && bv$bic < best_bic) {
      best_bic <<- bv$bic
      best <<- list(Bmat = B, Bsupp = fit$S, L = fit$L, S = fit$S,
                    rank = fit$rank, box_active = box, rss = bv$rss)
    }
    if (is.finite(bv$gcv) && bv$gcv < best_gcv) {
      best_gcv <<- bv$gcv
      best_g <<- list(Bmat = B, Bsupp = fit$S, rank = fit$rank,
                      index = c(S = iS, L = iL))
    }
  }
  trk <- refit_tracker(gram)
  zero <- matrix(0, q, q)
  lasso <- vector("list", n_lambda_S)
  for (iS in seq_len(n_lambda_S)) {
    S <- sol$coefs[[iS]]
    H <- S %*% A
    lasso[[iS]] <- list(
      L = zero, S = S, rank = 0L, nuclear = 0, l1 = sum(abs(S)),
      fit = 0.5 * sum(S * H) - sum(S * C), iterations = 0L,
      residual = l1_kkt(gram, S, 2 * grid_S[iS] / Tn),
      ## L = 0 stays optimal as long as lambda_L is at least this norm
      grad_norm = op_norm(H - C))
    record(lasso[[iS]], iS, 0L, grid_S[iS], Inf,
           lasso[[iS]]$residual <= L1_KKT_TOL)
    trk$add(S)
  }
  rm(sol)

  ## ---- low-rank part switched on -----------------------------------------
  top <- op_norm(C)
  if (is.null(lambda_L_min)) {
    sigma <- sqrt(best$rss / (Tn * q))
    lambda_L_min <- sigma * (sqrt(sum(diag(A))) + sqrt(q * eig_max)) / 4
  }
  lambda_L_min <- min(lambda_L_min, top / 2)
  grid_L <- top * (lambda_L_min / top)^(seq_len(n_lambda_L) / n_lambda_L)
  objective <- function(f, lS, lL) {
    if (is.null(f)) Inf else f$fit + lS * f$l1 + lL * f$nuclear
  }
  ## For each lambda_S the values of lambda_L are visited downwards, starting
  ## from the Lasso solution.  The fit with the same lambda_L at the previous
  ## lambda_S is the alternative starting value; the one with the smaller
  ## objective is taken.
  previous <- vector("list", n_lambda_L)
  for (iS in index_S[index_S <= n_lambda_S]) {
    lS <- grid_S[iS]
    current <- lasso[[iS]]
    ok <- current$residual <= L1_KKT_TOL
    for (iL in seq_len(n_lambda_L)) {
      lL <- grid_L[iL]
      if (lasso[[iS]]$grad_norm > lL) {
        start <- if (objective(previous[[iL]], lS, lL) <
                     objective(current, lS, lL)) previous[[iL]] else current
        current <- lrs_solve(step * A, step * C, step, lS, lL, alpha_L, start,
                             tol, max_iter)
        ok <- current$residual <= tol
      }
      previous[[iL]] <- current
      record(current, iS, iL, lS, lL, ok)
    }
  }
  z <- which.min(path$bic)
  ref <- if (best$rank == 0L) trk$get() else list(Bmat = NULL, bic = NULL)
  structure(list(Bmat = best$Bmat, Bsupp = best$Bsupp, L = best$L, S = best$S,
                 rank = best$rank, box_active = best$box_active,
                 lambda_S = path$lambda_S[z], lambda_L = path$lambda_L[z],
                 index = c(S = path$index_S[z], L = path$index_L[z]),
                 Bmat_gcv = best_g$Bmat, Bsupp_gcv = best_g$Bsupp,
                 rank_gcv = best_g$rank, index_gcv = best_g$index,
                 alpha_L = alpha_L, bic = best_bic, path = path,
                 Bmat_refit = ref$Bmat, refit_bic = ref$bic,
                 converged = path$converged[z],
                 n_converged = sum(path$converged), n_path = nrow(path),
                 iterations = path$iterations[z],
                 method = "lowrank_sparse_var"),
            class = "varfit")
}

#' Print the method and the number of nonzero coefficients of a fit
#'
#' @param x an object of class `"varfit"`.
#' @param ... ignored.
print.varfit <- function(x, ...) {
  cat(sprintf("VAR fit [%s]: %d x %d, %d nonzero entries\n", x$method,
              nrow(x$Bmat), ncol(x$Bmat), sum(x$Bmat != 0)))
  if (!is.null(x$Bsupp) && !identical(x$Bsupp, x$Bmat)) {
    cat(sprintf("  selection reported on a separate component: %d nonzeros\n",
                sum(x$Bsupp != 0)))
  }
  invisible(x)
}

## ---------------------------------------------------------------------------
## Matrix autoregression
## ---------------------------------------------------------------------------
## Model B_ij = gamma_ij Theta with one p x p matrix Theta for all pairs, i.e.
## B = Gamma (x) Theta.  For
##   L(B) + lambda ||Gamma||_1 + mu N(Theta),   N(Theta) = sum |W o Theta| ,
## the product Gamma (x) Theta does not change when Gamma is multiplied and
## Theta divided by a constant c > 0, and the penalty is smallest over c when
## its two parts are equal.  Its value is then
##   kappa sqrt(||Gamma||_1 N(Theta)),   kappa = 2 sqrt(lambda mu),
## so the two penalties form a single tuning parameter.  The computations use
## lambda = mu = kappa / 2, for which the balance is ||Gamma||_1 = N(Theta).

## The loss depends on the data only through the cross-products of pairs of
## variables.  Arranged with one column per pair, the Gram matrices of both
## half-steps are matrix-vector products.
mar_setup <- function(gram, Omega, W) {
  m <- gram$m; p <- gram$p
  blk <- function(j) ((j - 1) * p + 1):(j * p)
  one <- rep(seq_len(m), times = m); two <- rep(seq_len(m), each = m)
  list(
    ## column (j, k): X_j'X_k;  column (i, j): Y_i'X_j
    xx = vapply(seq_len(m * m), function(z) {
      as.vector(gram$XtX[blk(one[z]), blk(two[z])])
    }, numeric(p * p)),
    yx = vapply(seq_len(m * m), function(z) {
      as.vector(t(gram$XtY[blk(two[z]), blk(one[z])]))
    }, numeric(p * p)),
    yy = sum(gram$YtY_diag), nbrs = neighbour_list(Omega), W = W,
    T = gram$T, m = m, p = p)
}

## Quadratic form in Gamma for given Theta: RSS equals
## yy - 2 sum(Gamma * C) + sum((Gamma G) * Gamma).
mar_gamma_form <- function(su, Theta) {
  list(G = matrix(crossprod(su$xx, as.vector(crossprod(Theta))), su$m),
       C = matrix(crossprod(su$yx, as.vector(Theta)), su$m))
}

## Quadratic form in Theta for given Gamma, of the same shape.
mar_theta_form <- function(su, Gamma) {
  list(G = matrix(su$xx %*% as.vector(crossprod(Gamma)), su$p),
       C = matrix(su$yx %*% as.vector(Gamma), su$p))
}

mar_rss <- function(su, Gamma, Theta) {
  f <- mar_gamma_form(su, Theta)
  su$yy - 2 * sum(Gamma * f$C) + sum((Gamma %*% f$G) * Gamma)
}

## Rescales (Gamma, Theta) to ||Gamma||_1 = N(Theta) without changing the
## product.
mar_balance <- function(su, Gamma, Theta) {
  g <- sum(abs(Gamma)); n <- sum(su$W * abs(Theta))
  if (g == 0 || n == 0) return(list(Gamma = 0 * Gamma, Theta = 0 * Theta))
  list(Gamma = Gamma * sqrt(n / g), Theta = Theta * sqrt(g / n))
}

## Half-steps: weighted Lasso problems, one per row of Gamma and of Theta.
mar_gamma_step <- function(su, Theta, kappa, Gamma0) {
  f <- mar_gamma_form(su, Theta)
  for (i in seq_len(su$m)) {
    Gamma0[i, ] <- cd_quadratic(f$G, f$C[i, ], rep(kappa / 2, su$m), su$T,
                                b0 = Gamma0[i, ])
  }
  Gamma0
}

mar_theta_step <- function(su, Gamma, kappa, Theta0) {
  f <- mar_theta_form(su, Gamma)
  Theta <- matrix(0, su$p, su$p)
  for (s in seq_len(su$p)) {
    ns <- su$nbrs[[s]]
    if (length(ns) == 0L) next
    Theta[s, ns] <- cd_quadratic(f$G[ns, ns, drop = FALSE], f$C[s, ns],
                                 kappa / 2 * su$W[s, ns], su$T,
                                 b0 = Theta0[s, ns])
  }
  Theta
}

## Alternating search from one starting value.  The factors are rescaled to
## the balance before every half-step.  This leaves the fit unchanged and
## cannot increase the penalty, so the objective decreases monotonically.
## Stops when the relative change of Gamma (x) Theta is at most `tol`.
mar_search <- function(su, start, kappa, tol, max_iter) {
  cur <- mar_balance(su, start$Gamma, start$Theta)
  converged <- FALSE
  for (it in seq_len(max_iter)) {
    old <- cur
    cur <- mar_balance(su, mar_gamma_step(su, cur$Theta, kappa, cur$Gamma),
                       cur$Theta)
    if (any(cur$Gamma != 0)) {
      cur <- mar_balance(su, cur$Gamma,
                         mar_theta_step(su, cur$Gamma, kappa, cur$Theta))
    }
    if (all(cur$Gamma == 0)) { converged <- TRUE; break }
    ## ||G1 (x) T1 - G0 (x) T0||_F^2 from the inner products of the factors
    size <- sum(cur$Gamma^2) * sum(cur$Theta^2)
    gap <- size + sum(old$Gamma^2) * sum(old$Theta^2) -
      2 * sum(cur$Gamma * old$Gamma) * sum(cur$Theta * old$Theta)
    if (gap <= tol^2 * size) { converged <- TRUE; break }
  }
  c(cur, list(objective = mar_rss(su, cur$Gamma, cur$Theta) / su$T +
                kappa * sqrt(sum(abs(cur$Gamma)) * sum(su$W * abs(cur$Theta))),
              iterations = it, converged = converged))
}

## Alternating least squares on the supports of Gamma and Theta, started from
## the penalized estimates.  Returns NULL if a system is singular.
mar_refit <- function(su, Gamma, Theta, tol = 1e-10, max_iter = 500L) {
  on_G <- Gamma != 0; on_T <- Theta != 0
  if (!any(on_G)) return(list(Gamma = Gamma, Theta = Theta))
  ls_rows <- function(f, on) {
    out <- matrix(0, nrow(on), ncol(on))
    for (k in which(rowSums(on) > 0)) {
      a <- which(on[k, ])
      out[k, a] <- solve(f$G[a, a, drop = FALSE], f$C[k, a])
    }
    out
  }
  rss <- Inf
  for (it in seq_len(max_iter)) {
    Theta <- Theta / sqrt(sum(Theta^2))
    ok <- tryCatch({
      Gamma <- ls_rows(mar_gamma_form(su, Theta), on_G)
      Theta <- ls_rows(mar_theta_form(su, Gamma), on_T)
      TRUE
    }, error = function(e) FALSE)
    if (!ok) return(NULL)
    rss_new <- mar_rss(su, Gamma, Theta)
    if (rss - rss_new <= tol * rss_new) break
    rss <- rss_new
  }
  list(Gamma = Gamma, Theta = Theta)
}

#' Matrix autoregression: a common spatial transition across all variable pairs
#'
#' Fits the restriction `B_ij = gamma_ij * Theta` in which every variable pair
#' shares one spatial transition matrix, so that the transition operator is
#' separable: the panel evolves through `Gamma` acting across variables and
#' `Theta` acting across locations.  This is the matrix autoregressive model of
#' Chen, Xiao and Yang (2021) applied to the `p x m` panel, with `l1` penalties
#' on both factors, and it is the special case of the proposed model in which
#' `Theta_ij` does not depend on `(i, j)`.  The comparison with it shows what is
#' gained by letting the spatial pattern differ across variable pairs.  If the
#' data share one spatial operator, this model is the more parsimonious one.
#'
#' The criterion is `L(B) + lambda ||Gamma||_1 + mu sum |W o Theta|`.  Since the
#' scale can be moved between the factors, only `kappa = 2 sqrt(lambda mu)`
#' matters, and the path runs over this single parameter.  For each value the
#' alternating search is started twice: from the shared `Theta` fitted with all
#' `gamma_ij = 1`, and from the Kronecker product nearest to the
#' graph-restricted weighted Lasso fit (Van Loan and Pitsianis, 1993), which is
#' left out if that fit is zero.  The result with the smaller objective is
#' kept.  The path starts at the smallest `kappa` for which the first half-step
#' from both starting values gives zero.
#'
#' The model has `||Gamma||_0 + ||Theta||_0 - 1` free parameters, one being lost
#' to the scale, and this number is used in the BIC.
#'
#' @param X_list length-`m` list of `n x p` observation matrices.
#' @param Omega `p x p` admissible-edge indicator, or `NULL` for the complete
#'   graph, which is the graph-agnostic version of the model.
#' @param W optional `p x p` spatial weights.
#' @param n_kappa number of values of `kappa`.
#' @param kappa_min_ratio smallest `kappa` as a fraction of the largest.
#' @param max_iter,tol controls of the alternating search; `tol` applies to the
#'   relative change of the fitted transition matrix.
#' @return an object of class `"varfit"` with `Bmat`, `Gamma`, `Theta` (an
#'   `m x m` list matrix of blocks as returned by [stvar_fit()], equal to
#'   `Theta_common` where `gamma_ij` is nonzero and zero elsewhere),
#'   `Theta_common` (normalized to `||Theta||_F = 1` with its first nonzero
#'   entry positive), `kappa`, `index`, `start` (which starting value was kept),
#'   `bic`, `df` and the table `path`.  `Bmat_gcv` and `index_gcv` belong to the
#'   fit with the smallest GCV criterion.  `Bmat_refit` is the unpenalized
#'   alternating least-squares fit on the supports of `Gamma` and `Theta` with
#'   the smallest BIC on the path, `refit_bic` its BIC with the same degrees of
#'   freedom, and `refit_index` its position.
#' @references Chen, Xiao and Yang (2021), Journal of Econometrics 222(1),
#'   539-560.
#'
#'   Van Loan and Pitsianis (1993), in Linear Algebra for Large Scale and
#'   Real-Time Applications, Kluwer, 293-314.
fit_matrix_ar <- function(X_list, Omega = NULL, W = NULL, n_kappa = 20,
                          kappa_min_ratio = 1e-3, max_iter = 500, tol = 1e-6) {
  gram <- precompute_grams(make_design(X_list))
  m <- gram$m; p <- gram$p
  if (is.null(Omega)) Omega <- matrix(1, p, p)
  if (is.null(W)) W <- matrix(1, p, p)
  su <- mar_setup(gram, Omega, W)

  ## --- starting values ----------------------------------------------------
  ## A shared Theta at a light penalty, with every gamma_ij equal to one.  The
  ## first half-step updates Gamma, so its starting value sets only the scale.
  kap0 <- 2 * 0.05 * mu_max_value(gram, matrix(1, m, m), W)
  Theta <- mar_theta_step(su, matrix(1, m, m), kap0, matrix(0, p, p))
  if (all(Theta == 0)) Theta <- Omega / max(1, sqrt(sum(Omega^2)))
  starts <- list(shared = list(Gamma = diag(m), Theta = Theta))
  ## The Kronecker product nearest to B in the Frobenius norm is the leading
  ## singular pair of the matrix whose columns are the vectorized blocks of B
  hook <- options(stVAR.on_fit = NULL)   # these fits are not on the path
  B <- fit_graph_weighted_lasso_var(X_list, Omega, W)$Bmat
  options(hook)
  if (any(B != 0)) {
    blk <- function(j) ((j - 1) * p + 1):(j * p)
    R <- vapply(seq_len(m * m), function(z) {
      as.vector(B[blk((z - 1) %% m + 1), blk((z - 1) %/% m + 1)])
    }, numeric(p * p))
    sv <- svd(R, nu = 1, nv = 1)
    starts$kronecker <- list(Gamma = matrix(sv$d[1L] * sv$v[, 1L], m),
                             Theta = matrix(sv$u[, 1L], p) * (Omega != 0))
  }

  ## --- path ----------------------------------------------------------------
  ## the Gamma half-step gives zero when kappa / 2 >= 2 max |C| / T
  kap_max <- max(vapply(starts, function(s) {
    b <- mar_balance(su, s$Gamma, s$Theta)
    4 * max(abs(mar_gamma_form(su, b$Theta)$C)) / su$T
  }, numeric(1)), .Machine$double.eps) * (1 + 1e-8)
  path <- kap_max * exp(seq(0, log(kappa_min_ratio), length.out = n_kappa))
  n_par <- function(f) {
    if (all(f$Gamma == 0)) 0 else sum(f$Gamma != 0) + sum(f$Theta != 0) - 1
  }
  best <- NULL; best_bic <- Inf; tab <- NULL
  best_g <- NULL; best_gcv <- Inf
  ref <- NULL; ref_bic <- Inf; ref_pos <- NA_integer_; seen <- character(0)
  for (z in seq_along(path)) {
    fits <- lapply(starts, mar_search, su = su, kappa = path[z], tol = tol,
                   max_iter = max_iter)
    pick <- which.min(vapply(fits, function(f) f$objective, numeric(1)))
    f <- fits[[pick]]
    Bz <- kronecker(f$Gamma, f$Theta)
    report_fit(Bz)
    bv <- bic_from_Bmat(gram, Bz, n_par(f))
    tab <- rbind(tab, data.frame(
      kappa = path[z], start = names(starts)[pick], objective = f$objective,
      nnz_Gamma = sum(f$Gamma != 0), nnz_Theta = sum(f$Theta != 0),
      df = bv$df, bic = bv$bic, gcv = bv$gcv, iterations = f$iterations,
      converged = f$converged))
    if (is.finite(bv$bic) && bv$bic < best_bic) {
      best_bic <- bv$bic
      best <- c(f, list(Bmat = Bz, index = z))
    }
    if (is.finite(bv$gcv) && bv$gcv < best_gcv) {
      best_gcv <- bv$gcv
      best_g <- list(Bmat = Bz, index = z)
    }
    id <- paste(c(which(f$Gamma != 0), 0, which(f$Theta != 0)), collapse = " ")
    if (id %in% seen) next
    seen <- c(seen, id)
    r <- mar_refit(su, f$Gamma, f$Theta)
    if (is.null(r)) next
    Br <- kronecker(r$Gamma, r$Theta)
    br <- bic_from_Bmat(gram, Br, n_par(f))$bic
    if (is.finite(br) && br < ref_bic) { ref_bic <- br; ref <- Br; ref_pos <- z }
  }

  ## --- report in the identifiable scale -------------------------------------
  z <- best$index
  Theta <- best$Theta; Gamma <- best$Gamma
  if (any(Theta != 0)) {
    scale <- sqrt(sum(Theta^2)) * sign(Theta[Theta != 0][1L])
    Theta <- Theta / scale; Gamma <- Gamma * scale
  }
  blocks <- matrix(lapply(seq_len(m * m), function(k) {
    if (Gamma[k] != 0) Theta else matrix(0, p, p)
  }), m, m)
  structure(list(Bmat = best$Bmat, Gamma = Gamma, Theta = blocks,
                 Theta_common = Theta, kappa = path[z], index = z,
                 start = tab$start[z], bic = best_bic, df = tab$df[z],
                 path = tab, Bmat_gcv = best_g$Bmat, index_gcv = best_g$index,
                 Bmat_refit = ref, refit_bic = ref_bic,
                 refit_index = ref_pos, converged = tab$converged[z],
                 n_converged = sum(tab$converged), n_path = nrow(tab),
                 iterations = tab$iterations[z], method = "matrix_ar"),
            class = "varfit")
}
