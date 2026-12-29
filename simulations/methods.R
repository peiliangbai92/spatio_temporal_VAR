## methods.R ----------------------------------------------------------------
## The estimators of the simulation study, the scores that are computed for
## each of them, and the function that computes one replication.
##
## settings.R and the functions in the folder R have to be loaded first, see
## load_study() in functions.R.
## ---------------------------------------------------------------------------

## Values of the mixing parameter of the sparse group Lasso, and of the exponent
## of the distance weights of the spatially weighted Lasso.
ALPHAS <- c(0.05, 0.25, 0.5, 0.75, 0.95)
POWERS <- c(0.5, 1, 5, 10, 15, 20, 25, 30)

source(file.path("simulations", "adaptive_group_lasso.R"))

## ---------------------------------------------------------------------------
## The methods
## ---------------------------------------------------------------------------

## Fields of an entry:
##   group   "proposed", "ablation" (variants of the proposed estimator),
##           "graph" and "nograph" (competitors that are given the spatial graph
##           and competitors that are not), "variant" (the two versions of the
##           adaptive group Lasso, which have a table of their own), or "oracle";
##   uses    which of the inputs "graph" and "weights" the method is given;
##   lag2    whether the method can be fitted with two lags;
##   max_q   largest dimension q = mp for which the method is computed;
##   needs   another method whose fit is used;
##   fit     function of the data `d` of design_data() and of the list `fits` of
##           the fits named in `needs`.
## Only the oracle uses the true parameters.
METHODS <- list(
  stVAR = list(
    group = "proposed", uses = c("graph", "weights"),
    lag2 = TRUE, max_q = Inf,
    fit = function(d, fits) stvar_fit(d$X, d$Omega, d$W, lag = d$lag)),

  ## --- variants of the proposed estimator ----------------------------------
  ## no block threshold, only the penalty is selected
  stVAR_t0 = list(
    group = "ablation", uses = c("graph", "weights"),
    lag2 = TRUE, max_q = Inf,
    fit = function(d, fits) stvar_fit(d$X, d$Omega, d$W, lag = d$lag,
                                      thresholds = 0)),
  ## complete spatial graph; a spatial subproblem then has m p coefficients
  stVAR_nograph = list(
    group = "ablation", uses = "weights",
    lag2 = TRUE, max_q = 100,
    fit = function(d, fits) stvar_fit(d$X, matrix(1, d$cfg$p, d$cfg$p), d$W,
                                      lag = d$lag)),
  ## the point from which the alternating search of stVAR starts
  stVAR_start = list(
    group = "ablation", uses = c("graph", "weights"),
    lag2 = TRUE, max_q = Inf, needs = "stVAR",
    fit = function(d, fits) start_as_fit(fits$stVAR)),
  ## penalty of the start selected by the BIC instead of the GCV criterion
  stVAR_bic_start = list(
    group = "ablation", uses = c("graph", "weights"),
    lag2 = TRUE, max_q = 400,
    fit = function(d, fits) stvar_fit(d$X, d$Omega, d$W, lag = d$lag,
                                      start_criterion = "bic")),
  ## start from the averaged process instead of the convex program
  stVAR_mean_init = list(
    group = "ablation", uses = c("graph", "weights"),
    lag2 = TRUE, max_q = 200,
    fit = function(d, fits) stvar_fit(d$X, d$Omega, d$W, lag = d$lag,
                                      init = "mean")),

  ## --- competitors with the graph ------------------------------------------
  graph_lasso = list(
    group = "graph", uses = "graph",
    lag2 = TRUE, max_q = Inf,
    fit = function(d, fits) fit_graph_lasso_var(d$X, d$Omega, lag = d$lag)),
  graph_wlasso = list(
    group = "graph", uses = c("graph", "weights"),
    lag2 = TRUE, max_q = Inf,
    fit = function(d, fits) fit_graph_weighted_lasso_var(d$X, d$Omega, d$W,
                                                         lag = d$lag)),
  graph_group = list(
    group = "graph", uses = "graph",
    lag2 = FALSE, max_q = Inf,
    fit = function(d, fits) fit_group_lasso_var(d$X, d$Omega)),
  graph_sgl = list(
    group = "graph", uses = "graph",
    lag2 = FALSE, max_q = Inf,
    fit = function(d, fits) fit_sparse_group_lasso_var(d$X, d$Omega,
                                                       alphas = ALPHAS,
                                                       df = "divergence")),
  graph_agroup = list(
    group = "variant", uses = c("graph", "weights"),
    lag2 = FALSE, max_q = Inf,
    fit = function(d, fits) fit_adaptive_group_lasso_var(d$X, d$Omega, d$W)),
  ## the same path; the number of nonzero coefficients as degrees of freedom
  graph_agroup_count = list(
    group = "variant", uses = c("graph", "weights"),
    lag2 = FALSE, max_q = Inf, needs = "graph_agroup",
    fit = function(d, fits) fits$graph_agroup$by_count),
  matrix_ar = list(
    group = "graph", uses = c("graph", "weights"),
    lag2 = FALSE, max_q = Inf,
    fit = function(d, fits) fit_matrix_ar(d$X, d$Omega, d$W)),

  ## --- competitors without the graph ---------------------------------------
  lasso = list(
    group = "nograph", uses = character(0),
    lag2 = TRUE, max_q = Inf,
    fit = function(d, fits) fit_lasso_var(d$X, lag = d$lag)),
  wlasso = list(
    group = "nograph", uses = "weights",
    lag2 = TRUE, max_q = Inf,
    fit = function(d, fits) fit_weighted_lasso_var(d$X, d$W, lag = d$lag,
                                                   powers = POWERS)),
  group = list(
    group = "nograph", uses = character(0),
    lag2 = FALSE, max_q = Inf,
    fit = function(d, fits) fit_group_lasso_var(d$X)),
  sgl = list(
    group = "nograph", uses = character(0),
    lag2 = FALSE, max_q = Inf,
    fit = function(d, fits) fit_sparse_group_lasso_var(d$X, alphas = ALPHAS,
                                                       df = "divergence")),
  lowrank_sparse = list(
    group = "nograph", uses = character(0),
    lag2 = FALSE, max_q = Inf,
    fit = function(d, fits) fit_lowrank_sparse_var(d$X)),
  ridge = list(
    group = "nograph", uses = character(0),
    lag2 = FALSE, max_q = Inf,
    fit = function(d, fits) fit_ridge_var(d$X)),

  oracle = list(
    group = "oracle", uses = character(0),
    lag2 = TRUE, max_q = Inf,
    fit = function(d, fits) fit_oracle_ls(d$X, d$params$Bmat, lag = d$lag))
)

#' The thresholded start of a fit of stvar_fit(), in the form of a fit
#'
#' `Bmat` has the threshold that the BIC selects for the proposed estimator and
#' `Bmat_gcv` the one that GCV selects.
start_as_fit <- function(fit) {
  if (is.null(fit)) stop("the fit of the proposed estimator is not available")
  B <- matrix_to_blocks(fit$Bmat_start, fit$m, fit$p)
  id <- normalize_identifiability(matrix(1, fit$m, ncol(B)), B, tol = 0)
  list(Bmat = fit$Bmat_start, Bmat_gcv = fit$Bmat_start_gcv,
       Gamma = id$Gamma, Theta = id$Theta,
       index = fit$start$index, index_gcv = fit$start$index,
       n_grid = formals(stvar_fit)$n_tau, method = "stvar_start")
}

#' Methods that are computed in a design
#'
#' A design with a base has the data of that design.  Methods whose other input
#' is also the same would give the same results, so they are not computed again;
#' make_tables.R takes their results from the base.
#'
#' @param name the design.
#' @param methods names of the methods to choose from.  Methods whose fits they
#'   need are added.
#' @return the names in the order of METHODS.
design_methods <- function(name, methods = names(METHODS)) {
  unknown <- setdiff(methods, names(METHODS))
  if (length(unknown) > 0L) {
    stop("unknown method: ", paste(unknown, collapse = ", "), "; available: ",
         paste(names(METHODS), collapse = ", "))
  }
  methods <- union(methods, unlist(lapply(METHODS[methods], `[[`, "needs")))
  cfg <- get_setting(name)
  input <- changed_input(name)
  ok <- vapply(METHODS, function(s) {
    cfg$m * cfg$p <= s$max_q && (cfg$lag == 1 || s$lag2) &&
      (cfg$base == name || any(s$uses %in% input))
  }, logical(1))
  names(METHODS)[ok & names(METHODS) %in% methods]
}

## ---------------------------------------------------------------------------
## Scores
## ---------------------------------------------------------------------------

## One row of the results.  Entries that do not apply to a method or design
## stay NA:
##   SEN, SPE, F1, MCC      support recovery over all entries of B*
##   F1_adm, MCC_adm        the same over the entries that the true graph admits
##   F1_pairs               F1 score of the selection of variable pairs; a pair
##                          (i, j) counts as selected if the block B_ij has a
##                          nonzero coefficient
##   RelErr, MSFE_ratio     relative Frobenius error; squared error of the
##                          one-step forecasts relative to the forecast zero
##   nonzeros               number of nonzero coefficients
## These scores belong to the estimate that the BIC selects, for ridge
## regression to the one that generalized cross-validation (GCV) selects.
##   *_gcv                  the scores of the estimate that GCV selects among the
##                          same models; equal to the first ones for ridge
##                          regression and for the oracle, which has no tuning
##                          parameter
##   RelErr_best            the smallest relative error of all estimates on the
##                          tuning path, that is, the error with the best
##                          possible choice of the tuning parameters
##   *_refit                the scores of the least-squares refit; MSFE_gcv and
##                          MSFE_refit are ratios as well
##   index, at_edge         position of the selected penalty on its grid, and
##                          whether it is the first or the last position with a
##                          finite criterion
##   alpha, power           selected mixing parameter of the sparse group Lasso
##                          and selected exponent of the weighted Lasso
##   rank, rank_gcv,        rank of the low-rank part; whether its bound is
##   box_active             attained
##   iterations, converged  of the selected fit; for the proposed estimator and
##                          the matrix autoregression the number of rounds of
##                          the alternating search, and for the Lasso versions
##                          the passes of glmnet over all equations and penalties
##   share_converged        share of all fits on the path that have converged
##   Gamma_fro, Theta_fro   errors of the factors, see eval_factors()
##   pairs_exact            whether exactly the active variable pairs are
##                          selected
##   threshold, kappa       tuning parameters of the proposed estimator; the
##                          remaining columns are explained in
##                          start_conditions() and error_bound()
EMPTY_SCORES <- data.frame(
  SEN = NA_real_, SPE = NA_real_, F1 = NA_real_, MCC = NA_real_,
  F1_adm = NA_real_, MCC_adm = NA_real_, F1_pairs = NA_real_,
  RelErr = NA_real_, MSFE_ratio = NA_real_, nonzeros = NA_real_,
  F1_gcv = NA_real_, F1_adm_gcv = NA_real_, F1_pairs_gcv = NA_real_,
  RelErr_gcv = NA_real_, MSFE_gcv = NA_real_, nonzeros_gcv = NA_real_,
  at_edge_gcv = NA, RelErr_best = NA_real_,
  F1_refit = NA_real_, MCC_refit = NA_real_, F1_adm_refit = NA_real_,
  F1_pairs_refit = NA_real_, RelErr_refit = NA_real_, MSFE_refit = NA_real_,
  index = NA_integer_, at_edge = NA, alpha = NA_real_, power = NA_real_,
  rank = NA_real_, rank_gcv = NA_real_, box_active = NA,
  iterations = NA_real_, converged = NA,
  share_converged = NA_real_,
  Gamma_fro = NA_real_, Theta_fro = NA_real_, pairs_exact = NA,
  threshold = NA_real_, kappa = NA_real_, max_inactive = NA_real_,
  min_active = NA_real_, separated = NA, threshold_between = NA,
  cond_blocks = NA, cond_size = NA, bound_ratio = NA_real_,
  bound_relative = NA_real_, bound_below_min = NA)

#' Position of the penalty that a criterion selects on its grid
#'
#' @param criterion "bic" for the estimate `Bmat` or "gcv" for `Bmat_gcv`.
penalty_position <- function(fit, criterion = c("bic", "gcv")) {
  criterion <- match.arg(criterion)
  ## ridge regression has only one choice, by GCV, stored under the plain names
  if (identical(fit$method, "ridge")) criterion <- "bic"
  selected <- function(x) {
    fit[[if (criterion == "gcv") paste0(x, "_gcv") else x]]
  }
  tab <- fit$path
  index <- selected("index")
  if (inherits(fit, "stvar")) {
    tab <- tab[tab$threshold == selected("threshold"), ]
    index <- match(selected("kappa"), tab$kappa)
    usable <- which(is.finite(tab[[criterion]]))
  } else if (is.null(index)) {
    return(list())
  } else if (fit$method == "stvar_start") {
    if (is.na(index)) return(list())
    usable <- seq_len(fit$n_grid)
  } else if (fit$method == "lowrank_sparse_var") {
    same <- tab$index_L == index[["L"]]
    usable <- tab$index_S[same & is.finite(tab[[criterion]])]
    if (index[["L"]] == max(tab$index_L)) usable <- index[["S"]]
    index <- index[["S"]]
  } else if (fit$method %in% c("sparse_group_lasso_var", "weighted_lasso_var")) {
    family <- if (fit$method == "weighted_lasso_var") "power" else "alpha"
    usable <- tab$index[tab[[family]] == selected(family) &
                          is.finite(fit[[paste0(criterion, "_path")]])]
  } else {
    values <- if (fit$method == "matrix_ar") tab[[criterion]] else
      if (fit$method == "ridge") fit$gcv_path else
        fit[[paste0(criterion, "_path")]]
    usable <- which(is.finite(values))
  }
  list(index = as.integer(index), at_edge = index %in% c(1L, max(usable)))
}

#' Conditions on the start of the proposed estimator
#'
#' With the norms of the blocks of the unthresholded start:
#'   max_inactive, min_active   the largest norm of an inactive variable pair
#'                              (zero if there is none) and the smallest norm of
#'                              an active one;
#'   separated                  max_inactive < min_active;
#'   threshold_between          the selected threshold t satisfies
#'                              max_inactive <= t < min_active;
#'   cond_blocks                all active blocks exceed t, and all inactive
#'                              blocks are zero after the first half-step;
#'   cond_size                  the weighted l1 norm of every active block is at
#'                              least one half of the smallest Frobenius norm of
#'                              the active blocks of B*.
#' The last two are the conditions of the error bound for the iterates.
start_conditions <- function(fit, d) {
  true_norm <- block_fnorm(matrix_to_blocks(d$params$Bmat, fit$m, fit$p))
  active <- true_norm > 0
  norms <- fit$start$block_norms
  max_inactive <- max(0, norms[!active])
  min_active <- min(norms[active])
  start <- matrix_to_blocks(fit$start$Bmat, fit$m, fit$p)
  gram <- precompute_grams(make_design(d$X, fit$lag))
  first <- theta_step(gram, threshold_blocks(start, fit$threshold), fit$Omega,
                      fit$W, fit$kappa)
  list(max_inactive = max_inactive, min_active = min_active,
       separated = max_inactive < min_active,
       threshold_between = max_inactive <= fit$threshold &&
         fit$threshold < min_active,
       cond_blocks = min_active > fit$threshold &&
         all(block_fnorm(first)[!active] == 0),
       cond_size = all(block_wnorm(start, fit$W)[active] >=
                         min(true_norm[active]) / 2))
}

#' The error bound for the iterates, evaluated with the true parameters
#'
#' For every variable i the bound is `||B_i - B*_i||_F <= 2 r_i` with
#' `r_i = {2 Z_i + r_w kappa sqrt(s_i s_Omega / (2 gamma_min))} / a`, where `a`
#' is the smallest curvature of the loss and `Z_i` the norm of the noise term on
#' the admissible coefficients of the active blocks.  Both separate over the
#' rows of `B`.  `r_w` is the largest weight of an admissible location pair, `s_i`
#' the number of active blocks of variable i, `s_Omega` the number of admissible
#' location pairs, and `gamma_min` the smallest Frobenius norm of an active block
#' of `B*`.
#'   bound_ratio       largest value of `||B_i - B*_i||_F / (2 r_i)`; at most one
#'                     if the conditions of start_conditions() hold;
#'   bound_relative    largest value of `2 r_i / ||B*_i||_F`;
#'   bound_below_min   `2 r_i < gamma_min` for all i, the condition for the
#'                     selection of all active pairs.
error_bound <- function(fit, d) {
  m <- fit$m; p <- fit$p
  norms <- block_fnorm(matrix_to_blocks(d$params$Bmat, m, p))
  active <- norms > 0
  gamma_min <- min(norms[active])
  st <- stack_design(make_design(d$X, fit$lag))
  G <- crossprod(st$X) / fit$T
  noise <- crossprod(st$Y - st$X %*% t(d$params$Bmat), st$X) / fit$T
  adm <- fit$Omega != 0
  nbrs <- lapply(seq_len(p), function(s) which(adm[s, ]))
  curvature <- Inf
  Z <- error <- size <- numeric(m)
  for (i in seq_len(m)) {
    for (s in seq_len(p)) {
      row <- (i - 1L) * p + s
      idx <- as.vector(outer(nbrs[[s]], (which(active[i, ]) - 1L) * p, `+`))
      if (length(idx) == 0L) next
      ev <- eigen(G[idx, idx, drop = FALSE], symmetric = TRUE, only.values = TRUE)
      curvature <- min(curvature, ev$values)
      Z[i] <- Z[i] + sum(noise[row, idx]^2)
    }
    rows <- (i - 1L) * p + seq_len(p)
    error[i] <- sqrt(sum((fit$Bmat[rows, ] - d$params$Bmat[rows, ])^2))
    size[i] <- sqrt(sum(d$params$Bmat[rows, ]^2))
  }
  if (curvature <= 0) return(list())
  penalty <- max(fit$W[adm]) * fit$kappa *
    sqrt(rowSums(active) * sum(adm) / (2 * gamma_min))
  r <- (2 * sqrt(Z) + penalty) / curvature
  used <- rowSums(active) > 0
  list(bound_ratio = max(error[used] / (2 * r[used])),
       bound_relative = max(2 * r[used] / size[used]),
       bound_below_min = all(2 * r[used] < gamma_min))
}

#' Scores of one fit
#'
#' The error and the forecasts use `Bmat`.  The support is that of `Bsupp` if
#' the fit has such an element, which is the case for the low-rank-plus-sparse
#' estimator, where it is the sparse part.
#'
#' If the truth has a low-rank part, all its coefficients are nonzero and the
#' support scores are left NA.  The factors and the variable pairs are compared
#' only if the truth follows the block model.
score_fit <- function(fit, d) {
  B <- d$params$Bmat
  out <- EMPTY_SCORES
  fill <- function(x) {
    x <- x[!vapply(x, is.null, logical(1))]
    out[names(x)] <<- x
  }
  has_support <- d$cfg$truth != "lowrank_sparse"
  has_blocks <- d$cfg$truth %in% c("blocks", "shared")

  active_pairs <- function(M) {
    as.vector(block_fnorm(matrix_to_blocks(M, d$cfg$m, d$cfg$p)) > 0)
  }
  f1 <- function(x, true) 2 * sum(x & true) / (sum(x) + sum(true))

  ## all scores of the matrix `Bhat`, whose support is that of `selected`
  evaluate <- function(Bhat, selected) {
    all <- eval_support(selected, B, op_norm = FALSE)
    adm <- eval_support(selected, B, op_norm = FALSE,
                        domain = admissible_domain(d$Omega_true, d$cfg$m, d$lag))
    s <- c(all[c("SEN", "SPE", "F1", "MCC")],
           F1_adm = adm[["F1"]], MCC_adm = adm[["MCC"]])
    if (!has_support) s[] <- NA
    c(s, F1_pairs = if (has_blocks) {
        f1(active_pairs(selected), active_pairs(B))
      } else NA,
      RelErr = eval_support(Bhat, B, op_norm = FALSE)[["RelErr"]],
      MSFE = eval_forecast(Bhat, d$X_test)[["MSFE_ratio"]],
      nonzeros = sum(selected != 0))
  }
  or <- function(x, y) if (is.null(x)) y else x

  s <- evaluate(fit$Bmat, or(fit$Bsupp, fit$Bmat))
  fill(as.list(s[names(s) != "MSFE"]))
  fill(list(MSFE_ratio = s[["MSFE"]]))
  if (identical(fit$method, "oracle_ls")) fill(list(RelErr_best = s[["RelErr"]]))
  g <- if (isTRUE(fit$method %in% c("ridge", "oracle_ls"))) s else
    if (!is.null(fit$Bmat_gcv)) {
      evaluate(fit$Bmat_gcv, or(fit$Bsupp_gcv, fit$Bmat_gcv))
    }
  if (!is.null(g)) {
    g <- g[c("F1", "F1_adm", "F1_pairs", "RelErr", "MSFE", "nonzeros")]
    fill(stats::setNames(as.list(g), paste0(names(g), "_gcv")))
  }
  if (!is.null(fit$Bmat_refit)) {
    r <- evaluate(fit$Bmat_refit, fit$Bmat_refit)
    r <- r[c("F1", "MCC", "F1_adm", "F1_pairs", "RelErr", "MSFE")]
    fill(stats::setNames(as.list(r), paste0(names(r), "_refit")))
  }

  fill(penalty_position(fit))
  fill(list(at_edge_gcv = penalty_position(fit, "gcv")$at_edge))
  fill(fit[intersect(c("alpha", "power", "rank", "rank_gcv", "box_active",
                       "iterations", "converged"), names(fit))])
  if (!is.null(fit$n_converged)) {
    n_fits <- if (inherits(fit, "stvar")) fit$n_grid else fit$n_path
    fill(list(share_converged = fit$n_converged / n_fits))
  }
  if (!is.null(fit$Gamma) && has_blocks) {
    fill(as.list(eval_factors(fit$Gamma, fit$Theta, d$params$Gamma,
                              d$params$Theta)))
    fill(list(pairs_exact = identical(unname(fit$Gamma != 0),
                                      unname(d$params$Gamma != 0))))
  }
  if (inherits(fit, "stvar")) {
    fill(fit[c("threshold", "kappa")])
    if (has_blocks && fit$init == "convex") {
      fill(start_conditions(fit, d))
      ## the bound is for one lag and requires that the graph is correct
      if (d$lag == 1 && all(d$params$Bmat[!admissible_domain(d$Omega, d$cfg$m)] == 0)) {
        fill(error_bound(fit, d))
      }
    }
  }
  stopifnot(nrow(out) == 1L, identical(names(out), names(EMPTY_SCORES)))
  out
}

## ---------------------------------------------------------------------------
## One replication
## ---------------------------------------------------------------------------

#' Compute one replication of a design
#'
#' An error in a method is recorded in the column `error` of its row and does
#' not affect the other methods.
#'
#' @param name,rep the design and the number of the replication.
#' @param methods names of the methods.
#' @return a list with the parameters of the design (`setting`), the data frame
#'   `results` (one row per method), the one-row data frame `diagnostics` of
#'   design_data(), the one-row data frame `runs` with the time of completion, the
#'   total time in seconds and the versions of the software, and the session
#'   information.
run_replication <- function(name, rep, methods = names(METHODS)) {
  t_start <- proc.time()[["elapsed"]]
  methods <- design_methods(name, methods)
  d <- design_data(name, rep)
  needed <- unlist(lapply(METHODS[methods], `[[`, "needs"))
  fits <- list()
  B <- d$params$Bmat
  on.exit(options(stVAR.on_fit = NULL))
  rows <- lapply(methods, function(nm) {
    notes <- character(0)
    seconds <- NA_real_
    ## Every estimate on the tuning path is passed to this function.  Its value
    ## is not returned to the estimator.
    smallest <- Inf
    options(stVAR.on_fit = function(Bhat) {
      smallest <<- min(smallest, sqrt(sum((Bhat - B)^2) / sum(B^2)))
    })
    scores <- tryCatch(withCallingHandlers({
      ## the estimators use no random numbers; the seed is set in case a library
      ## routine does
      set.seed(d$diagnostics$seed)
      t0 <- proc.time()[["elapsed"]]
      fit <- METHODS[[nm]]$fit(d, fits)
      if (is.null(METHODS[[nm]]$needs)) {
        seconds <- proc.time()[["elapsed"]] - t0
      }
      if (nm %in% needed) fits[[nm]] <<- fit
      s <- score_fit(fit, d)
      if (is.finite(smallest)) s$RelErr_best <- smallest
      s
    }, warning = function(w) {
      notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = function(e) conditionMessage(e))
    failed <- is.character(scores)
    cbind(data.frame(design = name, rep = rep, method = nm),
          if (failed) EMPTY_SCORES else scores,
          data.frame(seconds = seconds,
                     error = if (failed) scores else NA_character_,
                     warning = if (length(notes) > 0L) {
                       paste(unique(notes), collapse = " | ")
                     } else NA_character_))
  })
  list(setting = d$cfg, results = do.call(rbind, rows), diagnostics = d$diagnostics,
       runs = data.frame(finished = Sys.time(),
                         seconds = proc.time()[["elapsed"]] - t_start,
                         R = as.character(getRversion()),
                         glmnet = as.character(utils::packageVersion("glmnet")),
                         Matrix = as.character(utils::packageVersion("Matrix"))),
       session = utils::sessionInfo())
}
