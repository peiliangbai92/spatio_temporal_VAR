## settings.R ---------------------------------------------------------------
## The simulation designs, their seeds, the number of replications, and the
## function that generates the data of one replication.
##
## Two choices that matter for the interpretation of the results:
##
## 1. Random signs.  If every nonzero coefficient is positive, the spectral
##    radius of the assembled transition matrix is usually of the order of its
##    average row sum.  Rescaling to a fixed spectral radius then leaves coefficients
##    that are typically two to six times smaller than with random signs.  In
##    the designs with a spectral radius of 0.8 the median of the population
##    one-step predictive R^2 over the replications would be between 0.02 and
##    0.2 instead of 0.38 to 0.59.  All designs use random signs, and the R^2 is
##    recorded.
##
## 2. `theta_density`, the share of the admissible edges that is active in each
##    block.  With the value one the support of B* is the product of the support
##    of Gamma* and the whole admissible graph, and recovering it reduces to
##    recovering the m x m matrix Gamma*.  This is the case in the designs A, B
##    and C.  In the designs D the support within the graph has to be found as
##    well.
## ---------------------------------------------------------------------------

## A design with a `base` inherits all parameters of that design that it does
## not state itself, and uses its seeds.  Its replications therefore have the
## same data as those of the base, and only the input of the methods differs.
##
## A design with `seeds` uses only the seeds of the design named there.  The
## designs B have the same transition matrices as the design A of their
## dimensions, so that a comparison over T is not a comparison of different
## matrices, and in the designs C these matrices are multiplied by a constant.
SETTINGS <- list(
  ## --- dimension ------------------------------------------------------------
  A.1 = list(m =  5, p = 20, T = 500, rho = 0.8),
  A.2 = list(m =  5, p = 40, T = 500, rho = 0.8),
  A.3 = list(m =  5, p = 60, T = 500, rho = 0.8),
  A.4 = list(m = 20, p = 20, T = 500, rho = 0.8),
  A.5 = list(m = 20, p = 40, T = 500, rho = 0.8),
  A.6 = list(m = 20, p = 60, T = 500, rho = 0.8),
  ## --- sample size ----------------------------------------------------------
  B.1 = list(m = 20, p = 20, T = 300, rho = 0.8, seeds = "A.4"),
  B.2 = list(m = 20, p = 40, T = 300, rho = 0.8, seeds = "A.5"),
  B.3 = list(m = 20, p = 20, T = 800, rho = 0.8, seeds = "A.4"),
  B.4 = list(m = 20, p = 40, T = 800, rho = 0.8, seeds = "A.5"),
  ## --- spectral radius ------------------------------------------------------
  C.1 = list(m = 20, p = 20, T = 500, rho = 0.5, seeds = "A.4"),
  C.2 = list(m = 20, p = 40, T = 500, rho = 0.5, seeds = "A.5"),
  ## --- only a part of the admissible edges is active ------------------------
  D.1 = list(m =  5, p = 20, T = 500, rho = 0.8, theta_density = 0.5),
  D.2 = list(m = 20, p = 20, T = 500, rho = 0.8, theta_density = 0.5),
  D.3 = list(m = 20, p = 40, T = 500, rho = 0.8, theta_density = 0.3),
  ## --- the spatial graph given to the methods is wrong ----------------------
  ## `graph_perturb` changes the graph handed to the estimators, not the one
  ## that generated the data.  "delete" removes a share `rate` of the true
  ## edges, so that B* is not in the feasible set any more; "add" inserts as
  ## many wrong edges as `rate` times the number of true ones; "both" does each
  ## at half the rate.
  E.1 = list(base = "A.4", graph_perturb = list(type = "delete", rate = 0.1)),
  E.2 = list(base = "A.4", graph_perturb = list(type = "delete", rate = 0.3)),
  E.3 = list(base = "A.4", graph_perturb = list(type = "add", rate = 0.5)),
  E.4 = list(base = "A.4", graph_perturb = list(type = "both", rate = 0.3)),
  ## --- data from other models, see make_scenario() --------------------------
  ## F.1 one spatial matrix for all variable pairs; F.2 sparse as in design D
  ## plus a matrix of rank two; F.3 the nonzero coefficients of design D at
  ## random positions; F.4 as design D, with spatially correlated innovations
  F.1 = list(m = 10, p = 20, T = 500, rho = 0.8, theta_density = 0.5,
             truth = "shared"),
  F.2 = list(m = 10, p = 20, T = 500, rho = 0.8, theta_density = 0.5,
             truth = "lowrank_sparse"),
  F.3 = list(m = 10, p = 20, T = 500, rho = 0.8, theta_density = 0.5,
             truth = "unstructured"),
  F.4 = list(m = 10, p = 20, T = 500, rho = 0.8, theta_density = 0.5,
             neighbour_cor = 0.5),
  ## --- spatial weights from the Jaccard index instead of the distances ------
  W.1 = list(base = "A.1", weight_type = "jaccard"),
  W.2 = list(base = "A.4", weight_type = "jaccard"),
  W.3 = list(base = "D.1", weight_type = "jaccard"),
  ## --- two lags -------------------------------------------------------------
  L.1 = list(m = 5, p = 20, T = 500, rho = 0.8, lag = 2),
  L.2 = list(m = 5, p = 20, T = 800, rho = 0.8, lag = 2)
)

## Defaults shared by every design.
SETTING_DEFAULTS <- list(
  n_clusters = 4,
  graph_q = 0.15,
  weight_type = "distance",
  c_w = 1,
  theta_density = 1,
  sign_flip = TRUE,
  sigma = 1,
  T_test = 100,
  graph_perturb = NULL,
  truth = "blocks",
  neighbour_cor = NULL,
  lag = 1
)

SEED0 <- 20260101L

#' Complete parameter list of a design, including `name` and `base`
get_setting <- function(name) {
  if (!name %in% names(SETTINGS)) {
    stop("unknown design '", name, "'; available: ",
         paste(names(SETTINGS), collapse = ", "))
  }
  own <- SETTINGS[[name]]
  base <- if (is.null(own$base)) name else own$base
  cfg <- utils::modifyList(SETTING_DEFAULTS, SETTINGS[[base]])
  cfg <- utils::modifyList(cfg, own)
  cfg$name <- name
  cfg$base <- base
  if (is.null(cfg$seeds)) cfg$seeds <- base
  cfg
}

#' Input of the methods that differs from that in the base of a design
#'
#' @return a subset of c("graph", "weights"), the names in the element `uses` of
#'   the methods.
changed_input <- function(name) {
  own <- names(SETTINGS[[name]])
  stopifnot(is.null(SETTINGS[[name]]$base) ||
              all(own %in% c("base", "graph_perturb", "weight_type", "c_w")))
  c(if ("graph_perturb" %in% own) "graph",
    if (any(c("weight_type", "c_w") %in% own)) "weights")
}

#' Seed of one replication
#'
#' Depends on the position of a design in `SETTINGS`, normally of the design
#' itself.  New designs have to be appended at the end, otherwise the data of the
#' existing ones change.
design_seed <- function(name, rep) {
  SEED0 + 1000L * match(get_setting(name)$seeds, names(SETTINGS)) + as.integer(rep)
}

#' Planned number of replications, by the dimension q = mp of the process
planned_reps <- function(name) {
  cfg <- get_setting(name)
  q <- cfg$m * cfg$p
  if (q <= 300) 50L else if (q <= 400) 30L else if (q <= 800) 15L else 8L
}

#' Perturb an admissible-edge indicator
#'
#' Returns the graph that is *handed to the estimators*, which may differ from
#' the graph that generated the data.  Diagonal entries are always retained so
#' that every location may depend on its own past.
perturb_graph <- function(Omega, type, rate, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  A <- Omega
  off <- which(row(A) != col(A))
  present <- off[A[off] != 0]
  absent <- off[A[off] == 0]
  do_delete <- function(A, r) {
    k <- round(r * length(present))
    if (k > 0) A[sample(present, min(k, length(present)))] <- 0
    A
  }
  do_add <- function(A, r) {
    k <- round(r * length(present))
    if (k > 0 && length(absent) > 0) A[sample(absent, min(k, length(absent)))] <- 1
    A
  }
  A <- switch(type,
    delete = do_delete(A, rate),
    add = do_add(A, rate),
    both = do_add(do_delete(A, rate / 2), rate / 2),
    stop("unknown perturbation type: ", type))
  diag(A) <- 1
  A
}

#' Data of one replication
#'
#' @return a list with the training data `X`, the held-out continuation
#'   `X_test`, the inputs `Omega`, `W` and `lag` of the methods, the true
#'   parameters `params` and graph `Omega_true`, the design `cfg`, and the
#'   one-row data frame `diagnostics`.
design_data <- function(name, rep) {
  cfg <- get_setting(name)
  seed <- design_seed(name, rep)
  sc <- make_scenario(m = cfg$m, p = cfg$p, Tn = cfg$T, rho = cfg$rho,
                      n_clusters = cfg$n_clusters, graph_q = cfg$graph_q,
                      weight_type = cfg$weight_type, c_w = cfg$c_w,
                      theta_density = cfg$theta_density,
                      sign_flip = cfg$sign_flip, sigma = cfg$sigma,
                      T_test = cfg$T_test, seed = seed, truth = cfg$truth,
                      lag = cfg$lag, neighbour_cor = cfg$neighbour_cor)
  Omega <- if (is.null(cfg$graph_perturb)) sc$Omega else {
    perturb_graph(sc$Omega, cfg$graph_perturb$type, cfg$graph_perturb$rate,
                  seed = seed + 500000L)
  }
  B <- sc$params$Bmat
  given <- admissible_domain(Omega, cfg$m, cfg$lag)
  diagnostics <- data.frame(
    design = name, rep = rep, seed = seed,
    R2 = sc$snr[["R2"]], var_per_coord = sc$snr[["var_per_coord"]],
    radius = sc$params$spectral_radius,
    s_Omega = sum(sc$Omega != 0), s_Omega_given = sum(Omega != 0),
    s_Gamma = sc$params$s_Gamma, s_B = sc$params$s_B,
    nonzero_share = sc$params$s_B / length(B),
    ## share of the nonzero coefficients that the graph given to the methods
    ## allows; it is one when the graph is correct
    in_graph_share = sum(B[given] != 0) / sc$params$s_B,
    ## largest entry of the low-rank part, to be compared with the bound that
    ## the low-rank-plus-sparse method imposes
    max_L = if (is.null(sc$params$L)) NA_real_ else max(abs(sc$params$L)))
  list(cfg = cfg, X = sc$X, X_test = sc$X_test, Omega = Omega, W = sc$W,
       lag = cfg$lag, p = cfg$p, params = sc$params, Omega_true = sc$Omega,
       diagnostics = diagnostics)
}
