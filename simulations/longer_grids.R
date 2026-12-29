## longer_grids.R -----------------------------------------------------------
## Computes single replications again with longer grids of the penalties.
##
## The grids of the study end at 1e-3 times their first value, the smallest
## penalty for which the estimate is zero.  In a few replications the signal is
## very strong and some series have a much larger variance than the others.
## These series determine the first value, and the last one is then still far too
## large for the other equations, so that the criteria select it for most
## methods.  This script finds such replications and computes their methods again
## with grids that go on with the same spacing to 1e-6 times the first value.
##
## The low-rank-plus-sparse estimator has a second penalty, that of the nuclear
## norm, with six values.  In design F.2, the only one with a low-rank part, GCV
## selects the last of them in nearly all replications.  With the option
## --nuclear the script computes this estimator again for all replications of the
## chosen designs, with three more values of the same spacing.
##
## Only replications with results of run_simulation.R are considered.
##
## Usage, from the root of the repository, after run_simulation.R has finished:
##   Rscript simulations/longer_grids.R
##   Rscript simulations/longer_grids.R --designs F.2 --nuclear
## Options:
##   --designs, --reps, --workers, --out   as in run_simulation.R
##   --nuclear                             see above
##   --list                                only show the replications
##
## The results are written to <out>/longer/<design>/, and collect.R takes them
## instead of the first results of the same methods.  Methods that are there
## already are skipped, unless they ended with an error, so the call without
## --nuclear has to be the first one.  If methods are added or repaired with
## run_simulation.R later, call this script again.
## ---------------------------------------------------------------------------

source(file.path("simulations", "functions.R"))
load_study()

#' Double the length of all grids in this process
#'
#' Changes the default values of the estimators.  The first values of a longer
#' grid are those of the grid of the study.
use_longer_grids <- function() {
  ## the arguments for the number of values and for the ratio of the last to the
  ## first one
  grids <- list(
    init_convex = c("n_tau", "tau_ratio"),
    stvar_fit = c("n_kappa", "kappa_ratio"),
    fit_lasso_var = c("nlambda", "lambda_min_ratio"),
    fit_graph_lasso_var = c("n_mu", "mu_min_ratio"),
    fit_graph_weighted_lasso_var = c("n_mu", "mu_min_ratio"),
    fit_group_lasso_var = c("n_lambda", "lambda_min_ratio"),
    fit_adaptive_group_lasso_var = c("n_lambda", "lambda_min_ratio"),
    fit_sparse_group_lasso_var = c("n_lambda", "lambda_min_ratio"),
    fit_lowrank_sparse_var = c("n_lambda_S", "lambda_S_min_ratio"),
    fit_matrix_ar = c("n_kappa", "kappa_min_ratio"))
  for (name in names(grids)) {
    f <- get(name)
    x <- grids[[name]]
    n <- eval(formals(f)[[x[1]]])
    formals(f)[x] <- list(2 * n - 1, eval(formals(f)[[x[2]]])^2)
    ## the grid of init_convex() has the length that stvar_fit() asks for
    if (name == "stvar_fit") formals(f)$n_tau <- 2 * formals(f)$n_tau - 1
    ## the low-rank part is combined with all but the last five values
    if (name == "fit_lowrank_sparse_var") formals(f)$index_S <- seq_len(2 * n - 6)
    assign(name, f, envir = environment(f))
  }
}

#' Continue the grid of the nuclear norm penalty in this process
#'
#' The first values are those of the study, and the three further ones have the
#' same spacing.
use_longer_nuclear_grid <- function() {
  fit <- fit_lowrank_sparse_var
  longer <- function(X_list) {
    ## a fit with a single value of the other penalty shows the grid of the study
    x <- fit(X_list, index_S = 1L)$path$lambda_L
    x <- sort(unique(x[is.finite(x)]), decreasing = TRUE)
    n <- length(x)
    fit(X_list, n_lambda_L = n + 3L, lambda_L_min = x[n] * (x[n] / x[n - 1L])^3)
  }
  assign("fit_lowrank_sparse_var", longer, envir = globalenv())
}

#' Is the grid of a replication too short?
#'
#' @param results the rows of one replication.
#' @return whether BIC or GCV select the last penalty for at least half of the
#'   competing methods.  Ridge regression has another grid and is left out, and
#'   so are the adaptive group Lasso and the methods that have no result.
grid_too_short <- function(results) {
  competing <- vapply(METHODS, function(s) s$group %in% c("graph", "nograph"), NA)
  r <- results[results$method %in% setdiff(names(METHODS)[competing], "ridge") &
                 is.na(results$error), ]
  ## at the first penalty the estimate is zero
  last <- (r$at_edge & r$nonzeros > 0) | (r$at_edge_gcv & r$nonzeros_gcv > 0)
  nrow(r) > 0L && mean(last %in% TRUE) >= 0.5
}

#' Which replications have a grid that is too short?
#'
#' A design with a base has the data of that design, and its replications are
#' treated like those of the base.
short_grids <- function(tasks, out) {
  base <- vapply(tasks$design, function(nm) get_setting(nm)$base, "")
  vapply(rep_file(out, base, tasks$rep), function(file) {
    z <- read_result(file)
    !is.null(z) && grid_too_short(z$results)
  }, NA)
}

#' Methods of a task that are not yet computed with the longer grids
#'
#' @param task a row of task_list() with the output file in the column `new`.
#' @param nuclear whether only the grid of the nuclear norm penalty is longer.
#' @return the names, separated by commas.
methods_left <- function(task, nuclear) {
  wanted <- if (nuclear) "lowrank_sparse" else read_result(task$file)$results$method
  paste(methods_to_do(task$new, wanted, retry = TRUE), collapse = ",")
}

#' Compute the methods in the column `methods` of a task
compute_longer <- function(task) {
  add_methods(task, split_list(task$methods), task$new)
}

opt <- read_options(list(designs = "", reps = "", workers = default_workers(),
                         out = RESULTS), c("nuclear", "list"))
tasks <- task_list(opt$designs, opt$reps, opt$out)
tasks <- tasks[file.exists(tasks$file), ]
tasks <- tasks[if (opt$nuclear) {
  vapply(tasks$design, function(nm) "lowrank_sparse" %in% design_methods(nm), NA)
} else short_grids(tasks, opt$out), ]
message(nrow(tasks), " replication(s)", if (nrow(tasks) > 0L) {
  paste0(": ", paste(tasks$design, "replication", tasks$rep, collapse = ", "))
})
if (!opt$list) {
  tasks$new <- file.path(opt$out, "longer", tasks$design, basename(tasks$file))
  tasks$methods <- vapply(seq_len(nrow(tasks)), function(i) {
    methods_left(tasks[i, ], opt$nuclear)
  }, "")
  open <- nzchar(tasks$methods)
  if (any(!open)) message("already finished: ", sum(!open))
  run_tasks(tasks[open, ], compute_longer, positive_number(opt$workers, "workers"),
            setup = if (opt$nuclear) use_longer_nuclear_grid else use_longer_grids)
}
