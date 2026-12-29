## additional_checks.R ------------------------------------------------------
## Three small computations that the text of the paper mentions and that are in
## none of its tables.
##
## 1. Signs.  The predictive R^2 and the size of the coefficients in the designs A
##    and D if all coefficients were positive (Section 4.1).
## 2. Degrees of freedom of the group Lasso.  For the group Lasso with the graph
##    in design C.2, how much the BIC charges for one nonzero coefficient, and
##    which model it selects if the number of nonzero coefficients is used as the
##    degrees of freedom (Section 4.4).
## 3. Grid of kappa.  In some designs the criteria often select the smallest value
##    of the grid for the proposed estimator.  Some replications are fitted again
##    with seven further values of the same spacing (Supplement, Additional
##    Simulation Results).
##
## Usage, from the root of the repository:
##   Rscript simulations/additional_checks.R [--workers 8]
## The results are printed.  The files of the other scripts are not needed.  The
## script takes about 20 minutes with twelve processes.
## ---------------------------------------------------------------------------

source(file.path("simulations", "functions.R"))
load_study()
opt <- read_options(list(workers = default_workers()))

#' Predictive R^2 and average size of the nonzero coefficients with random signs,
#' as in the study, and with positive signs
check_signs <- function(task) {
  cfg <- get_setting(task$design)
  draw <- function(sign_flip) {
    set.seed(design_seed(task$design, task$rep))
    coords <- generate_locations(cfg$p, n_clusters = cfg$n_clusters)
    B <- generate_parameters(cfg$m, cfg$p,
                             build_spatial_graph(coords, q = cfg$graph_q)$Omega,
                             rho = cfg$rho, theta_density = cfg$theta_density,
                             sign_flip = sign_flip)$Bmat
    c(R2 = process_snr(B, cfg$sigma)[["R2"]], size = mean(abs(B[B != 0])))
  }
  random <- draw(TRUE)
  positive <- draw(FALSE)
  data.frame(design = task$design, R2_random = random[["R2"]],
             R2_positive = positive[["R2"]],
             size_ratio = random[["size"]] / positive[["size"]])
}

#' Charge of the BIC per nonzero coefficient, and the number of nonzero
#' coefficients of the model selected with the other degrees of freedom
check_group_lasso <- function(task) {
  d <- design_data(task$design, task$rep)
  fit <- METHODS$graph_group$fit(d, list())
  log_T <- log(make_design(d$X)$T)
  other <- fit$bic_path + (fit$nnz_path - fit$df_path) * log_T
  data.frame(charge = log_T * fit$df_path[fit$index] / fit$nnz_path[fit$index],
             nonzeros = fit$nnz_path[which.min(other)])
}

#' Change of the relative errors of the proposed estimator with the longer grid
check_kappa_grid <- function(task) {
  d <- design_data(task$design, task$rep)
  B <- d$params$Bmat
  n <- formals(stvar_fit)$n_kappa
  ratio <- formals(stvar_fit)$kappa_ratio
  errors <- function(further) {
    fit <- stvar_fit(d$X, d$Omega, d$W, lag = d$lag, n_kappa = n + further,
                     kappa_ratio = ratio^((n + further - 1) / (n - 1)))
    vapply(fit[c("Bmat", "Bmat_gcv")],
           function(M) sqrt(sum((M - B)^2) / sum(B^2)), 1)
  }
  change <- errors(7) - errors(0)
  data.frame(design = task$design, BIC = change[[1]], GCV = change[[2]])
}

#' Results of `f` for the first `reps` replications of the designs
compute_all <- function(designs, reps, f) {
  tasks <- Map(function(design, rep) list(design = design, rep = rep),
               rep(designs, reps), sequence(reps))
  do.call(rbind, unname(parallel::clusterApplyLB(cl, tasks, f)))
}

cl <- start_processes(positive_number(opt$workers, "workers"))

designs <- c("A.6", "A.5", "A.4", "A.3", "A.2", "A.1", "D.3", "D.2", "D.1")
x <- compute_all(designs, vapply(designs, planned_reps, 1L), check_signs)
message("\n1. medians over the replications; size_ratio is the average size of the ",
        "coefficients\n   with random signs divided by that with positive signs")
print(stats::aggregate(cbind(R2_random, R2_positive, size_ratio) ~ design, x,
                       stats::median), digits = 2)

x <- compute_all("C.2", planned_reps("C.2"), check_group_lasso)
message("\n2. group Lasso with the graph in design C.2, ", nrow(x), " replications",
        "\n   average charge of the BIC per nonzero coefficient: ",
        round(mean(x$charge), 2),
        "\n   replications in which the BIC with the number of nonzero ",
        "coefficients selects zero: ", sum(x$nonzeros == 0))

x <- compute_all(c("B.4", "A.4", "B.3"), c(3L, 6L, 6L), check_kappa_grid)
message("\n3. change of the relative error of the proposed estimator with seven ",
        "further values of kappa")
print(stats::aggregate(cbind(BIC, GCV) ~ design, x, mean), digits = 2)
message("   largest change in a single replication: ",
        signif(max(abs(x[c("BIC", "GCV")])), 2))

parallel::stopCluster(cl)
