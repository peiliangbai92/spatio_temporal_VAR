## run_timing.R -------------------------------------------------------------
## Computing times of the methods.  They are measured separately from the study,
## in one process with one thread and one method at a time, because the times of
## the study depend on the number of processes that run at the same time.  The
## computer should do nothing else meanwhile.
##
## Usage, from the root of the repository:
##   Rscript simulations/run_timing.R [--designs A.1,A.4,A.5] [--reps n]
##                                    [--methods ...] [--out simulations/results]
## Without --reps the numbers of replications are those of the paper, three for
## A.1 and A.4 and one for A.5.  The result is <out>/timing.rds, a list with
## `results` (one row per replication and method), `date` and `session`.  It is
## written after every replication and replaces an earlier file.
## ---------------------------------------------------------------------------

source(file.path("simulations", "functions.R"))
load_study()

#' Computing times of some methods for one replication of a design
measure <- function(design, rep, methods) {
  ## Otherwise glmnet would be loaded in the first Lasso fit and count as
  ## computing time of that method.
  invisible(loadNamespace("glmnet"))
  d <- design_data(design, rep)
  do.call(rbind, lapply(methods, function(m) {
    invisible(gc())
    t0 <- proc.time()[["elapsed"]]
    fit <- tryCatch(suppressWarnings(METHODS[[m]]$fit(d, list())),
                    error = function(e) NULL)
    seconds <- proc.time()[["elapsed"]] - t0
    message(sprintf("%s replication %d  %-16s %8.1f s", design, rep, m, seconds))
    data.frame(design = design, rep = rep, method = m,
               seconds = if (is.null(fit)) NA else seconds)
  }))
}

opt <- read_options(list(designs = "A.1,A.4,A.5", reps = "", methods = "", out = RESULTS))
dir.create(opt$out, recursive = TRUE, showWarnings = FALSE)
file <- file.path(opt$out, "timing.rds")
cl <- start_processes(1L, nice = 0)
tab <- NULL
for (nm in select_designs(opt$designs)) {
  methods <- design_methods(nm, select_methods(opt$methods))
  ## a method that only reads off the fit of another one has no time of its own
  methods <- Filter(function(x) is.null(METHODS[[x]]$needs), methods)
  n <- if (nzchar(opt$reps)) positive_number(opt$reps, "reps") else
    if (nm %in% c("A.1", "A.4")) 3L else 1L
  for (r in seq_len(n)) {
    tab <- rbind(tab, parallel::clusterCall(cl, measure, nm, r, methods)[[1]])
    saveRDS(list(results = tab, date = Sys.time(), session = utils::sessionInfo()), file)
  }
}
parallel::stopCluster(cl)
message("wrote ", file)
