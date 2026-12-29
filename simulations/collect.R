## collect.R ----------------------------------------------------------------
## Merges the files of the single replications into one file per design,
## <out>/<design>.rds, from which make_tables.R and make_figures.R read the
## results.
##
## Usage, from the root of the repository, with the options --designs and --out
## of run_simulation.R:
##   Rscript simulations/collect.R
##
## The script prints what a reader of the tables has to know: missing
## replications, errors, warnings, and estimates whose computation did not
## converge.
##
## A file contains a list with
##   design, setting    the name and the parameters of the design;
##   results            one row per replication and method, see methods.R;
##   diagnostics        one row per replication, see design_data();
##   runs               times and software versions of the computations;
##   n_rep, n_planned   numbers of finished and planned replications;
##   longer             the replications with the longer grids of longer_grids.R.
## ---------------------------------------------------------------------------

source(file.path("simulations", "functions.R"))
load_study()

opt <- read_options(list(designs = "", out = RESULTS))
for (nm in select_designs(opt$designs)) {
  files <- list.files(file.path(opt$out, "reps", nm), full.names = TRUE,
                      pattern = "^rep_[0-9]+\\.rds$")
  if (length(files) == 0L) {
    message(nm, ": no results")
    next
  }
  parts <- lapply(files, read_result)
  ## the methods that were computed again, see longer_grids.R
  again <- file.path(opt$out, "longer", nm, basename(files))
  longer <- file.exists(again)
  parts[longer] <- Map(merge_result, parts[longer], lapply(again[longer], read_result))
  results <- bind_rows(lapply(parts, `[[`, "results"))
  diagnostics <- bind_rows(lapply(parts, `[[`, "diagnostics"))
  rownames(results) <- rownames(diagnostics) <- NULL
  stopifnot(all(results$design == nm), !anyDuplicated(diagnostics$rep),
            !anyDuplicated(results[c("rep", "method")]))
  runs <- bind_rows(lapply(seq_along(parts), function(i) {
    cbind(rep = diagnostics$rep[i], parts[[i]]$runs)
  }))
  saveRDS(list(design = nm, setting = get_setting(nm), results = results,
               diagnostics = diagnostics, runs = runs, n_rep = length(files),
               longer = diagnostics$rep[longer], n_planned = planned_reps(nm)),
          file.path(opt$out, paste0(nm, ".rds")))

  notes <- character(0)
  list_counts <- function(x) paste0(names(x), " ", x, collapse = ", ")
  if (any(longer)) {
    notes <- c(notes, paste("longer grids in replication",
                            paste(diagnostics$rep[longer], collapse = ", ")))
  }
  if (length(files) < planned_reps(nm)) {
    notes <- c(notes, paste(planned_reps(nm) - length(files), "still missing"))
  }
  count <- table(factor(results$method, design_methods(nm)))
  if (any(count < length(files))) {
    notes <- c(notes, paste("not in every replication:",
                            paste(names(count)[count < length(files)], collapse = ", ")))
  }
  problems <- list(errors = !is.na(results$error),
                   warnings = !is.na(results$warning),
                   "not converged" = !is.na(results$converged) & !results$converged)
  for (k in names(problems)) {
    bad <- table(results$method[problems[[k]]])
    if (length(bad) > 0L) notes <- c(notes, paste0(k, ": ", list_counts(bad)))
  }
  message(nm, ": ", length(files), " replications",
          if (length(notes) > 0L) paste0(" (", paste(notes, collapse = "; "), ")"))
}
