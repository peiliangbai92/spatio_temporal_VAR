## run_simulation.R ---------------------------------------------------------
## Computes the replications of the simulation study on several processes.
##
## Usage, from the root of the repository:
##   Rscript simulations/run_simulation.R
##   Rscript simulations/run_simulation.R --designs A.1,F --reps 5 --workers 8
## Options:
##   --designs   comma-separated designs or initial letters, e.g. "A.1,F";
##               default: all
##   --reps      number n of replications, which are numbered 1 to n; default:
##               the numbers of the paper, see planned_reps() in settings.R
##   --methods   comma-separated names of METHODS in methods.R; default: all.
##               They are added to the result files that exist already.
##   --workers   number of processes; default: the number of cores that R detects
##               minus two
##   --out       output folder; default: simulations/results
##   --retry     compute the methods again that ended with an error
##
## A replication is stored in <out>/reps/<design>/rep_<number>.rds, a list with
##   setting       the parameters of the design;
##   results       one row per method, see methods.R;
##   diagnostics   one row, see design_data() in settings.R;
##   runs          one row per computation: time of completion, computing time and
##                 software versions;
##   session       the session information of the last computation.
##
## Finished replications are skipped.  After an interruption the same command
## therefore continues the study.  Two runs that compute the same designs should
## not be started at the same time.
##
## A change of the code does not lead to a new computation.  Delete the old
## results or use another output folder in this case.
## ---------------------------------------------------------------------------

source(file.path("simulations", "functions.R"))
load_study()

opt <- read_options(list(designs = "", reps = "", methods = "",
                         workers = default_workers(), out = RESULTS), "retry")
workers <- positive_number(opt$workers, "workers")
methods <- select_methods(opt$methods)
tasks <- task_list(opt$designs, opt$reps, opt$out)
used <- vapply(tasks$design, function(nm) length(design_methods(nm, methods)) > 0L, NA)
if (!all(used)) {
  message("none of these methods is computed in the designs ",
          paste(unique(tasks$design[!used]), collapse = ", "))
  tasks <- tasks[used, ]
}
open <- vapply(seq_len(nrow(tasks)), function(i) {
  length(methods_to_do(tasks$file[i], design_methods(tasks$design[i], methods),
                       opt$retry)) > 0L
}, NA)
message(sum(!open), " of ", nrow(tasks), " replications are finished")
run_tasks(tasks[open, ], compute_task, workers, methods = methods, retry = opt$retry)
