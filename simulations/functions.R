## functions.R --------------------------------------------------------------
## Functions shared by the scripts of the simulation study: loading of the code,
## options, the list of tasks, the result files, and the computation on several
## processes.
##
## A task is one replication of one design.  Its results are written to
## <out>/reps/<design>/rep_XXX.rds, see run_replication() in methods.R.
## ---------------------------------------------------------------------------

#' Load the code of the study
#'
#' The functions of the folder R get an environment of their own on the search
#' path, so that they do not depend on the variables of a script.  settings.R and
#' methods.R are loaded into the workspace.
load_study <- function() {
  if (!all(file.exists("R", file.path("simulations", "settings.R")))) {
    stop("the scripts have to be run from the root of the repository", call. = FALSE)
  }
  if (getRversion() < "4.0.0") {
    stop("the simulation study needs R 4.0.0 or later", call. = FALSE)
  }
  if (!requireNamespace("glmnet", quietly = TRUE)) {
    stop("the simulation study needs the package glmnet", call. = FALSE)
  }
  if ("stvar" %in% search()) detach("stvar", character.only = TRUE)
  env <- attach(NULL, name = "stvar", warn.conflicts = FALSE)
  for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) {
    sys.source(f, envir = env)
  }
  ## methods are not found on the search path
  registerS3method("print", "stvar", env$print.stvar)
  registerS3method("print", "varfit", env$print.varfit)
  registerS3method("predict", "stvar", env$predict.stvar)
  for (f in c("settings.R", "methods.R")) {
    sys.source(file.path("simulations", f), envir = globalenv())
  }
}

## ---------------------------------------------------------------------------
## Options
## ---------------------------------------------------------------------------

#' Read `--name value` options and `--name` switches from the command line
#'
#' An unknown argument is an error, so that a misspelled option cannot start a
#' longer computation than intended.
#'
#' @param values named list with the default values.
#' @param switches names of the options without a value.
read_options <- function(values, switches = character(0),
                         args = commandArgs(trailingOnly = TRUE)) {
  out <- c(values, stats::setNames(as.list(rep(FALSE, length(switches))), switches))
  i <- 1L
  while (i <= length(args)) {
    name <- sub("^--", "", args[i])
    if (!startsWith(args[i], "--") || !name %in% names(out)) {
      stop("unknown argument '", args[i], "'; options: ",
           paste0("--", names(out), collapse = ", "), call. = FALSE)
    }
    if (name %in% switches) {
      out[[name]] <- TRUE
      i <- i + 1L
    } else {
      if (i == length(args) || startsWith(args[i + 1L], "--")) {
        stop("--", name, " needs a value", call. = FALSE)
      }
      out[[name]] <- args[i + 1L]
      i <- i + 2L
    }
  }
  out
}

RESULTS <- file.path("simulations", "results")

#' A whole number of at least one, given as text
positive_number <- function(x, option) {
  n <- suppressWarnings(as.integer(x))
  if (is.na(n) || n < 1L) stop("--", option, " has to be a positive number", call. = FALSE)
  n
}

split_list <- function(x) {
  x <- trimws(strsplit(x, ",", fixed = TRUE)[[1]])
  x[nzchar(x)]
}

#' Names of designs from a list like "A.1,F", where F stands for F.1 to F.4
select_designs <- function(x) {
  x <- split_list(x)
  if (length(x) == 0L) return(names(SETTINGS))
  initial <- substr(names(SETTINGS), 1, 1)
  unknown <- setdiff(x, c(names(SETTINGS), initial))
  if (length(unknown) > 0L) {
    stop("unknown design: ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  names(SETTINGS)[names(SETTINGS) %in% x | initial %in% x]
}

select_methods <- function(x) {
  x <- split_list(x)
  if (length(x) == 0L) names(METHODS) else x
}

## ---------------------------------------------------------------------------
## Tasks and result files
## ---------------------------------------------------------------------------

rep_file <- function(out, design, rep) {
  file.path(out, "reps", design, sprintf("rep_%03d.rds", rep))
}

#' Data frame of the tasks, the designs of the largest dimension first
#'
#' With this order no process is left alone with a long task at the end.
#'
#' @param designs,reps values of the options of these names; without a number of
#'   replications the numbers of the paper are used.
#' @param out output folder.
task_list <- function(designs = "", reps = "", out = RESULTS) {
  tab <- do.call(rbind, lapply(select_designs(designs), function(nm) {
    n <- if (nzchar(reps)) positive_number(reps, "reps") else planned_reps(nm)
    cfg <- get_setting(nm)
    data.frame(design = nm, rep = seq_len(n), q = cfg$m * cfg$p)
  }))
  tab <- tab[order(-tab$q), ]
  tab$file <- rep_file(out, tab$design, tab$rep)
  rownames(tab) <- NULL
  tab
}

#' Read a result file; NULL if it does not exist
#'
#' Results of a design whose parameters have been changed in the meantime are an
#' error, so that they are not combined with new ones.
read_result <- function(file) {
  if (!file.exists(file)) return(NULL)
  z <- tryCatch(readRDS(file), error = function(e) {
    stop("cannot read ", file, ": ", conditionMessage(e), call. = FALSE)
  })
  if (!is.null(z$setting) && !identical(z$setting, get_setting(z$setting$name))) {
    stop(file, " was computed with other parameters of design ", z$setting$name,
         "; delete the old results or use another output folder", call. = FALSE)
  }
  z
}

#' Methods of a task that are not in its result file
#'
#' @param wanted names of the methods, as returned by design_methods().
#' @param retry whether a method that ended with an error counts as missing.
methods_to_do <- function(file, wanted, retry = FALSE) {
  old <- read_result(file)$results
  setdiff(wanted, old$method[is.na(old$error) | !retry])
}

#' Row-bind data frames with different columns; missing entries are NA
bind_rows <- function(parts) {
  parts <- parts[vapply(parts, NROW, integer(1)) > 0L]
  columns <- unique(unlist(lapply(parts, names)))
  do.call(rbind, lapply(parts, function(x) {
    x[setdiff(columns, names(x))] <- NA
    x[columns]
  }))
}

#' Add the new rows of a task to those of its result file
merge_result <- function(old, new) {
  if (is.null(old)) return(new)
  keep <- !old$results$method %in% new$results$method
  r <- bind_rows(list(new$results, old$results[keep, ]))
  new$results <- r[order(match(r$method, names(METHODS))), ]
  new$runs <- bind_rows(list(old$runs, new$runs))
  new
}

## The file is written under another name and then renamed, so that an
## interruption never leaves an incomplete result file.  On Windows a file cannot
## be replaced while another program has it open, hence the repetitions.
write_result <- function(z, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  tmp <- sprintf("%s.tmp%d", file, Sys.getpid())
  saveRDS(z, tmp)
  for (attempt in 1:10) {
    if (suppressWarnings(file.rename(tmp, file))) return(invisible(file))
    Sys.sleep(0.5)
  }
  stop("cannot write ", file)
}

## ---------------------------------------------------------------------------
## Several processes
## ---------------------------------------------------------------------------

## Default number of processes: two cores are left free.  An R session has at most
## 128 connections, and every process needs one.
default_workers <- function() {
  cores <- parallel::detectCores(logical = FALSE)
  as.character(max(1L, min(120L, cores - 2L), na.rm = TRUE))
}

#' Start R processes that have loaded the code of the study
#'
#' Every process uses one thread for matrix products.  The matrix library reads
#' this setting when it is loaded, so it has to be made before the process
#' starts.
#'
#' @param n number of processes.
#' @param nice their priority, from 0 (normal) to 19 (lowest).
#' @return a cluster of the package parallel, to be ended with stopCluster().
start_processes <- function(n, nice = 15) {
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
             MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
  cl <- parallel::makePSOCKcluster(n, outfile = "")
  parallel::clusterCall(cl, function(dir, lib, nice) {
    .libPaths(lib)
    setwd(dir)
    source(file.path("simulations", "functions.R"), local = globalenv())
    load_study()
    tools::psnice(value = nice)
    NULL
  }, getwd(), .libPaths(), nice)
  cl
}

#' Apply a function to every row of a table of tasks, on several processes
#'
#' An error in one task does not affect the others.  All errors are listed again
#' at the end.
#'
#' @param tasks data frame with the columns `design` and `rep`.
#' @param compute function whose first argument is a row of `tasks`; it returns
#'   the text of a message.
#' @param workers number of processes.
#' @param ... further arguments of `compute`.
#' @param setup optional function without arguments that is called in every
#'   process first.
run_tasks <- function(tasks, compute, workers, ..., setup = NULL) {
  if (nrow(tasks) == 0L) return(invisible())
  cl <- start_processes(min(workers, nrow(tasks)))
  on.exit(try(parallel::stopCluster(cl), silent = TRUE))
  if (!is.null(setup)) {
    parallel::clusterCall(cl, function(setup) { setup(); NULL }, setup)
  }
  rows <- lapply(seq_len(nrow(tasks)), function(i) tasks[i, ])
  failed <- tryCatch(
    unlist(parallel::clusterApplyLB(cl, rows, try_task, compute = compute, ...)),
    error = function(e) {
      stop("a process has ended unexpectedly, for example for lack of memory (",
           conditionMessage(e), "). The same command continues with the missing ",
           "replications; --workers sets a smaller number of processes.", call. = FALSE)
    })
  failed <- failed[!is.na(failed)]
  if (length(failed) > 0L) {
    message(paste(failed, collapse = "\n"))
    stop(length(failed), " task(s) failed", call. = FALSE)
  }
  invisible()
}

## Prints the message that compute() returns for a task, or the text of an error.
## The value is NA or this text.
try_task <- function(task, compute, ...) {
  time <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S  ")
  tryCatch({
    text <- compute(task, ...)
    message(time(), text)
    NA_character_
  }, error = function(e) {
    text <- paste0(task$design, " replication ", task$rep, ": ", conditionMessage(e))
    message(time(), "FAILED: ", text)
    text
  })
}

#' Compute some methods of a task and add them to a result file
#'
#' @param task a row of task_list().
#' @param methods names of the methods.
#' @param file the result file.
#' @return a message with the computing time and the errors.
add_methods <- function(task, methods, file) {
  name <- paste(task$design, "replication", task$rep)
  if (length(methods) == 0L) return(paste0(name, ": finished by another run"))
  z <- run_replication(task$design, task$rep, methods)
  write_result(merge_result(read_result(file), z), file)
  n <- nrow(z$results)
  bad <- z$results[!is.na(z$results$error), ]
  paste0(name, ": ", n, if (n == 1L) " method in " else " methods in ",
         round(z$runs$seconds), " s",
         if (nrow(bad) > 0L) paste0("; error in ", bad$method, " (", bad$error, ")",
                                    collapse = ""))
}

#' Compute the missing methods of a task
#'
#' @param methods,retry see methods_to_do().
compute_task <- function(task, methods = names(METHODS), retry = FALSE) {
  add_methods(task, methods_to_do(task$file, design_methods(task$design, methods),
                                  retry), task$file)
}
