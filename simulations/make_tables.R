## make_tables.R ------------------------------------------------------------
## Builds the LaTeX tables of the simulation section from the files written by
## collect.R and, for the computing times, by run_timing.R.
##
## Usage, from the root of the repository:
##   Rscript simulations/make_tables.R [--res simulations/results]
##                                     [--out simulations/tables]
##
## The tables of the paper are table-designs, table-main-*, table-robustness,
## table-ablation and table-conditions.  The tables table-cmp-* of the Supplement
## contain the averages of table-main-* and those of the designs B with their
## standard errors.  Tables whose designs have no results are left out.
## summary.csv has the averages of all scores.
## ---------------------------------------------------------------------------

source(file.path("simulations", "functions.R"))
load_study()
source(file.path("simulations", "labels.R"))

opt <- read_options(list(res = RESULTS, out = file.path("simulations", "tables")))

## ---------------------------------------------------------------------------
## Labels
## ---------------------------------------------------------------------------

## Ridge regression selects no variables, so its support is not evaluated.
NO_SELECTION <- "ridge"

## What distinguishes a design from others with the same dimensions, for the
## captions and titles, and in short form for the columns of a table.
DESIGN_NOTES <- c(
  E.1 = "10\\% of the edges deleted", E.2 = "30\\% of the edges deleted",
  E.3 = "50\\% wrong edges added", E.4 = "15\\% deleted and 15\\% added",
  F.1 = "one spatial matrix for all variable pairs",
  F.2 = "sparse plus rank two", F.3 = "unstructured sparse",
  F.4 = "spatially correlated innovations",
  W.1 = "Jaccard weights", W.2 = "Jaccard weights", W.3 = "Jaccard weights",
  L.1 = "two lags", L.2 = "two lags")
GRAPH_CHANGE <- c(E.1 = "$-10\\%$", E.2 = "$-30\\%$", E.3 = "$+50\\%$",
                  E.4 = "$\\pm 15\\%$")
stopifnot(all(names(DESIGN_NOTES) %in% names(SETTINGS)))

## Columns of the comparison tables.  `best` is the function that finds the
## best value of a column.
COLUMNS <- list(
  F1 = list(label = "$\\mathrm{F}_1$", best = max, support = TRUE),
  F1_adm = list(label = "$\\mathrm{F}_1$, adm.", best = max, support = TRUE),
  F1_pairs = list(label = "$\\mathrm{F}_1$, pairs", best = max, support = TRUE),
  F1_gcv = list(label = "$\\mathrm{F}_1$, GCV", best = max, support = TRUE),
  RelErr = list(label = "Error", best = min, support = FALSE),
  RelErr_gcv = list(label = "Error, GCV", best = min, support = FALSE),
  RelErr_refit = list(label = "Error, refit", best = min, support = FALSE),
  MSFE_ratio = list(label = "MSFE", best = min, support = FALSE),
  MSFE_gcv = list(label = "MSFE, GCV", best = min, support = FALSE),
  RelErr_best = list(label = "Smallest error", best = min, support = FALSE)
)

## Explanations of the columns in the captions.
SCORE_NOTES <- c(
  F1 = "$\\mathrm{F}_1$: agreement of the selected with the true nonzero coefficients.",
  F1_adm = "Adm.: the $\\mathrm{F}_1$ score for the admissible entries only.",
  F1_pairs = "Pairs: agreement of the selected with the true active variable pairs.",
  RelErr = "Error: relative Frobenius error of the estimated transition matrix.",
  RelErr_refit = "Refit: after the least-squares refit.",
  MSFE_ratio = "MSFE: mean squared error of the one-step forecasts divided by that of the forecast zero.",
  gcv = "The tuning parameters are selected by the BIC and, in the columns marked GCV, by generalized cross-validation.")

#' The explanations that belong to some scores, in a table with some methods
score_notes <- function(scores, methods) {
  gcv <- if (any(grepl("_gcv$", scores))) "gcv"
  notes <- SCORE_NOTES[c(intersect(names(SCORE_NOTES), scores), gcv)]
  if (!is.null(gcv) && "ridge" %in% methods) {
    notes <- c(notes, "Ridge regression is tuned by GCV in all columns.")
  }
  paste(notes, collapse = " ")
}

## The captions of these two tables, one in the paper and one in the supplement,
## explain the columns; the others refer to them.
MAIN_TABLE <- "tab:main-A"
FIRST_TABLE <- "tab:cmp-A1"

## ---------------------------------------------------------------------------
## Reading and averaging
## ---------------------------------------------------------------------------

#' The collected results, a list named by the designs in the order of SETTINGS
load_results <- function(dir) {
  out <- list()
  for (nm in names(SETTINGS)) {
    file <- file.path(dir, paste0(nm, ".rds"))
    if (!file.exists(file)) next
    z <- readRDS(file)
    stopifnot(identical(z$design, nm), all(z$results$design == nm))
    out[[nm]] <- z
  }
  if (length(out) == 0L) {
    stop("no collected results in ", dir, "; run simulations/collect.R first",
         call. = FALSE)
  }
  ## A design with the data of another one contains only the methods whose input
  ## differs; the results of the others are those of that design.
  for (nm in names(out)) {
    base <- out[[out[[nm]]$setting$base]]
    if (is.null(base) || identical(base$design, nm)) next
    d <- out[[nm]]$diagnostics
    k <- match(d$rep, base$diagnostics$rep)
    stopifnot(all(d$seed == base$diagnostics$seed[k], na.rm = TRUE))
    r <- out[[nm]]$results
    same <- base$results[base$results$rep %in% d$rep &
                           !base$results$method %in% design_methods(nm), ]
    same <- same[!paste(same$rep, same$method) %in% paste(r$rep, r$method), ]
    same$design <- rep(nm, nrow(same))
    out[[nm]]$results <- bind_rows(list(r, same))
  }
  out
}

#' The values of one score of one method in one design
#'
#' NULL if the method was not computed in the design or if the score is not
#' defined for it.  A score that is missing in some replications only, although
#' the method was computed, is treated as not defined: an average over the
#' remaining replications would refer to other data than the other averages.
#' Replications in which the method ended with an error are left out, and
#' failure_note() reports them.  A method must have a row for every replication.
score_values <- function(z, method, score) {
  r <- z$results[z$results$method == method, ]
  if (nrow(r) == 0L) return(NULL)
  if (nrow(r) != z$n_rep) {
    stop("design ", z$design, ": ", nrow(r), " results of ", method, " in ",
         z$n_rep, " replications; complete the simulations first", call. = FALSE)
  }
  r <- r[is.na(r$error), ]
  if (method %in% NO_SELECTION && isTRUE(COLUMNS[[score]]$support)) return(NULL)
  x <- r[[score]][order(r$rep)]
  if (anyNA(x)) NULL else as.numeric(x)
}

number <- function(x, digits = 3) {
  ## adding zero turns a negative zero into zero
  formatC(round(x, digits) + 0, format = "f", digits = digits)
}

#' Mean with its standard error, in units of the last decimal place, in
#' parentheses as a subscript
cell <- function(x, digits = 3, bold = FALSE, se = TRUE) {
  if (is.null(x) || length(x) == 0L) return("--")
  m <- number(mean(x), digits)
  if (bold) m <- paste0("\\mathbf{", m, "}")
  se <- if (se && length(x) > 1L) {
    paste0("_{(", number(mc_se(x) * 10^digits, 0), ")}")
  } else ""
  paste0("$", m, se, "$")
}

#' Rows of LaTeX cells for some methods and scores
#'
#' The best mean of every column is set in bold; means that are equal when
#' rounded are all marked.
#'
#' @param values function(method, score) that returns the values of a cell.
#' @param methods,scores names of the rows and columns.
#' @param compete the methods among which the best value is determined.
#' @param se whether to show the standard errors.
cell_rows <- function(values, methods, scores, compete = methods, digits = 3,
                      se = TRUE) {
  out <- matrix("", length(methods), length(scores),
                dimnames = list(methods, scores))
  for (s in scores) {
    x <- lapply(stats::setNames(nm = methods), values, s)
    mean_of <- vapply(x, function(v) if (is.null(v)) NA_real_ else
      round(mean(v), digits), numeric(1))
    ok <- names(mean_of) %in% compete & !is.na(mean_of)
    best <- if (sum(ok) > 1L) COLUMNS[[s]]$best(mean_of[ok]) else NA_real_
    out[, s] <- vapply(methods, function(m) {
      cell(x[[m]], digits, se = se,
           bold = ok[[match(m, methods)]] && !is.na(best) && mean_of[[m]] == best)
    }, character(1))
  }
  out
}

## ---------------------------------------------------------------------------
## LaTeX
## ---------------------------------------------------------------------------

tex_table <- function(caption, label, align, body, size = "\\scriptsize", sep = 3) {
  c("\\begin{table}[!tbp]", "\\centering", size,
    sprintf("\\caption{%s}", paste(caption[nzchar(caption)], collapse = " ")),
    sprintf("\\label{%s}", label), sprintf("\\setlength{\\tabcolsep}{%gpt}", sep),
    "\\renewcommand{\\arraystretch}{0.9}",
    sprintf("\\begin{tabular}{%s}", align), "\\hline\\hline", body,
    "\\hline\\hline", "\\end{tabular}", "\\end{table}")
}

tex_row <- function(...) paste0(paste(c(...), collapse = " & "), " \\\\")
tex_title <- function(text, n_col) {
  sprintf("\\multicolumn{%d}{c}{%s} \\\\", n_col, text)
}
tex_subtitle <- function(text, n_col) {
  sprintf("\\multicolumn{%d}{l}{\\textit{%s}} \\\\", n_col, text)
}

design_title <- function(z) {
  cfg <- z$setting
  note <- if (z$design %in% names(DESIGN_NOTES)) {
    paste0(" (", DESIGN_NOTES[[z$design]], ")")
  } else ""
  sprintf("%s%s: $m=%d$, $p=%d$, $T=%d$, $\\rho=%.1f$", z$design, note, cfg$m,
          cfg$p, cfg$T, cfg$rho)
}

#' Enumeration as text, e.g. "A.1, A.2 and A.3"
join <- function(x) {
  if (length(x) < 2L) return(paste(x))
  paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
}

#' Sentence with the numbers of replications of the designs
replication_note <- function(sets) {
  n <- vapply(sets, `[[`, numeric(1), "n_rep")
  if (length(unique(n)) == 1L) {
    return(sprintf("Averages over %d replication%s.", n[1], if (n[1] == 1) "" else "s"))
  }
  parts <- vapply(unique(n), function(k) {
    sprintf("%d replication%s for %s", k, if (k == 1) "" else "s",
            join(names(sets)[n == k]))
  }, character(1))
  sprintf("Averages over %s.", join(parts))
}

#' Sentence on the averages, if the largest standard errors are given in the
#' caption
average_note <- function(sets, errors) {
  if (all(vapply(sets, `[[`, numeric(1), "n_rep") == 1)) {
    return("Results of one replication.")
  }
  paste("Averages over the replications;", errors)
}

#' Sentence that explains the numbers in parentheses, if there are any
se_note <- function(sets) {
  if (all(vapply(sets, `[[`, numeric(1), "n_rep") == 1)) return("")
  "The numbers in parentheses are the standard errors of the averages in units of the last decimal place."
}

#' Sentence with the errors of the methods, if there were any
failure_note <- function(sets, methods) {
  parts <- unlist(lapply(sets, function(z) {
    bad <- z$results[!is.na(z$results$error) & z$results$method %in% methods, ]
    count <- table(factor(bad$method, methods))
    count <- count[count > 0L]
    if (length(count) == 0L) return(NULL)
    name <- long_name(names(count))
    small <- !startsWith(name, "Lasso")
    name[small] <- paste0(tolower(substr(name[small], 1, 1)), substring(name[small], 2))
    sprintf("%s in %d replication%s of %s", name, count,
            ifelse(count == 1L, "", "s"), z$design)
  }))
  if (length(parts) == 0L) return("")
  sprintf("Replications in which a method ended with an error are left out for this method: %s.",
          join(parts))
}

## Label of a method in a table that is not divided into the groups of
## GROUP_TITLES
long_name <- function(method) {
  name <- METHOD_LABELS[method]
  extra <- c(graph = " with the graph", nograph = " without the graph")
  g <- METHOD_GROUP[method]
  unname(paste0(name, ifelse(g %in% names(extra) & method != "ridge", extra[g], "")))
}

#' Sentence that explains the dashes of a comparison table
#'
#' @param methods the methods of the table; only these are mentioned.
dash_note <- function(scores, sets, methods) {
  support <- any(vapply(COLUMNS[scores], `[[`, NA, "support"))
  note <- character(0)
  if ("ridge" %in% methods && support) {
    note <- "ridge regression does not select variables"
  }
  if ("RelErr_refit" %in% scores) {
    without <- c(ridge = "for ridge regression", oracle = "for the oracle",
                 lowrank_sparse = paste("for the low-rank-plus-sparse estimator if",
                                        "its low-rank part is nonzero in a replication"))
    without <- without[names(without) %in% methods]
    if (length(without) > 0L) {
      note <- c(note, paste("a refit is not defined", join(without)))
    }
  }
  if ("F1_pairs" %in% scores && any(c("F.2", "F.3") %in% names(sets))) {
    note <- c(note, "in designs F.2 and F.3 the transition matrix has no block structure, so that variable pairs are not evaluated")
  }
  if ("F.2" %in% names(sets) && support) {
    note <- c(note, paste(
      "in design F.2 all coefficients are nonzero, so that the selection is not",
      "evaluated and the oracle is least squares without restrictions"))
  }
  if (length(note) == 0L) return("")
  paste0("A dash marks an entry that is not applicable: ",
         paste(note, collapse = "; "), ".")
}

## ---------------------------------------------------------------------------
## Tables
## ---------------------------------------------------------------------------

#' Averages with the designs in the columns, for the paper
#'
#' The standard errors are left out; the caption states the largest one of every
#' score.
#'
#' @param store output of load_results().
#' @param designs names of the designs; those without results are left out.
#' @param text first part of the caption.
#' @param label the label.
#' @param score_rows list of character vectors; the scores of a vector are placed
#'   next to each other, and the vectors below each other.
#' @param methods names of the methods.
#' @param heads optional function(design) with a second line of column titles,
#'   and `heads_title` its row name.
#' @param notes further sentences of the caption.
main_table <- function(store, designs, text, label,
                       score_rows = list(c("F1", "F1_pairs"),
                                         c("RelErr", "RelErr_gcv"),
                                         c("RelErr_refit", "MSFE_ratio")),
                       methods = names(METHODS)[!METHOD_GROUP %in% c("ablation", "variant")],
                       heads = NULL, heads_title = "", notes = "") {
  sets <- store[intersect(designs, names(store))]
  if (length(sets) == 0L) return(NULL)
  methods <- Filter(function(m) any(vapply(sets, function(z)
    m %in% z$results$method, logical(1))), methods)
  if (length(methods) == 0L) return(NULL)
  compete <- setdiff(methods, "oracle")
  grouped <- any(METHOD_GROUP[methods] %in% names(GROUP_TITLES))
  widest <- max(lengths(score_rows))
  n_col <- 1L + widest * length(sets)
  body <- character(0)
  for (scores in score_rows) {
    if (length(body) > 0L) body <- c(body, "\\hline")
    cells <- do.call(cbind, lapply(scores, function(s) {
      x <- vapply(sets, function(z) cell_rows(function(m, k) score_values(z, m, k),
        methods, s, compete = compete, se = FALSE)[, 1], character(length(methods)))
      matrix(x, nrow = length(methods))
    }))
    empty <- rep("", (widest - length(scores)) * length(sets))
    head <- vapply(COLUMNS[scores], `[[`, "", "label")
    body <- c(body,
      tex_row("", sprintf("\\multicolumn{%d}{c}{%s}", length(sets), head), empty),
      tex_row("Method", rep(names(sets), length(scores)), empty),
      if (!is.null(heads)) {
        tex_row(heads_title, rep(vapply(names(sets), heads, ""), length(scores)), empty)
      }, "\\hline")
    for (g in unique(METHOD_GROUP[methods])) {
      if (grouped && g %in% setdiff(names(GROUP_TITLES), "oracle")) {
        body <- c(body, tex_subtitle(GROUP_TITLES[[g]], n_col))
      }
      for (k in which(METHOD_GROUP[methods] == g)) {
        body <- c(body, tex_row(METHOD_LABELS[[methods[k]]], cells[k, ], empty))
      }
    }
  }
  scores <- unlist(score_rows)
  largest <- vapply(scores, function(s) max(vapply(sets, function(z) max(vapply(
    methods, function(m) {
      x <- score_values(z, m, s)
      if (length(x) > 1L) mc_se(x) else 0
    }, 0)), 0)), 0)
  short <- vapply(COLUMNS[scores], `[[`, "", "label")
  explained <- c("F1", "F1_pairs", "RelErr", "RelErr_gcv", "RelErr_refit", "MSFE_ratio")
  caption <- c(text,
    if (label == MAIN_TABLE) score_notes(scores, methods) else c(
      sprintf("The scores are explained in Table~\\ref{%s}.", MAIN_TABLE),
      SCORE_NOTES[intersect(setdiff(scores, explained), names(SCORE_NOTES))]),
    average_note(sets, sprintf("the largest standard errors are %s.", join(
      sprintf("%s (%s)", number(largest, 3), short)))),
    sprintf("Bold: best average in a column%s.",
            if ("oracle" %in% methods) " among all methods in the table except the oracle" else ""),
    notes, dash_note(scores, sets, methods), failure_note(sets, methods))
  tex_table(caption, label,
            paste0("@{}l", paste(rep(strrep("c", length(sets)), widest),
                                 collapse = "@{\\hspace{9pt}}"), "@{}"), body,
            size = "\\scriptsize", sep = if (n_col > 11L) 2 else 3)
}

#' Comparison of the methods with standard errors, one block of rows per design,
#' for the supplement
#'
#' @param store output of load_results().
#' @param designs names of the designs; those without results are left out.
#' @param text first part of the caption.
#' @param label the label.
comparison_table <- function(store, designs, text, label,
                             scores = setdiff(names(COLUMNS), "RelErr_best")) {
  sets <- store[intersect(designs, names(store))]
  if (length(sets) == 0L) return(NULL)
  shown <- names(METHODS)[!METHOD_GROUP %in% c("ablation", "variant")]
  n_col <- length(scores) + 1L
  body <- tex_row("Method", vapply(COLUMNS[scores], `[[`, "", "label"))
  for (z in sets) {
    methods <- intersect(shown, z$results$method)
    rows <- cell_rows(function(m, s) score_values(z, m, s), methods, scores,
                      compete = setdiff(methods, "oracle"))
    body <- c(body, "\\hline", tex_title(design_title(z), n_col), "\\hline")
    for (g in unique(METHOD_GROUP[methods])) {
      if (g %in% setdiff(names(GROUP_TITLES), "oracle")) {
        body <- c(body, tex_subtitle(GROUP_TITLES[[g]], n_col))
      }
      for (m in methods[METHOD_GROUP[methods] == g]) {
        body <- c(body, tex_row(METHOD_LABELS[[m]], rows[m, ]))
      }
    }
  }
  shown <- intersect(shown, unlist(lapply(sets, function(z) z$results$method)))
  caption <- c(text, replication_note(sets), se_note(sets),
    if (label == FIRST_TABLE) score_notes(scores, shown) else
      sprintf("The columns are those of Table~\\ref{%s}.", FIRST_TABLE),
    "Bold: best average in a column among all methods in the table except the oracle.",
    dash_note(scores, sets, shown), failure_note(sets, shown))
  tex_table(caption, label, paste0("@{}l", strrep("c", n_col - 1L), "@{}"), body, sep = 1.6)
}

#' The smallest error on the tuning path of every method, for the supplement
#'
#' All designs with one lag and data of their own.
path_table <- function(store) {
  sets <- Filter(function(z) z$setting$base == z$design && z$setting$lag == 1, store)
  sets <- Filter(function(z) !is.null(z$results$RelErr_best), sets)
  if (length(sets) == 0L) return(NULL)
  methods <- names(METHODS)[!METHOD_GROUP %in% c("ablation", "variant")]
  compete <- setdiff(methods, "oracle")
  ## two blocks of designs below each other
  half <- ceiling(length(sets) / 2)
  blocks <- split(sets, seq_along(sets) > half)
  n_col <- 1L + half
  body <- character(0)
  for (block in blocks) {
    empty <- rep("", half - length(block))
    cells <- vapply(block, function(z) cell_rows(function(m, k)
      score_values(z, m, k), methods, "RelErr_best", compete, se = FALSE)[, 1],
      character(length(methods)))
    cells <- matrix(cells, nrow = length(methods))
    if (length(body) > 0L) body <- c(body, "\\hline")
    body <- c(body, tex_row("Method", names(block), empty), "\\hline")
    for (g in unique(METHOD_GROUP[methods])) {
      if (g %in% setdiff(names(GROUP_TITLES), "oracle")) {
        body <- c(body, tex_subtitle(GROUP_TITLES[[g]], n_col))
      }
      for (k in which(METHOD_GROUP[methods] == g)) {
        body <- c(body, tex_row(METHOD_LABELS[[methods[k]]], cells[k, ], empty))
      }
    }
  }
  largest <- max(vapply(sets, function(z) max(vapply(methods, function(m) {
    x <- score_values(z, m, "RelErr_best")
    if (length(x) > 1L) mc_se(x) else 0
  }, 0)), 0))
  caption <- c(
    "Smallest relative Frobenius error among all estimates on the tuning path of a method.",
    "This choice of the tuning parameters needs the true transition matrix and is not available in practice; the table shows whether the order of the methods depends on the criterion that selects the tuning parameters.",
    average_note(sets, sprintf("the largest standard error is %s.", number(largest, 3))),
    "Bold: best average in a column among all methods in the table except the oracle, which has no tuning parameters.",
    failure_note(sets, methods))
  tex_table(caption, "tab:path", paste0("l", strrep("c", half)), body)
}

#' The designs with their realized sparsity and signal strength
#'
#' A design with the data of another one gets no row of its own, unless its
#' number of replications differs; the caption explains it.
design_table <- function(store) {
  base_of <- vapply(store, function(z) z$setting$base, "")
  derived <- names(store)[base_of != names(store)]
  repeated <- Filter(function(x) base_of[[x]] %in% names(store) &&
                       store[[base_of[[x]]]]$n_rep == store[[x]]$n_rep, derived)
  body <- tex_row("Design", "$m$", "$p$", "$T$", "$\\rho$", "$\\pi_\\Theta$",
                  "$s_\\Omega^\\star$", "$s_\\Gamma^\\star$",
                  "$\\|\\mathbf{B}^\\star\\|_0$", "in \\%", "$R^2$", "replications")
  previous <- ""
  for (z in store[setdiff(names(store), repeated)]) {
    cfg <- z$setting; d <- z$diagnostics
    if (substr(z$design, 1, 1) != previous) body <- c(body, "\\hline")
    previous <- substr(z$design, 1, 1)
    ## the blocks describe the truth only if it follows the block model
    blocks <- cfg$truth %in% c("blocks", "shared")
    spread <- if (z$n_rep > 1L) sprintf("_{(%s)}", number(stats::sd(d$R2), 2)) else ""
    body <- c(body, tex_row(
      z$design, cfg$m, cfg$p, cfg$T, number(cfg$rho, 1),
      if (blocks) number(cfg$theta_density, 1) else "--",
      number(mean(d$s_Omega), 0),
      if (blocks) number(mean(d$s_Gamma), 0) else "--",
      number(mean(d$s_B), 0), number(100 * mean(d$nonzero_share), 1),
      paste0("$", number(mean(d$R2), 2), spread, "$"), z$n_rep))
  }
  ## designs with the same note are mentioned together
  explain <- function(designs) {
    note <- DESIGN_NOTES[designs]
    paste(vapply(unique(note), function(x) {
      paste0(join(designs[note == x]), ": ", x)
    }, ""), collapse = "; ")
  }
  sentences <- vapply(unique(base_of[derived]), function(b) {
    own <- derived[base_of[derived] == b]
    sprintf("The data of %s are also used in %s with other input for the methods (%s).",
            b, join(own), explain(own))
  }, "")
  others <- setdiff(intersect(names(DESIGN_NOTES), names(store)), derived)
  caption <- c(
    "Simulation designs.",
    "$\\rho$ is the spectral radius of the transition matrix, $\\pi_\\Theta$ the fraction of the admissible location pairs that have a nonzero coefficient in an active block, $s_\\Omega^\\star$ the number of admissible location pairs, $s_\\Gamma^\\star$ the number of active variable pairs, and $\\|\\mathbf{B}^\\star\\|_0$ the number of nonzero coefficients, also in percent of all coefficients.",
    "$R^2$ is the population value of the one-step predictive $R^2$.",
    "These quantities are random; the table shows their averages over the replications and, for $R^2$, the standard deviation between the replications in parentheses.",
    if (length(others) > 0L) paste0(explain(others), ".") else "",
    if (any(grepl("^L", names(store)))) {
      "With two lags $\\rho$ is the spectral radius of the companion matrix, and the numbers refer to the matrices of both lags together."
    } else "",
    if (any(c("F.2", "F.3") %in% names(store))) {
      "A dash marks quantities that do not describe the transition matrix of the design."
    } else "",
    sentences)
  tex_table(caption, "tab:designs", "lccccccccccc", body)
}

#' Effect of a wrong graph
robustness_table <- function(store) {
  designs <- names(SETTINGS)[vapply(names(SETTINGS), function(x) {
    !is.null(get_setting(x)$graph_perturb)
  }, logical(1))]
  base <- unique(vapply(designs, function(x) get_setting(x)$base, ""))
  if (length(base) != 1L || length(intersect(designs, names(store))) == 0L) return(NULL)
  main_table(store, c(base, designs),
    sprintf("Misspecified spatial graph. All columns use the data of design %s, but the graph that is given to the methods is changed: true edges are deleted ($-$), wrong edges are added ($+$), or both ($\\pm$). The percentages refer to the number of true edges between different locations.", base),
    "tab:robustness",
    score_rows = list(c("F1", "F1_pairs"), c("RelErr", "RelErr_gcv")),
    heads = function(x) if (x == base) "none" else GRAPH_CHANGE[[x]],
    heads_title = "Change of the graph",
    notes = "Methods that do not use the graph have the same results in all columns.")
}

#' Jaccard weights compared with distance weights on the same data
weights_table <- function(store) {
  designs <- names(SETTINGS)[vapply(names(SETTINGS), function(x) {
    get_setting(x)$weight_type == "jaccard"
  }, logical(1))]
  designs <- Filter(function(x) all(c(x, get_setting(x)$base) %in% names(store)),
                    designs)
  if (length(designs) == 0L) return(NULL)
  methods <- names(METHODS)[!METHOD_GROUP %in% c("ablation", "variant") & vapply(METHODS, function(s)
    "weights" %in% s$uses, logical(1))]
  scores <- c("F1", "RelErr")
  body <- c(
    sprintf(" & %s \\\\", paste(sprintf("\\multicolumn{3}{c}{%s}",
      vapply(COLUMNS[scores], `[[`, "", "label")), collapse = " & ")),
    tex_row("Method", rep(c("distance", "Jaccard", "difference"), length(scores))))
  n <- integer(0)
  for (nm in designs) {
    base <- store[[get_setting(nm)$base]]; other <- store[[nm]]
    ## the pairs are the replications that both designs have
    reps <- intersect(base$diagnostics$rep, other$diagnostics$rep)
    seeds <- function(z) z$diagnostics$seed[match(reps, z$diagnostics$rep)]
    stopifnot(identical(seeds(base), seeds(other)))
    n[nm] <- length(reps)
    body <- c(body, "\\hline",
              tex_title(sprintf("Data of design %s", base$design),
                        3L * length(scores) + 1L), "\\hline")
    for (m in methods) {
      cells <- unlist(lapply(scores, function(s) {
        pick <- function(z) {
          r <- z$results[z$results$method == m, ]
          r[[s]][match(reps, r$rep)]
        }
        a <- pick(base); b <- pick(other)
        ok <- !is.na(a) & !is.na(b)
        if (!any(ok)) return(rep("--", 3L))
        c(cell(a[ok]), cell(b[ok]), cell(b[ok] - a[ok]))
      }))
      body <- c(body, tex_row(long_name(m), cells))
    }
  }
  caption <- c(
    "Spatial weights based on the distances between the locations and on the Jaccard index of their neighborhoods, for the methods that use weights.",
    "Within a replication both versions are applied to the same data; the difference is Jaccard minus distance.",
    if ("wlasso" %in% methods) {
      "The Jaccard index is computed from the graph, so that with these weights the weighted Lasso without the graph also receives information about it."
    },
    sprintf("The scores are explained in Table~\\ref{%s}, and the tuning parameters are selected by the BIC.",
            FIRST_TABLE),
    if (length(unique(n)) == 1L) {
      sprintf("Averages over %d replication%s.", n[1], if (n[1] == 1) "" else "s")
    } else {
      sprintf("Averages over %s.", join(sprintf(
        "%d replication%s for %s", n, ifelse(n == 1, "", "s"),
        vapply(names(n), function(x) get_setting(x)$base, ""))))
    },
    if (any(n > 1)) {
      "The numbers in parentheses are the standard errors of the averages and, for the differences, of the average paired difference, in units of the last decimal place."
    },
    failure_note(store[unique(c(vapply(designs, function(x) get_setting(x)$base, ""),
                                designs))], methods))
  tex_table(caption, "tab:weights", paste0("l", strrep("c", 3L * length(scores))), body)
}

#' Variants of the proposed estimator
ablation_table <- function(store, designs) {
  limit <- function(m) METHODS[[m]]$max_q
  main_table(store, designs, "Variants of the proposed estimator.", "tab:ablation",
    score_rows = list(c("F1", "RelErr", "RelErr_gcv")),
    methods = names(METHODS)[METHOD_GROUP %in% c("proposed", "ablation")],
    notes = c(
      "``Without block threshold'' uses only the penalty, that is, $\\eta=0$.",
      "``Without the graph'' replaces the admissible set by all location pairs.",
      "``Initial value only'' is the initial value without the alternating search, with the threshold that the criterion selects for the proposed estimator.",
      "``Initial value selected by the BIC'' uses the BIC instead of GCV for the penalty of the initial value.",
      "``Initial value from the averaged process'' estimates $\\Gamma$ by the Lasso from the averages of the variables over the locations and then the spatial matrices for this $\\Gamma$ with a small penalty; the search starts from the product without a block threshold.",
      sprintf("Because of its computing time, the variant without the graph is computed for $mp\\leq %d$ only. The start from the averaged process is computed for $mp\\leq %d$ only.",
              limit("stVAR_nograph"), limit("stVAR_mean_init"))))
}

#' The conditions and the error bound of Theorem 2 in the simulations
#'
#' Only designs in which the theorem applies: one lag, a transition matrix with
#' the block structure, and the correct graph.  The bound is evaluated in the
#' replications in which both conditions hold.
conditions_table <- function(store) {
  sets <- Filter(function(z) {
    cfg <- z$setting
    cfg$lag == 1 && cfg$truth %in% c("blocks", "shared") && cfg$base == z$design &&
      "stVAR" %in% z$results$method
  }, store)
  if (length(sets) == 0L) return(NULL)
  share <- c(separated = "separable", threshold_between = "by $\\widehat{\\eta}$",
             cond_blocks = "\\ref{cond:sep}", cond_size = "\\ref{cond:size}",
             both = "both", pairs_exact = "exact")
  body <- tex_row("Design", share, "error/bound", "bound/norm", "rounds")
  previous <- ""
  for (z in sets) {
    r <- z$results[z$results$method == "stVAR" & is.na(z$results$error), ]
    r$both <- r$cond_blocks & r$cond_size
    stopifnot(!anyNA(r[c(names(share), "bound_ratio", "bound_relative")]),
              all(r$bound_ratio[r$both] <= 1))
    if (substr(z$design, 1, 1) != previous) body <- c(body, "\\hline")
    previous <- substr(z$design, 1, 1)
    body <- c(body, tex_row(
      z$design, vapply(names(share), function(k) number(mean(r[[k]]), 2), ""),
      if (any(r$both)) c(number(max(r$bound_ratio[r$both]), 2),
                         number(mean(r$bound_relative[r$both]), 1)) else c("--", "--"),
      number(mean(r$iterations), 1)))
  }
  caption <- c(
    "The conditions and the error bound of Theorem~\\ref{thm:2} for the tuning parameters selected by the BIC, in the designs with the correct graph.",
    "The first six columns give the fraction of the replications in which a statement holds.",
    "Separable: every active block of the initial value has a larger Frobenius norm than every inactive one, so that a threshold with \\eqref{eq:separation} exists.",
    "By $\\widehat{\\eta}$: the selected threshold satisfies \\eqref{eq:separation}.",
    "\\ref{cond:sep}, \\ref{cond:size} and both: the conditions of the theorem.",
    "Exact: exactly the active variable pairs are selected.",
    "Error/bound and bound/norm refer to the replications in which both conditions hold. Error/bound is the largest value of $\\|\\widehat{\\mathbf{B}}_i-\\mathbf{B}_i^\\star\\|_F/(2r_i)$ over all variables and replications. Bound/norm is the average over these replications of the largest value of $2r_i/\\|\\mathbf{B}_i^\\star\\|_F$ among the variables.",
    "Rounds: average number of rounds of the alternating search.")
  tex_table(caption, "tab:conditions", "lccccccccc", body)
}

#' The adaptive group Lasso with two choices of the degrees of freedom
#'
#' The estimates on its path are the same; only the selection differs.
agroup_table <- function(store) {
  sets <- Filter(function(z) {
    grepl("^[A-F]", z$design) && "graph_agroup_count" %in% z$results$method
  }, store)
  if (length(sets) == 0L) return(NULL)
  methods <- c("stVAR", "graph_agroup", "graph_agroup_count")
  scores <- c("F1", "RelErr", "RelErr_gcv")
  body <- c(
    sprintf(" & %s \\\\", paste(sprintf("\\multicolumn{3}{c}{%s}",
      vapply(COLUMNS[scores], `[[`, "", "label")), collapse = " & ")),
    tex_row("", rep(c("Proposed", "\\multicolumn{2}{c}{Adaptive}"), length(scores))),
    tex_row("Design", rep(c("", "unbiased", "count"), length(scores))))
  previous <- ""
  for (z in sets) {
    if (substr(z$design, 1, 1) != previous) body <- c(body, "\\hline")
    previous <- substr(z$design, 1, 1)
    body <- c(body, tex_row(z$design, unlist(lapply(scores, function(s) {
      vapply(methods, function(m) cell(score_values(z, m, s)), "")
    }))))
  }
  caption <- c(
    "Adaptive group Lasso with two choices of the degrees of freedom in the BIC and in GCV: the unbiased estimate and the number of nonzero coefficients (count).",
    "For comparison, the results of the proposed estimator are repeated.",
    sprintf("The columns are those of Table~\\ref{%s}.", FIRST_TABLE),
    replication_note(sets), se_note(sets),
    if ("F.2" %in% names(sets)) {
      "In design F.2 all coefficients are nonzero, so that the selection is not evaluated."
    }, failure_note(sets, methods))
  tex_table(caption, "tab:agroup", paste0("l", strrep("c", 9)), body)
}

#' Computing times from run_timing.R
timing_table <- function(file) {
  if (!file.exists(file)) return(NULL)
  r <- readRDS(file)$results
  designs <- intersect(names(SETTINGS), r$design)
  methods <- intersect(names(METHODS)[METHOD_GROUP != "variant"], r$method)
  n <- vapply(designs, function(d) max(table(r$method[r$design == d])), 1L)
  body <- c(tex_row("Method", designs), "\\hline")
  for (m in methods) {
    cells <- vapply(designs, function(d) {
      x <- r$seconds[r$design == d & r$method == m]
      if (length(x) == 0L || anyNA(x)) "--" else number(mean(x), 1)
    }, "")
    body <- c(body, tex_row(paste0(
      if (METHOD_GROUP[[m]] == "ablation") "Proposed: " else "", long_name(m)), cells))
  }
  caption <- c(
    "Computing time in seconds for one data set, including the selection of the tuning parameters and the refits.",
    paste0(if (length(unique(n)) == 1L) sprintf("Averages over %d replication%s", n[1],
                                                 if (n[1] == 1L) "" else "s") else
             paste("Averages over", join(sprintf("%d replication%s for %s", n,
                                                 ifelse(n == 1L, "", "s"), designs))),
           ". The methods were computed one after the other in a process with one thread."),
    "A dash means that the method was not computed for the design.")
  tex_table(caption, "tab:timing", paste0("l", strrep("r", length(designs))), body,
            size = "\\small")
}

## ---------------------------------------------------------------------------
## Output
## ---------------------------------------------------------------------------

store <- load_results(opt$res)
message("designs with results: ", paste(names(store), collapse = ", "))
incomplete <- Filter(function(z) z$n_rep < z$n_planned, store)
if (length(incomplete) > 0L) {
  message("fewer replications than planned: ", paste0(
    names(incomplete), " (", vapply(incomplete, `[[`, 1, "n_rep"), "/",
    vapply(incomplete, `[[`, 1, "n_planned"), ")", collapse = ", "))
}
dir.create(opt$out, recursive = TRUE, showWarnings = FALSE)

save_table <- function(lines, file) {
  if (is.null(lines)) {
    message("no results for ", file)
    return(invisible())
  }
  writeLines(lines, file.path(opt$out, file))
  message("wrote ", file.path(opt$out, file))
}

## --- tables of the paper ----------------------------------------------------
save_table(design_table(store), "table-designs.tex")
save_table(main_table(store, sprintf("A.%d", 1:6),
  "Comparison of the methods in the designs A.", MAIN_TABLE), "table-main-A.tex")
save_table(main_table(store, c("C.1", "C.2", "D.1", "D.2", "D.3"),
  "Comparison of the methods for a smaller spectral radius (C) and when only a part of the admissible location pairs is active (D).",
  "tab:main-CD", score_rows = list(c("F1", "F1_adm"), c("RelErr", "RelErr_gcv"),
                                   c("RelErr_refit", "MSFE_ratio"))),
  "table-main-CD.tex")
save_table(main_table(store, sprintf("F.%d", 1:4),
  "Comparison of the methods for data with another structure. F.1: matrix autoregression; F.2: low rank plus sparse; F.3: sparse without block structure; F.4: spatially correlated innovations.",
  "tab:main-F", score_rows = list(c("F1", "F1_adm", "MSFE_ratio"),
                                  c("RelErr", "RelErr_gcv", "RelErr_refit"))),
  "table-main-F.tex")
save_table(robustness_table(store), "table-robustness.tex")
save_table(ablation_table(store, c("A.1", "D.1", "C.1", "D.2")), "table-ablation.tex")
save_table(conditions_table(store), "table-conditions.tex")

## --- tables of the supplement -----------------------------------------------
PAGES <- list(
  "tab:cmp-A1" = c("A.1", "A.2", "A.3"), "tab:cmp-A2" = c("A.4", "A.5", "A.6"),
  "tab:cmp-B1" = c("B.1", "B.2"), "tab:cmp-B2" = c("B.3", "B.4"),
  "tab:cmp-C" = c("C.1", "C.2"), "tab:cmp-D" = c("D.1", "D.2", "D.3"),
  "tab:cmp-F1" = c("F.1", "F.2"), "tab:cmp-F2" = c("F.3", "F.4"))
for (label in names(PAGES)) {
  save_table(comparison_table(store, PAGES[[label]],
    sprintf("Results with standard errors for the designs %s.", join(PAGES[[label]])),
    label), paste0("table-", sub("tab:", "", label), ".tex"))
}
save_table(path_table(store), "table-path.tex")
save_table(agroup_table(store), "table-agroup.tex")
save_table(weights_table(store), "table-weights.tex")
save_table(comparison_table(store, c("L.1", "L.2"),
  "Comparison of the methods for processes with two lags. The scores refer to the matrices of both lags. The table contains the methods whose implementation allows two lags.",
  "tab:lag2"), "table-lag2.tex")
save_table(timing_table(file.path(opt$res, "timing.rds")), "table-timing.tex")

## --- averages of all scores -------------------------------------------------
summary <- do.call(rbind, lapply(store, function(z) {
  r <- z$results
  scores <- names(EMPTY_SCORES)
  do.call(rbind, lapply(intersect(names(METHODS), r$method), function(m) {
    own <- r[r$method == m, ]
    own[setdiff(c(scores, "seconds"), names(own))] <- NA
    means <- vapply(own[c(scores, "seconds")], function(x)
      if (all(is.na(x))) NA_real_ else mean(as.numeric(x), na.rm = TRUE), numeric(1))
    data.frame(design = z$design, method = m, replications = nrow(own),
               errors = sum(!is.na(own$error)), as.list(means))
  }))
}))
utils::write.csv(summary, file.path(opt$out, "summary.csv"), row.names = FALSE)
message("wrote ", file.path(opt$out, "summary.csv"))
