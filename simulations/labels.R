## labels.R -----------------------------------------------------------------
## Names of the methods in the tables and the figure of the paper.  Used by
## make_tables.R and make_figures.R.
## ---------------------------------------------------------------------------

METHOD_LABELS <- c(
  stVAR           = "Proposed",
  stVAR_t0        = "Without block threshold",
  stVAR_nograph   = "Without the graph",
  stVAR_start     = "Initial value only",
  stVAR_bic_start = "Initial value selected by the BIC",
  stVAR_mean_init = "Initial value from the averaged process",
  graph_lasso     = "Lasso",
  graph_wlasso    = "Weighted Lasso",
  graph_group     = "Group Lasso",
  graph_sgl       = "Sparse group Lasso",
  graph_agroup    = "Adaptive group Lasso",
  graph_agroup_count = "Adaptive group Lasso, df by count",
  matrix_ar       = "Matrix AR",
  lasso           = "Lasso",
  wlasso          = "Weighted Lasso",
  group           = "Group Lasso",
  sgl             = "Sparse group Lasso",
  lowrank_sparse  = "Low rank $+$ sparse",
  ridge           = "Ridge",
  oracle          = "Oracle least squares"
)
stopifnot(setequal(names(METHOD_LABELS), names(METHODS)))

METHOD_GROUP <- vapply(METHODS, `[[`, "", "group")
GROUP_TITLES <- c(graph = "Methods that use the graph",
                  nograph = "Methods that do not use the graph",
                  oracle = "Estimator that uses the true support")
