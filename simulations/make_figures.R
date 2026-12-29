## make_figures.R -----------------------------------------------------------
## The figure of the simulation section, from the files written by collect.R:
## relative estimation error against the sample size, for both tuning criteria.
##
## Usage, from the root of the repository:
##   Rscript simulations/make_figures.R [--res simulations/results]
##                                      [--out simulations/figures]
## ---------------------------------------------------------------------------

source(file.path("simulations", "functions.R"))
load_study()
source(file.path("simulations", "labels.R"))
opt <- read_options(list(res = RESULTS, out = file.path("simulations", "figures")))

INK <- "#191919"
INK2 <- "#666666"
## A line type and a symbol for every method, so that the figure can be read
## without colors.
STYLE <- data.frame(
  method = c("stVAR", "graph_group", "graph_lasso", "wlasso", "lowrank_sparse",
             "oracle"),
  label = c("Proposed", "Group Lasso, graph", "Lasso, graph", "Weighted Lasso",
            "Low rank + sparse", "Oracle"),
  col = c("#257de0", "#f47230", "#f2a600", "#ee7fac", "#008a17", INK2),
  pch = c(19, 17, 18, 6, 4, NA), lty = c(1, 1, 1, 1, 1, 2),
  lwd = c(2.4, 1.6, 1.6, 1.6, 1.6, 1.4))
stopifnot(all(STYLE$method %in% names(METHODS)))

## Columns: designs that differ in the sample size only.  Rows: the criteria.
COLUMNS <- list(c("B.1", "A.4", "B.3"), c("B.2", "A.5", "B.4"))
ROWS <- c("tuned by the BIC" = "RelErr", "tuned by GCV" = "RelErr_gcv")

files <- file.path(opt$res, paste0(unlist(COLUMNS), ".rds"))
if (!all(file.exists(files))) {
  stop("the figure needs the collected results of the designs ",
       paste(sort(unlist(COLUMNS)), collapse = ", "), call. = FALSE)
}
SCORES <- stats::setNames(lapply(files, function(x) readRDS(x)$results),
                          unlist(COLUMNS))
mean_error <- function(design, method, score) {
  z <- SCORES[[design]]
  x <- z[[score]][z$method == method & is.na(z$error)]
  if (length(x) == 0L || anyNA(x)) {
    stop("the figure needs the results of the method ", method, " in the design ",
         design, call. = FALSE)
  }
  mean(x)
}

## the vertical axis ends at one, unless there are larger errors
errors <- vapply(names(SCORES), function(d) max(vapply(ROWS, function(s) max(vapply(
  STYLE$method, mean_error, 1, design = d, score = s)), 1)), 1)
top <- max(1, ceiling(5 * max(errors)) / 5)

dir.create(opt$out, recursive = TRUE, showWarnings = FALSE)
file <- file.path(opt$out, "sim-error.pdf")
grDevices::pdf(file, width = 6.6, height = 5.4, pointsize = 9)
graphics::layout(rbind(c(1, 2, 5), c(3, 4, 5)), widths = c(1, 1, 0.62))
graphics::par(mar = c(3.6, 3.6, 1.8, 0.6), mgp = c(2.3, 0.6, 0), tcl = -0.25, las = 1)
for (row in names(ROWS)) for (designs in COLUMNS) {
  cfg <- lapply(designs, get_setting)
  T <- vapply(cfg, `[[`, 1, "T")
  same <- c("m", "p", "rho", "theta_density")
  stopifnot(all(vapply(cfg, function(x) identical(x[same], cfg[[1]][same]), NA)))
  graphics::plot(NULL, xlim = range(T) + c(-20, 20), ylim = c(0, top), axes = FALSE,
                 xlab = "Sample size T", ylab = "Relative error", yaxs = "i")
  graphics::abline(h = seq(0, top, 0.2), col = "#e6e6e6", lwd = 0.6)
  graphics::axis(1, T, lwd = 0, lwd.ticks = 0.6, cex.axis = 0.95)
  graphics::axis(2, seq(0, top, 0.2), lwd = 0, lwd.ticks = 0.6, cex.axis = 0.95)
  graphics::mtext(sprintf("m = %d, p = %d, %s", cfg[[1]]$m, cfg[[1]]$p, row), 3,
                  line = 0.4, cex = 0.8, col = INK)
  for (k in rev(seq_len(nrow(STYLE)))) {
    y <- vapply(designs, mean_error, 1, method = STYLE$method[k], score = ROWS[[row]])
    graphics::lines(T, y, col = STYLE$col[k], lty = STYLE$lty[k], lwd = STYLE$lwd[k])
    if (!is.na(STYLE$pch[k])) {
      graphics::points(T, y, col = STYLE$col[k], pch = STYLE$pch[k], cex = 1.15)
    }
  }
}
graphics::par(mar = c(0, 0, 0, 0))
graphics::plot.new()
graphics::legend("left", STYLE$label, col = STYLE$col, pch = STYLE$pch, lty = STYLE$lty,
                 lwd = STYLE$lwd, bty = "n", text.col = INK, seg.len = 2.6,
                 y.intersp = 1.35, cex = 0.98)
invisible(grDevices::dev.off())
message("wrote ", file)
