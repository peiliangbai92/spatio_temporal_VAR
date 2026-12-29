## refit.R ------------------------------------------------------------------
## Least-squares refitting on a selected support.
##
## Every l1-type estimator shrinks the coefficients it selects.  To separate
## what a method selects from how much it shrinks, each path-based estimator in
## this repository can also report a least-squares refit: for the support of
## every model on the path the unpenalized fit is computed, and the BIC of the
## refitted models chooses among them.
## ---------------------------------------------------------------------------

#' Least squares on a given support
#'
#' Equation by equation, regresses each response on the predictors marked in
#' `support` and leaves the other coefficients at zero.
#'
#' @param gram output of [precompute_grams()].
#' @param support logical matrix with one row per response and one column per
#'   predictor, i.e. of the same shape as the stacked coefficient matrix.
#' @param max_frac supports with an equation of more than `max_frac * T`
#'   predictors are refused, because such a fit interpolates.
#' @return the refitted coefficient matrix, or `NULL` when the support is
#'   refused or the normal equations are singular.
refit_ls <- function(gram, support, max_frac = 0.5) {
  qy <- ncol(gram$XtY); qx <- nrow(gram$XtY)
  stopifnot(nrow(support) == qy, ncol(support) == qx)
  k <- rowSums(support)
  if (any(k > max_frac * gram$T)) return(NULL)
  B <- matrix(0, qy, qx)
  for (a in which(k > 0)) {
    A <- which(support[a, ])
    ch <- tryCatch(chol(gram$XtX[A, A, drop = FALSE]), error = function(e) NULL)
    if (is.null(ch)) return(NULL)
    B[a, A] <- backsolve(ch, backsolve(ch, gram$XtY[A, a], transpose = TRUE))
  }
  B
}

## Collects the refitted models along a path and keeps the one with the
## smallest BIC, with df = size of the support.  Usage:
##   trk <- refit_tracker(gram); trk$add(Bmat); ...; trk$get()
## Supports already seen are skipped, so adding a whole path is cheap.
refit_tracker <- function(gram, max_frac = 0.5) {
  best <- NULL; best_bic <- Inf; seen <- character(0)
  key <- function(S) {
    w <- which(S)
    paste(length(w), sum(as.numeric(w)), sum(sqrt(as.numeric(w))), sep = "_")
  }
  list(
    add = function(Bmat) {
      S <- Bmat != 0
      id <- key(S)
      if (id %in% seen) return(invisible(NULL))
      seen <<- c(seen, id)
      B <- refit_ls(gram, S, max_frac)
      if (is.null(B)) return(invisible(NULL))
      rss <- sum(gram$YtY_diag) - 2 * sum(B * t(gram$XtY)) +
        sum((B %*% gram$XtX) * B)
      n_eff <- gram$T * ncol(gram$XtY)
      bic <- n_eff * log(max(rss, .Machine$double.eps) / n_eff) + sum(S) * log(gram$T)
      if (is.finite(bic) && bic < best_bic) { best_bic <<- bic; best <<- B }
      invisible(NULL)
    },
    get = function() list(Bmat = best, bic = best_bic)
  )
}
