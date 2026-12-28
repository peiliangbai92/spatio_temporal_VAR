## spatial.R ----------------------------------------------------------------
## The set S_0 of admissible location pairs, stored as its 0/1 indicator matrix
## Omega, and the spatial penalty weights W.
## ---------------------------------------------------------------------------

#' Admissible spatial edge set from a distance threshold
#'
#' Follows the short-distance criterion used in the paper: an ordered pair of
#' locations `(s, s')` is admissible when `d(s, s') <= q * d_max`, where
#' `d_max` is the largest pairwise distance.  Self-pairs are always included,
#' so that each location may depend on its own past.
#'
#' @param coords `p x 2` matrix of coordinates.
#' @param q threshold as a fraction of the maximum pairwise distance.
#' @return a list with the `p x p` 0/1 indicator matrix `Omega`, the distance
#'   matrix `D`, and the sparsity level `s_Omega = sum(Omega)`.
build_spatial_graph <- function(coords, q = 0.15) {
  D <- as.matrix(stats::dist(coords))
  d_max <- max(D)
  Omega <- (D <= q * d_max) * 1
  diag(Omega) <- 1
  storage.mode(Omega) <- "double"
  list(Omega = Omega, D = D, d_max = d_max, s_Omega = sum(Omega != 0))
}

#' Neighbour index list of the admissible graph
#'
#' @param Omega `p x p` 0/1 adjacency matrix.
#' @return a length-`p` list; element `s` holds the column indices `s'` with
#'   `Omega[s, s'] != 0`, i.e. the locations allowed to influence `s`.
neighbour_list <- function(Omega) {
  lapply(seq_len(nrow(Omega)), function(s) which(Omega[s, ] != 0))
}

#' Distance-based spatial penalty weights
#'
#' `w_{ss'} = 1 + c1 * d_{ss'} / d_max`.
#'
#' @param D `p x p` distance matrix.
#' @param c1 positive constant.
#' @return `p x p` matrix of weights, all at least one.
weights_distance <- function(D, c1 = 1) {
  1 + c1 * D / max(D)
}

#' Jaccard-index spatial penalty weights
#'
#' `w_{ss'} = 1 + c2 * (1 - |N(s) ∩ N(s')| / |N(s) ∪ N(s')|)`, where `N(s)` is
#' the neighbourhood of location `s` in the admissible graph.  Pairs with no
#' neighbours in common receive the maximal weight `1 + c2`.
#'
#' @param Omega `p x p` 0/1 adjacency matrix of the admissible graph.
#' @param c2 positive constant.
#' @return `p x p` matrix of weights, all at least one.
weights_jaccard <- function(Omega, c2 = 1) {
  A <- (Omega != 0) * 1
  inter <- A %*% t(A)
  deg <- rowSums(A)
  union <- outer(deg, deg, "+") - inter
  jac <- ifelse(union > 0, inter / union, 0)
  1 + c2 * (1 - jac)
}
