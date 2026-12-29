## adaptive_group_lasso.R ---------------------------------------------------
## Adaptive group Lasso with the spatial graph.
##
## The estimator minimizes
##   (1/T) ||Y - X B'||_F^2 + lambda sum_ij ||B_ij||_F / ||B0_ij||_F
## over supp(B_ij) contained in the graph.  B0 is the initial value of the
## proposed estimator without the block threshold, that is, the weighted Lasso
## with the graph whose penalty is selected by generalized cross-validation.  A
## block that is zero in B0 stays zero.  A large block has a small weight and is
## shrunk less than by the group Lasso (Wang and Leng, 2008).
##
## The functions are those of the group Lasso in R/competitors.R, with a penalty
## for every block.
## ---------------------------------------------------------------------------

#' Block coordinate descent as in sgl_solve(), without an l1 penalty
#'
#' @param su output of sgl_setup().
#' @param pen `m x m` matrix of the penalties of the blocks; infinite for the
#'   blocks that are excluded.
#' @param B starting value; its excluded blocks have to be zero.
#' @param tol largest residual of the optimality condition of a block, relative
#'   to the penalty of the block.
adaptive_group_solve <- function(su, pen, B, tol = 1e-4, max_cycles = 5000L,
                                 inner = 5L, depth = 5L) {
  p <- su$p
  worst_kkt <- 0; cycles <- 0L
  for (i in seq_len(su$m)) {
    ri <- su$blk[[i]]
    Yi <- su$YX[ri, , drop = FALSE]
    Bi <- B[ri, , drop = FALSE]
    open <- which(is.finite(pen[i, ]))
    if (length(open) == 0L) next
    active <- open[vapply(su$blk[open], function(cj) any(Bi[, cj] != 0), logical(1))]
    n_cyc <- 0L
    repeat {
      G <- -Yi
      if (length(active) > 0L) {
        ca <- unlist(su$blk[active])
        la <- pen[i, active]
        Xa <- su$XX[ca, ca, drop = FALSE]
        Ya <- Yi[, ca, drop = FALSE]
        Ba <- Bi[, ca, drop = FALSE]
        Ga <- Ba %*% Xa - Ya
        ## objective up to a constant, for B with gradient G of the loss
        group <- rep(seq_along(active), each = p)
        value <- function(B, G) {
          0.5 * sum(B * (G - Ya)) +
            sum(la * sqrt(rowsum(colSums(B^2), group, reorder = FALSE)))
        }
        H <- matrix(0, length(Ba), depth + 1L)
        H[, 1L] <- Ba; nh <- 1L
        repeat {
          n_cyc <- n_cyc + 1L
          worst <- 0
          for (l in seq_along(active)) {
            cl <- su$blk[[l]]; h <- su$curv[active[l]]
            b0 <- Ba[, cl, drop = FALSE]
            g <- Ga[, cl, drop = FALSE] * su$mask
            worst <- max(worst, sgl_residual(b0, g, 0, la[l]) / la[l])
            b <- b0
            for (r in seq_len(inner)) {
              bn <- sgl_prox(b - g / h, 0, la[l] / h)
              if (r < inner) {
                g <- g + ((bn - b) %*% Xa[cl, cl, drop = FALSE]) * su$mask
              }
              b <- bn
            }
            D <- b - b0
            if (any(D != 0)) {
              Ba[, cl] <- b
              Ga <- Ga + D %*% Xa[cl, , drop = FALSE]
            }
          }
          if (worst <= tol || n_cyc >= max_cycles) break
          nh <- nh + 1L; H[, nh] <- Ba
          if (nh == depth + 1L) {
            Be <- sgl_extrapolate(H)
            if (!is.null(Be)) {
              Be <- matrix(Be, p)
              Ge <- Be %*% Xa - Ya
              if (value(Be, Ge) < value(Ba, Ga)) { Ba <- Be; Ga <- Ge }
            }
            H[, 1L] <- Ba; nh <- 1L
          }
        }
        Bi[, ca] <- Ba
        G <- Ba %*% su$XX[ca, , drop = FALSE] - Yi
      }
      res <- vapply(open, function(j) {
        cj <- su$blk[[j]]
        sgl_residual(Bi[, cj, drop = FALSE], G[, cj, drop = FALSE] * su$mask,
                     0, pen[i, j]) / pen[i, j]
      }, numeric(1))
      bad <- open[res > tol]
      if (length(bad) == 0L || n_cyc >= max_cycles) break
      active <- sort(union(active, bad))
    }
    B[ri, ] <- Bi
    worst_kkt <- max(worst_kkt, res)
    cycles <- max(cycles, n_cyc)
  }
  list(B = B, kkt = worst_kkt, cycles = cycles)
}

#' Degrees of freedom as in sgl_df(), with a penalty for every block
#'
#' The weights are treated as fixed.
adaptive_group_df <- function(su, B, pen) {
  m <- su$m; p <- su$p
  block <- rep(seq_len(m), each = p)
  total <- 0
  for (i in seq_len(m)) {
    Bi <- B[su$blk[[i]], , drop = FALSE]
    nb <- sqrt(as.vector(rowsum(colSums(Bi^2), block, reorder = FALSE)))
    act <- which(nb > 0)
    if (length(act) == 0L) next
    ratio <- pen[i, ] / nb
    inner <- diag(length(act)); outer_part <- 0 * inner
    rows <- which(rowSums(Bi != 0) > 0)
    positions <- vapply(rows, function(s) paste(which(Bi[s, ] != 0), collapse = " "), "")
    for (same in split(rows, positions)) {
      a <- which(Bi[same[1L], ] != 0); g <- block[a]
      d <- ratio[g]
      M <- su$XX[a, a, drop = FALSE]
      diag(M) <- diag(M) + d
      Mi <- chol2inv(chol(M))
      total <- total + length(same) * (length(a) - sum(diag(Mi) * d))
      for (s in same) {
        U <- matrix(0, length(a), length(act))
        U[cbind(seq_along(a), match(g, act))] <- Bi[s, a] * sqrt(d) / nb[g]
        V <- Mi %*% U
        inner <- inner - crossprod(U, V)
        outer_part <- outer_part + crossprod(V, U - d * V)
      }
    }
    total <- total + sum(diag(solve(inner, outer_part)))
  }
  total
}

#' Adaptive group Lasso VAR with the spatial graph
#'
#' The path of the penalty has the same form as that of fit_group_lasso_var(),
#' and the returned object has the same fields.  The degrees of freedom are those
#' of adaptive_group_df().  In addition `by_count` has the estimates that the
#' criteria select on the same path if the degrees of freedom are the number of
#' nonzero coefficients.
#'
#' @param X_list length-`m` list of `n x p` observation matrices.
#' @param Omega,W graph and spatial weights; the weights enter only through the
#'   initial value.
fit_adaptive_group_lasso_var <- function(X_list, Omega, W, n_lambda = 30,
                                         lambda_min_ratio = 1e-3, tol = 1e-4,
                                         max_cycles = 5000) {
  gram <- precompute_grams(make_design(X_list))
  start <- unname(block_fnorm(init_convex(gram, Omega, W)$B))
  su <- sgl_setup(gram, Omega)
  admissible <- kronecker(matrix(1, su$m, su$m), su$mask)
  ## zero is optimal from the largest norm of the gradient of a block, divided by
  ## the weight of the block, upwards
  lam_max <- max(sqrt(block_sums((su$YX * admissible)^2, su$m, su$p)) *
                   start) * (1 + 1e-8)
  path <- max(lam_max, .Machine$double.eps) *
    exp(seq(0, log(lambda_min_ratio), length.out = n_lambda))
  col <- path_collector(gram)
  count <- list(bic_path = numeric(0), gcv_path = numeric(0),
                method = "adaptive_group_lasso_var")
  B <- matrix(0, su$m * su$p, su$m * su$p)
  for (lam in path) {
    pen <- lam / start
    fit <- adaptive_group_solve(su, pen, B, tol, max_cycles)
    B <- fit$B
    df <- adaptive_group_df(su, B, pen)
    col$add(B, df, fit$kkt, fit$cycles)
    value <- bic_from_Bmat(gram, B)
    z <- length(count$bic_path) + 1L
    if (value$bic < min(Inf, count$bic_path)) count[c("Bmat", "index")] <- list(B, z)
    if (value$gcv < min(Inf, count$gcv_path)) {
      count[c("Bmat_gcv", "index_gcv")] <- list(B, z)
    }
    count$bic_path[z] <- value$bic; count$gcv_path[z] <- value$gcv
    if (df > gram$T * nrow(B) / 2) break
  }
  out <- col$get()
  path <- path[seq_along(out$bic_path)]
  ok <- out$kkt_path <= tol
  structure(c(out[c("Bmat", "index", "bic", "bic_path", "Bmat_gcv", "index_gcv",
                    "gcv_path", "df_path", "nnz_path", "kkt_path", "Bmat_refit",
                    "refit_bic", "refit_index")],
              list(lambda = path[out$index], path = path,
                   converged = ok[out$index], n_converged = sum(ok),
                   n_path = length(path),
                   iterations = out$iter_path[out$index], by_count = count,
                   method = "adaptive_group_lasso_var")),
            class = "varfit")
}
