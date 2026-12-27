# Factorized solves for the optimal weights. The calibration covariance is never
# overwritten in these calculations.

#' Solve a positive semidefinite weight system with one or more right sides
#'
#' @param S Symmetric covariance of the transformed statistics.
#' @param rhs Matrix of modeled mean changes, one column per scheme.
#' @param tol Relative spectral cutoff for a numerical null space.
#' @return A list with the raw solution matrix and optional diagnostics for
#'   systems requiring spectral resolution.
#' @details Use triangular solves for a well-resolved Cholesky factor. A
#'   reciprocal condition estimate on that factor screens for ill conditioning.
#'   On the spectral path, solve on the resolved range only. A shift outside
#'   that range cannot define an optimum there. Flag it and use equal weights
#'   for that scheme. Never take absolute values of negative eigenvalues.
#'   Cost is cubic in the dimension and quadratic per additional right side.
#' @examples
#' \dontrun{
#' .solve_weight_system(diag(2), matrix(c(1, 2), 2))
#' }
#' @noRd
.solve_weight_system <- function(S, rhs, tol = 1e-10) {
  rhs <- as.matrix(rhs)
  n <- nrow(S)
  if (n == 0L || ncol(S) != n || nrow(rhs) != n || any(!is.finite(rhs)) ||
      any(!is.finite(S))) stop("Invalid weight system.")
  scale <- max(abs(S))
  if (max(abs(S - t(S))) > tol * scale) stop("Weight covariance is asymmetric.")
  S <- (S + t(S)) / 2
  factor <- tryCatch(chol(S), error = function(e) NULL)
  if (!is.null(factor) && rcond(factor, triangular = TRUE) > sqrt(tol)) {
    w <- backsolve(factor, forwardsolve(t(factor), rhs))
    if (all(is.finite(w))) return(list(w = w, diagnostics = NULL))
  }

  decomp <- eigen(S, symmetric = TRUE)
  cutoff <- tol * max(abs(decomp$values))
  if (min(decomp$values) < -cutoff) {
    stop("Weight covariance is not positive semidefinite.", call. = FALSE)
  }
  keep <- decomp$values > cutoff
  basis <- decomp$vectors[, keep, drop = FALSE]
  coords <- crossprod(basis, rhs)
  gap <- sqrt(colSums((rhs - basis %*% coords)^2)) /
    pmax(sqrt(colSums(rhs^2)), .Machine$double.xmin)
  w <- basis %*% (coords / decomp$values[keep])
  fallback <- gap > 1e-7 | !any(keep)
  if (any(fallback)) {
    w[, fallback] <- 1
    warning("Unresolved weight system. Using equal weights for incompatible ",
            "or zero-rank schemes.", call. = FALSE)
  }
  if (any(!is.finite(w))) stop("Nonfinite solution in weight system.")
  list(w = w, diagnostics = data.frame(
    rank = sum(keep), dimension = n, min_eigen = min(decomp$values),
    max_eigen = max(decomp$values), range_gap = gap,
    method = ifelse(fallback, "equal", "spectral"), row.names = NULL))
}

#' Compute Burden APR without inverting the nonsymmetric system
#'
#' @param M Correlation of the scores.
#' @param V Diagonal of the effect covariance.
#' @param mu Column of mean effects.
#' @return A column solving \eqn{(I + V M) w = \mu}.
#' @details With \eqn{H = \sqrt{V}}, the symmetric system
#'   \eqn{I + H M H} is positive definite even for singular M or zero
#'   variances. Check the original residual after subtraction and solve the
#'   original system directly if cancellation caused a loss of precision.
#'   The factorization costs cubic time.
#' @examples
#' \dontrun{
#' .burden_apr(diag(2), c(0, 1), matrix(1, 2))
#' }
#' @noRd
.burden_apr <- function(M, V, mu) {
  h <- sqrt(V)
  system <- M * outer(h, h)
  diag(system) <- diag(system) + 1
  R <- chol(system)
  rhs <- h * (M %*% mu)
  w <- mu - h * backsolve(R, forwardsolve(t(R), rhs))
  if (!all(is.finite(w)) ||
      max(abs(w + V * (M %*% w) - mu)) > 1e-9 * max(abs(mu))) {
    w <- solve(diag(length(V)) + V * M, mu)
    if (!all(is.finite(w)) ||
        max(abs(w + V * (M %*% w) - mu)) > 1e-9 * max(abs(mu))) {
      stop("Burden APR solve has an unresolved residual.", call. = FALSE)
    }
  }
  w
}

#' Solve and normalize the four transformed-score systems for one family
#'
#' @param mom Moments from \code{.optimal_weight_moments()}.
#' @param positive Whether to truncate negative weights.
#' @return The four named normalized columns, with diagnostics on the spectral path.
#' @details Reuse the BE factor for exactly matching covariances. The two
#'   null variances can differ under finite quadrature. Never substitute one
#'   covariance for the other in that case.
#' @examples
#' \dontrun{
#' .family_weights(mom, TRUE)
#' }
#' @noRd
.family_weights <- function(mom, positive) {
  keys <- c("BE_N", "APE_N", "BE_sparse", "APE_sparse")
  covariances <- mom[paste0("Sigma_", keys)]
  shifts <- list(mom$r_N, mom$r_N, mom$r_sparse, mom$r_sparse)
  groups <- if (identical(covariances[[1]], covariances[[3]])) {
    list(c(1, 3), 2, 4)
  } else as.list(seq_along(keys))
  result <- stats::setNames(vector("list", 4L), paste0("wts_", keys))
  diagnostics <- list()
  for (idx in groups) {
    fit <- .solve_weight_system(covariances[[idx[1L]]], do.call(cbind, shifts[idx]))
    for (j in seq_along(idx)) {
      i <- idx[j]
      result[[i]] <- .normalize_weight_solution(fit$w[, j, drop = FALSE], positive)$w_normalized
      if (!is.null(fit$diagnostics)) diagnostics[[keys[i]]] <- fit$diagnostics[j, ]
    }
  }
  if (length(diagnostics)) attr(result, "weight_diagnostics") <- diagnostics
  result
}
