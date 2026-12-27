########## Helper Functions for B Estimation ##########
#
# This file contains helper functions used by get_B and related functions

#' Calculate Cross-Validation R-squared
#'
#' @description
#' Internal function to calculate leave-one-out cross-validation R-squared
#' for model selection. Uses the analytically efficient PRESS (Predicted
#' Residual Sum of Squares) statistic to compute LOOCV predictions without
#' refitting the model n times.
#'
#' The PRESS statistic computes LOOCV predictions using the formula:
#' \deqn{\hat{y}_{(-i)} = y_i - \frac{r_i}{1 - h_{ii}}}
#' where \eqn{r_i} is the residual from the full model and \eqn{h_{ii}} is
#' the i-th diagonal element of the hat matrix.
#'
#' The candidate diagnostics use the same calculation on the fitted response
#' scale. Use \code{LOOCV_MSE} in \code{\link{select_best_model}} to compare
#' models with different response transformations.
#'
#' @param X Predictor variable(s) - can be a vector, matrix, or data frame
#' @param Y Response variable (numeric vector of length n)
#' @param model_formula Formula for the model (e.g., Y ~ X or Y ~ X + I(X^2))
#' @param model_env Environment containing variables referenced in model_formula.
#'   Default is parent.frame(), which allows access to variables in calling environment
#' @param verbose Verbosity level (0 = silent, 1+ = messages)
#'
#' @return Cross-validated R-squared value (numeric).
#'   Can be negative if predictions are worse than using the mean.
#'   Range: (-Inf, 1], where:
#'   \itemize{
#'     \item 1.0 = perfect predictions
#'     \item 0.0 = predictions as good as using the mean
#'     \item < 0 = predictions worse than using the mean (poor model fit)
#'   }
#'
#' @details
#' This function returns zero when fitting fails or the score is undefined.
#' Model selection instead marks undefined scores as missing.
#'
#' IMPORTANT: When model_formula references transformed variables (e.g., logY, logX),
#' those variables must either be:
#' 1. Included in the data frame X (if X is a data frame), OR
#' 2. Available in model_env (the calling environment)
#'
#' @references
#' Allen, D. M. (1974). "The Relationship Between Variable Selection and Data
#' Augmentation and a Method for Prediction." Technometrics, 16(1), 125-127.
#'
#' @keywords internal
#' @noRd
cv_r_squared <- function(X, Y, model_formula, model_env = parent.frame(), verbose = 0) {

  # Create data frame for modeling
  # Handle different input types: vector, matrix, or data frame
  if (is.matrix(X) || is.data.frame(X)) {
    model_data <- cbind(Y = Y, X)
  } else {
    model_data <- data.frame(Y = Y, X = X)
  }

  # Fit full model once (not n times!)
  # Ensure the formula can find variables in model_env
  # by setting the formula's environment attribute
  environment(model_formula) <- model_env

  fit <- tryCatch({
    lm(model_formula, data = model_data)
  }, error = function(e) {
    # If model fails to fit, return NULL
    # This can happen with rank-deficient designs or other issues
    if (verbose >= 1) {
      message("  Warning: Model fitting failed in cv_r_squared: ", e$message)
    }
    return(NULL)
  })

  # If model fitting failed, return 0
  if (is.null(fit)) {
    return(0)
  }

  score <- .B_loo_scores(fit)$CV_R2
  if (verbose >= 1) message("  CV R^2 = ", score)
  if (is.finite(score)) score else 0
}


#' Score the same held-out observations for every candidate
#'
#' @param fit A fitted least-squares model.
#' @param Y Positive squared magnitudes on their own scale, or NULL to compute CV R-squared only.
#' @return List of CV_R2 on the fitted scale and LOOCV_MSE on the magnitude scale.
#'   An undefined score is NA.
#' @details With a fixed design, the deleted residual equals the full residual
#'   divided by one minus its leverage. For the standard candidates this takes
#'   linear time. Never drop individual folds to rescue an unstable score.
#' @keywords internal
#' @noRd
.B_loo_scores <- function(fit, Y = NULL) {
  scores <- list(CV_R2 = NA_real_, LOOCV_MSE = NA_real_)
  response <- model.response(model.frame(fit))
  if (fit$rank < length(coef(fit)) || fit$df.residual < 1L ||
      !is.null(fit$na.action) || (!is.null(Y) && length(response) != length(Y))) {
    return(scores)
  }

  # Deleting a point with leverage one changes the design rank. Near one,
  # roundoff in the denominator can dominate the deleted residual.
  denom <- 1 - hatvalues(fit)
  if (any(!is.finite(denom) | denom <= sqrt(.Machine$double.eps))) return(scores)
  deleted_residual <- residuals(fit) / denom
  held_out <- response - deleted_residual
  if (any(!is.finite(held_out))) return(scores)

  # Keep the CV R-squared diagnostic separate. It can be undefined for a
  # constant response even when the magnitude score is well defined.
  total <- sum((response - mean(response))^2)
  if (is.finite(total) && total > 0) {
    r2 <- 1 - sum(deleted_residual^2) / total
    if (is.finite(r2)) scores$CV_R2 <- r2
  }

  if (!is.null(Y)) {
    predicted <- .B_magnitude(held_out, formula(fit)[[2L]])
    mse <- mean((predicted - sqrt(Y))^2)
    if (is.finite(mse)) scores$LOOCV_MSE <- mse
  }
  scores
}


#' Back-transform predictions to the magnitude used in scoring and prediction
#'
#' @param predicted Numeric predictions on the fitted response scale.
#' @param response Left side of the fitted formula.
#' @return Numeric vector of effect magnitudes or standardized magnitudes.
#' @details Preserve the absolute-value convention for a negative predicted
#'   square. Halve the log prediction before exponentiation to avoid overflow.
#' @keywords internal
#' @noRd
.B_magnitude <- function(predicted, response) {
  if (identical(response, quote(logY)) || identical(response, quote(log(Y)))) {
    exp(predicted / 2)
  } else {
    sqrt(abs(predicted))
  }
}
