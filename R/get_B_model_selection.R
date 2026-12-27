########## Model Selection Functions for B Estimation ##########
#
# This file contains functions for selecting the best regression model
# when estimating effect sizes (B) from minor allele frequency (MAF).
# It supports multiple selection criteria and custom models.

#################### EXPORTED FUNCTIONS ####################

#' Select Best Regression Model for B Estimation
#'
#' @description
#' Selects the best linear regression model for predicting effect size B based
#' on minor allele frequency (MAF). This function fits 8 different models with
#' various transformations of X (MAF) and Y (effect size measure) and selects
#' the best model based on the specified criterion.
#'
#' @param X Numeric vector of minor allele frequencies (MAF values)
#' @param Y Numeric vector of effect size measures (typically BETA^2 or related)
#' @param criterion \code{"LOOCV_MSE"} (default) minimizes the leave-one-out
#'   mean squared error of the predicted magnitude. For reproduction,
#'   \code{"R2"}, \code{"adj_R2"}, and \code{"CV_R2"} maximize the original
#'   scores on each fitted response scale. \code{"CV"} is a deprecated alias
#'   for \code{"CV_R2"}.
#' @param custom_models Optional list of formulas with response \code{Y},
#'   \code{logY}, or \code{log(Y)}. Use fixed functions of \code{X},
#'   \code{fX}, \code{logX}, or \code{logfX} that also work on new data.
#' @param return_all Logical. If TRUE, returns list of all fitted models with
#'   their fit statistics. If FALSE (default), returns only the best model
#' @param verbose Logical. If TRUE (default), prints detailed model comparison
#'   table and selection summary. Set to FALSE to suppress output in loops or
#'   simulations. Default is TRUE for transparency in model selection.
#'
#' @return If return_all=FALSE: A fitted linear model object (class "lm")
#'   representing the best model based on the specified criterion.
#'   If return_all=TRUE: A list with elements:
#'   \itemize{
#'     \item best_model: The selected fitted lm object
#'     \item best_name: Character name of the selected model
#'     \item all_models_info: A list with
#'       \itemize{
#'         \item models: A named list with one element per candidate model, each
#'           a list containing model (the fitted lm), formula, formula_text, R2,
#'           adj_R2, CV_R2, LOOCV_MSE, sigma, and coefficients
#'         \item summary_table: A data frame with columns model_name, formula,
#'           R2, adj_R2, CV_R2, LOOCV_MSE, and is_best (one row per model)
#'         \item criterion_used: The criterion used for selection
#'         \item training_data: A list with the original X and Y
#'       }
#'   }
#'
#' @details
#' The function considers the following transformations:
#' \itemize{
#'   \item X transformations: X, f(X) = X(1-X), log(X), log(f(X))
#'   \item Y transformations: Y, log(Y)
#' }
#'
#' This results in 8 possible models:
#' \enumerate{
#'   \item Y ~ X
#'   \item Y ~ f(X)
#'   \item Y ~ log(X)
#'   \item Y ~ log(f(X))
#'   \item log(Y) ~ X
#'   \item log(Y) ~ f(X)
#'   \item log(Y) ~ log(X)
#'   \item log(Y) ~ log(f(X))
#' }
#'
#' Within one estimation method, all candidates predict the same held-out
#' magnitude \eqn{\sqrt{Y_i}}, either \eqn{|\hat{\beta}_i|} or \eqn{h_i}.
#' For a fixed design, let \eqn{u_i} be the fitted response variable
#' (\eqn{Y_i} or \eqn{\log Y_i}), \eqn{e_i} the full-fit residual, and
#' \eqn{H_{ii}} the leverage. The leave-one-out prediction on the fitted
#' scale is \eqn{v_i = u_i - e_i/(1-H_{ii})}. As in \code{\link{predict_B}},
#' the magnitude prediction is \eqn{\sqrt{|v_i|}} for a model of \eqn{Y}
#' and \eqn{\exp(v_i/2)} for a model of \eqn{\log Y}. The default score
#' averages squared differences from \eqn{\sqrt{Y_i}} over all rows supplied
#' to this function. Any training filters precede cross-validation.
#'
#' The calculation requires at least three observations. A rank-deficient fit,
#' a leverage within \code{sqrt(.Machine$double.eps)} of one, or a nonfinite
#' prediction or loss makes the magnitude score unavailable. Selection skips
#' missing scores and stops if none are finite. Ties favor the first candidate.
#' The eight standard fits and their validation scores take linear time.
#'
#' Each R-squared diagnostic describes its own response scale. Comparing
#' these diagnostics across transformations does not measure prediction
#' error on a common scale. Use the R-squared criteria (\code{"R2"},
#' \code{"adj_R2"}, \code{"CV_R2"}) only to reproduce a selection made by
#' GLOWr 0.3.8 or earlier, where \code{"R2"} was the default.
#'
#' @examples
#' # Simulate MAF and effect sizes
#' set.seed(123)
#' MAF <- runif(100, 0.01, 0.5)
#' BETA <- sqrt(0.5 * MAF * (1 - MAF)) + rnorm(100, 0, 0.1)
#' Y <- BETA^2
#'
#' # Inspect the held-out error and the fit diagnostics
#' result <- select_best_model(MAF, Y, return_all = TRUE)
#' print(result$all_models_info$summary_table)
#' summary(result$best_model)
#'
#' # Select by R-squared, the default criterion through GLOWr 0.3.8
#' best_model_r2 <- select_best_model(MAF, Y, criterion = "R2", verbose = FALSE)
#'
#' # Add custom model
#' custom_formula <- formula(Y ~ poly(X, 2))  # Polynomial model
#' best_custom <- select_best_model(MAF, Y,
#'                                  custom_models = list(custom_formula))
#'
#' @seealso
#' \code{\link{get_B}} for B estimation using the selected model
#' \code{\link{compare_B_models}} for comparing fitted B models
#'
#' @export
select_best_model <- function(X, Y,
                              criterion = "LOOCV_MSE",
                              custom_models = NULL,
                              return_all = FALSE,
                              verbose = TRUE) {
  # Input validation for NA/Inf
  validate_numeric_input(X, "X (MAF)", allow_negative = FALSE, allow_zero = FALSE)
  validate_numeric_input(Y, "Y (effect size)", allow_negative = FALSE, allow_zero = FALSE)

  # Additional validation
  if (length(X) != length(Y)) {
    stop("X and Y must have the same length")
  }
  if (any(X <= 0 | X >= 1)) {
    stop("X (MAF) values must be in the interval (0, 1)")
  }
  if (any(Y <= 0)) {
    stop("Y values must be positive for log transformation")
  }

  # Handle backward compatibility: "CV" -> "CV_R2" with deprecation warning
  if (criterion == "CV") {
    warning("The 'CV' criterion name is deprecated. Please use 'CV_R2' instead. ",
            "The old name will be removed in a future version.")
    criterion <- "CV_R2"
  }

  # Validate criterion input
  valid_criteria <- c("LOOCV_MSE", "R2", "adj_R2", "CV_R2")
  if (!criterion %in% valid_criteria) {
    stop("criterion must be one of: ", paste(valid_criteria, collapse = ", "))
  }

  # Validate custom_models if provided
  if (!is.null(custom_models)) {
    if (!is.list(custom_models)) {
      stop("custom_models must be a list of formula objects")
    }
    if (!all(sapply(custom_models, inherits, "formula"))) {
      stop("All elements of custom_models must be formula objects")
    }
  }

  # ==========  Use shared utility to fit all models ==========

  # Determine if we need to compute CV
  compute_cv <- (criterion == "CV_R2" || return_all)

  # Fit all 8 candidate models plus any custom models using shared utility
  all_models <- .fit_all_candidate_models(
    X = X,
    Y = Y,
    custom_models = custom_models,
    compute_cv = compute_cv,
    verbose = if (verbose) 1 else 0
  )

  # Check if any models succeeded
  if (length(all_models) == 0) {
    stop("All models failed to fit")
  }

  # Create summary table from model results
  summary_table <- do.call(rbind, lapply(names(all_models), function(name) {
    m <- all_models[[name]]
    data.frame(
      model_name = name,
      formula = m$formula_text,
      R2 = m$R2,
      adj_R2 = m$adj_R2,
      CV_R2 = m$CV_R2,
      LOOCV_MSE = m$LOOCV_MSE,
      stringsAsFactors = FALSE
    )
  }))

  # A failed fold disqualifies the candidate. Changing the criterion when
  # all scores are missing would silently change the meaning of the fit.
  score <- summary_table[[criterion]]
  score[!is.finite(score)] <- NA_real_
  if (all(is.na(score))) {
    err <- simpleError(paste0("No candidate has a finite ", criterion,
                              " score. Check training variation, rank, and leverage."))
    class(err) <- c("glow_B_no_score", class(err))
    stop(err)
  }
  best_idx <- if (criterion == "LOOCV_MSE") which.min(score) else which.max(score)

  best_name <- names(all_models)[best_idx]
  best_model <- all_models[[best_name]]$model

  # Mark best model in summary table
  summary_table$is_best <- FALSE
  summary_table$is_best[best_idx] <- TRUE

  # Print verbose output if requested
  if (verbose) {
    .print_model_comparison_table(summary_table, criterion)
  }

  # Return results
  if (return_all) {
    # Return comprehensive structure with all model information
    return(list(
      best_model = best_model,
      best_name = best_name,
      all_models_info = list(
        models = all_models,           # Full lm objects + metadata for all 8 models
        summary_table = summary_table, # Data frame with all statistics
        criterion_used = criterion,    # Which criterion was used for selection
        training_data = list(X = X, Y = Y)  # Original training data
      )
    ))
  } else {
    # Current behavior - just return best model
    return(best_model)
  }
}


#################### INTERNAL HELPER FUNCTIONS ####################

#' Print Model Comparison Table (Internal)
#'
#' @description
#' Internal helper function to print a formatted table comparing all candidate
#' models with their fit statistics. Called when verbose = TRUE in
#' select_best_model().
#'
#' @param results Candidate summary table, including the selected row.
#' @param criterion Criterion used to select the model.
#' @return NULL, invisibly.
#' @keywords internal
#' @noRd
.print_model_comparison_table <- function(results, criterion) {
  label <- switch(criterion, LOOCV_MSE = "LOOCV_MSE (lower is better)",
                  R2 = "R^2", adj_R2 = "Adj. R^2", CV_R2 = "CV R^2")
  cat("\n========================================\n")
  cat("Model Selection for B Estimation\n")
  cat("========================================\n")
  cat(sprintf("Fitting %d candidate models...\n\n", nrow(results)))
  cat("Model Comparison:\n")
  cat(sprintf("%-4s %-24s %8s %8s %10s %12s\n",
              "ID", "Formula", "R^2", "Adj.R^2", "CV R^2", "LOOCV_MSE"))
  for (i in seq_len(nrow(results))) {
    m <- results[i, ]
    cat(sprintf("%-4d %-24s %8.4f %8.4f %10.4f %12.5g%s\n", i, m$formula,
                m$R2, m$adj_R2, m$CV_R2, m$LOOCV_MSE,
                if (m$is_best) "  <- SELECTED" else ""))
  }
  best <- results[results$is_best, ]
  cat(sprintf("\nSelection Criterion: %s\n", label))
  cat(sprintf("Best Model: %s (%s = %.5g)\n", best$formula, criterion, best[[criterion]]))
  cat("========================================\n\n")
  invisible(NULL)
}
