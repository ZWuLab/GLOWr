########## Train B Estimation Model ##########
#
# This file contains train_B_model() for training regression models that
# predict effect sizes (B) from minor allele frequency (MAF). It also
# defines the glow_B_model S3 class returned by train_B_model().
#
# This function extracts the training logic from get_B(), separating model
# training from prediction. The companion predict_B() function applies the
# trained model to new MAF values.
#
# EXPORTED FUNCTIONS:
#   train_B_model()       - Train B estimation model(s) from training data
#   print.glow_B_model()  - S3 print method for glow_B_model objects

#################### EXPORTED MAIN FUNCTIONS ####################

#' Train a B Estimation Model from Training Data
#'
#' @description
#' Trains a regression model to predict allelic effect sizes (B) from minor
#' allele frequency (MAF), without requiring target data. This function
#' supports two estimation methods: (1) direct beta method using effect
#' sizes, and (2) p-value/Z-score method using a trait-independent h-squared
#' transformation. The trained model can be applied to new MAF values via
#' \code{\link{predict_B}}.
#'
#' This function performs the training step only. It does not produce B
#' predictions -- use \code{\link{predict_B}} for that. This separation
#' enables "train once, predict many times" workflows.
#'
#' @param training_trait Character string or NULL, trait type of training data.
#'   Can be "binary", "continuous", "mixed" (when training data contains both
#'   trait types), or NULL (unspecified). When "mixed" or NULL, only the
#'   p-value/Z-score method is available since the direct beta method requires
#'   a single trait type
#' @param training_MAF Numeric vector of minor allele frequencies from training
#'   data, used to fit the B prediction model. Values should be in (0, 0.5].
#'   Values > 0.5 are automatically folded to 1 - MAF with a warning
#' @param training_BETA Numeric vector of effect sizes (regression coefficients)
#'   from training data. Required for direct beta method. Should have the same
#'   length as training_MAF
#' @param training_P Numeric vector of p-values from training data. Used for
#'   p-value/Z-score method. Values should be in (0, 1). Either training_P OR
#'   training_P_mlog10 should be provided (not both)
#' @param training_P_mlog10 Numeric vector of -log10 transformed p-values from
#'   training data. Use this instead of training_P when dealing with extremely
#'   small p-values to avoid numerical underflow
#' @param training_N Positive sample sizes for the p-value method. Supply one
#'   value for all variants or a vector aligned with \code{training_MAF}.
#' @param method \code{"auto"} (default) and \code{"both"} fit each available
#'   method and use the p-value method as primary when possible. If only one
#'   method has enough usable rows and a finite score, use that method. Choose
#'   \code{"beta"} or \code{"pvalue"} to require that method alone.
#' @param selection_criterion Criterion for selecting a curve within each
#'   method. The default \code{"LOOCV_MSE"} minimizes mean squared error
#'   on held-out magnitudes. For the R-squared criteria (\code{"R2"},
#'   \code{"adj_R2"}, and \code{"CV_R2"}), see \code{\link{select_best_model}}.
#' @param custom_models Optional list of custom model formulas to include in
#'   candidate model set. Each element should be a formula object
#' @param outlier_method Character string specifying outlier detection method:
#'   "none" (default), "statistical" (Cook's distance), "biological"
#'   (implausible MAF-effect combinations), or "both"
#' @param outlier_action Character string specifying action for detected
#'   outliers: "flag" (default, report but don't remove) or "remove"
#'   (exclude from analysis)
#' @param cook_threshold Numeric threshold multiplier for Cook's distance
#'   outlier detection (default: 4). Outliers are defined as points with
#'   Cook's D > cook_threshold/n
#' @param biological_rules Optional list of custom rules for biological
#'   outlier detection
#' @param show_model_selection Logical. If TRUE (default), prints model
#'   selection comparison table. Set to FALSE to suppress in loops
#' @param verbose Integer controlling verbosity: 0=silent, 1=warnings
#'   (default), 2=info messages, 3=debug output
#'
#' @return An object of class \code{glow_B_model} containing:
#'   \describe{
#'     \item{method_used}{Character: "beta_method", "pvalue_method", or "both"}
#'     \item{models}{List with \code{beta_method} and/or \code{pvalue_method}
#'       containing the best fitted lm objects}
#'     \item{all_models_info}{List with \code{beta_method} and/or
#'       \code{pvalue_method} containing complete model comparison info}
#'     \item{outliers}{List with outlier detection results}
#'     \item{training_summary}{List with n_original, n_used (primary fit),
#'       n_outliers_detected, and trait_type}
#'     \item{training_data}{List with MAF, BETA, P, P_mlog10, N, trait
#'       (retained for diagnostics)}
#'     \item{comparison}{List filled when both methods gave a fit:
#'       selection_criterion, the criterion value of each method, and
#'       method_selected (the primary method). Its elements are NULL otherwise}
#'     \item{selection_criterion}{The model selection criterion used}
#'   }
#'
#' @details
#' \strong{Two Estimation Methods:}
#'
#' \strong{Method 1: Beta Method} (\code{beta_method})
#' \itemize{
#'   \item Uses training_BETA values directly
#'   \item Fits regression model: \eqn{BETA^2 \sim f(MAF)}
#'   \item Requires matching trait types and coefficients in target units
#'     (log odds for binary traits)
#' }
#'
#' \strong{Method 2: P-value Method} (\code{pvalue_method})
#' \itemize{
#'   \item Converts p-values to trait-independent h-squared
#'   \item Fits regression model: \eqn{h^2 \sim f(MAF)}
#'   \item Can transfer information between different trait types
#' }
#'
#' For the p-value method, compute \eqn{h^2=Z^2/(2Nq(1-q))}, where
#' \eqn{q} is the MAF and \eqn{Z^2} is the upper-tail chi-squared quantile
#' with one degree of freedom. The model assumes that the standardized
#' magnitude transfers across studies. See \code{\link{predict_B}} for
#' conversion to the target phenotype scale.
#'
#' Each method needs at least three usable observations. The beta method
#' uses finite nonzero coefficients for one trait type. The p-value method
#' uses finite p-values below one and positive finite sample sizes. A raw
#' p-value rounded to zero uses the numerical floor. Prefer
#' \code{training_P_mlog10} for very small p-values. Each method excludes
#' rows without a finite positive squared magnitude before fitting its
#' candidates. When removing outliers, both fits exclude the union of
#' flagged variants. The original row numbers remain in \code{outliers}.
#'
#' When both fits are available, \code{comparison$method_selected} is
#' \code{"pvalue_method"}. The two criterion values describe separate
#' responses, \eqn{|\hat{\beta}|} and \eqn{h} for the default criterion.
#' They never decide between methods. To compare predictions in the same
#' units, use \code{\link{get_B}} with \code{return_full = TRUE}.
#'
#' @section Computational Complexity:
#' The standard fits and their leave-one-out scores take linear time in
#' the number of training variants.
#'
#' @examples
#' \dontrun{
#' # Example 1: Train with beta method
#' set.seed(123)
#' training_MAF <- runif(50, 0.001, 0.3)
#' training_BETA <- sqrt(0.5 * training_MAF * (1 - training_MAF)) * 0.1
#'
#' b_model <- train_B_model(
#'   training_trait = "binary",
#'   training_MAF = training_MAF,
#'   training_BETA = training_BETA,
#'   method = "beta"
#' )
#' print(b_model)
#'
#' # Predict B for new MAF values
#' B_values <- predict_B(b_model, target_MAF = c(0.01, 0.05, 0.1))
#'
#' # Example 2: Train with p-value method
#' training_P <- runif(50, 1e-8, 0.01)
#' training_N <- rep(5000, 50)
#'
#' b_model_pval <- train_B_model(
#'   training_trait = "binary",
#'   training_MAF = training_MAF,
#'   training_P = training_P,
#'   training_N = training_N,
#'   method = "pvalue"
#' )
#'
#' # Example 3: Train with both methods
#' b_model_both <- train_B_model(
#'   training_trait = "binary",
#'   training_MAF = training_MAF,
#'   training_BETA = training_BETA,
#'   training_P = training_P,
#'   training_N = training_N,
#'   method = "both",
#'   verbose = 2
#' )
#'
#' # Example 4: Save and reload
#' save_B_model(b_model, "my_model.rds")
#' loaded <- load_B_model("my_model.rds")
#' }
#'
#' @seealso
#' \code{\link{predict_B}} for applying trained models to new data
#' \code{\link{get_B}} for combined train + predict in one call
#' \code{\link{select_best_model}} for model selection details
#' \code{\link{save_B_model}} for persisting trained models
#'
#' @export
train_B_model <- function(training_trait,
                          training_MAF,
                          training_BETA = NULL,
                          training_P = NULL,
                          training_P_mlog10 = NULL,
                          training_N = NULL,
                          method = "auto",
                          selection_criterion = "LOOCV_MSE",
                          custom_models = NULL,
                          outlier_method = "none",
                          outlier_action = "flag",
                          cook_threshold = 4,
                          biological_rules = NULL,
                          show_model_selection = TRUE,
                          verbose = 1) {

  # ========== Input Validation ==========

  # Validate trait types
  valid_training_traits <- c("binary", "continuous", "mixed")

  # training_trait can be NULL, "binary", "continuous", or "mixed"
  if (!is.null(training_trait) &&
      (length(training_trait) != 1L || !training_trait %in% valid_training_traits)) {
    stop("training_trait must be 'binary', 'continuous', 'mixed', or NULL, got: ",
         training_trait)
  }

  # Normalize NULL training_trait to "mixed" for downstream processing
  training_trait_normalized <- if (is.null(training_trait)) "mixed" else training_trait

  # Validate MAF values: must be numeric, non-empty, no NAs in valid range
  if (!is.numeric(training_MAF) || !is.null(dim(training_MAF)) || length(training_MAF) == 0) {
    stop("training_MAF must be a non-empty numeric vector")
  }

  if (any(!is.finite(training_MAF))) stop("training_MAF must contain finite values")

  # Fold MAF values > 0.5 to minor allele frequency convention
  # After folding, validates that all values are in (0, 0.5]
  training_MAF <- .fold_maf(training_MAF, allow_zero = FALSE,
                            context = "training_MAF")

  # Validate method parameter
  valid_methods <- c("auto", "beta", "pvalue", "both")
  if (!method %in% valid_methods) {
    stop("method must be one of: ", paste(valid_methods, collapse = ", "))
  }

  # Validate selection_criterion parameter
  # Handle backward compatibility for CV -> CV_R2
  if (selection_criterion == "CV") {
    warning("The 'CV' criterion name is deprecated. Please use 'CV_R2' instead. ",
            "The old name will be removed in a future version.")
    selection_criterion <- "CV_R2"
  }

  valid_criteria <- c("LOOCV_MSE", "R2", "adj_R2", "CV_R2")
  if (!selection_criterion %in% valid_criteria) {
    if (selection_criterion %in% c("AIC", "BIC")) {
      stop(
        "AIC and BIC criteria are inappropriate for comparing models with ",
        "different response transformations (Y vs log(Y)).\n\n",
        "Valid criteria: 'LOOCV_MSE', 'R2', 'adj_R2', 'CV_R2'."
      )
    } else {
      stop("selection_criterion must be one of: ",
           paste(valid_criteria, collapse = ", "))
    }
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

  # Validate outlier_method parameter
  valid_outlier_methods <- c("none", "statistical", "biological", "both")
  if (!outlier_method %in% valid_outlier_methods) {
    stop("outlier_method must be one of: ",
         paste(valid_outlier_methods, collapse = ", "))
  }

  # Validate outlier_action parameter
  valid_outlier_actions <- c("flag", "remove")
  if (!outlier_action %in% valid_outlier_actions) {
    stop("outlier_action must be one of: ",
         paste(valid_outlier_actions, collapse = ", "))
  }

  # Validate cook_threshold
  if (!is.numeric(cook_threshold) || cook_threshold <= 0) {
    stop("cook_threshold must be a positive numeric value")
  }

  # Keep separate masks so missing coefficients cannot discard p-value data.
  responses <- .B_training_responses(
    training_trait_normalized, training_MAF, training_BETA, training_P,
    training_P_mlog10, training_N, method, verbose
  )

  # Outlier indices refer to the original table, even for partial columns.
  outliers <- list(method = outlier_method, action = outlier_action,
                   beta_method = NULL, pvalue_method = NULL, indices_removed = integer())
  flagged <- integer()
  if (outlier_method != "none") {
    for (key in names(responses)) {
      outliers[[key]] <- .B_training_outliers(
        responses[[key]], training_MAF, method = outlier_method,
        cook_threshold = cook_threshold, biological_rules = biological_rules,
        verbose = verbose
      )
      flagged <- union(flagged, outliers[[key]]$indices)
    }
    if (outlier_action == "remove") outliers$indices_removed <- sort(flagged)
  }

  # Select each curve on a common set of rows within its own method.
  models <- all_models_info <- list(beta_method = NULL, pvalue_method = NULL)
  for (key in names(responses)) {
    response <- responses[[key]]
    rows <- setdiff(which(is.finite(response)), outliers$indices_removed)
    if (verbose >= 2) {
      message("Training ", sub("_method$", "", key), " method model on ",
              length(rows), " variants.")
    }
    # A partial column may have enough observations but no estimable
    # slope. Only a lack of usable rows or scores can drop that method.
    fit <- if (length(rows) < 3L) {
      simpleError("Need at least 3 observations to fit models after filtering.")
    } else {
      tryCatch(select_best_model(
        training_MAF[rows], response[rows], criterion = selection_criterion,
        custom_models = custom_models, return_all = TRUE, verbose = show_model_selection
      ), glow_B_no_score = identity)
    }
    if (inherits(fit, "error")) {
      if (length(responses) == 1L) stop(fit)
      warning("Skipping ", key, ". ", conditionMessage(fit), call. = FALSE)
      next
    }

    # Retain the response scale when a caller extracts an lm for prediction.
    info <- fit$all_models_info
    for (i in seq_along(info$models)) {
      attr(info$models[[i]]$model, "B_method") <- key
      attr(info$models[[i]]$model, "training_trait") <- training_trait_normalized
    }
    models[[key]] <- info$models[[fit$best_name]]$model
    all_models_info[[key]] <- info
  }

  # Use the saved within-method scores for diagnostics only. A beta error
  # and a standardized-magnitude error do not share a unit.
  primary <- if (!is.null(models$pvalue_method)) "pvalue_method" else "beta_method"
  if (is.null(models[[primary]])) stop("No method has a usable training fit.")
  both <- !is.null(models$beta_method) && !is.null(models$pvalue_method)
  comparison <- list(selection_criterion = NULL, criterion_beta_method = NULL,
                     criterion_pvalue_method = NULL, method_selected = NULL)
  if (both) {
    beta <- all_models_info$beta_method$summary_table
    pvalue <- all_models_info$pvalue_method$summary_table
    comparison <- list(
      selection_criterion = selection_criterion,
      criterion_beta_method = beta[[selection_criterion]][beta$is_best],
      criterion_pvalue_method = pvalue[[selection_criterion]][pvalue$is_best],
      method_selected = primary
    )
    if (verbose >= 1) {
      message("Selected pvalue_method as primary because p-values and sample sizes are available.")
    }
  }

  structure(list(
    method_used = if (both) "both" else primary,
    models = models,
    all_models_info = all_models_info,
    outliers = outliers,
    training_summary = list(
      n_original = length(training_MAF),
      n_used = length(all_models_info[[primary]]$training_data$X),
      n_outliers_detected = length(flagged),
      trait_type = training_trait_normalized
    ),
    training_data = list(
      MAF = training_MAF, BETA = training_BETA, P = training_P,
      P_mlog10 = training_P_mlog10, N = training_N, trait = training_trait_normalized
    ),
    comparison = comparison,
    selection_criterion = selection_criterion
  ), class = "glow_B_model")
}


#' Print Method for glow_B_model Objects
#'
#' @description
#' Displays a concise summary of a trained B estimation model, including
#' method used, model formula, fit statistics, and training data summary.
#'
#' @param x A \code{glow_B_model} object from \code{\link{train_B_model}}
#' @param ... Additional arguments (ignored)
#'
#' @return The input object, invisibly
#'
#' @examples
#' \dontrun{
#' b_model <- train_B_model(
#'   training_trait = "binary",
#'   training_MAF = runif(50, 0.001, 0.3),
#'   training_BETA = rnorm(50, 0, 0.1),
#'   method = "beta"
#' )
#' print(b_model)
#' }
#'
#' @export
print.glow_B_model <- function(x, ...) {

  cat("\n")
  cat("========================================\n")
  cat("GLOW B Estimation Model (glow_B_model)\n")
  cat("========================================\n\n")

  # Method used
  method_display <- switch(x$method_used,
    beta_method = "Beta Method (BETA^2 ~ f(MAF))",
    pvalue_method = "P-value Method (h^2 ~ f(MAF))",
    both = "Both Methods"
  )
  cat("Method:              ", method_display, "\n")
  cat("Selection criterion: ", x$selection_criterion, "\n")

  # Training summary
  cat("\n--- Training Data ---\n")
  cat("  Trait type:         ", x$training_summary$trait_type, "\n")
  cat("  Variants (original):", x$training_summary$n_original, "\n")
  cat("  Variants (used):    ", x$training_summary$n_used, "\n")
  if (x$training_summary$n_outliers_detected > 0) {
    cat("  Outliers detected:  ", x$training_summary$n_outliers_detected, "\n")
    cat("  Outlier action:     ", x$outliers$action, "\n")
  }

  # Model details for each method
  .print_method_model_info <- function(method_name, lm_obj) {
    if (is.null(lm_obj)) return()

    display_name <- switch(method_name,
      beta_method = "Beta Method",
      pvalue_method = "P-value Method"
    )

    cat("\n--- ", display_name, " Model ---\n")

    # Formula
    model_terms <- all.vars(formula(lm_obj))
    formula_str <- paste(deparse(formula(lm_obj)), collapse = " ")
    cat("  Formula:  ", formula_str, "\n")

    # Model ID
    model_id <- attr(lm_obj, "model_id")
    if (!is.null(model_id)) {
      cat("  Model ID: ", model_id, "\n")
    }

    # Fit statistics
    summ <- summary(lm_obj)
    cat("  R-squared:", sprintf("%.4f", summ$r.squared), "\n")
    cat("  Adj R-sq: ", sprintf("%.4f", summ$adj.r.squared), "\n")
    cat("  Sigma:    ", sprintf("%.6g", summ$sigma), "\n")
  }

  # Print info for available methods
  if (!is.null(x$models$beta_method)) {
    .print_method_model_info("beta_method", x$models$beta_method)
  }
  if (!is.null(x$models$pvalue_method)) {
    .print_method_model_info("pvalue_method", x$models$pvalue_method)
  }

  # Comparison info (when both methods)
  if (x$method_used == "both" && !is.null(x$comparison$method_selected)) {
    cat("\n--- Method Comparison ---\n")
    cat("  Within-method criterion: ", x$comparison$selection_criterion, "\n")
    cat("  Beta method:      ",
        sprintf("%.5g", x$comparison$criterion_beta_method), "\n")
    cat("  P-value method:   ",
        sprintf("%.5g", x$comparison$criterion_pvalue_method), "\n")
    cat("  Selected:         ", x$comparison$method_selected, "\n")
  }

  cat("\n========================================\n\n")

  invisible(x)
}
