########## Shared Utilities for B Estimation ##########
#
# This file contains internal helper functions shared across the B estimation
# framework. These utilities handle data preparation and model fitting to ensure
# consistency and avoid code duplication.
#
# INTERNAL HELPERS (all @noRd):
#   .fold_maf()                - Fold MAF values > 0.5 to minor allele frequency
#   .compute_chi2_from_pvalue() - Convert p-values to chi-squared statistics
#   .B_training_responses() - Form aligned squared magnitudes by method
#   .B_training_outliers() - Preserve original indices after input filtering
#   .fit_all_candidate_models() - Fit standard and custom regression models
#   .compare_B_methods() - Compare prediction results from both methods

#################### INTERNAL HELPER FUNCTIONS ####################

#' Fold MAF Values Greater Than 0.5 to Minor Allele Frequency
#'
#' @description
#' Internal helper that converts allele frequency values greater than 0.5
#' to their complement (1 - MAF), ensuring the minor allele frequency
#' convention where MAF is at most 0.5. Issues a warning
#' when folding is performed.
#'
#' @param maf Numeric vector of allele frequencies
#' @param allow_zero Logical. If TRUE, allow MAF = 0 (for prediction where
#'   MAF = 0 returns B = 0). Default FALSE (for training, where MAF = 0
#'   is not informative).
#' @param context Character string describing the parameter being validated,
#'   used in warning/error messages (e.g., "training_MAF", "target_MAF").
#'
#' @return Numeric vector of folded frequencies up to 0.5. A zero frequency
#'   is allowed only when \code{allow_zero = TRUE}.
#'
#' @details
#' The function performs two steps:
#' \enumerate{
#'   \item Fold: Any non-NA value > 0.5 is replaced with 1 - value, and a
#'     warning is issued indicating how many values were folded.
#'   \item Validate: After folding, checks that all non-NA values fall within
#'     the expected range. Stops with an error if any values are out of range.
#' }
#'
#' This is useful when input data may contain allele frequencies coded as
#' major allele frequency (e.g., 0.7 instead of 0.3). The folding converts
#' these to the minor allele frequency convention.
#'
#' @keywords internal
#' @noRd
.fold_maf <- function(maf, allow_zero = FALSE, context = "MAF") {
  # Fold values > 0.5 to their complement
  needs_fold <- !is.na(maf) & maf > 0.5
  if (any(needs_fold)) {
    n_folded <- sum(needs_fold)
    warning(n_folded, " ", context, " value(s) > 0.5 detected. ",
            "Converting to 1 - MAF (minor allele frequency convention).",
            call. = FALSE)
    maf[needs_fold] <- 1 - maf[needs_fold]
  }

  # Validate range after folding
  lower <- if (allow_zero) 0 else .Machine$double.eps
  if (any(!is.na(maf) & (maf < lower | maf > 0.5))) {
    stop(context, " values must be in ",
         if (allow_zero) "[0, 0.5]" else "(0, 0.5]",
         " after folding. Found values outside this range.",
         call. = FALSE)
  }

  maf
}


#' Compute Chi-Squared Statistic from P-value
#'
#' @description
#' Internal helper function that converts p-values to chi-squared statistics
#' with robust handling of extremely small p-values that cause numerical
#' underflow. Supports both regular p-values and -log10 transformed p-values
#' for numerical stability.
#'
#' @param p Numeric vector of p-values in (0, 1). Either \code{p} or
#'   \code{p_mlog10} must be provided, but not both
#' @param p_mlog10 Numeric vector of -log10 transformed p-values. When provided,
#'   this is used preferentially over \code{p} for numerical stability
#'
#' @details
#' With \code{p_mlog10}, the function computes the upper chi-squared quantile
#' from the log probability \eqn{-\ln(10)\,p_{mlog10}}. A tail area that is
#' too small to hold as a number (below about \eqn{10^{-308}}) keeps its
#' quantile this way.
#'
#' When only \code{p} is provided, the function protects against underflow by
#' ensuring p >= .Machine$double.xmin before calling qchisq.
#'
#' @return Numeric vector of chi-squared statistics (df = 1) corresponding to
#'   the input p-values
#'
#' @section Mathematical Details:
#' For a chi-squared statistic with 1 degree of freedom, \eqn{\chi^2 = Z^2}
#' where Z is a standard normal variable, and the two-sided p-value is
#' \eqn{p = 2\Phi(-|Z|)} where \eqn{\Phi} is the standard normal CDF.
#' For large z, Mills' ratio gives the expansion of the tail probability
#' \deqn{\ln(1 - \Phi(z)) \sim -\frac{z^2}{2} - \ln(z) - \frac{1}{2}\ln(2\pi),}
#' so that, with \eqn{\ln(p) = -\ln(10)\,p_{mlog10}},
#' \deqn{\chi^2 = 2\ln(10)\,p_{mlog10} - \ln(\chi^2) - \ln(\pi/2) + o(1).}
#' The leading term \eqn{2\ln(10)\,p_{mlog10} \approx 4.60517\,p_{mlog10}}
#' alone exceeds the quantile by 0.5 percent at \eqn{p_{mlog10} = 324} and by
#' 0.2 percent at \eqn{p_{mlog10} = 1000}. Through GLOWr 0.3.8 the function
#' returned this leading term for \eqn{p_{mlog10} > 324}, so the statistic
#' jumped by 0.5 percent at 324. It now returns the quantile for every value.
#'
#' @references
#' Mills' ratio and asymptotic expansions: Abramowitz & Stegun (1972) Handbook of
#' Mathematical Functions, Section 26.2.12
#'
#' Chi-square tail probability: Johnson, Kotz & Balakrishnan (1994) Continuous
#' Univariate Distributions Vol 1, Sec 18.3
#'
#' @examples
#' \dontrun{
#' # Regular p-values
#' p <- c(0.05, 0.01, 1e-10)
#' chi2 <- .compute_chi2_from_pvalue(p = p)
#'
#' # Extremely small p-values using -log10 transformation
#' p_mlog10 <- c(10, 50, 100, 350)  # p-values from 1e-10 to 1e-350
#' chi2_log <- .compute_chi2_from_pvalue(p_mlog10 = p_mlog10)
#' }
#'
#' @keywords internal
#' @noRd
.compute_chi2_from_pvalue <- function(p = NULL, p_mlog10 = NULL) {
  # Validate input: need exactly one of p or p_mlog10
  if (is.null(p) && is.null(p_mlog10)) {
    stop("Either p or p_mlog10 must be provided")
  }
  if (!is.null(p) && !is.null(p_mlog10)) {
    stop("Only one of p or p_mlog10 should be provided, not both")
  }

  # If p_mlog10 is provided, use it preferentially for better numerical stability
  if (!is.null(p_mlog10)) {
    # Validate p_mlog10 values (should be positive)
    if (any(p_mlog10 < 0)) {
      stop("p_mlog10 values must be non-negative (representing -log10 of p-values)")
    }

    # The quantile is computed from the log probability, ln(p) = -ln(10) * p_mlog10,
    # which stays accurate however small the p-value is.
    return(qchisq(-log(10) * p_mlog10, df = 1, lower.tail = FALSE, log.p = TRUE))

  } else {
    # Using p directly
    # Validate p values
    if (any(p < 0 | p > 1)) {
      stop("p values must be in the interval [0, 1]")
    }

    # Protect against underflow: ensure p >= machine epsilon
    p_protected <- pmax(p, .Machine$double.xmin)

    # Use qchisq with protected p-values
    chi2 <- qchisq(p_protected, df = 1, lower.tail = FALSE)

    return(chi2)
  }
}


#' Form the training responses on the original variant index
#'
#' @param training_trait Training trait type, with NULL normalized to mixed.
#' @param training_MAF Folded minor allele frequencies.
#' @param training_BETA Direct coefficients, if available.
#' @param training_P,training_P_mlog10 Raw or negative log base ten p-values.
#' @param training_N Sample sizes, one per row or a single common value.
#' @param method Requested training method.
#' @param verbose Verbosity level.
#' @return List of aligned squared magnitudes with NA for unusable rows.
#' @details Both response transformations require positive observations.
#'   Check alignment before arithmetic to prevent unintended recycling.
#' @keywords internal
#' @noRd
.B_training_responses <- function(training_trait, training_MAF, training_BETA,
                                  training_P, training_P_mlog10, training_N,
                                  method, verbose) {
  n <- length(training_MAF)
  has_p <- !is.null(training_P) || !is.null(training_P_mlog10)
  has_beta <- !is.null(training_BETA) && training_trait != "mixed"
  if (method == "beta" && training_trait == "mixed") {
    stop("Direct beta method cannot be used when training_trait is 'mixed' or NULL.")
  }
  if (method == "beta" && !has_beta) stop("training_BETA is required for method 'beta'")
  if (method != "beta" && !is.null(training_P) && !is.null(training_P_mlog10)) {
    stop("Provide either training_P or training_P_mlog10, not both")
  }
  if (method == "pvalue" && !has_p) {
    stop("Either training_P or training_P_mlog10 is required for method 'pvalue'")
  }
  if (method == "both" && training_trait == "mixed" && verbose >= 1) {
    message("Only p-value method available for mixed training traits.")
  }

  # NA-only columns can be logical after importing a GWAS table.
  check_column <- function(x, name) {
    if (length(x) != n || !is.null(dim(x))) {
      stop(name, " and training_MAF must have the same length and be vectors")
    }
    if (!is.numeric(x) && !all(is.na(x))) stop(name, " must be numeric")
  }
  responses <- list()
  if (method != "pvalue" && has_beta) {
    check_column(training_BETA, "training_BETA")
    beta2 <- training_BETA^2
    zero <- is.finite(beta2) & beta2 == 0
    if (any(zero) && verbose >= 1) {
      message("Excluding ", sum(zero), " zero-valued BETA elements from beta training.")
    }
    beta2[!is.finite(beta2) | zero] <- NA_real_
    if (sum(!is.na(beta2)) >= 3L) responses$beta_method <- beta2
  }

  if (method != "beta" && has_p && !is.null(training_N)) {
    if (length(training_N) == 1L) training_N <- rep(training_N, n)
    check_column(training_N, "training_N")
    valid <- is.finite(training_N) & training_N > 0
    if (!is.null(training_P)) {
      check_column(training_P, "training_P")
      # Retain the existing protection for a p-value rounded to zero.
      valid <- valid & is.finite(training_P) & training_P >= 0 & training_P < 1
      z2 <- .compute_chi2_from_pvalue(p = training_P[valid])
    } else {
      check_column(training_P_mlog10, "training_P_mlog10")
      valid <- valid & is.finite(training_P_mlog10) & training_P_mlog10 > 0
      z2 <- .compute_chi2_from_pvalue(p_mlog10 = training_P_mlog10[valid])
    }
    maf <- training_MAF[valid]
    h2 <- rep(NA_real_, n)
    h2[valid] <- z2 / (2 * training_N[valid] * maf * (1 - maf))
    h2[!is.finite(h2) | h2 <= 0] <- NA_real_
    if (sum(!is.na(h2)) >= 3L) responses$pvalue_method <- h2
  }

  if (!length(responses)) {
    if (method != "beta" && has_p) {
      if (is.null(training_N)) stop("training_N is required for method 'pvalue'")
      stop("Need at least 3 observations to fit models with usable training_P or ",
           "training_P_mlog10 and positive finite training_N.")
    }
    if (has_beta) {
      if (isTRUE(all(training_BETA == 0))) stop("All training_BETA values are zero.")
      stop("Need at least 3 observations to fit models with finite nonzero training_BETA.")
    }
    stop("Insufficient data: need either training_BETA (for beta method) ",
         "or training_P/training_P_mlog10 (for pvalue method) with training_N")
  }
  if (verbose >= 1 && method %in% c("auto", "both")) {
    if (is.null(responses$pvalue_method) && (has_p || method == "both")) {
      message("Insufficient usable p-values and sample sizes. Using direct beta only.")
    }
    if (is.null(responses$beta_method) && training_trait != "mixed" &&
        (has_beta || method == "both")) {
      message("Insufficient usable coefficients. Using the p-value method only.")
    }
  }
  responses
}


#' Detect outliers among usable observations and restore original row indices
#'
#' @param response Squared magnitudes on the original variant index.
#' @param maf Folded training frequencies.
#' @param ... Detection settings for \code{\link{detect_B_outliers}}.
#' @return A \code{glow_outliers} object indexed by original training rows.
#' @keywords internal
#' @noRd
.B_training_outliers <- function(response, maf, ...) {
  rows <- which(is.finite(response))
  out <- detect_B_outliers(maf[rows], response[rows], ...)
  if (length(rows) != length(maf)) {
    for (field in c("indices", "statistical", "biological")) {
      out[[field]] <- rows[out[[field]]]
    }
    if (length(out$reasons)) names(out$reasons) <- as.character(rows[as.integer(names(out$reasons))])
  }
  out
}


#' Fit All Candidate Models (Internal)
#'
#' @description
#' Internal helper function that fits all candidate regression models for
#' B estimation. This is the ONLY place where models are fitted in the entire
#' B estimation framework, ensuring consistency across model selection and
#' model comparison functions.
#'
#' The function fits 8 standard models plus any custom models provided.
#' Standard models represent all combinations of transformations:
#' \itemize{
#'   \item Y transformations: Y, log(Y)
#'   \item X transformations: X, f(X)=X(1-X), log(X), log(f(X))
#' }
#'
#' @param X Numeric vector of MAF values (already filtered for valid range)
#' @param Y Numeric vector of response values (BETA^2 or h^2, already filtered)
#' @param custom_models Optional list of custom formula objects to fit in addition
#'   to the 8 standard models. Custom models can use X, Y, and their transformations
#'   (fX, logX, logfX, logY) which are available in the fitting environment
#' @param compute_cv Logical. Also compute the CV R-squared diagnostic.
#' @param verbose Integer verbosity level (0=silent, 1=warnings, 2=info, 3=debug)
#'
#' @return Named list with one element per successfully fitted model. Each element
#'   is a list containing:
#'   \itemize{
#'     \item model: The fitted lm object
#'     \item formula: The formula used (as formula object)
#'     \item formula_text: Character representation of formula (for printing)
#'     \item R2: R-squared value from summary
#'     \item adj_R2: Adjusted R-squared value from summary
#'     \item CV_R2: Cross-validated R^2 (NA if compute_cv=FALSE or if CV failed)
#'     \item LOOCV_MSE: Mean squared error of held-out magnitudes
#'     \item sigma: Residual standard error
#'     \item coefficients: Named vector of model coefficients
#'   }
#'
#'   Models that fail to fit are omitted from the returned list. An empty list
#'   indicates all models failed.
#'
#' @details
#' The 8 candidate models are:
#' \enumerate{
#'   \item Y ~ X
#'   \item Y ~ f(X) where f(X) = X(1-X)
#'   \item Y ~ log(X)
#'   \item Y ~ log(f(X))
#'   \item log(Y) ~ X
#'   \item log(Y) ~ f(X)
#'   \item log(Y) ~ log(X)
#'   \item log(Y) ~ log(f(X))
#' }
#'
#' Each model is fitted using lm() with error handling. Failed models (e.g.,
#' due to numerical issues with log transformations) are skipped with optional
#' warning messages.
#'
#' Each candidate uses the same rows. The prediction and validation steps
#' share the inverse transformation in \code{.B_magnitude()}.
#' The eight standard fits and their validation scores take linear time.
#'
#' @keywords internal
#' @noRd
.fit_all_candidate_models <- function(X, Y, custom_models = NULL, compute_cv = FALSE, verbose = 0) {
  # Validate inputs
  if (length(X) != length(Y)) {
    stop("X and Y must have the same length")
  }
  if (length(X) < 3) {
    stop("Need at least 3 observations to fit models")
  }

  # Validate custom models if provided
  if (!is.null(custom_models)) {
    if (!is.list(custom_models)) {
      stop("custom_models must be a list of formula objects")
    }
    if (!all(sapply(custom_models, inherits, "formula"))) {
      stop("All elements of custom_models must be formula objects")
    }
  }

  # Create transformations in this environment
  fX <- X * (1 - X)
  logX <- log(X)
  logfX <- log(fX)
  logY <- log(Y)

  # Define all 8 model formulas
  # Note: The formula names are used for identification
  model_formulas <- list(
    "Y ~ X" = Y ~ X,
    "Y ~ f(X)" = Y ~ fX,
    "Y ~ log(X)" = Y ~ logX,
    "Y ~ log(f(X))" = Y ~ logfX,
    "log(Y) ~ X" = logY ~ X,
    "log(Y) ~ f(X)" = logY ~ fX,
    "log(Y) ~ log(X)" = logY ~ logX,
    "log(Y) ~ log(f(X))" = logY ~ logfX
  )

  # Restrict custom fits to responses we can invert and predictors available
  # at prediction time. In particular, a predictor may not use a held-out Y.
  for (j in seq_along(custom_models)) {
    fmla <- custom_models[[j]]
    if (length(fmla) != 3L ||
        !(identical(fmla[[2L]], quote(Y)) || identical(fmla[[2L]], quote(logY)) ||
          identical(fmla[[2L]], quote(log(Y)))) ||
        !all(all.vars(fmla[[3L]]) %in% c("X", "fX", "logX", "logfX"))) {
      stop("Custom models must predict Y, logY, or log(Y) using only MAF predictors ",
           "X, fX, logX, and logfX.")
    }
    name <- names(custom_models)[j]
    if (is.null(name) || is.na(name) || !nzchar(name)) name <- paste0("Custom_", j)
    if (name %in% names(model_formulas)) stop("Duplicate model name: ", name)
    model_formulas[[name]] <- fmla
  }

  results <- list()
  for (i in seq_along(model_formulas)) {
    model_name <- names(model_formulas)[i]
    fmla <- model_formulas[[i]]
    tryCatch({
      fit <- lm(fmla, data = environment(), na.action = na.fail)
      summ <- summary(fit)
      scores <- .B_loo_scores(fit, Y)
      attr(fit, "model_id") <- i
      results[[model_name]] <- list(
        model = fit,
        formula = fmla,
        formula_text = paste(deparse(fmla), collapse = " "),
        R2 = summ$r.squared,
        adj_R2 = summ$adj.r.squared,
        CV_R2 = if (compute_cv) scores$CV_R2 else NA_real_,
        LOOCV_MSE = scores$LOOCV_MSE,
        sigma = summ$sigma,
        coefficients = coef(fit)
      )
    }, error = function(e) {
      if (verbose >= 1) {
        warning(sprintf("Model '%s' failed to fit: %s", model_name, e$message))
      }
    })
  }

  # Check if any models succeeded
  if (length(results) == 0) {
    warning("All candidate models (including custom) failed to fit. Check input data validity.")
  }

  return(results)
}


#' Compare Prediction Results from Both B Estimation Methods
#'
#' @description
#' Internal helper function that calculates comparison metrics between
#' beta method and p-value method B prediction results.
#'
#' Note: This function compares B *predictions* (not model fits). It requires
#' actual B vectors from both methods, which are only available after
#' prediction. Used by \code{get_B()} after calling \code{predict_B()}.
#'
#' @param B_beta_method Numeric vector of B estimates from the beta method
#' @param B_pvalue_method Numeric vector of B estimates from the p-value method
#' @param target_MAF Numeric vector of target MAF values
#'
#' @return List with comparison metrics:
#'   \itemize{
#'     \item correlation: Pearson correlation between methods
#'     \item rmse: Root mean squared error between methods
#'     \item mean_percent_diff: Mean percentage difference
#'     \item max_percent_diff: Maximum percentage difference
#'     \item summary_stats: Data frame with summary statistics
#'   }
#'
#' @keywords internal
#' @noRd
.compare_B_methods <- function(B_beta_method, B_pvalue_method, target_MAF) {
  # Calculate comparison metrics
  correlation <- if (length(B_beta_method) > 1L &&
                     sd(B_beta_method) > 0 && sd(B_pvalue_method) > 0) {
    cor(B_beta_method, B_pvalue_method)
  } else {
    NA_real_
  }
  rmse <- sqrt(mean((B_beta_method - B_pvalue_method)^2, na.rm = TRUE))

  # Calculate percentage difference
  # Use mean of two methods as denominator to avoid division by very small numbers
  percent_diff <- 100 * abs(B_beta_method - B_pvalue_method) /
    ((B_beta_method + B_pvalue_method) / 2)
  percent_diff[B_beta_method == 0 & B_pvalue_method == 0] <- 0

  # Summary statistics
  summary_stats <- data.frame(
    Method = c("Beta Method", "P-value Method"),
    Mean_B = c(mean(B_beta_method, na.rm = TRUE),
               mean(B_pvalue_method, na.rm = TRUE)),
    SD_B = c(sd(B_beta_method, na.rm = TRUE),
             sd(B_pvalue_method, na.rm = TRUE)),
    Min_B = c(min(B_beta_method, na.rm = TRUE),
              min(B_pvalue_method, na.rm = TRUE)),
    Max_B = c(max(B_beta_method, na.rm = TRUE),
              max(B_pvalue_method, na.rm = TRUE))
  )

  return(list(
    correlation = correlation,
    rmse = rmse,
    mean_percent_diff = mean(percent_diff, na.rm = TRUE),
    max_percent_diff = max(percent_diff, na.rm = TRUE),
    summary_stats = summary_stats
  ))
}
