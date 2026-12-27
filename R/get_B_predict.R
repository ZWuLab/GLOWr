########## Predict B Values from a Trained Model ##########
#
# This file contains predict_B() for applying a trained B estimation model
# to new MAF values without re-training. Handles both beta method models
# (direct B prediction) and p-value method models (h-squared to B conversion).
#
# EXPORTED FUNCTIONS:
#   predict_B() - Predict B values from a trained model for new MAF values
#
# INTERNAL HELPERS:
#   .predict_B_from_lm() - Core prediction + back-transformation from lm
#   .B_resolve_fit()     - The fit that predictions use and its training trait
#   .check_beta_trait()  - A direct beta fit serves only its own trait type
#   .B_primary_method()  - Read the method selected when the model was trained
#   .B_target_sd()       - Resolve the deprecated target_SE argument
#   .convert_h_to_B()    - Scale the standardized magnitude for the target

#################### EXPORTED MAIN FUNCTIONS ####################

#' Predict B Values from a Trained Model
#'
#' @description
#' Predict allelic effect magnitudes at new minor allele frequencies (MAFs).
#' A direct beta fit gives magnitudes in the units of its training coefficients.
#' A p-value fit gives standardized magnitudes that require target study data.
#'
#' @param model A \code{glow_B_model} from \code{\link{train_B_model}}, or a
#'   fitted \code{lm} with a \code{model_id} attribute. See Details for older
#'   fits and raw \code{lm} objects.
#' @param target_MAF Numeric vector of target frequencies. Values above 0.5
#'   are folded with a warning. Zero MAF gives zero effect.
#' @param target_trait \code{"binary"} or \code{"continuous"}. Required for
#'   p-value predictions at positive MAF. For direct beta, omitting this
#'   argument assumes the training trait type.
#' @param target_sd Supply this argument by name. Positive finite scalar giving the sample SD of the target
#'   phenotype. Required for continuous targets with the p-value method.
#'   Use 1 for a phenotype standardized to unit sample variance.
#' @param target_case_prop Proportion of cases in the target study, in (0, 1).
#'   Required for binary targets with the p-value method. Supply one value
#'   or a vector aligned with \code{target_MAF}, including zero MAFs.
#' @param method \code{"auto"} uses the stored primary method.
#'   \code{"beta_method"} or \code{"pvalue_method"} selects a specific fit.
#' @param target_SE Deprecated alias for \code{target_sd}. The value must
#'   be the phenotype SD. A coefficient standard error is inappropriate.
#'
#' @return An unnamed numeric vector of nonnegative magnitudes in target
#'   units, in the same order as \code{target_MAF}.
#'
#' @details
#' For a predicted square \eqn{v}, the magnitude is \eqn{\sqrt{|v|}}.
#' For a predicted log square \eqn{v}, it is \eqn{\exp(v/2)}. The p-value
#' method gives \eqn{h} on this scale. Following Section 6.1 of the paper
#' cited in \code{\link{get_B}}, the target effect magnitude is
#' \eqn{h/\sqrt{c(1-c)}} for a binary phenotype with study case fraction
#' \eqn{c}, and \eqn{h\,\mathrm{SD}(Y)} for a continuous phenotype \eqn{Y}.
#' Prediction stops if the required target information is missing.
#'
#' The direct beta method applies no further scaling. When the training
#' trait type is known it must match the target. The caller must verify
#' that continuous measurements use the same units and that binary
#' coefficients are log odds ratios.
#'
#' For a model containing both fits, \code{"auto"} reads
#' \code{model$comparison$method_selected}, including for older models.
#' Individual \code{lm} fits from new training runs carry their method.
#' For an older unmarked \code{lm}, \code{"auto"} assumes direct beta.
#' Supply \code{method = "pvalue_method"} for an unmarked fit of \eqn{h^2}.
#' Prediction takes linear time in the number of target variants for the
#' standard models.
#'
#' @examples
#' \dontrun{
#' # Train a B model
#' b_model <- train_B_model(
#'   training_trait = "binary",
#'   training_MAF = known_snps$MAF,
#'   training_BETA = known_snps$BETA,
#'   method = "beta"
#' )
#'
#' # Predict B for new MAF values (beta method -- no conversion needed)
#' new_maf <- c(0.001, 0.01, 0.05, 0.1, 0.2)
#' B_predicted <- predict_B(b_model, new_maf)
#'
#' # P-value method with binary trait conversion
#' b_model_pval <- train_B_model(
#'   training_trait = "binary",
#'   training_MAF = known_snps$MAF,
#'   training_P = known_snps$P,
#'   training_N = known_snps$N,
#'   method = "pvalue"
#' )
#' B_binary <- predict_B(b_model_pval, new_maf,
#'                        target_trait = "binary",
#'                        target_case_prop = 0.3)
#'
#' # P-value method with continuous trait conversion
#' B_continuous <- predict_B(b_model_pval, new_maf,
#'                            target_trait = "continuous",
#'                            target_sd = 0.5)
#' }
#'
#' @seealso
#' \code{\link{train_B_model}} for training B estimation models
#' \code{\link{get_B}} for combined train + predict in one call
#' \code{\link{save_B_model}} for saving trained models
#' \code{\link{load_B_model}} for loading saved models
#'
#' @export
predict_B <- function(model, target_MAF,
                      target_trait = NULL,
                      target_SE = NULL,
                      target_case_prop = NULL,
                      method = "auto",
                      target_sd = NULL) {
  if (!is.numeric(target_MAF) || !is.null(dim(target_MAF))) {
    stop("target_MAF must be a numeric vector")
  }
  if (anyNA(target_MAF)) stop("target_MAF must not contain NA values")
  target_MAF <- .fold_maf(target_MAF, allow_zero = TRUE, context = "target_MAF")
  if (!is.null(target_trait) && (length(target_trait) != 1L ||
      !is.character(target_trait) || !target_trait %in% c("binary", "continuous"))) {
    stop("target_trait must be either 'binary', 'continuous', or NULL")
  }
  target_sd <- .B_target_sd(target_sd, target_SE)
  valid_methods <- c("auto", "beta_method", "pvalue_method")
  if (length(method) != 1L || !method %in% valid_methods) {
    stop("method must be one of: ", paste(valid_methods, collapse = ", "))
  }

  # Read the stored method, even if a new training run would choose differently.
  fit <- .B_resolve_fit(model, method)
  method <- fit$method
  lm_obj <- fit$lm_obj

  # These coefficients are already in the units of the training phenotype.
  .check_beta_trait(method, fit$training_trait, target_trait)

  # Keep zero positions when applying a vector of study case fractions.
  positive <- target_MAF > 0
  B <- numeric(length(target_MAF))
  if (!any(positive)) return(B)
  B[positive] <- .predict_B_from_lm(lm_obj, target_MAF[positive])
  if (method == "pvalue_method") {
    B <- .convert_h_to_B(B, target_trait, target_sd, target_case_prop)
  }
  if (any(!is.finite(B))) stop("Nonfinite B prediction. Check the model and target scale.")
  as.numeric(B)
}


#################### INTERNAL HELPER FUNCTIONS ####################

#' Resolve the fit that predictions use, and the trait type it was trained on
#' @param model A \code{glow_B_model}, or a fitted \code{lm} taken from one.
#' @param method \code{"auto"} for the stored primary method, or
#'   \code{"beta_method"} or \code{"pvalue_method"}.
#' @return List with the resolved \code{method}, its \code{lm_obj}, and the
#'   \code{training_trait}, which is NULL when the object does not record it.
#' @keywords internal
#' @noRd
.B_resolve_fit <- function(model, method = "auto") {
  if (inherits(model, "glow_B_model")) {
    if (method == "auto") method <- .B_primary_method(model)
    lm_obj <- model$models[[method]]
    if (is.null(lm_obj)) {
      available <- names(Filter(Negate(is.null), model$models))
      stop("Method '", method, "' not available in this model. Available methods: ",
           paste(available, collapse = ", "))
    }
    training_trait <- model$training_summary$trait_type
    if (is.null(training_trait)) training_trait <- model$training_data$trait
  } else if (inherits(model, "lm")) {
    lm_obj <- model
    if (is.null(attr(lm_obj, "model_id"))) {
      stop("Raw lm object must have a 'model_id' attribute. Use a glow_B_model instead.")
    }
    source <- attr(lm_obj, "B_method")
    if (method == "auto") method <- if (is.null(source)) "beta_method" else source
    if (!is.null(source) && method != source) {
      stop("Requested method conflicts with the stored lm method '", source, "'.")
    }
    training_trait <- attr(lm_obj, "training_trait")
  } else {
    stop("model must be a 'glow_B_model' object or an 'lm' object, got class: ",
         paste(class(model), collapse = ", "))
  }
  list(method = method, lm_obj = lm_obj, training_trait = training_trait)
}


#' Stop when a direct beta fit is asked to serve another trait type
#'
#' The coefficients of a direct beta fit are in the units of the training
#' phenotype (log odds ratios for a binary trait), and no conversion to another
#' trait type is defined for them.
#' @param method Resolved method name.
#' @param training_trait Trait type recorded at training, or NULL if unknown.
#' @param target_trait Trait type of the analysis, or NULL to assume the training one.
#' @return NULL, invisibly. Stops on a recorded training trait that is
#'   \code{"mixed"} or differs from the target.
#' @keywords internal
#' @noRd
.check_beta_trait <- function(method, training_trait, target_trait) {
  if (method == "beta_method" && !is.null(training_trait) &&
      (training_trait == "mixed" ||
       (!is.null(target_trait) && training_trait != target_trait))) {
    stop("Direct beta method requires matching trait types and units. Training is '",
         training_trait, "'. Use a compatible model or the p-value method.", call. = FALSE)
  }
  invisible(NULL)
}


#' Read the stored primary method without reselecting a model
#' @param model A trained \code{glow_B_model}.
#' @return Name of the primary fit in \code{model$models}.
#' @keywords internal
#' @noRd
.B_primary_method <- function(model) {
  key <- model$method_used
  if (identical(key, "both")) key <- model$comparison$method_selected
  if (length(key) != 1L || !key %in% c("beta_method", "pvalue_method")) {
    stop("No valid stored primary method. Specify method explicitly.")
  }
  key
}


#' Resolve the target phenotype SD at the public interface
#' @param target_sd,target_SE Current and deprecated arguments.
#' @return A positive finite scalar, or NULL when omitted.
#' @keywords internal
#' @noRd
.B_target_sd <- function(target_sd, target_SE) {
  if (!is.null(target_SE)) {
    if (!is.null(target_sd)) stop("Supply only target_sd, not both target_sd and target_SE.")
    warning("target_SE is deprecated. Pass the target phenotype SD as target_sd. ",
            "A coefficient standard error is inappropriate.", call. = FALSE)
    target_sd <- target_SE
  }
  if (!is.null(target_sd) && (!is.numeric(target_sd) || length(target_sd) != 1L ||
      !is.null(dim(target_sd)) || !is.finite(target_sd) || target_sd <= 0)) {
    stop("target_sd must be a positive finite scalar giving the target phenotype SD.")
  }
  target_sd
}


#' Predict magnitudes before any conversion to target units
#' @param lm_obj Fitted linear model of squared or log squared magnitude.
#' @param nonzero_maf Positive folded target MAFs.
#' @return Numeric vector of direct beta magnitudes or standardized magnitudes.
#' @keywords internal
#' @noRd
.predict_B_from_lm <- function(lm_obj, nonzero_maf) {
  newdata <- data.frame(
    X = nonzero_maf, fX = nonzero_maf * (1 - nonzero_maf),
    logX = log(nonzero_maf), logfX = log(nonzero_maf * (1 - nonzero_maf))
  )
  predicted <- predict(lm_obj, newdata = newdata)
  if (length(predicted) != length(nonzero_maf) || any(!is.finite(predicted))) {
    stop("Expected one finite prediction per positive target MAF.")
  }
  as.numeric(.B_magnitude(predicted, formula(lm_obj)[[2L]]))
}


#' Convert standardized magnitudes to target phenotype units
#' @param h Magnitudes after back-transformation.
#' @param target_trait,target_sd,target_case_prop Target information from \code{predict_B}.
#' @return Numeric vector of target effect magnitudes.
#' @keywords internal
#' @noRd
.convert_h_to_B <- function(h, target_trait, target_sd, target_case_prop) {
  if (is.null(target_trait)) {
    stop("P-value method requires target_trait ('binary' or 'continuous') to convert h to B.")
  }
  if (target_trait == "continuous") {
    if (is.null(target_sd)) {
      stop("target_sd is required for continuous target trait with p-value method")
    }
    return(h * target_sd)
  }

  if (is.null(target_case_prop)) {
    stop("target_case_prop is required for binary target trait with p-value method")
  }
  if (!length(target_case_prop) %in% c(1L, length(h)) || !is.null(dim(target_case_prop))) {
    stop("target_case_prop must be a single value or have the same length as target_MAF")
  }
  if (!is.numeric(target_case_prop) || any(!is.finite(target_case_prop)) ||
      any(target_case_prop <= 0 | target_case_prop >= 1)) {
    stop("target_case_prop values must be in the interval (0, 1)")
  }
  h / sqrt(target_case_prop * (1 - target_case_prop))
}
