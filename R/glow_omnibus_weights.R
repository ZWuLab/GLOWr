# Resolve public test names to normalized Cauchy combination weights.

#' Choose the components of the final GLOW Cauchy combination test
#'
#' @param omnibus_weights Either \code{"equal"} (default), \code{"equal_bsf_snv"},
#'   or a named numeric vector or list of nonnegative relative weights.
#'   Use the exact names in the returned vector. Omitted and zero-weight
#'   components have no influence on the final test. All rows are still reported.
#'   The shorthand \code{GLOW_BSF_Omni} divides a group weight equally across
#'   the defined Burden, SKAT and Fisher tests. Do not mix it with individual
#'   members of that group.
#' @param test_specs Optional test specifications as in \code{\link{GLOW_Omni}}.
#' @details
#' Write \eqn{C(p)=\cot(\pi\min(p,0.999))}. For defined set-test p-values \eqn{p_j}
#' and \eqn{m} processed units with \eqn{q_i=2\Phi(-|Z_i|)}, the statistic is
#' \deqn{T=\sum_j w_j C(p_j) + (w_s/m)\sum_i C(q_i).}
#' The reported p-value is the upper tail at \eqn{T} of the standard Cauchy
#' reference distribution. This is an approximation under dependence.
#' A collapsed group counts as one unit. The default assigns 1/14 to each of
#' the usual 13 set tests and \code{GLOW_SNV_CCT}. With \code{"equal_bsf_snv"}
#' the latter receives 1/2 and each of the 13 set tests receives 1/26.
#' When a mixed test omits an unresolved Burden contrast, the group
#' shorthand preserves its total across the remaining members. Individual
#' weights are renormalized over the available components. At least one
#' available component must have positive weight. Choose weights in advance.
#'
#' Each GLOW CCT limits its inputs to at most 0.999 before the transformation.
#' The limit is needed because a set-test p-value can equal one exactly (the
#' hybrid approximation returns one when the statistic lies below the support
#' of its fitted gamma distribution) and \eqn{\cot(\pi p)} decreases without
#' bound as \eqn{p} approaches one. Without a limit, one such component would
#' set the combined p-value to one whatever the other components show. An input
#' at the limit contributes \eqn{\cot(0.999\pi) \approx -318.3} times its
#' weight. With the default weights this lowers \eqn{T} by about 22.7, so a set
#' with one component at the limit and no strong evidence in the others
#' receives a combined p-value of about 0.986, and a larger one with more
#' components at the limit. A statistic of the size that a genome-wide
#' threshold requires (\eqn{T \approx 1.27 \times 10^5} for a p-value of
#' \eqn{2.5 \times 10^{-6}}) changes little.
#'
#' For the same inputs and weights, a higher limit never gives a smaller
#' combined p-value, because \eqn{\cot(\pi\min(p,b))} does not increase in
#' \eqn{b}. The limit of 0.999 is therefore at least as conservative as the
#' limit of 0.9 in GLOWr 0.3.8. The limit also changes the null distribution
#' of the combination, so the large p-values in a QQ plot of \code{GLOW_Omni}
#' and its median-based inflation factor are not comparable between the two
#' limits.
#'
#' The final CCT uses the component and unit inputs directly. The reported
#' individual probabilities remain unchanged. A positive-weight input of
#' zero gives a combined probability of zero.
#' @return Named numeric vector of normalized component weights assuming
#'   all specified tests are defined. See \code{effective_omnibus_weights}
#'   in the test result for the weights actually used.
#' @examples
#' resolve_omnibus_weights()
#' resolve_omnibus_weights("equal_bsf_snv")
#' resolve_omnibus_weights(c(GLOW_BSF_Omni = 3, GLOW_SNV_CCT = 1))
#' resolve_omnibus_weights(c(GLOW_SKAT_BE_N = 1, GLOW_SNV_CCT = 2))
#' @importFrom GFisher weighted_cct
#' @export
resolve_omnibus_weights <- function(omnibus_weights = "equal", test_specs = NULL) {
  components <- if (is.null(test_specs)) .default_components() else .component_names(test_specs)
  .resolve_weights(omnibus_weights, components)
}

.component_names <- function(specs) {
  rows <- generate_test_names(specs, include_snv_cct = FALSE)
  paste0("GLOW_", .strip_df_prefix(rows[rows != "BSF_Omni"]))
}

# Derive the standard names only once, outside the repeated regional calculations.
.default_components <- local({
  components <- NULL
  function() {
    if (is.null(components)) components <<- .component_names(default_test_specs())
    components
  }
})

.resolve_weights <- function(request, components, omitted = integer()) {
  group <- "GLOW_BSF_Omni"
  single <- "GLOW_SNV_CCT"
  keys <- c(components, single)
  if (anyDuplicated(c(keys, group, "GLOW_Omni"))) {
    stop("Ambiguous omnibus component names in test_specs.", call. = FALSE)
  }
  if (identical(request, "equal_bsf_snv")) {
    request <- c(GLOW_BSF_Omni = 1, GLOW_SNV_CCT = 1)
  } else if (identical(request, "equal")) {
    request <- stats::setNames(rep(1, length(keys)), keys)
  }
  nm <- names(request)
  if (!length(request) || is.null(nm) || anyNA(nm) || any(!nzchar(nm)) ||
      anyDuplicated(nm) || !is.null(dim(request)) ||
      !(is.numeric(request) || is.list(request)) ||
      !all(vapply(request, function(x) is.numeric(x) && length(x) == 1L &&
                  is.finite(x) && x >= 0, logical(1)))) {
    stop("omnibus_weights requires 'equal_bsf_snv', 'equal' or uniquely named finite nonnegative weights.",
         call. = FALSE)
  }
  unknown <- setdiff(nm, c(keys, group))
  if (length(unknown)) stop("Unknown omnibus_weights names: ", paste(unknown, collapse = ", "))
  if (group %in% nm && any(components %in% nm)) {
    stop("omnibus_weights cannot combine GLOW_BSF_Omni with its individual tests.")
  }
  values <- stats::setNames(as.numeric(unlist(request, use.names = FALSE)), nm)
  w <- stats::setNames(numeric(length(keys)), keys)
  defined <- components[!seq_along(components) %in% omitted]
  values <- values[names(values) %in% c(defined, single, if (length(defined)) group)]
  if (!length(values) || max(values) == 0) {
    stop("omnibus_weights requires at least one positive weight on a defined component.")
  }
  values <- values / max(values)
  if (group %in% names(values)) w[defined] <- values[[group]] / length(defined)
  individual <- intersect(names(values), keys)
  w[individual] <- values[individual]
  w / sum(w)
}

.check_omnibus_args <- function(request, enabled, dots) {
  if ("snv_share" %in% dots) stop("Replace snv_share with omnibus_weights.")
  if (!enabled && !identical(request, "equal")) {
    stop("omnibus_weights requires the omnibus test and include_snv_cct = TRUE.")
  }
}
