
test_that("resolved weight systems agree with direct solutions", {
  set.seed(25122026)
  A <- matrix(rnorm(90), 15)
  S <- crossprod(A)
  rhs <- matrix(rnorm(12), 6)
  fit <- .solve_weight_system(S, rhs)
  expect_equal(unname(fit$w), unname(solve(S, rhs)), tolerance = 1e-12)
  expect_null(fit$diagnostics)
  expect_equal(.solve_weight_system(S * 1e-8, rhs * 1e-8)$w, fit$w, tolerance = 1e-11)
  expect_error(.solve_weight_system(matrix(c(1, 2, 2, 1), 2), 1:2), "semidefinite")
  expect_error(.solve_weight_system(matrix(1:4, 2), 1:2), "asymmetric")
})

test_that("only incompatible shifts fall back at a numerical null space", {
  for (gap in c(0, 1e-12)) {
    M <- matrix(c(1, 1-gap, 1-gap, 1), 2)
    S <- 2 * M^2
    rhs <- cbind(drop(M^2 %*% 1:2), c(1, 2))
    original <- S
    expect_warning(fit <- .solve_weight_system(S, rhs), "equal weights")
    expect_identical(original, S)
    expect_equal(fit$diagnostics$rank, c(1, 1))
    expect_equal(fit$diagnostics$method, c("spectral", "equal"))
    expect_lt(fit$diagnostics$range_gap[1], 1e-10)
    expect_gt(fit$diagnostics$range_gap[2], .3)
    expect_equal(fit$w[, 1], c(.75, .75), tolerance = 1e-10)
    expect_equal(fit$w[, 2], c(1, 1))
    expect_equal(drop(S %*% fit$w[, 1]), rhs[, 1], tolerance = 1e-10)
  }
  expect_warning(empty <- .solve_weight_system(matrix(0, 2, 2), c(1, 1)), "equal")
  expect_equal(empty$w[, 1], c(1, 1))
})

test_that("Burden APR handles singular M, zero variances and one coordinate", {
  for (n in c(1L, 4L)) {
    M <- matrix(1, n, n)
    mu <- matrix(seq_len(n), n)
    for (v in list(rep(.2, n), seq_len(n)-1)) {
      w <- .burden_apr(M, v, mu)
      expect_equal(w, solve(diag(n) + v * M, mu), tolerance = 1e-11)
    }
  }
})

test_that("LD policies distinguish correlation from rank and ignore constants", {
  x <- rep(0:1, 100)
  y <- x
  y[1] <- 1
  G <- unname(cbind(x, y, x, 0))
  expect_length(filter_variants_ld(G, ld_threshold = .9), 1L)
  for (flag in c(TRUE, FALSE)) {
    expect_identical(filter_variants_ld(matrix(0, 3), remove_lindep = flag), integer())
    expect_identical(filter_variants_ld(matrix(x), remove_lindep = flag), 1L)
  }
  expect_identical(filter_variants_ld(G), 1:2)
  expect_identical(filter_variants_ld(G, remove_lindep = FALSE), 1:3)
  expect_length(filter_variants_ld(G, .01, remove_lindep = FALSE), 1L)
  for (x in list(0, NA, 2, c(.1,.2), "1")) expect_error(filter_variants_ld(G, x), "ld_threshold")
  for (f in list(0, NA, "yes")) expect_error(filter_variants_ld(G, remove_lindep = f), "remove_lindep")
})

test_that("the omnibus records unsupported sparse shifts and stays symmetric", {
  M <- matrix(1, 2, 2)
  sc <- list(M_Z = M, M_s = diag(2), s0 = 1, Zscores = c(2, 2))
  a <- suppressWarnings(GLOW_Omni(sc, c(1, 2), c(.5, .25), return_weights = TRUE))
  b <- suppressWarnings(GLOW_Omni(sc, c(2, 1), c(.25, .5), return_weights = TRUE))
  expect_identical(a$weight_diagnostics$SKAT_BE_sparse$method, "equal")
  expect_equal(unname(a$weights["SKAT_BE_sparse", ]), c(1, 1))
  expect_true(all(is.finite(a$PVAL)))
  expect_equal(a$PVAL, b$PVAL, tolerance = 1e-9)
  expect_identical(rownames(a$weights), rownames(b$weights))
  expect_equal(unname(a$weights), unname(b$weights[, 2:1]), tolerance = 1e-8)
})

test_that("only unresolved Burden rows are omitted after covariate projection", {
  G <- diag(3)[rep(1:3, 400), ]
  set.seed(2425)
  nm <- fit_null_model(matrix(1, nrow(G), 1), rbinom(nrow(G), 1, .35), "binary")
  sc <- compute_score_stats(G, nm, FALSE, 0)
  expect_equal(qr(G)$rank, 3)
  expect_equal(qr(sc$M_Z)$rank, 2)
  expect_equal(qr(sc$M_Z^2)$rank, 3)
  expect_error(burden_test(sc$Zscores, sc$M_Z, rep(1, 3), TRUE), "unresolved")
  expect_error(burden_test(c(1, 1), -diag(2), c(1, 1), TRUE), "Invalid")
  for (scheme in c("equal", "equal_bsf_snv")) {
    test <- suppressWarnings(GLOW_Omni(sc, rep(.1, 3), rep(.3, 3), omnibus_weights = scheme))
    expect_equal(unname(test$omitted_burden), c("Burden_BE", "Burden_APR", "Burden_equ"))
    p <- test$PVAL[, 1]
    expect_identical(unname(which(is.na(p))), 6:8)
    valid <- p[c(1:5, 9:13)]
    expected <- if (scheme == "equal") cct_test(c(valid, p[15]))$pval_cct else
      pcauchy((cct_test(valid)$cct + test$STAT[15])/2, lower.tail = FALSE)
    expect_equal(test$PVAL[16], unname(expected), tolerance = 1e-12)
  }
})

test_that("large duplicate blocks reproduce the one-score tail at perfect LD", {
  for (n in c(8L, 64L, 128L)) for (gap in c(0, 1e-12, 1e-7, 1e-3)) {
    M <- matrix(1 - gap, n, n)
    diag(M) <- 1
    sc <- list(M_Z = M, M_s = diag(n), s0 = 1, Zscores = rep(3.5, n))
    # Only the assumed effects differ. Reversing the coordinates must leave
    # the tail unchanged. Warn about known degeneracy, surface other issues.
    fit <- function(effects) withCallingHandlers(
      GLOW_Omni(sc, effects, rep(.3, n)),
      warning = function(w) {
        if (grepl("^(Correlation matrix M is nearly singular|Unresolved weight system)",
                  conditionMessage(w))) invokeRestart("muffleWarning")
      })
    effects <- rep(c(.1, .2), length.out = n)
    result <- fit(effects)
    p <- result$PVAL[, 1]
    expect_true(all(is.finite(p) & p > 0 & p <= 1))
    expect_lt(max(abs(p / fit(rev(effects))$PVAL[, 1] - 1)), 1e-9)
    if (gap == 0) {
      expect_lt(max(abs(p / (2 * pnorm(-3.5)) - 1)), 1e-9)
      expect_identical(result$weight_diagnostics$SKAT_BE_sparse$method, "equal")
    }
  }
})
