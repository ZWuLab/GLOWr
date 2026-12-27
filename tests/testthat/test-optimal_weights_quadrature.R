# File: test-optimal_weights_quadrature.R
# Purpose: Validate the installed moment engines against the generic R calculation.

test_that("built-in tables reproduce the R quadrature and preserve order", {
  specs <- default_test_specs()
  expect_identical(specs[[1]]$g, .skat_transform)
  expect_identical(specs[[3]]$g, .fisher_transform)
  # Include cuts inside, on, and outside the integration boundaries.
  mu <- c(0, 1e-7, -6, 6, -2, 0, 15, -15, 0.3)
  s <- c(1, 0.2, 0.5, 0.5, 4, 1, 1, 1, 8)
  for (g in list(.skat_transform, .fisher_transform)) {
    for (order in c(0L, 1L, 2L, 64L)) {
      built <- .hermite_table(g, mu, s, order)
      generic <- .hermite_table(function(x) g(x), mu, s, order)
      expect_identical(dim(built$b), c(order + 1L, length(mu)))
      expect_identical(built$b[, 1L], built$b[, 6L])
      expect_lt(max(abs(built$b - generic$b)), 1e-9)
      expect_equal(built$Eg2, generic$Eg2, tolerance = 1e-11)
      expect_equal(built$Var, generic$Var, tolerance = 1e-11)
    }
    expect_error(.hermite_table(g, Inf, 1, 1), "finite")
    expect_error(.hermite_table(g, 0, 0, 2), "positive")
    expect_error(.hermite_table(g, 1e100, 1, 2), "not finite")
  }
})

test_that("exact low orders, centered variances and custom bindings are respected", {
  tab <- .hermite_table(.skat_transform, c(0, -2), c(1, 3), 5L)
  expect_equal(tab$b[, 2], c(13, -12, 9 * sqrt(2), 0, 0, 0))
  expect_equal(tab$Var, c(2, 306))
  expect_equal(tab$Eg2, c(3, 475))
  fisher <- .hermite_table(.fisher_transform, 0, 1, 0L)
  expect_equal(c(fisher$b, fisher$Eg2, fisher$Var), c(2, 8, 4), tolerance = 1e-12)
  # Same syntax, different environment. The local function must run.
  custom <- local({
    g_GFisher_two <- function(x, df) df + x
    function(x, df = 2) g_GFisher_two(x, df)
  })
  expect_identical(body(custom), body(.fisher_transform))
  expect_equal(drop(.hermite_table(custom, 3, 1, 2L)$b), c(5, 1, 0), tolerance = 1e-12)
  expect_error(.hermite_table(function(x) 1, 0, 1, 2), "one value per input")
})

test_that("selected orders and singular covariance retain their meanings", {
  M <- matrix(c(1,1,-.2, 1,1,-.2, -.2,-.2,1), 3)
  for (g in list(.skat_transform, .fisher_transform)) {
    for (orders in list(1L, c(2L, 4L), 3:4, 1:64)) {
      moments <- function(fun) .optimal_weight_moments(fun, c(.5,.5,1.2),
                                                       c(.1,.1,.4), M, orders)
      expect_equal(moments(g), moments(function(x) g(x)), tolerance = 1e-9)
    }
  }
})

test_that("all omnibus outputs agree with generic transforms on signed LD", {
  specs <- default_test_specs()
  specs[[1]]$g <- function(x) x^2
  specs[[3]]$g <- function(x) g_GFisher_two(x, 2)
  M <- (-0.72)^abs(outer(1:5, 1:5, "-"))
  scores <- list(Zscores = c(4.3, -2, .1, 1, -.3), M_Z = M, M_s = M, s0 = 1)
  for (rule in list("equal", c(GLOW_BSF_Omni = 3, GLOW_SNV_CCT = 1), "equal_bsf_snv")) {
    evaluate <- function(test_specs) GLOW_Omni(scores, c(1.8, .3, .3, 1, 2),
        c(.5, .4, .4, .1, .8), test_specs = test_specs,
        omnibus_weights = rule, return_weights = TRUE)
    accelerated <- evaluate(NULL)
    reference <- evaluate(specs)
    expect_lt(max(abs(accelerated$weights - reference$weights)), 1e-8)
    expect_lt(max(abs(accelerated$PVAL / reference$PVAL - 1)), 1e-8)
  }
})
test_that("Fisher preserves two-sided symmetry near a linear dependency", {
  M <- matrix(c(1, .99999, .99999, 1), 2)
  B <- c(.95, -.95)
  z <- c(3, 3.005)
  fit <- function(signs) {
    R <- M * tcrossprod(signs)
    GLOW_Omni(list(Zscores = z * signs, M_Z = R, M_s = R, s0 = 1),
              B * signs, c(1, 1), return_weights = TRUE)
  }
  original <- fit(c(1, 1))
  recoded <- fit(c(1, -1))
  # The two modeled means differ only by sign, so the two weights are equal. This
  # comparison uses dyadic values, for which the means M %*% (B * PI) are exact in
  # floating point (0.9375 * (1 - 2^-17) needs 21 bits).
  rho <- 1 - 2^-17
  w <- Optimal_Weights_M(.fisher_transform, c(.9375, -.9375), c(1, 1),
                         matrix(c(1, rho, rho, 1), 2))
  expect_equal(drop(w$wts_BE_N), c(1, 1), tolerance = 1e-9)
  expect_equal(drop(w$wts_APE_N), c(1, 1), tolerance = 1e-9)
  # With the decimal values above, the two means 0.95 - 0.99999 * 0.95 and its mirror
  # image lose five digits to cancellation. A BLAS kernel that fuses the multiplication
  # with the addition in one of the two rows (the AVX-512 kernel of OpenBLAS 0.3.32)
  # returns means that differ by 4.1e-12 in relative terms. The mean change is quadratic
  # in the mean (8.2e-12), and the solve multiplies its asymmetry by
  # (d + o) / (2 (d - o)) = 4.7e4, with d the diagonal and o the off-diagonal of the
  # covariance. That gives 3.9e-7 in the weights, which the tolerance allows for.
  w <- Optimal_Weights_M(.fisher_transform, B, c(1, 1), M)
  expect_equal(drop(w$wts_BE_N), c(1, 1), tolerance = 1e-5)
  expect_equal(drop(w$wts_APE_N), c(1, 1), tolerance = 1e-5)
  expect_equal(original$weights[9:13, ], recoded$weights[9:13, ], tolerance = 1e-9)
  expect_lt(max(abs(original$PVAL[9:13] / recoded$PVAL[9:13] - 1)), 1e-9)
  tab <- .hermite_table(.fisher_transform, c(0, 2, -2), rep(1, 3), 64L)
  expect_equal(tab$b[seq(2, 65, 2), 1], numeric(32), tolerance = 0)
  expect_equal(tab$b[, 2], tab$b[, 3] * (-1)^(0:64), tolerance = 0)
})

test_that("centered Fisher moments keep large-mean sparse covariance PSD", {
  M <- matrix(c(1, 1 - 2e-10, 1 - 2e-10, 1), 2)
  mom <- .optimal_weight_moments(.fisher_transform, rep(1e7, 2), c(1, 1), M)
  expect_gt(min(eigen(mom$Sigma_APE_sparse, symmetric = TRUE)$values), 0)
  weights <- .family_weights(mom, TRUE)
  expect_equal(drop(weights$wts_APE_sparse), c(1, 1), tolerance = 1e-5)
})

test_that("small Fisher shifts agree with independent paired density integration", {
  # Pair positive and negative x before subtraction. For X ~ N(mu,1+v),
  # the even density ratio is exp(a) cosh(b), so cosh(b)-1 = 2 sinh(b/2)^2.
  direct <- function(mu, v) {
    integrand <- function(x) {
      a <- -.5 * log1p(v) + .5 * (v * x^2 - mu^2) / (1 + v)
      b <- mu * x / (1 + v)
      ratio_change <- expm1(a) + exp(a) * 2 * sinh(b / 2)^2
      2 * dnorm(x) * g_GFisher_two(x, 2) * ratio_change
    }
    integrate(integrand, 0, 12, abs.tol = 1e-29, rel.tol = 1e-10)$value
  }
  M <- matrix(c(1, .99999, .99999, 1), 2)
  B <- c(1e-5, 2e-5)
  PI <- c(.5, .5)
  mu <- drop(M %*% (B * PI))
  v <- drop((M^2) %*% (B^2 * PI * (1 - PI)))
  for (g in list(.skat_transform, .fisher_transform)) {
    m <- .optimal_weight_moments(g, B, PI, M)
    expected <- if (identical(g, .skat_transform)) mu^2 + v else mapply(direct, mu, v)
    expect_lt(max(abs(m$r_N / expected - 1)), 1e-10)
    target <- solve(m$Sigma_BE_N, expected)
    target <- target / mean(abs(target))
    expect_equal(drop(.family_weights(m, TRUE)$wts_BE_N), target, tolerance = 1e-8)
  }
  # Check the expansion also at the boundary with direct quadrature.
  b0 <- .hermite_table(.fisher_transform, 0, 1, 64L)$b[, 1]
  m <- c(0, .06, .09999)
  v <- c(.01, .00639, 0)
  expect_equal(.fisher_mean_shift(m, v, numeric(3), b0), mapply(direct, m, v),
               tolerance = 1e-11)
})
