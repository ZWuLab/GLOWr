# Tests for final component weighting and capped transforms.

test_that("presets and named relative weights expand to probabilities", {
  w <- resolve_omnibus_weights("equal_bsf_snv")
  expect_equal(unname(w), c(rep(1/26, 13), .5))
  expect_equal(unname(resolve_omnibus_weights()), rep(1/14, 14))
  expect_equal(w, resolve_omnibus_weights(list(GLOW_SNV_CCT = 2, GLOW_BSF_Omni = 2)))
  a <- resolve_omnibus_weights(c(GLOW_SKAT_BE_N = 1, GLOW_SNV_CCT = 3, GLOW_Burden_equ = 0))
  expect_equal(a[a > 0], c(GLOW_SKAT_BE_N = .25, GLOW_SNV_CCT = .75))
  expect_equal(sum(a), 1)
  expect_identical(resolve_omnibus_weights(c(GLOW_BSF_Omni = 1e308, GLOW_SNV_CCT = 1e308)), w)
  for (bad in list(NULL, "test", NA, 0, list(), c(x = 1), c(GLOW_SNV_CCT = NA_real_),
                   c(GLOW_SNV_CCT = -1), c(GLOW_Omni = 1), c(GLOW_SNV_CCT = Inf),
                   c(GLOW_SNV_CCT = 0), c(GLOW_SNV_CCT = 1, GLOW_SNV_CCT = 2),
                   list(GLOW_BSF_Omni = c(1,2)), list(GLOW_BSF_Omni = 1, GLOW_Burden_BE = 2))) {
    expect_error(resolve_omnibus_weights(bad), "omnibus_weights")
  }
})

test_that("effective weights exclude unavailable rows before normalization", {
  keys <- names(resolve_omnibus_weights())[1:13]
  requested <- c(GLOW_Burden_equ = 2, GLOW_SNV_CCT = 1)
  expect_error(.resolve_weights(requested[1], keys, 6:8), "positive")
  expect_equal(.resolve_weights(requested, keys, 6:8)[[14]], 1)
  expect_equal(.resolve_weights("equal", keys, 6:8)[[14]], 1/11)
  expect_equal(.resolve_weights("equal_bsf_snv", keys, 6:8)[[14]], .5)
})

test_that("final test uses the named rows, with bounded negative contributions", {
  z <- c(.01, 2.1, -1.6)
  run <- function(...) GLOW_Omni_byP(2 * pnorm(-abs(z)), sign(z), diag(3), rep(.2,3),
                                       rep(.4,3), ...)
  r <- run(omnibus_weights = c(GLOW_SKAT_BE_N = 3, GLOW_SNV_CCT = 1))
  q <- 2 * pnorm(-abs(z))
  single <- mean(1 / tanpi(q))
  expect_equal(r$STAT[15], single, tolerance = 1e-10)
  expect_equal(r$STAT[16], .75 / tanpi(r$PVAL[1]) + .25 * single, tolerance = 1e-10)
  expect_equal(run(omnibus_weights = c(GLOW_Fisher_equ = 1))$PVAL[16], r$PVAL[13])
  expect_error(run(snv_share = .5), "omnibus_weights")
  expect_error(run(include_snv_cct = FALSE, omnibus_weights = "equal_bsf_snv"), "omnibus_weights")
  expect_equal(cct_test(c(.01, 1))$cct, mean(qcauchy(c(.01,.999), lower.tail = FALSE)))
  one <- glow_test(list(Zscores = 10, M_Z = matrix(1), M_s = matrix(1), s0 = 1),
                   .2, .4, verbose = 0, omnibus_weights = "equal")
  expect_equal(one$raw$omni$effective_omnibus_weights, resolve_omnibus_weights("equal"))
  expect_equal(one$statistics[["GLOW_Omni"]], 1 / tanpi(2 * pnorm(-10)))
})

test_that("undefined summaries are isolated only when the final CCT is defined", {
  expect_warning(a <- cct_test(c(0, 1), thr.largp = 1, auxiliary = TRUE), "Auxiliary CCT undefined")
  expect_true(is.na(a$pval_cct))
  expect_error(cct_test(c(0, 1), thr.largp = 1), "undefined")
  expect_error(cct_test(c(0, 1, NA), auxiliary = TRUE), "finite")
  expect_equal(GFisher::weighted_cct(c(0,1,.3), c(0,0,1))$pval_cct, .3)
})

test_that("Cauchy rows limit upper inputs, including in one-unit sets", {
  for (m in c(1L, 3L)) {
    z <- c(0, rep(.15, m - 1L))
    a <- glow_test(list(Zscores = z, M_Z = diag(m), M_s = diag(m), s0 = 1),
                   rep(.2,m), rep(.4,m), verbose = 0)
    p <- unname(a$pvalues)
    q <- 2 * pnorm(-abs(z))
    b <- mean(qcauchy(pmin(.999, p[1:13]), lower.tail = FALSE))
    s <- mean(qcauchy(pmin(.999, q), lower.tail = FALSE))
    target <- c(b, s, (13*b + s)/14)
    expect_equal(unname(a$statistics[14:16]), target)
    expect_equal(p[14:16], pcauchy(target, lower.tail = FALSE))
    expect_equal(a$raw$omni$cct_input_cap, .999)
    expect_equal(unname(a$raw$omni$cct_endpoints$units), 1)
    if (m == 1L) expect_equal(p[1:13], rep(1, 13))
  }
  expect_equal(cct_test(c(0, 1))$pval_cct, 0)
  expect_equal(cct_test(c(.5, .998))$cct, mean(qcauchy(c(.5,.998), lower.tail = FALSE)))
})
