## Shapes for which y^alpha, mu^alpha or the beta-generator quantile is below
## the smallest double. The reference values come from 1500-digit arithmetic.

## A one-row tape and its coefficients at given shapes.
one_row <- function(fam, y, mu, shapes, tau = 0.5) {
  obj <- make_obj(fam, data.frame(y = y), tau = tau, formula = y ~ 1)
  list(obj = obj,
       par = c(stats::qlogis(mu), log(shapes[gkwq_parts(fam)[-1L]])))
}

test_that("the log-density is exact where y^alpha underflows", {
  ref <- utils::read.table(header = TRUE, text = "
    fam y    mu     alpha delta lambda log_beta           ld
    kw  0.45 0.4501 1500  0     1      1197.0617351042934 6.915238810744866
    ekw 0.01 0.0101 400   0     1      1837.7214291333876 6.2370392869804743
    ekw 0.01 0.0102 200   0     2.5    917.42292284691993 1.7447500359951199
    kkw 0.01 0.0099 200   2     0.5    919.90891857527684 8.0055672045198191
    gkw 0.3  0.2999 900   1.5   3      1083.8515665458996 7.6081614883896142
    kw  0.5  0.6    2     0     1      0.44027988561790592 0.28115088904441829")
  ld <- gq(".gkwq_logdens")
  for (i in seq_len(nrow(ref))) {
    r <- ref[i, ]
    o <- one_row(r$fam, r$y, r$mu, c(alpha = r$alpha, gamma = 1,
                                     delta = r$delta, lambda = r$lambda))
    expect_equal(-o$obj$fn(o$par), r$ld, tolerance = 1e-11)
    expect_equal(o$obj$report(o$par)$logbetaVec, r$log_beta, tolerance = 1e-11)
    expect_equal(ld(r$y, r$alpha, exp(r$log_beta), 1, r$delta, r$lambda,
                    delta_is_zero = r$delta == 0, log_beta = r$log_beta),
                 r$ld, tolerance = 1e-11)
    num <- numDeriv::grad(o$obj$fn, o$par,
                          method.args = list(eps = 1e-6, d = 1e-6))
    expect_equal(as.numeric(o$obj$gr(o$par)), num, tolerance = 1e-5)
  }
})

test_that("the fitted value is the tau-quantile when gamma is small", {
  lcdf <- gq(".gkwq_logcdf")
  for (fam in c("bkw", "gkw", "mc")) for (g in c(1e-4, 5e-4, 0.002, 0.2)) {
    o <- one_row(fam, c(0.02, 0.4, 0.97), 0.55,
                 c(alpha = 1.3, beta = 1.2, gamma = g, delta = 0.4,
                   lambda = 1.1 / g), tau = 0.3)
    r <- o$obj$report(o$par)
    p <- exp(lcdf(r$muVec, r$alphaVec, r$betaVec, r$gammaVec, r$deltaVec,
                  r$lambdaVec, log_beta = r$logbetaVec))
    expect_equal(p, rep(0.3, 3), tolerance = 1e-9)
    num <- numDeriv::grad(o$obj$fn, o$par,
                          method.args = list(eps = 1e-5, d = 1e-5))
    expect_equal(as.numeric(o$obj$gr(o$par)), num, tolerance = 1e-4)
  }
  expect_equal(gq(".gkwq_log_qbeta")(c(0.25, 0.01), c(2.3e-4, 1e-4), c(1.4, 11)),
               c(-6027.882547359165, -46054.630750650487), tolerance = 1e-12)
})

test_that("a response concentrated around its quantile is fitted and usable", {
  set.seed(3)
  n <- 200; alpha <- 1500; x <- stats::rnorm(n)
  mu <- stats::plogis(-0.2 + 0.4 * x)
  ## Kumaraswamy draws with median mu, on the log scale
  log_b <- log(log(2)) - alpha * log(mu)
  u <- log(-log(stats::runif(n))) - log_b
  y <- exp(ifelse(u < -30, u, log(-expm1(-exp(u)))) / alpha)
  expect_silent(f <- gkwqreg(y ~ x, data.frame(y, x), family = "kw"))
  expect_equal(f$convergence, 0)
  ## above the likelihood at the truth, by an amount of the order of chi2_3 / 2
  ld <- gq(".gkwq_logdens")
  truth <- sum(ld(y, alpha, Inf, 1, 0, 1, delta_is_zero = TRUE, log_beta = log_b))
  expect_gt(f$loglik, truth)
  expect_lt(f$loglik, truth + 10)
  H <- numDeriv::jacobian(function(p) as.numeric(f$obj$gr(p)), coef(f),
                          method.args = list(eps = 1e-6, d = 1e-6, zero.tol = 1e-6))
  expect_equal(unname(f$se), sqrt(diag(solve(H))), tolerance = 0.01)
  for (type in c("quantile", "cox-snell", "pearson", "deviance")) {
    expect_true(all(is.finite(residuals(f, type))), info = type)
  }
  expect_lt(abs(stats::sd(residuals(f, "quantile")) - 1), 0.2)
  s <- simulate(f, nsim = 1, seed = 1)[[1L]]
  expect_true(all(s > 0 & s < 1))
  expect_lt(abs(mean(s <= fitted(f)) - 0.5), 0.15)
  expect_equal(predict(f, type = "probability", at = fitted(f)), rep(0.5, n),
               tolerance = 1e-8)
})

test_that("a constant response does not pass for a converged fit", {
  d <- data.frame(y = rep(0.5, 50), x = seq(-1, 1, length.out = 50))
  w <- character()
  f <- withCallingHandlers(gkwqreg(y ~ x, d, family = "kw"),
                           warning = function(c) {
                             w <<- c(w, conditionMessage(c))
                             invokeRestart("muffleWarning")
                           })
  expect_gt(length(w), 0L)
  ## alpha runs off; it does not settle where 0.5^alpha underflows
  expect_gt(f$parameter_vectors$alpha[1L], 2000)
})

test_that("the upper tail of the distribution function has no plateau", {
  lw <- -c(690, 705, 710, 740, 745, 746, 900)
  expect_equal(gq(".gkwq_logcdf")(1 - exp(lw / 720), 1, 720, 1, 0, 1,
                                  lower.tail = FALSE), lw, tolerance = 1e-12)
})

test_that("density and upper tail are exact for a small lambda", {
  ## y^alpha = 0.5^2000 with beta = 1, so x = v^lambda = 0.5^0.2
  s <- log1p(-0.5^0.2)
  expect_equal(gkwqreg:::.gkwq_logcdf(0.5, 2000, 1, 1, 0, 1e-4,
                                      lower.tail = FALSE), s)
  expect_equal(gkwqreg:::.gkwq_logdens(0.5, 2000, 1, 1, 1, 1e-4),
               log(1e-4) + log(2000) - lbeta(1, 2) + 1999 * log(0.5) +
                 (1e-4 - 1) * 2000 * log(0.5) + s)
  ## 1 - x rounds to 1: S = 1 - 0.5^0.5
  expect_equal(gkwqreg:::.gkwq_logcdf(0.5, 1, 1, 1e-3, 0, 500,
                                      lower.tail = FALSE), log1p(-0.5^0.5))
  ## far tail of a huge delta: S = (1 - y)^(delta + 1) for alpha = beta = 1
  for (delta in c(1e4, 1e6, 1e12)) {
    y <- c(0.1, 5, 900) / delta
    expect_equal(gkwqreg:::.gkwq_logcdf(y, 1, 1, 1, delta, 1,
                                        lower.tail = FALSE),
                 (delta + 1) * log1p(-y), info = paste(delta))
  }
})

test_that("the quantile has no plateau between moderate and huge beta", {
  lambda <- log(2) / 400
  for (lb in c(5, 200, 310, 400, 599, 601, 650)) {
    q <- gkwqreg:::.gkwq_q(0.5, 1000, 1, 0, lambda, lb)
    ## log(mu^alpha) = -400 - log(beta), up to terms of order exp(-400)
    expect_equal(log(q), (-400 - lb) / 1000, info = paste(lb))
  }
})

test_that("draws with a huge beta follow the fitted law for a small gamma", {
  spec <- gkwqreg:::.gkwq_family_info("gkw", NULL)
  P <- as.data.frame(gkwqreg:::.gkwq_reconstruct(
    rep(0.5, 5000), 0.5, spec,
    list(alpha = 2000, gamma = 1e-3, delta = 0.4, lambda = 800)))
  expect_gt(P$log_beta[1L], 600)
  set.seed(4)
  y <- gkwqreg:::.gkwq_draw(P)
  expect_gt(length(unique(y)), 4990)
  u <- exp(with(P, gkwqreg:::.gkwq_logcdf(y, alpha, beta, gamma, delta, lambda,
                                          log_beta = log_beta)))
  expect_lt(max(abs(sort(u) - (seq_along(u) - 0.5) / length(u))), 0.03)
})

test_that("standard errors are right for very narrow likelihoods", {
  set.seed(5)
  x <- stats::rnorm(200)
  mu <- stats::plogis(0.2 + 0.4 * x)
  u <- log(-log(stats::runif(200))) - log(log(2)) + 3e4 * log(mu)
  y <- exp(ifelse(u < -30, u, log(-expm1(-exp(u)))) / 3e4)
  f <- gkwqreg(y ~ x, family = "kw")
  ## curvature along each coefficient, from steps of a tenth of its width
  h <- 0.1 / sqrt(diag(solve(vcov(f))))
  d2 <- vapply(1:3, function(j) {
    e <- replace(numeric(3), j, h[[j]])
    (f$obj$fn(coef(f) + e) - 2 * f$obj$fn(coef(f)) +
        f$obj$fn(coef(f) - e)) / h[[j]]^2
  }, numeric(1))
  expect_equal(unname(diag(solve(vcov(f)))), d2, tolerance = 0.02)
})
