## Diagnostics for coherence across quantile levels.

sim_coh <- function(n = 300, seed = 1) {
  set.seed(seed)
  d <- data.frame(x = runif(n), w = rnorm(n))
  d$y <- gkwdist::rkw(n, alpha = exp(0.2 + 0.8 * d$x), beta = exp(0.3 + d$x))
  d
}

test_that("the index matches a direct computation and vanishes under a single law", {
  d <- sim_coh()
  f <- gkwqreg(y ~ x + w | 1, data = d, family = "kw", anchor = "beta")
  taus <- c(0.1, 0.5, 0.9)
  ii <- incoherence_index(f, taus = taus)
  G <- sapply(taus, function(t) qlogis(predict(f, type = "quantile", tau = t)))
  X <- cbind(1, d$x, d$w)
  num <- apply(G, 2, function(g) mean(lm.fit(X, g)$residuals^2))
  den <- apply(G, 2, function(g) mean((g - mean(g))^2))
  expect_equal(ii$iota, sqrt(sum(num) / sum(den)), tolerance = 1e-8)
  expect_equal(ii$profile$iota_k, sqrt(num / den), tolerance = 1e-6)
  ## the level of the fit is linear in the design by construction
  expect_lt(ii$profile$iota_k[2], 1e-8)
  expect_true(is.finite(ii$se) && ii$se > 0)
  expect_true(ii$conf.int[1] >= 0 && ii$conf.int[2] > ii$iota)
  expect_lte(ii$conf.int[2], 1)
  ## unequal level weights change the index, not the profile
  i2 <- incoherence_index(f, taus = taus, omega = c(1, 1, 8), se = FALSE)
  expect_equal(i2$profile$iota_k, ii$profile$iota_k)
  expect_equal(i2$iota, sqrt(sum(c(.1, .1, .8) * num) / sum(c(.1, .1, .8) * den)),
               tolerance = 1e-8)
  expect_true(is.na(i2$se))

  fc <- gkwqreg(y ~ x + w | 1, data = d, family = "kw", anchor = "beta",
                link = c(mu = "canonical"))
  ic <- incoherence_index(fc)
  expect_identical(ic$iota, 0)
  expect_true(is.na(ic$se))
  expect_output(print(ic), "zero by construction")
})

test_that("the standard error of the index agrees with a pairs bootstrap", {
  skip_on_cran()
  d <- sim_coh(n = 400, seed = 3)
  d$y <- gkwdist::rkw(400, alpha = 2, beta = exp(-0.5 + 2.5 * d$x))
  f <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta")
  ii <- incoherence_index(f)
  set.seed(11)
  bs <- vapply(1:60, function(r) {
    db <- d[sample.int(nrow(d), replace = TRUE), ]
    fb <- suppressWarnings(gkwqreg(y ~ x | 1, data = db, family = "kw",
                                   anchor = "beta"))
    incoherence_index(fb, se = FALSE)$iota
  }, numeric(1))
  expect_gt(ii$se / sd(bs), 0.6)
  expect_lt(ii$se / sd(bs), 1.6)
})

test_that("the index handles degenerate designs and bad input", {
  d <- sim_coh()
  f0 <- gkwqreg(y ~ 1 | 1, data = d, family = "kw", anchor = "beta")
  expect_identical(incoherence_index(f0, se = FALSE)$iota, 0)
  fn <- gkwqreg(y ~ 0 + x | 1, data = d, family = "kw", anchor = "beta")
  expect_error(incoherence_index(fn), "span a constant")
  f <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta")
  expect_error(incoherence_index(f, taus = c(0.2, 1)), "inside")
  expect_error(incoherence_index(f, taus = c(0.2, 0.2)), "distinct")
  expect_error(incoherence_index(f, omega = c(1, -1, 1, 1, 1)), "positive")
  ## weighted fits report the index without a standard error
  fw <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta",
                weights = rep(c(1, 2), length.out = nrow(d)))
  iw <- incoherence_index(fw)
  expect_true(is.finite(iw$iota) && is.na(iw$se))
})

test_that("the stacked Wald statistic matches its definition", {
  d <- sim_coh()
  f <- gkwqreg(y ~ x + w | 1, data = d, family = "kw", anchor = "beta")
  taus <- c(0.25, 0.75)
  st <- slope_equality_test(f, taus)
  expect_s3_class(st, "htest")
  ## oracle from two separate fits and their scores
  fits <- lapply(taus, function(t) update(f, tau = t))
  IF <- lapply(fits, function(g) (estfun.gkwqreg(g) %*% vcov(g))[, 2:3])
  dd <- coef(fits[[1]])[2:3] - coef(fits[[2]])[2:3]
  W <- as.numeric(dd %*% solve(crossprod(IF[[1]] - IF[[2]]), dd))
  expect_equal(unname(st$statistic), W, tolerance = 1e-3)
  expect_equal(unname(st$parameter), 2)
  expect_equal(st$p.value, pchisq(W, 2, lower.tail = FALSE), tolerance = 1e-3)
  expect_equal(unname(st$estimates[1, ]), unname(coef(fits[[1]])[2:3]),
               tolerance = 1e-5)
  ## with two levels the reduced-rank statistic is the same
  sr <- slope_equality_test(f, taus, reduced = TRUE)
  expect_equal(unname(sr$statistic), unname(st$statistic), tolerance = 1e-8)
  ## with three it has q degrees of freedom
  s3 <- slope_equality_test(f, c(0.1, 0.5, 0.9), reduced = TRUE)
  expect_equal(unname(s3$parameter), 2)
  expect_true(s3$statistic >= 0 && s3$p.value >= 0 && s3$p.value <= 1)
})

test_that("the slope test refuses fits it cannot serve", {
  d <- sim_coh()
  fc <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta",
                link = c(mu = "canonical"))
  expect_error(slope_equality_test(fc, c(0.25, 0.75)), "single law")
  f <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta")
  expect_error(slope_equality_test(f, 0.5), "two or more")
  f0 <- gkwqreg(y ~ 1 | 1, data = d, family = "kw", anchor = "beta")
  expect_error(slope_equality_test(f0, c(0.25, 0.75)), "intercept and at least")
})

test_that("the heterogeneity test is the LR test against constant inner shapes", {
  d <- sim_coh()
  lk <- c(mu = "canonical")
  f1 <- gkwqreg(y ~ x + w | x + w, data = d, family = "kw", anchor = "beta",
                link = lk)
  f0 <- gkwqreg(y ~ x + w | 1, data = d, family = "kw", anchor = "beta",
                link = lk)
  h <- heterogeneity_test(f1)
  expect_equal(unname(h$statistic), 2 * (f1$loglik - f0$loglik), tolerance = 1e-5)
  expect_equal(unname(h$parameter), 2)
  expect_identical(h$tested, "alpha")
  expect_equal(unname(h$loglik["null"]), f0$loglik, tolerance = 1e-6)
  ## the statistic does not depend on the level of the fit
  h9 <- heterogeneity_test(update(f1, tau = 0.9))
  expect_equal(unname(h9$statistic), unname(h$statistic), tolerance = 1e-4)

  ## lambda anchor: both inner shapes are tested
  set.seed(5)
  d$y2 <- gkwdist::rekw(nrow(d), alpha = exp(0.3 + 0.5 * d$x),
                        beta = exp(0.2 - 0.4 * d$x), lambda = exp(0.1 + 0.6 * d$x))
  ## three regressions in EKw sit on a flat ridge; only the maximum is used
  g1 <- suppressWarnings(gkwqreg(y2 ~ x | x | x, data = d, family = "ekw",
                                 anchor = "lambda", link = lk))
  g0 <- gkwqreg(y2 ~ x | 1 | 1, data = d, family = "ekw", anchor = "lambda",
                link = lk)
  hg <- heterogeneity_test(g1)
  expect_setequal(hg$tested, c("alpha", "beta"))
  expect_equal(unname(hg$parameter), 2)
  expect_equal(unname(hg$statistic), 2 * (g1$loglik - g0$loglik), tolerance = 1e-4)

  expect_error(heterogeneity_test(f0), "nothing to test")
  fl <- gkwqreg(y ~ x | x, data = d, family = "kw", anchor = "beta")
  expect_error(heterogeneity_test(fl), "canonical")
})

test_that("the bootstrap LR test returns a valid, reproducible p-value", {
  skip_on_cran()
  d <- sim_coh(n = 150)
  d$y <- gkwdist::rkw(150, alpha = 2, beta = exp(0.3 + d$x))
  f0 <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta")
  f1 <- gkwqreg(y ~ x | 1 | 1, data = d, family = "ekw", anchor = "beta")
  set.seed(42); u0 <- runif(1)
  set.seed(42)
  b <- boot_lrtest(f0, f1, R = 19, seed = 7)
  ## the caller's random stream is left where it was
  expect_identical(runif(1), u0)
  expect_s3_class(b, "htest")
  expect_equal(unname(b$statistic), 2 * (f1$loglik - f0$loglik))
  ok <- !is.na(b$replicates)
  expect_true(all(b$replicates[ok] >= 0))
  expect_equal(b$p.value, (1 + sum(b$replicates[ok] >= b$statistic - 1e-8)) /
                 (sum(ok) + 1))
  expect_identical(boot_lrtest(f0, f1, R = 19, seed = 7)$replicates, b$replicates)
  expect_equal(b$df, 1)

  expect_error(boot_lrtest(f1, f0, R = 5), "fewer parameters")
  expect_error(boot_lrtest(f0, update(f1, tau = 0.9), R = 5), "different quantile")
  d2 <- d; d2$y <- rev(d2$y)
  expect_error(boot_lrtest(f0, update(f1, data = d2), R = 5), "same response")
})

test_that("an offset in the quantile part is not counted as incoherence", {
  d <- sim_coh()
  d$o <- 0.5 * d$w^2
  f <- gkwqreg(y ~ x + offset(o) | 1, data = d, family = "kw", anchor = "beta")
  ii <- incoherence_index(f, taus = c(0.2, 0.5, 0.8), se = FALSE)
  ## the fit's own level is linear in the design once the offset is removed
  expect_lt(ii$profile$iota_k[2], 1e-8)
  G <- sapply(c(0.2, 0.5, 0.8), function(t) {
    qlogis(predict(f, type = "quantile", tau = t)) - d$o
  })
  X <- cbind(1, d$x)
  num <- apply(G, 2, function(g) mean(lm.fit(X, g)$residuals^2))
  den <- apply(G, 2, function(g) mean((g - mean(g))^2))
  expect_equal(ii$iota, sqrt(sum(num) / sum(den)), tolerance = 1e-8)
})

test_that("a level whose quantiles are constant has a zero level index", {
  d <- sim_coh()
  f <- gkwqreg(y ~ 1 | x, data = d, family = "kw", anchor = "beta")
  ii <- incoherence_index(f, taus = c(0.5, 0.9), se = FALSE)
  expect_identical(ii$profile$iota_k[1], 0)
  expect_true(all(ii$profile$iota_k <= 1 + 1e-12))
})

test_that("the standard error of the index follows its influence function", {
  d <- sim_coh()
  f <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta")
  taus <- c(0.1, 0.9)
  ii <- incoherence_index(f, taus = taus)
  n <- nrow(d)
  X <- cbind(1, d$x)
  i2 <- function(par) {
    a <- exp(par[3]); mu <- plogis(as.numeric(X %*% par[1:2]))
    b <- log(0.5) / log1p(-mu^a)
    G <- sapply(taus, function(t) qlogis((1 - (1 - t)^(1 / b))^(1 / a)))
    E <- apply(G, 2, function(g) lm.fit(X, g)$residuals)
    Gc <- scale(G, scale = FALSE)
    list(v = sum(colMeans(E^2)) / sum(colMeans(Gc^2)), E = E, Gc = Gc,
         D = mean(colMeans(Gc^2)))
  }
  at <- i2(coef(f))
  expect_equal(at$v, ii$iota2, tolerance = 1e-8)
  g <- numDeriv::grad(function(p) i2(p)$v, coef(f))
  psi <- n * as.numeric(estfun.gkwqreg(f) %*% (vcov(f) %*% g)) +
    rowMeans(at$E^2 - at$v * at$Gc^2) / at$D
  expect_equal(ii$se, sd(psi) / sqrt(n) / (2 * sqrt(at$v)), tolerance = 1e-4)
  ## the design term is part of it: without it the value differs
  se_coef <- sd(psi - rowMeans(at$E^2 - at$v * at$Gc^2) / at$D) / sqrt(n) /
    (2 * sqrt(at$v))
  expect_gt(abs(ii$se - se_coef) / ii$se, 10 * abs(ii$se - sd(psi) / sqrt(n) /
                                                     (2 * sqrt(at$v))) / ii$se)
})

test_that("the slope test does not depend on the units of the covariates", {
  d <- sim_coh()
  d$xs <- 1000 * d$x
  f1 <- gkwqreg(y ~ x + w | 1, data = d, family = "kw", anchor = "beta")
  f2 <- gkwqreg(y ~ xs + w | 1, data = d, family = "kw", anchor = "beta")
  a <- slope_equality_test(f1, c(0.25, 0.75))
  b <- slope_equality_test(f2, c(0.25, 0.75))
  expect_equal(unname(b$statistic), unname(a$statistic), tolerance = 1e-3)
  a3 <- slope_equality_test(f1, c(0.1, 0.5, 0.9), reduced = TRUE)
  b3 <- slope_equality_test(f2, c(0.1, 0.5, 0.9), reduced = TRUE)
  expect_equal(unname(b3$statistic), unname(a3$statistic), tolerance = 1e-2)
  expect_equal(unname(b$estimates[, "xs"]) * 1000, unname(a$estimates[, "x"]),
               tolerance = 1e-3)
})

test_that("the heterogeneity test counts dimension and sees designs without intercept", {
  d <- sim_coh()
  lk <- c(mu = "canonical")
  f1 <- gkwqreg(y ~ x | x, data = d, family = "kw", anchor = "beta", link = lk)
  f2 <- suppressWarnings(gkwqreg(y ~ x | x + I(2 * x), data = d, family = "kw",
                                 anchor = "beta", link = lk))
  h2 <- suppressWarnings(heterogeneity_test(f2))
  expect_equal(unname(h2$parameter), 1)
  expect_equal(unname(h2$statistic), unname(heterogeneity_test(f1)$statistic),
               tolerance = 1e-3)
  f3 <- gkwqreg(y ~ x | 0 + x, data = d, family = "kw", anchor = "beta", link = lk)
  expect_error(heterogeneity_test(f3), "does not span a constant")
})

test_that("a likelihood ratio at the boundary is zero, and weights are refused", {
  d <- sim_coh(n = 150)
  d$y <- gkwdist::rkw(150, alpha = 2, beta = exp(0.3 + d$x))
  f0 <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta")
  f1 <- f0
  f1$npar <- f0$npar + 1L
  f1$loglik <- f0$loglik - 1e-7
  b <- boot_lrtest(f0, f1, R = 3, seed = 1)
  expect_identical(unname(b$statistic), 0)
  expect_identical(b$p.value, 1)
  ## a larger model that stopped below the null one is refitted from it, which
  ## needs the same anchor in both
  f1$loglik <- f0$loglik - 1
  expect_equal(unname(boot_lrtest(f0, f1, R = 3, seed = 1)$statistic), 0)
  fa <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "alpha")
  fa$npar <- f0$npar + 1L
  fa$loglik <- f0$loglik - 1
  expect_error(boot_lrtest(f0, fa, R = 3), "lower log-likelihood")
  expect_error(boot_lrtest(f0, f1, R = c(5, 6)), "single positive")
  fw <- update(f0, weights = rep(2, nrow(d)))
  fw1 <- fw; fw1$npar <- fw$npar + 1L
  expect_error(boot_lrtest(fw, fw1, R = 3), "weighted")
  expect_error(incoherence_index(f0, level = 95), "level")
  expect_error(incoherence_index(f0, omega = 1:7), "omega")
})

test_that("the slope test does not depend on the origin of a covariate", {
  d <- sim_coh()
  d$xo <- d$x + 100
  f1 <- gkwqreg(y ~ x + w | 1, data = d, family = "kw", anchor = "beta")
  ## the fit's own standard errors are not used by the test
  f2 <- suppressWarnings(gkwqreg(y ~ xo + w | 1, data = d, family = "kw",
                                 anchor = "beta"))
  for (red in c(FALSE, TRUE)) {
    a <- slope_equality_test(f1, c(0.1, 0.5, 0.9), reduced = red)
    b <- slope_equality_test(f2, c(0.1, 0.5, 0.9), reduced = red)
    expect_equal(unname(b$statistic), unname(a$statistic), tolerance = 1e-2)
  }
})

test_that("rounding in constant quantiles is not reported as incoherence", {
  d <- sim_coh()
  for (fam in c("gkw", "mc")) {
    f <- suppressWarnings(gkwqreg(y ~ 1 | x, data = d, family = fam))
    ii <- incoherence_index(f, taus = f$tau, se = FALSE)
    expect_identical(ii$iota, 0)
  }
  d$o <- 0.3 * d$w
  f <- gkwqreg(y ~ 1 + offset(o) | 1, data = d, family = "kw", anchor = "beta")
  expect_identical(incoherence_index(f, taus = 0.5, se = FALSE)$iota, 0)
})

test_that("a heterogeneity statistic within tolerance of zero is zero", {
  d <- sim_coh()
  lk <- c(mu = "canonical")
  f1 <- gkwqreg(y ~ x | x, data = d, family = "kw", anchor = "beta", link = lk)
  f0 <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta", link = lk)
  f1$loglik <- f0$loglik - 1e-7
  h <- heterogeneity_test(f1)
  expect_identical(unname(h$statistic), 0)
  expect_identical(h$p.value, 1)
  expect_error(boot_lrtest(f0, f1, R = Inf), "single positive")
  expect_error(boot_lrtest(f0, f1, R = 2.7), "single positive")
})
