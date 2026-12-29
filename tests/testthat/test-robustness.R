## Fits that must not depend on the units of the covariates, nor pass for
## converged when they are not.

test_that("the units of a covariate do not change the fit or its inference", {
  d <- sim_kw(n = 300)
  f1 <- gkwqreg(y ~ x | x, data = d, tau = 0.3, family = "kw")
  for (s in c(1e-6, 1e3, 1e8)) {
    d2 <- transform(d, x = x * s)
    expect_silent(f2 <- gkwqreg(y ~ x | x, data = d2, tau = 0.3, family = "kw"))
    u <- c(1, s, 1, s)
    expect_equal(f2$loglik, f1$loglik, tolerance = 1e-9)
    expect_equal(coef(f2) * u, coef(f1), tolerance = 1e-5)
    expect_equal(vcov(f2) * outer(u, u), vcov(f1), tolerance = 1e-4)
    expect_equal(vcov(f2, type = "sandwich") * outer(u, u),
                 vcov(f1, type = "sandwich"), tolerance = 1e-4)
    expect_equal(f2$cond_number, f1$cond_number, tolerance = 1e-4)
    m1 <- marginal_effects(f1)$table; m2 <- marginal_effects(f2)$table
    expect_equal(m2$std.error * s, m1$std.error, tolerance = 1e-4)
    i1 <- incoherence_index(f1); i2 <- incoherence_index(f2)
    expect_equal(c(i2$iota, i2$se), c(i1$iota, i1$se), tolerance = 1e-4)
  }
})

test_that("the covariance is the inverse of the numerical information", {
  d <- sim_kw(n = 300)
  f <- gkwqreg(y ~ x | x, data = d, tau = 0.3, family = "kw")
  H <- numDeriv::jacobian(function(p) as.numeric(f$obj$gr(p)), coef(f))
  expect_equal(unname(solve(vcov(f))), (H + t(H)) / 2, tolerance = 1e-4)
  expect_equal(unname(f$hessian), (H + t(H)) / 2, tolerance = 1e-4)
})

test_that("a stalled nlminb is resumed", {
  opt <- gq(".gkwq_optimize")
  obj <- list(fn = function(p) sum((p - c(1, 2))^2) + 3,
              gr = function(p) 2 * (p - c(1, 2)))
  ct <- gkwq_control()
  o <- opt(obj, c(-5, 5), ct)
  expect_equal(o$par, c(1, 2), tolerance = 1e-6)
  ## a curved valley, where eight iterations are not enough for one run
  ros <- list(fn = function(p) 100 * (p[2] - p[1]^2)^2 + (1 - p[1])^2,
              gr = function(p) c(-400 * p[1] * (p[2] - p[1]^2) - 2 * (1 - p[1]),
                                 200 * (p[2] - p[1]^2)))
  first <- stats::nlminb(c(-1.2, 1), ros$fn, ros$gr,
                         control = list(iter.max = 8, eval.max = 16))
  o1 <- opt(ros, c(-1.2, 1), gkwq_control(maxit = 8))
  expect_gt(first$convergence, 0)
  expect_lt(o1$objective, first$objective)
  ## a gradient that is not finite on the way ends in a code, not in an error
  bad <- list(fn = function(p) sum((p - 3)^2),
              gr = function(p) if (any(p > 2)) NaN * p else 2 * (p - 3))
  o3 <- opt(bad, c(0, 0), ct)
  expect_gt(o3$convergence, 0)
  expect_true(all(is.finite(o3$par)) && o3$objective <= 18)
  ## the box holds in the units of the data as well
  o2 <- opt(obj, c(0, 0), ct, lower = c(-1, -1), upper = c(0.5, 0.7),
            basis = list(T = diag(1 / c(3, 1e-4)), Ti = diag(c(3, 1e-4))))
  expect_equal(o2$par, c(0.5, 0.7))
})

test_that("a bounded EKw fit reaches the maximum of the free one", {
  ## samples on which a single run of nlminb can stop short inside the box
  b <- log(400); sh <- c("alpha", "lambda")
  box <- gkwq_control(hessian = FALSE,
                      lower = stats::setNames(rep(-b, 2), sh),
                      upper = stats::setNames(rep(b, 2), sh))
  for (seed in c(380, 331, 444)) {
    set.seed(seed); n <- 100
    d <- data.frame(x1 = stats::runif(n), x2 = stats::rbinom(n, 1, 0.5))
    d$y <- gkwdist::rekw(n, 2, -log1p(-sqrt(0.5)) *
                           exp(0.3 - 0.8 * d$x1 + 0.4 * d$x2), 2)
    fit <- function(ctl) {
      gkwqreg(y ~ x1 + x2 | 1 | 1, d, family = "ekw",
              link = c(mu = "canonical"), control = ctl)
    }
    f1 <- fit(box); f0 <- fit(gkwq_control(hessian = FALSE))
    expect_equal(f1$convergence, 0)
    expect_equal(f1$loglik, f0$loglik, tolerance = 1e-6)
  }
})

test_that("fitted quantiles at the numerical limit are reported", {
  set.seed(2); n <- 200; x <- stats::rnorm(n); u <- stats::runif(n)
  expect_warning(f <- gkwqreg(y ~ x, data.frame(y = 10^(-12 - 4 * u), x),
                              family = "kw",
                              control = gkwq_control(eps_y = 1e-20,
                                                     hessian = FALSE)),
                 "every fitted quantile is at the limit")
  expect_equal(f$convergence, 98L)
  expect_true(all(fitted(f) == f$control$eps_mu))

  ## only some of them at the limit: a warning with their number
  d <- sim_kw(n = 200)
  f0 <- gkwqreg(y ~ x, d, family = "kw")
  ct <- gkwq_control(eps_mu = mean(sort(fitted(f0))[1:2]))
  expect_warning(f1 <- gkwqreg(y ~ x, d, family = "kw", control = ct),
                 "of 200 fitted quantiles are at the limit")
  expect_false(f1$convergence == 98)

  ## without a likelihood that responds to `mu` there is no covariance either
  f2 <- suppressWarnings(gkwqreg(y ~ x, data.frame(y = 10^(-12 - 4 * u), x),
                                 family = "kw",
                                 control = gkwq_control(eps_y = 1e-20)))
  expect_null(f2$vcov)
})

test_that("a coefficient is on a bound whatever the units of its covariate", {
  d <- sim_kw(n = 300)
  d$x <- d$x * 1e9
  f <- gkwqreg(y ~ x, d, family = "kw",
               control = gkwq_control(lower = c(mu = 0)))
  expect_false("mu:x" %in% f$at_bound)
})

test_that("a singular information matrix is not silent", {
  ## an objective without curvature gives a matrix of exact zeros
  d <- sim_kw(n = 60)
  build <- function() {
    f <- gkwqreg(y ~ x, d, family = "kw")
    fit <- list(obj = list(fn = function(p) 0, gr = function(p) 0 * p),
                opt = list(par = unname(coef(f)), convergence = 0L),
                report = f$obj$report(coef(f)), basis = f$basis,
                at_bound = rep(FALSE, 3), n_limit = 0L, start = f$start)
    gq(".gkwq_build")(fit, f$call, f$formula, gq(".gkwq_md")(f), f$spec, f$tau,
                      f$link, f$link_scale, f$control, FALSE, FALSE, TRUE, d$y)
  }
  expect_warning(f <- build(), "information matrix is singular")
  expect_null(f$vcov)
  expect_true(all(is.na(f$se)))
})

test_that("the log-scale quantile and links agree with the natural scale", {
  lq <- gq(".gkwq_log_quantile"); lf <- gq(".gkwq_mu_linkfun_log")
  lk <- gq(".gkwq_linkfun"); ck <- gq(".gkwq_canon_linkfun")
  P <- as.matrix(expand.grid(c(.6, 2), c(.5, 3), c(1, 1.7), c(0, .8), c(.7, 2)))
  P <- cbind(P, log(P[, 2]))
  for (t in c(0.05, 0.5, 0.95)) {
    q <- gkwdist::qgkw(t, P[, 1], P[, 2], P[, 3], P[, 4], P[, 5])
    expect_equal(exp(lq(t, P)), as.numeric(q), tolerance = 1e-10)
  }
  mu <- c(1e-6, 0.02, 0.5, 0.7, 1 - 1e-6)
  spec <- gq(".gkwq_family_info")("kw", "beta")
  for (l in c("logit", "probit", "cauchy", "cloglog", "loglog", "log",
              "identity", "sqrt", "inverse", "inverse-square")) {
    expect_equal(lf(log(mu), l, 1, spec), lk(mu, l, 1), tolerance = 1e-8, info = l)
  }
  expect_equal(lf(log(mu / 2), "logit", 0.8, spec), stats::qlogis(mu / 1.6),
               tolerance = 1e-8)
  expect_equal(lf(log(mu), "canonical", 1, spec, list(alpha = 2)),
               ck(mu, "beta", 2), tolerance = 1e-8)
  ## 1 - mu = 1e-20 is lost on the natural scale
  expect_equal(lf(-1e-20, "logit", 1, spec), 20 * log(10), tolerance = 1e-12)
  expect_equal(lf(-1e-20, "probit", 1, spec), -stats::qnorm(1e-20),
               tolerance = 1e-10)
  expect_equal(lf(-1e-20, "cloglog", 1, spec), log(20 * log(10)),
               tolerance = 1e-12)
  ## and mu below the smallest double: Q = 0.1^1000
  expect_equal(lf(-2000, "cloglog", 1, spec), -2000)
  expect_equal(lf(-2000, "log", 1, spec), -2000)
  expect_equal(as.numeric(lq(0.1, cbind(1, 1, 1, 0, 0.001, 0))), 1000 * log(0.1))
  b <- c(0.5, 2, 20)
  expect_equal(as.numeric(lq(0.1, cbind(1, b, 1, 0, 0.01, log(b)))),
               100 * log(0.1) - log(b), tolerance = 1e-12)
  ## a very large beta with a moderate z^(1 / lambda), also beyond a double
  for (lb in c(log(1e20), 2000)) {
    expect_equal(as.numeric(lq(0.5, cbind(2, exp(lb), 1, 0, 1, lb))),
                 (log(-log(0.5)) - lb) / 2, tolerance = 1e-12)
  }
})

test_that("a larger model below the null one restarts from it", {
  emb <- gq(".gkwq_embed"); md <- gq(".gkwq_md")
  d <- sim_kw(n = 150)
  f0 <- gkwqreg(y ~ x | 1, d, family = "kw")
  f1 <- gkwqreg(y ~ x | x | 1, d, family = "ekw")
  st <- emb(f0$coef_list, f0, md(f0), f1, md(f1))
  expect_equal(unlist(st, use.names = FALSE),
               unname(c(coef(f0), 0, 0)))
  g <- suppressWarnings(gkwqreg(y ~ x | x | 1, d, family = "ekw",
    control = gkwq_control(start_method = "user", start = st, maxit = 1)))
  expect_gte(g$loglik, f0$loglik - 1e-6)
  ## the refit from the null estimates counts without convergence too
  low1 <- f1
  low1$loglik <- f0$loglik - 1
  low1$control$maxit <- 1L
  b1 <- suppressWarnings(boot_lrtest(f0, low1, R = 3, seed = 1))
  expect_gte(unname(b1$statistic), 0)
  ## no embedding across anchors or links
  h <- suppressWarnings(gkwqreg(y ~ x | 1 | 1, d, family = "ekw",
                                anchor = "alpha"))
  expect_null(emb(f0$coef_list, f0, md(f0), h, md(h)))

  ## an alternative that stopped below the null model no longer ends the test
  low <- f1
  low$loglik <- f0$loglik - 1
  low$coef_list$mu <- low$coef_list$mu + 5
  b <- suppressWarnings(boot_lrtest(f0, low, R = 3, seed = 1))
  expect_gte(unname(b$statistic), 0)
  expect_equal(unname(b$statistic), max(0, 2 * (f1$loglik - f0$loglik)),
               tolerance = 1e-3)
})

## A fit whose density is unbounded at 1, so that draws round to exactly 1.
fit_at_one <- function(family = "kw", n = 200, eps_y = NULL) {
  set.seed(4)
  d <- data.frame(x = runif(n, -1, 1))
  d$y <- pmin(gkwdist::rkw(n, alpha = 2, beta = 0.15), 1 - 1e-16)
  ctrl <- if (is.null(eps_y)) gkwq_control() else gkwq_control(eps_y = eps_y)
  suppressWarnings(gkwqreg(y ~ x, data = d, family = family, control = ctrl))
}

## Replaces the generator by one that puts `lo` and `hi` in the first two draws.
local_draw <- function(lo, hi, env = parent.frame()) {
  draw <- gkwqreg:::.gkwq_draw
  testthat::local_mocked_bindings(
    .gkwq_draw = function(pv) {
      y <- draw(pv)
      y[1:2] <- c(lo, hi)
      y
    },
    .package = "gkwqreg", .env = env
  )
}

test_that("the parametric bootstrap keeps a sample with a draw at exactly 0 or 1", {
  f <- fit_at_one()
  eps <- f$control$eps_y
  expect_gt(eps, 0)

  ## the draws of the fit itself reach 1, and those replicates are refitted
  R <- 30L
  hit <- vapply(simulate(f, nsim = R, seed = 11), function(v) any(v == 1), NA)
  expect_gte(sum(hit), 3L)
  b <- suppressWarnings(gkwq_boot(f, R = R, type = "parametric", seed = 11))
  expect_gte(sum(stats::complete.cases(b$replicates)[hit]), 3L)

  ## an exact 0 and an exact 1 count as the limits they are moved to
  at_bound <- local({
    local_draw(0, 1)
    suppressWarnings(gkwq_boot(f, R = 6L, type = "parametric", seed = 2))
  })
  at_limit <- local({
    local_draw(eps, 1 - eps)
    suppressWarnings(gkwq_boot(f, R = 6L, type = "parametric", seed = 2))
  })
  expect_gte(at_bound$n_ok, 5L)
  expect_identical(at_bound$replicates, at_limit$replicates)
  ## and the limits are those of the fit: values just inside them stay apart
  inside <- local({
    local_draw(1.5 * eps, 1 - 1.5 * eps)
    suppressWarnings(gkwq_boot(f, R = 6L, type = "parametric", seed = 2))
  })
  expect_gt(max(abs(at_bound$replicates - inside$replicates), na.rm = TRUE), 1e-6)

  ## a missing draw drops the replicate, and so does a boundary value that
  ## eps_y = 0 has no limit for
  expect_error(local({
    local_draw(NA_real_, 0.5)
    suppressWarnings(gkwq_boot(f, R = 4L, type = "parametric", seed = 2))
  }), "fewer than two")
  f0 <- fit_at_one(eps_y = 0)
  expect_error(local({
    local_draw(0.5, 1)
    suppressWarnings(gkwq_boot(f0, R = 4L, type = "parametric", seed = 2))
  }), "fewer than two")
})

test_that("the bootstrap LR test keeps a sample with a draw at exactly 0 or 1", {
  skip_on_cran()
  f0 <- fit_at_one()
  f1 <- fit_at_one("ekw")
  eps <- f0$control$eps_y
  at_bound <- local({
    local_draw(0, 1)
    suppressWarnings(boot_lrtest(f0, f1, R = 6L, seed = 2))
  })
  at_limit <- local({
    local_draw(eps, 1 - eps)
    suppressWarnings(boot_lrtest(f0, f1, R = 6L, seed = 2))
  })
  expect_gte(unname(at_bound$parameter), 5)
  expect_identical(at_bound$replicates, at_limit$replicates)
  expect_identical(at_bound$p.value, at_limit$p.value)
  ## the limits are those of the fit: values just inside them stay apart
  inside <- local({
    local_draw(1.5 * eps, 1 - 1.5 * eps)
    suppressWarnings(boot_lrtest(f0, f1, R = 6L, seed = 2))
  })
  expect_gt(max(abs(at_bound$replicates - inside$replicates), na.rm = TRUE), 1e-6)
})

test_that("a simulated response goes to the limits and bad draws are refused", {
  sim_y <- gkwqreg:::.gkwq_sim_y
  expect_identical(sim_y(c(0, 1e-300, 0.3, 1 - 1e-12, 1), 1e-10),
                   c(1e-10, 1e-10, 0.3, 1 - 1e-10, 1 - 1e-10))
  expect_identical(sim_y(c(0, 0.5, 1), 1e-6), c(1e-6, 0.5, 1 - 1e-6))
  expect_identical(sim_y(c(0.2, 0.7), 0), c(0.2, 0.7))
  ## an eps_y of 2^-54 or less moves a draw away from 0 but not from 1
  expect_identical(sim_y(c(0, 0.5), 1e-17), c(1e-17, 0.5))
  expect_null(sim_y(c(0.5, 1), 1e-17))
  expect_null(sim_y(c(0.5, 1), 2^-54))
  expect_identical(sim_y(c(0.5, 1), 2^-53), c(0.5, 1 - 2^-53))
  expect_null(sim_y(c(0.2, 1), 0))
  expect_null(sim_y(c(0, 0.2), 0))
  expect_null(sim_y(c(0.2, NA), 1e-10))
  expect_null(sim_y(c(0.2, NaN), 1e-10))
  expect_null(sim_y(c(0.2, 1.5), 1e-10))
  expect_null(sim_y(c(-0.1, 0.2), 1e-10))
  expect_null(sim_y(numeric(0), 1e-10))
})
