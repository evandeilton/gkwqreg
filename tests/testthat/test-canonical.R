## The loglog and canonical quantile links: the transforms themselves, their
## derivatives, the likelihood against the R oracle, and the single-law property.

CANON_ANCHORS <- c("alpha", "beta", "lambda")

## EKw data whose law is log-linear in the anchored shape `anc`.
sim_canon <- function(anc, n = 400, seed = 7) {
  set.seed(seed)
  x <- stats::runif(n, -1, 1)
  w <- stats::rbinom(n, 1, 0.5)
  eta <- 0.3 + 0.8 * x
  a <- exp(0.5 + 0.4 * w); b <- rep(1.4, n); L <- rep(1.7, n)
  ## outer shapes stay constant so the truth is one law at every level
  if (anc == "alpha") a <- exp(-eta)
  if (anc == "beta") b <- exp(-eta)
  if (anc == "lambda") L <- exp(-eta)
  data.frame(y = gkwdist::rekw(n, alpha = a, beta = b, lambda = L), x = x, w = w)
}

## Formula with a regression on the first inner shape, when the anchor has one.
canon_formula <- function(anc) {
  switch(anc, alpha = y ~ x | 1 | 1, beta = y ~ x | w | 1, lambda = y ~ x | w | 1)
}

test_that("the canonical transforms invert and match their definitions", {
  lf <- gq(".gkwq_canon_linkfun"); li <- gq(".gkwq_canon_linkinv")
  mu <- c(1e-6, 0.03, 0.4, 0.9, 1 - 1e-6); a <- 1.7; b <- 0.6
  expect_equal(lf(mu, "alpha"), log(-log(mu)))
  expect_equal(lf(mu, "beta", a), log(-log(1 - mu^a)))
  expect_equal(lf(mu, "lambda", a, b), log(-log(1 - (1 - mu^a)^b)))
  for (anc in CANON_ANCHORS) {
    expect_equal(li(lf(mu, anc, a, b), anc, a, b), mu, tolerance = 1e-12)
  }
  ## both tails stay inside [0, 1] and finite
  for (anc in CANON_ANCHORS) {
    v <- li(c(-40, -20, 5, 8), anc, a, b)
    expect_true(all(is.finite(v) & v >= 0 & v <= 1))
  }
})

test_that("d mu / d eta matches numDeriv for loglog and canonical", {
  me <- gq(".gkwq_canon_mu_eta"); li <- gq(".gkwq_canon_linkinv")
  eta <- c(-3, -1, 0, 0.7, 1.5); a <- 1.7; b <- 0.6
  for (anc in CANON_ANCHORS) {
    num <- numDeriv::grad(function(e) li(e, anc, a, b), eta)
    expect_equal(me(eta, anc, a, b), num, tolerance = 1e-7)
  }
  num <- numDeriv::grad(function(e) gq(".gkwq_linkinv")(e, "loglog"), eta)
  expect_equal(gq(".gkwq_mu_eta")(eta, "loglog"), num, tolerance = 1e-7)
  expect_equal(gq(".gkwq_linkfun")(gq(".gkwq_linkinv")(eta, "loglog"), "loglog"),
               eta, tolerance = 1e-12)
})

test_that("the anchored shape from eta equals the solve from mu", {
  ca <- gq(".gkwq_canon_anchor"); av <- gq(".gkwq_anchor_value")
  li <- gq(".gkwq_canon_linkinv")
  eta <- c(-1.2, 0, 0.9); tau <- 0.3
  P <- list(alpha = 1.7, beta = 0.6, gamma = 1.3, delta = 0.8, lambda = 2.1)
  for (anc in CANON_ANCHORS) {
    direct <- do.call(ca, c(list(eta, tau, anc), P, list(z_mode = 3L)))
    ## the quantile of the law with the anchored shape set to `direct`
    for (i in seq_along(eta)) {
      Pi <- P; Pi[[anc]] <- direct[i]
      mu <- do.call(gkwq_quantile, c(list(tau), Pi))
      expect_equal(li(eta[i], anc, Pi$alpha, Pi$beta), mu, tolerance = 1e-10)
      back <- do.call(av, c(list(anc, mu, tau), Pi, list(z_mode = 3L)))
      expect_equal(back, direct[i], tolerance = 1e-8)
    }
  }
})

test_that("the AD gradient is correct under loglog and canonical links", {
  d <- sim_kw(n = 150, seed = 11)
  cases <- list(list("kw", "alpha"), list("kw", "beta"), list("ekw", "lambda"),
                list("kkw", "beta"), list("gkw", "beta"), list("gkw", "alpha"),
                list("gkw", "lambda"), list("mc", "beta"))
  for (cs in cases) {
    if (!cs[[2]] %in% gkwq_anchors(cs[[1]])) next
    for (lk in c("canonical", "loglog")) {
      obj <- make_obj(cs[[1]], d, anchor = cs[[2]], link = c(mu = lk))
      set.seed(99)
      p <- obj$par + stats::runif(length(obj$par), -0.5, 0.5)
      g_ad <- as.numeric(obj$gr(p))
      g_num <- numDeriv::grad(obj$fn, p)
      rel <- max(abs(g_ad - g_num)) / max(1, max(abs(g_num)))
      expect_lt(rel, 1e-6, label = sprintf("%s/%s/%s relative gradient error",
                                           cs[[1]], cs[[2]], lk))
    }
  }
})

test_that("the likelihood agrees with the R oracle", {
  ld <- gq(".gkwq_logdens")
  for (anc in CANON_ANCHORS) {
    d <- sim_canon(anc)
    fit <- gkwqreg(canon_formula(anc), data = d, tau = 0.4, family = "ekw",
                   anchor = anc, link = c(mu = "canonical"))
    P <- predict(fit, type = "parameter")
    ll <- sum(ld(d$y, P$alpha, P$beta, P$gamma, P$delta, P$lambda,
                 delta_is_zero = TRUE))
    expect_equal(ll, as.numeric(logLik(fit)), tolerance = 1e-9)
    ## the reported quantile is the tau-quantile of the fitted law
    q <- gkwq_quantile(0.4, P$alpha, P$beta, P$gamma, P$delta, P$lambda)
    expect_equal(unname(fitted(fit)), q, tolerance = 1e-10)
    expect_equal(unname(predict(fit)), q, tolerance = 1e-10)
  }
})

test_that("a canonical fit is one law at every level", {
  for (anc in CANON_ANCHORS) {
    d <- sim_canon(anc)
    fit <- function(t) gkwqreg(canon_formula(anc), data = d, tau = t,
                               family = "ekw", anchor = anc,
                               link = c(mu = "canonical"))
    f1 <- fit(0.2); f2 <- fit(0.5); f3 <- fit(0.9)
    expect_true(f1$single_law)
    expect_equal(as.numeric(logLik(f1)), as.numeric(logLik(f2)), tolerance = 1e-7)
    expect_equal(as.numeric(logLik(f3)), as.numeric(logLik(f2)), tolerance = 1e-7)
    ## every coefficient but the quantile intercept is common
    keep <- names(coef(f2)) != "mu:(Intercept)"
    expect_equal(coef(f1)[keep], coef(f2)[keep], tolerance = 1e-4)
    expect_equal(coef(f3)[keep], coef(f2)[keep], tolerance = 1e-4)
    ## quantiles read off one fit equal the fitted quantiles of the refit
    expect_equal(unname(predict(f2, tau = 0.9)[, 1]), unname(fitted(f3)),
                 tolerance = 1e-5)
    expect_equal(unname(predict(f2, tau = 0.2)[, 1]), unname(fitted(f1)),
                 tolerance = 1e-5)
  }
})

test_that("the intercept shift across levels is the closed-form one for Kw", {
  ## Kw, beta anchor: T{Q(tau)} = -log(beta) + log{-log(1 - tau)}.
  d <- sim_kw(n = 300, seed = 3)
  f <- function(t) gkwqreg(y ~ x | 1, data = d, tau = t, family = "kw",
                           link = c(mu = "canonical"))
  f1 <- f(0.25); f2 <- f(0.75)
  shift <- log(-log1p(-0.75)) - log(-log1p(-0.25))
  expect_equal(unname(coef(f2)[1] - coef(f1)[1]), shift, tolerance = 1e-5)
  expect_equal(unname(coef(f2)[2]), unname(coef(f1)[2]), tolerance = 1e-5)
})

test_that("the canonical Kw fit is the log-linear regression on beta", {
  d <- sim_kw(n = 300, seed = 5)
  tau <- 0.5
  fit <- gkwqreg(y ~ x | 1, data = d, tau = tau, family = "kw",
                 link = c(mu = "canonical"))
  ## direct maximum likelihood with log(beta) = c0 + c1 x and log(alpha) = la
  nll <- function(th) {
    a <- exp(th[3]); b <- exp(th[1] + th[2] * d$x)
    -sum(log(a) + log(b) + (a - 1) * log(d$y) + (b - 1) * log1p(-d$y^a))
  }
  o <- stats::optim(c(0, 0, 0), nll, method = "BFGS",
                    control = list(reltol = 1e-14, maxit = 1000))
  expect_equal(as.numeric(logLik(fit)), -o$value, tolerance = 1e-7)
  expect_equal(unname(coef(fit)[2]), -o$par[2], tolerance = 1e-4)
  expect_equal(unname(coef(fit)[1]), log(-log1p(-tau)) - o$par[1],
               tolerance = 1e-4)
})

test_that("loglog is the canonical link of the alpha anchor", {
  d <- sim_canon("alpha")
  fl <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "alpha",
                link = c(mu = "loglog"))
  fc <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "alpha",
                link = c(mu = "canonical"))
  expect_equal(as.numeric(logLik(fl)), as.numeric(logLik(fc)), tolerance = 1e-8)
  expect_equal(coef(fl), coef(fc), tolerance = 1e-5)
  expect_true(fl$single_law)
  expect_identical(fl$link[["mu"]], "canonical")
  ## it stays the same law at an extreme level, where a clamped mu would not
  d2 <- data.frame(x = d$x)
  set.seed(2)
  d2$y <- gkwdist::rkw(nrow(d2), alpha = exp(-1.3 + 0.4 * d2$x), beta = 1.2)
  g1 <- gkwqreg(y ~ x | 1, data = d2, tau = 0.01, family = "kw", anchor = "alpha",
                link = c(mu = "loglog"))
  g2 <- gkwqreg(y ~ x | 1, data = d2, tau = 0.5, family = "kw", anchor = "alpha",
                link = c(mu = "loglog"))
  expect_equal(as.numeric(logLik(g1)), as.numeric(logLik(g2)), tolerance = 1e-7)
  ## under another anchor loglog is an ordinary link
  fb <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta",
                link = c(mu = "loglog"))
  expect_false(fb$single_law)
})

test_that("a vector tau and the quantile process accept the canonical link", {
  d <- sim_canon("beta")
  fs <- gkwqreg(y ~ x | w | 1, data = d, tau = c(0.2, 0.5, 0.8), family = "ekw",
                anchor = "beta", link = c(mu = "canonical"))
  expect_s3_class(fs, "gkwqregs")
  ll <- vapply(fs$fits, function(f) as.numeric(logLik(f)), numeric(1))
  expect_lt(diff(range(ll)), 1e-6)
  qp <- quantile_process(fs$fits[[2]], taus = c(0.2, 0.5, 0.8))
  expect_s3_class(qp, "gkwq_process")
})

test_that("decreasing links start in the right tail at extreme levels", {
  ## the tau-quantile of y is the (1 - tau)-quantile of a decreasing g(y)
  d <- sim_kw(n = 300, seed = 3)
  for (tau in c(0.01, 0.99)) {
    ref <- gkwqreg(y ~ x | 1, data = d, tau = tau, family = "kw")
    fl <- gkwqreg(y ~ x | 1, data = d, tau = tau, family = "kw",
                  link = c(mu = "loglog"))
    ## a different link is a different model, but a fit started in the wrong
    ## tail ends on the eps_mu clamp, far below the logit fit and without
    ## standard errors
    expect_gt(as.numeric(logLik(fl)), as.numeric(logLik(ref)) - 20)
    expect_true(all(is.finite(fl$se)))
    expect_true(all(fitted(fl) > 1e-6 & fitted(fl) < 1 - 1e-6))
    expect_lt(abs(mean(d$y <= fitted(fl)) - tau), 0.05)
  }
  st <- gq(".gkwq_start"); info <- gq(".gkwq_family_info")
  md_f <- gq(".gkwq_model_data"); ep <- gq(".gkwq_eval_parts")
  for (anc in c("alpha", "beta")) {
    spec <- info("kw", anc)
    md <- md_f(y ~ x | 1, d, spec$parts, NULL, stats::na.omit, NULL, NULL, NULL,
               "kw", anc)
    lk <- gq(".gkwq_links")(c(mu = "canonical"), spec$parts, anc)
    sc <- gq(".gkwq_link_scales")(NULL, lk, spec$parts)
    s0 <- st(d$y, md, spec, 0.05, lk, sc, gkwq_control())$base
    mu0 <- ep(s0, md, spec, lk, sc)$mu
    expect_lt(abs(mean(d$y <= mu0) - 0.05), 0.1)
  }
})

test_that("without a constant in the quantile part the fit is not a single law", {
  d <- sim_canon("beta")
  f <- gkwqreg(y ~ 0 + x | 1 | 1, data = d, family = "ekw", anchor = "beta",
               link = c(mu = "canonical"))
  expect_false(f$single_law)
  ## a factor without intercept still spans the constant
  d$g <- factor(d$w)
  f <- gkwqreg(y ~ 0 + g | 1 | 1, data = d, family = "ekw", anchor = "beta",
               link = c(mu = "canonical"))
  expect_true(f$single_law)
})

test_that("d mu / d eta stays finite at extreme linear predictors", {
  me <- gq(".gkwq_canon_mu_eta")
  for (anc in CANON_ANCHORS) {
    v <- me(c(-800, -50, 7, 50, 800), anc, 1.7, 0.6)
    expect_true(all(is.finite(v)))
    expect_equal(v[c(1, 5)], c(0, 0))
  }
})

test_that("an outer-shape regression is flagged as not a single law", {
  d <- sim_canon("beta")
  ## lambda is outer under the beta anchor
  f <- gkwqreg(y ~ x | 1 | w, data = d, family = "ekw", anchor = "beta",
               link = c(mu = "canonical"))
  expect_false(f$single_law)
  ## beta is outer under the alpha anchor
  f <- gkwqreg(y ~ x | w | 1, data = d, family = "ekw", anchor = "alpha",
               link = c(mu = "canonical"))
  expect_false(f$single_law)
})

test_that("marginal effects under the canonical link are dQ/dx", {
  d <- sim_canon("beta")
  fit <- gkwqreg(y ~ x | w | 1, data = d, family = "ekw", anchor = "beta",
                 link = c(mu = "canonical"))
  me <- marginal_effects(fit, at = "observed")
  ## x enters the quantile part only, so the effect is the full derivative
  num <- vapply(seq_len(nrow(d)), function(i) {
    numDeriv::grad(function(v) {
      nd <- d[i, ]; nd$x <- v               # perturb x only, keep w
      predict(fit, nd)
    }, d$x[i])
  }, numeric(1))
  expect_equal(unname(me$effects[, "x"]), num, tolerance = 1e-6)
  ame <- marginal_effects(fit, variables = "x")
  expect_equal(ame$table$effect, mean(num), tolerance = 1e-6)
  expect_true(is.finite(ame$table$std.error) && ame$table$std.error > 0)
})

test_that("marginal effects include the path through the inner shapes", {
  ## numeric total derivative of the predicted quantile with respect to column v
  num_eff <- function(fit, d, v) {
    vapply(seq_len(nrow(d)), function(i) {
      numDeriv::grad(function(u) {
        nd <- d[i, ]; nd[[v]] <- u
        predict(fit, nd)
      }, d[[v]][i])
    }, numeric(1))
  }
  set.seed(21); n <- 250
  d <- data.frame(x = stats::runif(n, -1, 1), w = stats::runif(n, -1, 1))
  d$y <- gkwdist::rekw(n, alpha = exp(0.5 + 0.3 * d$w + 0.2 * d$x),
                       beta = exp(0.4 - 0.6 * d$x), lambda = 1.5)
  ## beta anchor: x in the quantile part and in alpha; w only in alpha
  f1 <- gkwqreg(y ~ x | x + w | 1, data = d, family = "ekw", anchor = "beta",
                link = c(mu = "canonical"))
  m1 <- marginal_effects(f1, at = "observed")
  expect_setequal(colnames(m1$effects), c("x", "w"))
  for (v in c("x", "w")) {
    expect_equal(unname(m1$effects[, v]), num_eff(f1, d, v), tolerance = 1e-6)
  }
  a1 <- marginal_effects(f1)
  expect_equal(a1$table$effect, unname(colMeans(m1$effects))[match(a1$table$variable,
                                                             colnames(m1$effects))],
               tolerance = 1e-10)
  expect_true(all(is.finite(a1$table$std.error)))
  expect_setequal(a1$through_inner, c("x", "w"))
  ## lambda anchor: both alpha and beta are inner
  f2 <- gkwqreg(y ~ x | w | x, data = d, family = "ekw", anchor = "lambda",
                link = c(mu = "canonical"))
  m2 <- marginal_effects(f2, at = "observed")
  for (v in c("x", "w")) {
    expect_equal(unname(m2$effects[, v]), num_eff(f2, d, v), tolerance = 1e-6)
  }
  ## at the means: the derivative at the averaged linear predictors
  mm <- marginal_effects(f1, at = "mem")
  expect_true(all(is.finite(mm$table$effect)))
  ## other links are unchanged: only quantile-part covariates are reported
  f3 <- gkwqreg(y ~ x | x + w | 1, data = d, family = "ekw", anchor = "beta")
  expect_equal(marginal_effects(f3)$table$variable, "x")
})

test_that("missing covariates give missing effects, never zeros", {
  d <- sim_canon("alpha")
  f <- gkwqreg(y ~ x | 1 | 1, data = d, family = "ekw", anchor = "alpha",
               link = c(mu = "canonical"))
  nd <- d[1:5, ]; nd$x[2] <- NA
  obs <- marginal_effects(f, at = "observed", newdata = nd)$effects[, "x"]
  expect_true(is.na(obs[2]) && all(is.finite(obs[-2])))
  expect_silent(m <- marginal_effects(f, newdata = nd)$table)
  expect_true(is.na(m$effect) && is.na(m$std.error))
  expect_true(is.na(marginal_effects(f, at = "mem", newdata = nd)$table$effect))
  ## the intercept is still available by name
  expect_equal(marginal_effects(f, variables = "(Intercept)")$table$variable,
               "(Intercept)")
})

test_that("links that cannot apply are refused", {
  d <- sim_kw(n = 60)
  expect_error(gkwqreg(y ~ x | 1, data = d, family = "beta",
                       link = c(mu = "canonical")), "no canonical link")
  expect_error(gkwqreg(y ~ x | 1, data = d, family = "kw",
                       link = c(alpha = "canonical")), "must map to")
  expect_error(gkwqreg(y ~ x | 1, data = d, family = "kw",
                       link = c(alpha = "loglog")), "must map to")
})

test_that("marginal_effects() gives NA, not zero, without a positive variance", {
  d <- sim_kw(n = 200)
  f <- gkwqreg(y ~ x, data = d, tau = 0.5, family = "kw")
  V <- -vcov(f)
  for (a in c("ame", "mem")) {
    expect_warning(tab <- marginal_effects(f, at = a, vcov. = V)$table,
                   "no positive variance")
    expect_true(is.na(tab$std.error))
    expect_true(is.na(tab$lower) && is.na(tab$upper))
    expect_true(is.finite(tab$effect))
  }
  ## a zero matrix declares the coefficients known: the error is zero
  expect_silent(z <- marginal_effects(f, vcov. = 0 * V)$table)
  expect_equal(z$std.error, 0)
  ## the regular case is unchanged
  J <- numDeriv::jacobian(function(b) {
    eta <- b[1] + b[2] * d$x
    mean(b[2] * stats::dlogis(eta))
  }, coef(f, part = "mu"))
  i <- c("mu:(Intercept)", "mu:x")
  expect_equal(marginal_effects(f)$table$std.error,
               sqrt(drop(J %*% vcov(f)[i, i] %*% t(J))), tolerance = 1e-6)
})
