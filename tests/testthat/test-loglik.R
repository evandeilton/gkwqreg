## V4 -- the reparametrized log-likelihood equals the original.

test_that("V4: the tape's log-likelihood equals gkwdist's at matching parameters", {
  d <- sim_kw(n = 200)
  fit <- gkwqreg(y ~ x, data = d, tau = 0.5, family = "kw")
  pv <- fit$parameter_vectors
  direct <- sum(gkwdist::dkw(fit$y, pv$alpha, pv$beta, log = TRUE))
  expect_equal(fit$loglik, direct, tolerance = 1e-10)
})

test_that("V4: the R cascade equals the tape for every family", {
  d <- sim_kw(n = 150)
  logdens <- gq(".gkwq_logdens")
  for (fam in ALL_FAMILIES) {
    fit <- suppressWarnings(gkwqreg(y ~ x, data = d, tau = 0.5, family = fam))
    pv <- fit$parameter_vectors
    ll_r <- sum(logdens(fit$y, pv$alpha, pv$beta, pv$gamma, pv$delta, pv$lambda,
                        delta_is_zero = fit$spec$delta_is_zero == 1L))
    ## The cascade and the tape are separate implementations, so the sum over n
    ## observations picks up whatever each compiler does with operation order
    ## and FMA contraction; macOS arm64 lands ~2e-9 from x86_64 Linux.
    ##
    ## Precision is also bounded by eps * |log B(gamma, delta + 1)| per
    ## observation, which matters when a gkw fit runs off to huge shapes.
    fp_floor <- 4 * length(fit$y) * .Machine$double.eps *
      max(abs(lbeta(pv$gamma, pv$delta + 1)), 1)
    expect_lt(abs(ll_r - fit$loglik),
              max(fp_floor, 1e-7 * abs(fit$loglik)),
              label = sprintf("cascade vs tape, family %s", fam))
  }
})

test_that("the log-domain cascade holds at responses within 1e-12 of 1", {
  ## Responses within 1e-10 of 1 are not exotic in bounded-response work. The
  ## expected value is derived independently: for the Kumaraswamy, log f =
  ## log(alpha*beta) + (alpha-1) log y + (beta-1) log(1 - y^alpha), and
  ## 1 - y^2 = (1-y)(1+y) is computed without cancellation.
  logdens <- gq(".gkwq_logdens")
  alpha <- 2; beta <- 3
  for (eps in c(1e-8, 1e-10, 1e-12)) {
    y <- 1 - eps
    gap <- 1 - y          # the exactly representable distance from 1
    want <- log(alpha * beta) + (alpha - 1) * log(y) +
      (beta - 1) * (log(gap) + log(1 + y))
    got <- logdens(y, alpha, beta, 1, 0, 1, delta_is_zero = TRUE)
    expect_true(is.finite(got))
    expect_lt(abs(got - want), 1e-6)
  }
  ## This block used to assert that gkwdist::dgkw returned -Inf here, which was
  ## the reason the cascade was written. Whether it still does depends on the
  ## version installed: 1.1.5 returns -Inf, 1.1.6 handles the boundary. Neither
  ## is something this package's tests should pin, so the comparison is made
  ## only where gkwdist itself produces a finite value -- where both can compute
  ## it, they must agree, and that is a check on the cascade rather than a claim
  ## about someone else's release.
  skip_if_not_installed("gkwdist")
  ## Mid-range first, so the block cannot pass by comparing nothing: every
  ## version computes this one, and agreement there is the anchor.
  expect_equal(logdens(0.6, alpha, beta, 1, 0, 1, delta_is_zero = TRUE),
               gkwdist::dgkw(0.6, alpha, beta, 1, 0, 1, log = TRUE),
               tolerance = 1e-10)
  ## Then the boundary, wherever the installed version can still reach it.
  for (eps in c(1e-8, 1e-10, 1e-12, 1e-14)) {
    y <- 1 - eps
    ref <- gkwdist::dgkw(y, alpha, beta, 1, 0, 1, log = TRUE)
    if (!is.finite(ref)) next
    expect_equal(logdens(y, alpha, beta, 1, 0, 1, delta_is_zero = TRUE), ref,
                 tolerance = 1e-10, info = sprintf("1 - y = %.0e", eps))
  }
})

test_that("the log-CDF keeps the upper tail that pbeta's argument destroys", {
  ## log F and log S were both taken from pbeta(exp(lambda * lv), ...). The
  ## argument rounds to 1 as soon as lambda*lv falls below about -1e-17, so the
  ## upper tail collapsed to -Inf while its true value stayed finite: for
  ## kw with alpha = 2, beta = 60 the function returned -Inf at y = 0.8, where
  ## log S is -201.93, and at y = 1 - 1e-10, where it is -1339.96.
  ##
  ## For the Kumaraswamy sub-family the survival function is elementary,
  ## log S(y) = beta * log(1 - y^alpha), which is what the result must equal.
  lcdf <- gq(".gkwq_logcdf"); l1me <- gq(".log1mexp")
  alpha <- 2; beta <- 60
  for (y in c(0.8, 0.95, 1 - 1e-2, 1 - 1e-6, 1 - 1e-10, 1 - 1e-14)) {
    exact <- beta * l1me(alpha * log(y))
    expect_equal(lcdf(y, alpha, beta, 1, 0, 1, lower.tail = FALSE), exact,
                 tolerance = 1e-10, info = sprintf("y = %.17g", y))
  }

  ## The two tails still sum to one wherever both are representable, and the
  ## result is unchanged from the previous route in that regime.
  set.seed(3)
  for (i in seq_len(200)) {
    y <- stats::runif(1, 0.05, 0.95)
    a <- stats::runif(1, 0.5, 3); b <- stats::runif(1, 0.5, 5)
    g <- stats::runif(1, 0.5, 3); d <- stats::runif(1, 0, 3)
    L <- stats::runif(1, 0.5, 2)
    lF <- lcdf(y, a, b, g, d, L, lower.tail = TRUE)
    lS <- lcdf(y, a, b, g, d, L, lower.tail = FALSE)
    expect_equal(exp(lF) + exp(lS), 1, tolerance = 1e-9)
  }
})

test_that("log(1 - v^lambda) stays exact, with a finite gradient, after log v underflows", {
  ## Large beta with y^alpha small pushes lw = beta * log(1 - y^alpha) below
  ## -745, where log v underflows; there log(1 - v^lambda) = log(lambda) + lw.
  l1 <- gq(".log1mexp"); ld <- gq(".gkwq_logdens")
  y <- 0.8509; a <- 1.696; b <- 777.1; g <- 90.2; L <- 0.01723
  lw <- b * l1(a * log(y))
  expect_lt(lw, -745)
  ## The delta term is linear in delta, so two delta values isolate log u.
  lu <- (ld(y, a, b, g, 1.5, L) - ld(y, a, b, g, 0.5, L)) -
    (lgamma(g + 2.5) - lgamma(2.5) - lgamma(g + 1.5) + lgamma(1.5))
  expect_equal(lu, log(L) + lw, tolerance = 1e-10)

  d <- sim_kw(n = 60, seed = 3)
  obj <- make_obj("gkw", d, tau = 0.3, anchor = "alpha")
  p <- obj$par; p[] <- 0; p[1] <- 1.5; p[3] <- log(800)
  r <- obj$report(p)
  expect_true(any(r$betaVec * l1(r$alphaVec * log(d$y)) < -745))
  expect_equal(as.numeric(r$loglik_i),
               ld(d$y, r$alphaVec, r$betaVec, r$gammaVec, r$deltaVec, r$lambdaVec),
               tolerance = 1e-10)
  g_ad <- as.numeric(obj$gr(p))
  g_num <- numDeriv::grad(obj$fn, p)
  expect_true(all(is.finite(g_ad)))
  expect_lt(max(abs(g_ad - g_num)) / max(1, max(abs(g_num))), 1e-6)
})

test_that("the log-likelihood keeps its precision at very large delta", {
  skip_if_not_installed("numDeriv")
  d <- sim_kw(n = 80)
  ## Values against gkwdist, a separate implementation; the gradient against
  ## differences of the objective, which are only smooth without cancellation.
  fit <- suppressWarnings(gkwqreg(y ~ x, data = d, tau = 0.5, family = "kkw"))
  p <- unname(coef(fit)) + 0.2          # away from the maximum
  k <- grep("delta", names(coef(fit)))
  expect_length(k, 1L)
  at <- function(ld) {
    p[k] <- ld
    f <- fit$obj$fn(p)
    pv <- fit$obj$report(p)
    list(fn = f, gr = as.vector(fit$obj$gr(p)),
         ref = -sum(gkwdist::dkkw(fit$y, pv$alphaVec, pv$betaVec, pv$deltaVec,
                                  pv$lambdaVec, log = TRUE)),
         cascade = -sum(gq(".gkwq_logdens")(fit$y, pv$alphaVec, pv$betaVec,
                                            pv$gammaVec, pv$deltaVec,
                                            pv$lambdaVec)))
  }
  for (ld in c(23, 28, 32, 36)) {
    v <- at(ld)
    expect_equal(v$fn, v$ref, tolerance = 1e-7)
    expect_equal(v$cascade, v$ref, tolerance = 1e-7)
    p[k] <- ld
    expect_equal(v$gr, numDeriv::grad(fit$obj$fn, p), tolerance = 1e-5)
  }
})

test_that("gradient and Hessian match numerical ones at large delta", {
  skip_if_not_installed("numDeriv")
  d <- sim_kw(n = 80)
  for (fam in c("kkw", "gkw")) {
    fit <- suppressWarnings(gkwqreg(y ~ x, data = d, tau = 0.5, family = fam))
    ## Shapes near one, delta = 5000 on the log scale
    p <- unname(coef(fit)) * 0 + 0.2
    p[grep("delta", names(coef(fit)))] <- log(5000)
    expect_equal(as.vector(fit$obj$gr(p)), numDeriv::grad(fit$obj$fn, p),
                 tolerance = 1e-5, label = paste("gradient,", fam))
    expect_equal(unname(fit$obj$he(p)), numDeriv::jacobian(fit$obj$gr, p),
                 tolerance = 1e-5, label = paste("Hessian,", fam))
  }
})

test_that("derivatives through the beta quantile hold at very large delta", {
  skip_if_not_installed("numDeriv")
  ## gkw, bkw and mc take the anchor through qbeta(tau, gamma, delta + 1)
  d <- sim_kw(n = 80)
  for (fam in c("gkw", "bkw", "mc")) {
    fit <- suppressWarnings(gkwqreg(y ~ x, data = d, tau = 0.5, family = fam))
    p <- unname(coef(fit)) * 0 + 0.2
    k <- grep("delta", names(coef(fit)))
    for (delta in c(1e8, 1e13)) {
      p[k] <- log(delta)
      expect_equal(as.vector(fit$obj$gr(p)), numDeriv::grad(fit$obj$fn, p),
                   tolerance = 1e-5,
                   label = sprintf("gradient, %s, delta %.0e", fam, delta))
    }
  }
})

test_that("the lower beta tail keeps its precision at very large shapes", {
  ## log I_t(1, q) = log(1 - (1 - t)^q) = log(q) + log(t) when q t is tiny
  tail <- gq(".gkwq_lbeta_tail")
  for (q in c(10, 1e6, 1e12, 1e15))
    expect_equal(tail(-800, 1, q), log(q) - 800, tolerance = 1e-13)
})
