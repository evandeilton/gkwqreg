## Extractors, updates and argument checks seen from the caller's side.

test_that("AIC() is minus twice the log-likelihood plus k per coefficient", {
  d <- sim_kw(n = 150)
  f <- gkwqreg(y ~ x, data = d, tau = 0.5, family = "kw")
  ll <- as.numeric(logLik(f))
  expect_equal(AIC(f), -2 * ll + 2 * length(coef(f)), tolerance = 1e-12)
  expect_equal(AIC(f, k = 3), -2 * ll + 3 * length(coef(f)), tolerance = 1e-12)
  expect_equal(AIC(f), f$aic, tolerance = 1e-12)
})

test_that("pinball() weights the check loss", {
  d <- sim_kw(n = 150)
  d$w <- rep(1:3, length.out = 150)
  f <- gkwqreg(y ~ x, data = d, tau = 0.7, family = "kw", weights = w)
  e <- d$y - fitted(f)
  expect_equal(pinball(f), stats::weighted.mean(e * (0.7 - (e < 0)), d$w),
               tolerance = 1e-12)
  expect_equal(pinball(f), f$pinball, tolerance = 1e-10)
})

test_that("Cox-Snell residuals are minus the log of the fitted survival function", {
  d <- sim_kw(n = 150)
  f <- gkwqreg(y ~ x, data = d, tau = 0.5, family = "kw")
  r <- residuals(f, type = "cox-snell")
  p <- predict(f, type = "parameter")
  expect_equal(unname(r), -p$beta * log1p(-d$y^p$alpha), tolerance = 1e-10)
  expect_true(all(r > 0))
})

test_that("gkwq_boot() warns when many replicates are dropped", {
  ## A level with one row is absent from about a third of the resamples, and
  ## those lose rank, whatever the optimizer does.
  d <- sim_kw(n = 80)
  d$g <- factor(c("b", rep("a", 79)))
  f <- suppressWarnings(gkwqreg(y ~ x + g, data = d, tau = 0.5, family = "kw"))
  expect_warning(b <- gkwq_boot(f, R = 40, seed = 1), "failed to converge")
  expect_lt(b$n_ok, 36L)
})

test_that("na.exclude keeps the rows of the data", {
  d <- sim_kw(n = 80)
  d$g <- factor(rep(c("a", "b"), 40))
  d$y[c(2, 9)] <- NA
  d$x[80] <- NA
  out <- c(2, 9, 80)
  fo <- gkwqreg(y ~ x + g | x, data = d, family = "kw")
  fe <- update(fo, na.action = na.exclude)
  pad <- function(v) replace(rep(NA_real_, 80), -out, v)
  expect_length(fitted(fo), 77L)
  expect_equal(fitted(fe), pad(fitted(fo)))
  expect_equal(fitted(fe, type = "mean"), pad(fitted(fo, type = "mean")))
  for (type in c("quantile", "deviance", "response")) {
    expect_equal(residuals(fe, type), pad(residuals(fo, type)),
                 ignore_attr = TRUE, info = type)
  }
  expect_equal(predict(fe), pad(predict(fo)))
  for (type in c("parameter", "link")) {
    p <- predict(fe, type = type)
    expect_equal(dim(p), c(80L, ncol(predict(fo, type = type))))
    expect_equal(as.matrix(p)[-out, ], as.matrix(predict(fo, type = type)),
                 ignore_attr = TRUE)
    expect_true(all(is.na(p[out, ])))
  }
  expect_equal(dim(predict(fe, tau = c(0.2, 0.8))), c(80L, 2L))
  expect_equal(nrow(predict(fe, type = "terms")$mu), 80L)
  ## `at` by row of the data or by row of the fit
  p <- predict(fe, type = "probability", at = d$y)
  expect_equal(p, pad(predict(fo, type = "probability", at = d$y[-out])))
  expect_equal(p, predict(fe, type = "probability", at = d$y[-out]))
  ## the rest of the package works on the rows of the fit
  expect_equal(nobs(fe), 77L)
  expect_equal(summary(fe)$residual_summary, summary(fo)$residual_summary)
  expect_equal(coverage_table(fe), coverage_table(fo), ignore_attr = TRUE)
  expect_equal(check_crossing(fe, taus = c(0.2, 0.8))$Q,
               check_crossing(fo, taus = c(0.2, 0.8))$Q)
  expect_equal(nrow(predict(fe, newdata = d[1:5, ], type = "parameter")), 5L)
  m <- gkwqreg(y ~ x, data = d, tau = c(0.3, 0.6), family = "kw",
               na.action = na.exclude)
  expect_equal(dim(fitted(m)), c(80L, 2L))
  expect_equal(dim(residuals(m)), c(80L, 2L))
})

test_that("update() evaluates its arguments like the original call", {
  dat <- sim_kw(n = 120)
  dat$only_here <- stats::runif(120)
  f <- gkwqreg(y ~ x, data = dat, family = "kw")
  f1 <- update(f, subset = only_here > 0.5)
  expect_equal(nobs(f1), sum(dat$only_here > 0.5))
  f2 <- update(f, weights = only_here)
  expect_equal(f2$weights, dat$only_here)
  ## a variable of the calling function
  g <- function(fit, level) update(fit, tau = level)
  expect_equal(g(f, 0.3)$tau, 0.3)
  ## an argument can be removed
  expect_null(update(f2, weights = NULL, evaluate = FALSE)$weights)
  ## from a larger family to a smaller one
  k <- suppressWarnings(gkwqreg(y ~ x, data = dat, family = "ekw"))
  s <- update(k, . ~ . + only_here, family = "kw")
  expect_identical(s$family, "kw")
  expect_identical(names(coef(s, part = "mu")),
                   c("(Intercept)", "x", "only_here"))
  expect_equal(formula(k), Formula::as.Formula(y ~ x), ignore_attr = TRUE)
  ## `.` in a part that the fit left out is a constant
  p <- update(f, . ~ . | . + only_here)
  expect_identical(names(coef(p)), c("mu:(Intercept)", "mu:x",
                                     "alpha:(Intercept)", "alpha:only_here"))
})

test_that("a fit updated inside a function can be refitted outside it", {
  dat <- sim_kw(n = 120)
  dat$z <- stats::runif(120)
  f <- gkwqreg(y ~ x, data = dat, family = "kw")
  fits <- lapply(c("kw", "ekw"), function(fam) {
    suppressWarnings(update(f, family = fam))
  })
  expect_identical(update(fits[[1L]], . ~ . + z)$family, "kw")
  q <- suppressWarnings(quantile_process(fits[[1L]], taus = c(0.4, 0.5)))
  expect_equal(unname(q$coef[, 2L]), unname(coef(f)), tolerance = 1e-4)
  local_fit <- function() {
    half <- dat[1:60, ]
    twice <- rep(2, 60)
    ct <- gkwq_control(maxit = 77)
    update(f, data = half, weights = twice, control = ct)
  }
  g <- update(local_fit(), . ~ . + z)
  expect_equal(nobs(g), 60L)
  expect_equal(g$weights, rep(2, 60))
  expect_equal(g$control$maxit, 77)
  ## through the dots of another function, by column and by value
  via <- function(fit, ...) update(fit, ...)
  expect_equal(nobs(via(f, subset = z > 0.5)), sum(dat$z > 0.5))
  level <- 0.3
  expect_equal(via(f, tau = level)$tau, 0.3)
  ## a column comes before a variable of the same name
  z <- rep(9, 120)
  expect_equal(update(f, weights = z)$weights, dat$z)
  expect_error(update(f, . ~ ., 0.3), "must be named")
  ## columns of another data set, and a column beside a local variable
  other <- function(send) {
    dd <- data.frame(z = rep(1:2, 60))
    send(f, weights = dd$z)
  }
  for (send in list(update, via)) {
    h <- other(send)
    expect_equal(h$weights, rep(1:2, 60))
    expect_equal(update(h, . ~ . + z)$weights, rep(1:2, 60))
  }
  cut_at <- function(at) update(f, subset = z > at)
  h <- cut_at(0.4)
  expect_equal(nobs(update(h, . ~ . + z)), sum(dat$z > 0.4))
  ## the expression follows a change of data, here the rows in reverse
  back <- dat[120:1, ]
  g <- update(h, data = back)
  expect_equal(g$y, back$y[back$z > 0.4], ignore_attr = TRUE)
  by_two <- function(k) update(f, weights = z * k)
  expect_equal(update(by_two(2), data = back)$weights, 2 * back$z)
  ## an argument of a function in the expression is not a local variable
  v <- 7
  g <- update(f, weights = vapply(z, function(v) v + 1, 0))
  expect_equal(g$weights, dat$z + 1)
  ## names that belong to the data set of with(), and a local function
  dd <- data.frame(z = rep(1:2, 60), q = 2)
  q <- 5
  g <- (function() update(f, weights = with(dd, z^q)))()
  expect_equal(g$weights, rep(c(1, 4), 60))
  expect_equal(via(f, weights = with(dd, z^q))$weights, rep(c(1, 4), 60))
  above <- function() {
    big <- function(v) v > 0.5
    update(f, subset = big(z))
  }
  expect_equal(nobs(update(above(), . ~ . + z)), sum(dat$z > 0.5))
  ## random weights that read no column are drawn once
  drawn <- (function() {
    n <- 120
    update(f, weights = dd$z * rexp(n))
  })()
  expect_identical(update(drawn, . ~ . + z)$weights, drawn$weights)
  ## a missing argument with the name of a column of another data set
  absent <- function(q) update(f, weights = with(dd, z^q))
  expect_equal(absent()$weights, rep(c(1, 4), 60))
  ## removing an argument that the fit does not have
  expect_equal(coef(update(f, weights = NULL)), coef(f))
  ## each fit of a loop keeps the value it was made with
  fits <- list()
  for (k in 1:2) fits[[k]] <- update(f, weights = z * k)
  expect_equal(update(fits[[1L]], . ~ . + z)$weights, dat$z)
  ## a variable of the wrapper is not the variable of the caller
  own <- function(fit, ...) {
    cut <- 0.9
    update(fit, ...)
  }
  cut <- 0.4
  rm(z)
  expect_error(own(f, subset = z > cut), "z")
  ## data in an environment
  fe <- gkwqreg(y ~ x, data = list2env(as.list(dat)), family = "kw")
  above_e <- function(at) update(fe, subset = z > at)
  expect_equal(nobs(above_e(0.4)), sum(dat$z > 0.4))
  ## an offset with a local object is evaluated in new data
  shifted <- function(by) update(f, offset = z * by)
  h <- shifted(0.1)
  expect_equal(predict(h, newdata = dat[1:5, ]), predict(h)[1:5],
               ignore_attr = TRUE)
  expect_gt(max(abs(predict(h) - predict(f))), 1e-4)
  ## a matrix column, with an empty index
  dat$M <- cbind(dat$z, dat$x)
  expect_equal(nobs(update(f, subset = M[, 1] > 0.5)), sum(dat$z > 0.5))
  ## NULL restores the default
  h <- update(f, tau = 0.3, control = gkwq_control(maxit = 77))
  h <- update(h, tau = NULL, control = NULL)
  expect_equal(h$tau, 0.5)
  expect_equal(h$control$maxit, gkwq_control()$maxit)
})

test_that("a fit taken from a multi-level object stands on its own", {
  dat <- sim_kw(n = 120)
  m <- gkwqreg(y ~ x, data = dat, tau = c(0.2, 0.5, 0.8), family = "kw")
  f <- m$fits[[1L]]
  u <- update(f, . ~ 1)
  expect_s3_class(u, "gkwqreg")
  expect_equal(u$tau, 0.2)
  cmp <- suppressWarnings(compare_families(f, c("kw", "ekw")))
  expect_equal(cmp$logLik[cmp$family == "kw"], as.numeric(logLik(f)),
               tolerance = 1e-6)
  expect_equal(length(m$call$tau), 4L)
})

test_that("compare_families() reports why a refit stopped", {
  mk <- function() {
    hidden <- sim_kw(n = 60)
    gkwqreg(y ~ x, data = hidden, family = "kw")
  }
  expect_warning(out <- compare_families(mk(), "kw"),
                 "stopped with an error for .kw. \\(.*hidden")
  expect_true(is.na(out$logLik))
})

test_that("impossible weights and control values are refused", {
  d <- sim_kw(n = 40)
  d$w <- 0
  expect_error(gkwqreg(y ~ x, data = d, family = "kw", weights = w),
               "all weights are zero")
  d$w <- c(Inf, rep(1, 39))
  expect_error(gkwqreg(y ~ x, data = d, family = "kw", weights = w), "finite")
  expect_error(gkwq_control(eps_y = 0.6), "eps_y")
  expect_error(gkwq_control(eps_mu = -1), "eps_mu")
  expect_error(gkwq_control(maxit = 0), "maxit")
  expect_error(gkwq_control(reltol = NA), "reltol")
  expect_error(gkwq_control(tiny = 0), "tiny")
  expect_s3_class(gkwq_control(reltol = 0, eps_y = 0), "gkwq_control")
})

test_that("AIC() and BIC() tabulate several fits", {
  dat <- sim_kw(n = 120)
  w <- rep(1:2, 60)
  a <- gkwqreg(y ~ x, data = dat, family = "kw", weights = w)
  b <- suppressWarnings(update(a, family = "ekw"))
  tab <- AIC(a, b)
  expect_identical(rownames(tab), c("a", "b"))
  expect_equal(tab$df, c(a$npar, b$npar))
  expect_equal(tab$AIC, c(AIC(a), AIC(b)))
  expect_equal(AIC(a, b, k = 5)$AIC, c(AIC(a, k = 5), AIC(b, k = 5)))
  ## the penalty of a weighted fit uses the sum of the weights
  expect_equal(BIC(a, b)$BIC, c(BIC(a), BIC(b)))
  expect_equal(BIC(a), -2 * a$loglik + log(sum(w)) * a$npar)
  other <- update(a, tau = 0.9)
  expect_error(AIC(a, other), "different quantile levels")
  expect_error(BIC(a, other), "different quantile levels")
})
