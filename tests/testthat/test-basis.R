## The search, the information matrix and every numerical derivative run in an
## orthogonal basis of each design, so the origin of a covariate cannot matter.

test_that("the basis is orthogonal, invertible and respects weights", {
  ortho <- gq(".gkwq_ortho")
  set.seed(1)
  n <- 60
  t <- sample(1990:2025, n, TRUE)
  X <- cbind("(Intercept)" = 1, t = t, t2 = t^2, z = stats::rnorm(n) * 1e6)
  w <- stats::runif(n); w[1:10] <- 0
  for (cols in list(1:4, 2:4, 1, 4)) {
    b <- ortho(X[, cols, drop = FALSE], w)
    k <- length(cols)
    expect_equal(b$rank, k)
    U <- X[, cols, drop = FALSE] %*% b$T
    expect_equal(unname(crossprod(U * sqrt(w / sum(w)))), diag(k),
                 tolerance = 1e-6)
    expect_equal(unname(b$T %*% b$Ti), diag(k), tolerance = 1e-6)
  }
  ## rows without weight play no part
  X2 <- X; X2[1:10, "z"] <- 1e12
  expect_equal(ortho(X2, w)$T, ortho(X, w)$T)
  ## seconds of one half minute, counted from 1970, are not a constant
  U <- function(s) { M <- cbind("(Intercept)" = 1, s = s); M %*% ortho(M)$T }
  expect_equal(U(1.7e9 + t - 1990), U(t - 1990), tolerance = 1e-6)
  ## dependent columns, a constant column and a column of zeros
  expect_identical(ortho(cbind(X, u = 3 * X[, "z"] - 2))$dependent, "u")
  expect_identical(ortho(cbind(X, u = 1.7e9))$dependent, "u")
  expect_identical(ortho(cbind(a = rep(0, n)))$rank, 0L)
  expect_identical(ortho(cbind(a = rep(0, n)))$dependent, "a")
})

test_that("a fit does not depend on the origin of a covariate", {
  set.seed(2)
  n <- 200
  t <- sample(2000:2025, n, TRUE)
  z <- (t - 2012) / 7
  mu <- stats::plogis(-0.2 + 0.6 * z)
  y <- gkwdist::rkw(n, 2, log(0.5) / log1p(-mu^2))
  fit <- function(shift, f = y ~ t) {
    expect_silent(out <- gkwqreg(f, data.frame(y = y, t = t + shift), family = "kw"))
    out
  }
  f0 <- fit(-2012)
  ci0 <- confint(f0, method = "profile")
  me0 <- marginal_effects(f0)
  for (shift in c(0, 1e6)) {
    f1 <- fit(shift)
    expect_equal(f1$loglik, f0$loglik, tolerance = 1e-9)
    expect_equal(coef(f1)[["mu:t"]], coef(f0)[["mu:t"]], tolerance = 1e-4)
    expect_equal(f1$se[-1L], f0$se[-1L], tolerance = 1e-4)
    expect_equal(f1$cond_number, f0$cond_number, tolerance = 1e-3)
    expect_equal(confint(f1, method = "profile")[-1L, ], ci0[-1L, ],
                 tolerance = 1e-4)
    expect_equal(estfun.gkwqreg(f1)[, 2:3] %*% diag(f1$se[2:3]),
                 (estfun.gkwqreg(f0)[, 2:3] +
                    cbind((shift + 2012) * estfun.gkwqreg(f0)[, 1L], 0)) %*%
                   diag(f1$se[2:3]), tolerance = 1e-3, ignore_attr = TRUE)
    expect_equal(marginal_effects(f1)$table, me0$table, tolerance = 1e-4)
  }
  ## one reading per day over four weeks, in seconds since 1970
  expect_silent(f2 <- gkwqreg(y ~ s, data.frame(y = y, s = 1.7e9 + 86400 * t),
                              family = "kw"))
  expect_equal(f2$loglik, f0$loglik, tolerance = 1e-9)
  expect_equal(86400 * coef(f2)[["mu:s"]], coef(f0)[["mu:t"]], tolerance = 1e-4)
  expect_equal(86400 * f2$se[["mu:s"]], f0$se[["mu:t"]], tolerance = 1e-4)
  ## a quadratic in the calendar year
  q0 <- fit(-2012, y ~ t + I(t^2))
  q1 <- fit(0, y ~ t + I(t^2))
  expect_equal(q1$loglik, q0$loglik, tolerance = 1e-8)
  expect_equal(coef(q1)[["mu:I(t^2)"]], coef(q0)[["mu:I(t^2)"]], tolerance = 1e-4)
  expect_equal(q1$se[["mu:I(t^2)"]], q0$se[["mu:I(t^2)"]], tolerance = 1e-4)
})

test_that("a rank-deficient design is refused, zero weights included", {
  d <- sim_kw(n = 80)
  d$x2 <- 1 - d$x
  d$g <- factor(rep(c("a", "b"), c(70, 10)))
  d$w <- rep(1:0, c(70, 10))
  expect_error(gkwqreg(y ~ x + x2, d, family = "kw"), "Remove it")
  expect_error(gkwqreg(y ~ x | x + x2, d, family = "kw"), "part .alpha.")
  expect_error(gkwqreg(y ~ x + g, d, family = "kw", weights = w),
               "over the rows with positive weight: .gb.")
  expect_s3_class(gkwqreg(y ~ x + g, d, family = "kw"), "gkwqreg")
})

test_that("the profile interval solves the likelihood-ratio equation", {
  d <- sim_kw(n = 120)
  f <- gkwqreg(y ~ x, d, family = "kw")
  ci <- confint(f, "mu:x", method = "profile")
  ## profiled by hand: the slope goes into the offset
  for (b in ci) {
    r <- gkwqreg(y ~ 1 + offset(b * x), d, family = "kw")
    expect_equal(2 * (f$loglik - r$loglik), stats::qchisq(0.95, 1),
                 tolerance = 5e-3)
  }
})

test_that("rows without weight do not count, whatever they hold", {
  d <- sim_kw(n = 120)
  d$z <- stats::rnorm(120)
  d$w <- 1
  f <- gkwqreg(y ~ z | x, d, family = "kw", weights = w)
  far <- rbind(d, transform(d[1:2, ], x = c(1e4, -1e9), w = 0))
  g <- gkwqreg(y ~ z | x, far, family = "kw", weights = w)
  expect_equal(logLik(g), logLik(f), ignore_attr = TRUE)
  expect_equal(coef(g), coef(f), tolerance = 1e-5)
  expect_equal(g$pinball, f$pinball, tolerance = 1e-6)
  expect_equal(vcov(g, type = "sandwich"), vcov(f, type = "sandwich"),
               tolerance = 1e-4)
})

test_that("values that are not finite are named as such, not as collinear", {
  d <- sim_kw(n = 60)
  d$p <- pmax(d$x, 0)
  expect_error(gkwqreg(y ~ log(p), d, family = "kw"),
               "not finite in .log\\(p\\)")
  d$w <- as.numeric(d$p > 0)
  expect_error(gkwqreg(y ~ log(p), d, family = "kw", weights = w),
               "not finite in .log\\(p\\)")
  ## columns whose squares overflow or underflow are ordinary columns
  X <- cbind("(Intercept)" = 1, a = d$x * 1e200, b = d$p * 1e-200)
  b <- gkwqreg:::.gkwq_ortho(X)
  expect_identical(b$rank, 3L)
  expect_equal(crossprod(X %*% b$T) / 60, diag(3), ignore_attr = TRUE)
  ## T and Ti undo each other, on the scale of each column
  gap <- apply(abs(X %*% b$T %*% b$Ti - X), 2L, max) / apply(abs(X), 2L, max)
  expect_lt(max(gap), 1e-10)
})
