## Which pairs of models are nested, and what each comparison does with them.

test_that("nesting accounts for families, covariates, links and offsets", {
  nested <- gq(".gkwq_model_nested")
  set.seed(4)
  n <- 120
  d <- data.frame(x = stats::runif(n), z = stats::rnorm(n),
                  g = factor(rep(1:3, 40)))
  d$y <- gkwdist::rkw(n, 2, exp(0.4 + d$x))
  ct <- gkwq_control(hessian = FALSE, maxit = 5)
  fit <- function(f, fam = "kw", ...) {
    suppressWarnings(gkwqreg(f, d, family = fam, control = ct, ...))
  }
  f1 <- fit(y ~ x)
  expect_true(nested(f1, fit(y ~ x + z)))
  expect_false(nested(fit(y ~ x + z), f1))
  expect_true(nested(f1, fit(y ~ 0 + I(1 - x) + x)))      # same span
  expect_true(nested(fit(y ~ g), fit(y ~ 0 + g + x)))
  expect_false(nested(f1, fit(y ~ z | x)))
  expect_true(nested(f1, fit(y ~ x | x, "ekw")))
  expect_true(nested(f1, fit(y ~ x, "gkw")))
  expect_false(nested(fit(y ~ x + z), fit(y ~ x, "ekw")))
  expect_false(nested(fit(y ~ x, "ekw"), fit(y ~ x, "bkw")))
  ## offsets: absorbed by the covariates or not
  expect_true(nested(fit(y ~ x + offset(0.5 * x)), f1))
  expect_false(nested(fit(y ~ x + offset(z)), f1))
  expect_true(nested(fit(y ~ x + offset(z)), fit(y ~ x + z)))
  ## links: irrelevant for a constant, not for a regression
  sq <- c(alpha = "sqrt")
  expect_true(nested(fit(y ~ x, link = sq), f1))
  expect_true(nested(fit(y ~ x, link = sq), fit(y ~ x | x)))
  expect_false(nested(fit(y ~ x | x, link = sq), fit(y ~ x | x)))
  expect_false(nested(fit(y ~ x, link = c(mu = "probit")), f1))
  ## anchors and links do not matter with a free value per covariate pattern
  expect_false(nested(f1, fit(y ~ x, anchor = "alpha")))
  expect_false(nested(fit(y ~ x | x), fit(y ~ x | x, anchor = "alpha")))
  expect_true(nested(fit(y ~ 1), fit(y ~ 1, "ekw", anchor = "alpha")))
  expect_true(nested(fit(y ~ 1), fit(y ~ x, anchor = "alpha")))
  expect_false(nested(fit(y ~ g), fit(y ~ g, anchor = "alpha")))
  expect_true(nested(fit(y ~ g), fit(y ~ g | g, anchor = "alpha")))
  expect_true(nested(fit(y ~ g), fit(y ~ g, link = c(mu = "probit"))))
  expect_true(nested(fit(y ~ g), fit(y ~ g | 1 | g, "ekw", anchor = "lambda")))
  expect_false(nested(fit(y ~ g), fit(y ~ g | g | 1, "ekw", anchor = "lambda")))
  canon <- c(mu = "canonical")
  expect_true(nested(fit(y ~ 1), fit(y ~ x, link = canon)))
  expect_true(nested(fit(y ~ g, link = canon), fit(y ~ g)))
  expect_false(nested(fit(y ~ 1 | x), fit(y ~ 1 | x, link = canon)))
  expect_false(nested(f1, fit(y ~ x, link = canon)))
  ## powers of a covariate far from zero
  d$yr <- rep(2000:2029, 4)
  p2 <- fit(y ~ yr + I(yr^2))
  p3 <- fit(y ~ yr + I(yr^2) + I(yr^3))
  expect_true(nested(p2, p3))
  expect_true(nested(fit(y ~ poly(yr, 2)), p3))
  expect_true(nested(p2, fit(y ~ poly(yr, 2))))
  expect_false(nested(p3, p2))
  expect_false(nested(p2, fit(y ~ yr)))
})

test_that("comparisons refuse what they cannot test", {
  set.seed(5)
  n <- 150
  d <- data.frame(x = stats::runif(n), z = stats::rnorm(n), w = 1 + stats::runif(n))
  d$y <- gkwdist::rkw(n, 2, exp(0.4 + d$x))
  d$y2 <- rev(d$y)
  f1 <- gkwqreg(y ~ x, d, family = "kw")
  f2 <- gkwqreg(y ~ z | x, d, family = "kw")
  f3 <- gkwqreg(y ~ x | x, d, family = "kw")
  expect_warning(a <- anova(f1, f2), "covariates, links or offsets")
  expect_true(is.na(a$`Pr(>Chisq)`[2L]))
  expect_silent(a <- anova(f1, f3))
  expect_true(is.finite(a$`Pr(>Chisq)`[2L]))
  expect_error(anova(f1, gkwqreg(y2 ~ x | x, d, family = "kw")),
               "different responses")
  expect_error(anova(f1, gkwqreg(y ~ x | x, d, family = "kw", weights = w)),
               "different weights")
  expect_error(boot_lrtest(f1, f2, R = 3), "not nested")
  ## one law per sample: the anchor and the link only rename it
  c1 <- gkwqreg(y ~ 1, d, family = "kw")
  expect_error(vuong_test(c1, gkwqreg(y ~ 1, d, family = "kw", anchor = "alpha")),
               "same model")
  expect_error(vuong_test(c1, gkwqreg(y ~ x, d, family = "kw", anchor = "alpha")),
               "nested")
  ## without the model frame the covariates cannot be compared
  n1 <- gkwqreg(y ~ z, d, family = "kw", model = FALSE)
  n2 <- gkwqreg(y ~ x | x, d, family = "kw", model = FALSE)
  expect_warning(anova(n1, n2), "only the families")
  expect_warning(vuong_test(n1, n2), "only the families")
  ## a statistic that is negative by rounding is zero
  f3$loglik <- f1$loglik - 1e-6
  expect_silent(a <- anova(f1, f3))
  expect_identical(a$Chisq[2L], 0)
  expect_equal(a$`Pr(>Chisq)`[2L], 1)
})

test_that("the covariance type of the control object is used throughout", {
  d <- sim_kw(n = 200)
  f0 <- gkwqreg(y ~ x, d, family = "kw")
  fs <- gkwqreg(y ~ x, d, family = "kw",
                control = gkwq_control(vcov_type = "sandwich"))
  V <- vcov(f0, type = "sandwich")
  se <- sqrt(diag(V))
  expect_equal(vcov(f0), vcov(f0, type = "observed"))
  expect_equal(vcov(fs), V, tolerance = 1e-6)
  expect_equal(vcov(fs, type = "observed"), vcov(f0), tolerance = 1e-6)
  expect_equal(confint(fs)[, 2L] - confint(fs)[, 1L], 2 * stats::qnorm(0.975) * se,
               tolerance = 1e-6)
  expect_equal(summary(fs)$coefficients[, 2L], se, tolerance = 1e-6)
  expect_equal(marginal_effects(fs)$table,
               marginal_effects(f0, vcov. = V)$table, tolerance = 1e-6)
  q <- quantile_process(fs, taus = c(0.4, 0.5))
  expect_equal(q$se[, 2L], se, tolerance = 1e-5)
})

test_that("averages over the sample follow integer weights", {
  set.seed(6)
  n <- 90
  d <- data.frame(x = stats::runif(n, -1, 1), w = sample(0:3, n, TRUE))
  d$y <- gkwdist::rekw(n, 2, exp(0.4 + d$x), 1.5)
  dr <- d[rep(seq_len(n), d$w), ]
  fw <- gkwqreg(y ~ x | x, d, family = "kw", weights = w)
  fr <- gkwqreg(y ~ x | x, dr, family = "kw")
  for (at in c("ame", "mem")) {
    expect_equal(marginal_effects(fw, at = at)$table,
                 marginal_effects(fr, at = at)$table, tolerance = 1e-4)
  }
  sw <- summary(fw); sr <- summary(fr)
  expect_equal(sw$parameter_summary, sr$parameter_summary, tolerance = 1e-4)
  expect_equal(range(sw$residual_summary), range(sr$residual_summary),
               tolerance = 1e-4)
  ew <- gkwqreg(y ~ x | x | 1, d, family = "ekw", anchor = "alpha", weights = w)
  er <- gkwqreg(y ~ x | x | 1, dr, family = "ekw", anchor = "alpha")
  cols <- c("min_dist", "max_dist", "share_near")
  expect_equal(identifiability_check(ew, tol = 0.8)$strata[cols],
               identifiability_check(er, tol = 0.8)$strata[cols], tolerance = 1e-3)
  ## scaling all weights leaves the averages alone
  d$w3 <- 3 * d$w
  f3 <- gkwqreg(y ~ x | x, d, family = "kw", weights = w3)
  expect_equal(summary(f3)$parameter_summary, sw$parameter_summary,
               tolerance = 1e-4)
})
