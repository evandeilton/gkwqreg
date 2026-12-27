## Box constraints on the coefficients, set through gkwq_control().

make_ekw <- function(n = 300, seed = 11) {
  set.seed(seed)
  x1 <- runif(n)
  mu <- plogis(-0.3 + 0.8 * x1)
  b <- log(0.5) / log(1 - mu^2)
  data.frame(y = gkwdist::rkw(n, alpha = 2, beta = b), x1 = x1)
}

test_that("bounds are validated", {
  expect_error(gkwq_control(upper = c(1, 2)), "one name per bounded part")
  expect_error(gkwq_control(lower = c(alpha = NA_real_)), "missing values")
  expect_error(gkwq_control(upper = c(alpha = 1, alpha = 2)), "one name")
  expect_error(gkwq_control(lower = c(alpha = 2), upper = c(alpha = 1)),
               "exceeds")
  expect_error(gkwq_control(method = "BFGS", upper = c(alpha = 1)),
               "nlminb")
  d <- make_ekw(80)
  expect_error(
    gkwqreg(y ~ x1, data = d, family = "kw",
            control = gkwq_control(upper = c(lambda = 1))),
    "unknown part"
  )
})

test_that("inactive bounds leave the fit unchanged", {
  d <- make_ekw()
  f0 <- gkwqreg(y ~ x1, data = d, family = "kw")
  f1 <- gkwqreg(y ~ x1, data = d, family = "kw",
                control = gkwq_control(lower = c(alpha = -20),
                                       upper = c(alpha = 20)))
  ## the two searches differ, so they agree up to the optimizer tolerance
  expect_equal(coef(f1), coef(f0), tolerance = 1e-5)
  expect_equal(f1$loglik, f0$loglik, tolerance = 1e-8)
  expect_length(f0$at_bound, 0L)
  expect_length(f1$at_bound, 0L)
})

test_that("an active bound is respected and reported", {
  d <- make_ekw()
  f0 <- gkwqreg(y ~ x1, data = d, family = "kw")
  a0 <- unname(f0$coef_list$alpha)
  for (m in c("nlminb", "L-BFGS-B")) {
    f1 <- suppressWarnings(gkwqreg(
      y ~ x1, data = d, family = "kw",
      control = gkwq_control(method = m, upper = c(alpha = a0 - 0.5))
    ))
    expect_equal(unname(f1$coef_list$alpha), a0 - 0.5, tolerance = 1e-6)
    expect_identical(f1$at_bound, "alpha:(Intercept)")
    ## the constrained maximum is below the free one, and it is a maximum
    ## over the box: the profile at the bound gives the same value
    expect_lt(f1$loglik, f0$loglik)
    f2 <- gkwqreg(y ~ x1 | 0 + offset(rep(a0 - 0.5, nrow(d))), data = d,
                  family = "kw")
    expect_equal(f1$loglik, f2$loglik, tolerance = 1e-6)
  }
  expect_output(print(summary(f1)), "On a bound: alpha:\\(Intercept\\)")
})

test_that("a start outside the box is moved inside", {
  d <- make_ekw()
  st <- list(mu = c(0, 0), alpha = 5)
  f <- suppressWarnings(gkwqreg(
    y ~ x1, data = d, family = "kw",
    control = gkwq_control(start_method = "user", start = st,
                           upper = c(alpha = 0.2))
  ))
  expect_lte(unname(f$coef_list$alpha), 0.2 + 1e-8)
  expect_equal(unname(f$start$alpha), 0.2)
  expect_true(is.finite(f$loglik))
})

test_that("a bound on a part applies to each of its coefficients", {
  d <- make_ekw()
  f <- suppressWarnings(gkwqreg(
    y ~ x1 | x1, data = d, family = "kw",
    control = gkwq_control(lower = c(alpha = -0.1), upper = c(alpha = 0.1))
  ))
  expect_true(all(abs(f$coef_list$alpha) <= 0.1 + 1e-8))
})

test_that("wrong-side infinite bounds are rejected", {
  expect_error(gkwq_control(lower = c(alpha = Inf)), "cannot be Inf")
  expect_error(gkwq_control(upper = c(alpha = -Inf)), "cannot be -Inf")
  expect_silent(gkwq_control(lower = c(alpha = -Inf), upper = c(alpha = Inf)))
})

test_that("a coefficient on a bound is held fixed in the covariance", {
  d <- make_ekw()
  f0 <- gkwqreg(y ~ x1, data = d, family = "kw")
  a0 <- unname(f0$coef_list$alpha)
  f1 <- gkwqreg(y ~ x1, data = d, family = "kw",
                control = gkwq_control(upper = c(alpha = a0 - 0.5)))
  ## same model with alpha fixed through an offset
  f2 <- gkwqreg(y ~ x1 | 0 + offset(rep(a0 - 0.5, nrow(d))), data = d,
                family = "kw")
  expect_true(is.na(f1$se[["alpha:(Intercept)"]]))
  expect_equal(unname(f1$se[1:2]), unname(f2$se), tolerance = 1e-4)
  V <- vcov(f1)
  expect_true(all(is.na(V["alpha:(Intercept)", ])))
  expect_true(all(f1$vcov["alpha:(Intercept)", ] == 0))
  expect_equal(unname(V[1:2, 1:2]), unname(vcov(f2)), tolerance = 1e-4)
  Vs <- vcov(f1, type = "sandwich")
  expect_true(all(is.na(Vs[3, ])) && all(is.finite(Vs[1:2, 1:2])))
  expect_equal(unname(Vs[1:2, 1:2]), unname(vcov(f2, type = "sandwich")),
               tolerance = 1e-3)
  s <- summary(f1)$coefficients
  expect_true(is.na(s["alpha:(Intercept)", 2]))
  ci <- confint(f1)
  expect_true(all(is.na(ci["alpha:(Intercept)", ])))
  expect_error(confint(f1, method = "profile"), "with bounds")
  ## every coefficient on a bound: a zero matrix, not a missing one
  cf <- f0$coef_list
  f3 <- gkwqreg(y ~ x1, data = d, family = "kw",
                control = gkwq_control(lower = c(mu = 0.1, alpha = a0),
                                       upper = c(mu = 0.1, alpha = a0)))
  expect_true(all(f3$vcov == 0))
  expect_true(all(is.na(vcov(f3))))
})

test_that("a bound on the quantile part withdraws the single law", {
  d <- make_ekw()
  f <- gkwqreg(y ~ x1, data = d, family = "kw", link = c(mu = "canonical"))
  expect_true(f$single_law)
  g <- gkwqreg(y ~ x1, data = d, family = "kw", link = c(mu = "canonical"),
               control = gkwq_control(lower = c(mu = -50)))
  expect_false(g$single_law)
  h <- gkwqreg(y ~ x1, data = d, family = "kw", link = c(mu = "canonical"),
               control = gkwq_control(upper = c(alpha = 20)))
  expect_true(h$single_law)
  ## an infinite value leaves the side open
  k <- gkwqreg(y ~ x1, data = d, family = "kw", link = c(mu = "canonical"),
               control = gkwq_control(lower = c(mu = -Inf)))
  expect_true(k$single_law)
})

test_that("tests built on an interior maximum warn on a bound", {
  d <- make_ekw()
  f0 <- gkwqreg(y ~ x1, data = d, family = "kw")
  a0 <- unname(f0$coef_list$alpha)
  ctl <- gkwq_control(upper = c(alpha = a0 - 0.5))
  f1 <- gkwqreg(y ~ x1, data = d, family = "kw", control = ctl)
  expect_silent(incoherence_index(f1, se = FALSE))
  expect_warning(incoherence_index(f1), "holds them fixed")
  ## marginal effects: conditional standard errors, whatever the covariance
  ## against the same model with alpha fixed at the bound through an offset
  f2 <- gkwqreg(y ~ x1 | 0 + offset(rep(a0 - 0.5, nrow(d))), data = d,
                family = "kw")
  for (a in c("ame", "mem")) {
    m1 <- marginal_effects(f1, at = a)
    expect_identical(m1$at, a)
    expect_true(all(is.finite(m1$table$std.error)))
    expect_equal(m1$table$std.error,
                 marginal_effects(f2, at = a)$table$std.error, tolerance = 1e-4)
    expect_equal(marginal_effects(f1, at = a, vcov. = vcov(f1))$table$std.error,
                 m1$table$std.error, tolerance = 1e-8)
  }
  expect_warning(gkwqreg:::bread.gkwqreg(f1), "held fixed")
  ## a tested slope on a bound cannot be tested
  fs <- gkwqreg(y ~ x1, data = d, family = "kw",
                control = gkwq_control(lower = c(mu = -5), upper = c(mu = 0.1)))
  expect_true("mu:x1" %in% fs$at_bound)
  expect_error(suppressWarnings(slope_equality_test(fs, taus = c(0.4, 0.5))),
               "on a bound")
  expect_warning(w <- slope_equality_test(f1, taus = c(0.25, 0.75)),
                 "on a bound")
  ## the statistic is that of the model with alpha fixed at the bound
  w2 <- slope_equality_test(f2, taus = c(0.25, 0.75))
  expect_equal(unname(w$statistic), unname(w2$statistic), tolerance = 1e-3)
  f1n <- gkwqreg(y ~ 1, data = d, family = "kw", control = ctl)
  expect_warning(anova(f0, gkwqreg(y ~ 1, data = d, family = "kw")), NA)
  w_an <- testthat::capture_warnings(anova(f1n, f1))
  expect_true(any(grepl("on a bound", w_an)))
  fc <- gkwqreg(y ~ x1 | x1, data = d, family = "kw",
                link = c(mu = "canonical"),
                control = gkwq_control(lower = c(alpha = -0.05),
                                       upper = c(alpha = 0.05)))
  expect_warning(heterogeneity_test(fc), "on a bound")
})

test_that("compare_families drops bounds of parts a family lacks", {
  d <- make_ekw()
  f <- gkwqreg(y ~ x1, data = d, family = "ekw",
               control = gkwq_control(upper = c(lambda = log(50))))
  cmp <- compare_families(f, families = c("kw", "ekw"))
  expect_true(all(is.finite(cmp$logLik)))
  f0 <- gkwqreg(y ~ x1, data = d, family = "kw")
  expect_equal(cmp$logLik[cmp$family == "kw"], f0$loglik, tolerance = 1e-6)
  ## bounds given directly to gkwqreg(), or to compare_families() itself
  g <- gkwqreg(y ~ x1, data = d, family = "ekw", upper = c(lambda = log(50)))
  expect_true(all(is.finite(compare_families(g, c("kw", "ekw"))$logLik)))
  ## an active bound is kept for the family that has the part
  fe <- gkwqreg(y ~ x1, data = d, family = "ekw")
  cap <- unname(fe$coef_list$lambda) - 1
  gb <- gkwqreg(y ~ x1, data = d, family = "ekw",
                control = gkwq_control(upper = c(lambda = cap)))
  cb <- compare_families(gb, c("kw", "ekw"))
  expect_equal(cb$logLik[cb$family == "ekw"], gb$loglik, tolerance = 1e-6)
  expect_lt(gb$loglik, fe$loglik - 1e-4)
  ## a fit made where its control is out of reach still compares
  mk <- function() {
    cc <- gkwq_control()
    gkwqreg(y ~ x1, data = d, family = "kw", control = cc)
  }
  expect_warning(c1 <- compare_families(mk(), c("kw", "ekw")),
                 "no converged fit for")
  expect_s3_class(c1, "data.frame")
  c2 <- compare_families(f0, c("kw", "ekw"), upper = c(lambda = log(50)))
  expect_true(all(is.finite(c2$logLik)))
  ## a part that exists only under the anchor passed in `...`
  h <- gkwqreg(y ~ x1, data = d, family = "kw", anchor = "alpha",
               control = gkwq_control(upper = c(beta = 5)))
  c3 <- compare_families(h, c("kw", "ekw"), anchor = "alpha")
  expect_true(all(is.finite(c3$logLik)))
})

test_that("refits of the bootstrap test keep the bounds", {
  d <- make_ekw(150)
  f0 <- gkwqreg(y ~ x1, data = d, family = "kw", link = c(mu = "canonical"))
  f1 <- gkwqreg(y ~ x1, data = d, family = "ekw", link = c(mu = "canonical"))
  ## a box that excludes the free maximum must lower every refit
  cap <- unname(f1$coef_list$lambda) - 1
  f1b <- gkwqreg(y ~ x1, data = d, family = "ekw", link = c(mu = "canonical"),
                 control = gkwq_control(upper = c(lambda = cap)))
  md <- gkwqreg:::.gkwq_md(f1b)
  r <- gkwqreg:::.gkwq_refit(f1b, md, start = f1$coef_list)
  expect_lte(r$opt$par[[4]], cap + 1e-8)
  expect_lt(sum(r$report$loglik_i), f1$loglik - 1e-4)
})

test_that("boot_lrtest searches the given starts on data and replicates", {
  d <- make_ekw(150)
  f0 <- gkwqreg(y ~ x1, data = d, family = "kw", link = c(mu = "canonical"))
  f1 <- gkwqreg(y ~ x1, data = d, family = "ekw", link = c(mu = "canonical"))
  ## an alternative recorded below its maximum: only a search on the observed
  ## response can restore the statistic
  f1s <- f1
  f1s$loglik <- f1$loglik - 0.5 * (f1$loglik - f0$loglik)
  st <- f1$coef_list
  b0 <- suppressWarnings(boot_lrtest(f0, f1s, R = 5, seed = 3))
  b1 <- suppressWarnings(boot_lrtest(f0, f1s, R = 5, seed = 3, starts = st))
  b2 <- suppressWarnings(boot_lrtest(f0, f1s, R = 5, seed = 3,
                                     starts = list(st)))
  expect_equal(b0$loglik[["alternative"]], f1s$loglik)
  expect_equal(b1$loglik[["alternative"]], f1$loglik, tolerance = 1e-6)
  expect_equal(unname(b1$statistic), 2 * (f1$loglik - f0$loglik),
               tolerance = 1e-5)
  expect_identical(b1$replicates, b2$replicates)
  expect_warning(boot_lrtest(f0, f1s2 <- local({
    z <- f1; z$convergence <- 1L; z
  }), R = 3, seed = 3), "did not report")
  ## the replicates search the starts too: one refit from `st` on the
  ## observed response and one per replicate
  n_st <- 0L
  refit <- gkwqreg:::.gkwq_refit
  testthat::local_mocked_bindings(
    .gkwq_refit = function(object, md, tau = object$tau, start = NULL) {
      if (identical(start, st)) n_st <<- n_st + 1L
      refit(object, md, tau = tau, start = start)
    },
    .package = "gkwqreg"
  )
  suppressWarnings(boot_lrtest(f0, f1, R = 4, seed = 3, starts = st))
  expect_identical(n_st, 5L)
  expect_error(boot_lrtest(f0, f1, R = 3, starts = list(list(mu = 1))),
               "one finite coefficient vector")
  bad <- st; bad$lambda <- c(1, 2)
  expect_error(boot_lrtest(f0, f1, R = 3, starts = bad), "per part")
})

test_that("boot_lrtest searches null_starts on data and replicates", {
  d <- make_ekw(150)
  f0 <- gkwqreg(y ~ x1, data = d, family = "kw", link = c(mu = "canonical"))
  f1 <- gkwqreg(y ~ x1, data = d, family = "ekw", link = c(mu = "canonical"))
  st0 <- f0$coef_list
  ## a null at its maximum: the search changes neither statistic nor replicates
  b0 <- suppressWarnings(boot_lrtest(f0, f1, R = 4, seed = 3))
  b1 <- suppressWarnings(boot_lrtest(f0, f1, R = 4, seed = 3, null_starts = st0))
  expect_equal(unname(b1$statistic), unname(b0$statistic))
  expect_equal(b1$replicates, b0$replicates, tolerance = 1e-5)
  ## a null recorded below its maximum would inflate the statistic: stop
  f0s <- f0
  f0s$loglik <- f0$loglik - 1
  expect_error(boot_lrtest(f0s, f1, R = 3, seed = 3, null_starts = st0),
               "higher log-likelihood than `null`")
  ## without null_starts the recorded value is taken as it is
  bs <- suppressWarnings(boot_lrtest(f0s, f1, R = 3, seed = 3))
  expect_equal(unname(bs$statistic), unname(b0$statistic) + 2, tolerance = 1e-8)
  ## the null search runs once on the observed response and on each replicate
  n0 <- 0L
  refit <- gkwqreg:::.gkwq_refit
  testthat::local_mocked_bindings(
    .gkwq_refit = function(object, md, tau = object$tau, start = NULL) {
      if (identical(object$family, "kw") && is.null(start)) n0 <<- n0 + 1L
      refit(object, md, tau = tau, start = start)
    },
    .package = "gkwqreg"
  )
  suppressWarnings(boot_lrtest(f0, f1, R = 4, seed = 3, null_starts = st0))
  expect_identical(n0, 5L)
  expect_error(boot_lrtest(f0, f1, R = 3, null_starts = list(list(mu = 1))),
               "`null_starts`")
})

test_that("the model-based covariance is labeled observed, with expected as a synonym", {
  d <- make_ekw(150)
  f <- gkwqreg(y ~ x1, data = d, family = "kw", link = c(mu = "canonical"))
  expect_identical(vcov(f), vcov(f, type = "observed"))
  expect_identical(vcov(f), vcov(f, type = "expected"))
  expect_identical(gkwq_control()$vcov_type, "observed")
  expect_identical(gkwq_control(vcov_type = "expected")$vcov_type, "observed")
  expect_identical(summary(f)$vcov_type, "observed")
  expect_identical(summary(f, vcov_type = "expected")$vcov_type, "observed")
  expect_identical(summary(f, vcov_type = "exp")$vcov_type, "observed")
  expect_identical(summary(f, vcov_type = "sandwich")$vcov_type, "sandwich")
})
