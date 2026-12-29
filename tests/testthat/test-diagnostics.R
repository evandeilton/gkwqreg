## Distance to the singular set and coverage of the fitted quantiles.

test_that("the singular sets follow the family", {
  expect_length(gkwqreg:::.gkwq_singular_set("kw"), 0L)
  expect_length(gkwqreg:::.gkwq_singular_set("beta"), 0L)
  at <- function(f) vapply(gkwqreg:::.gkwq_singular_set(f), function(s) {
    paste(names(s$at), s$at, sep = "=", collapse = ",")
  }, character(1))
  expect_identical(at("ekw"), "beta=1")
  expect_identical(at("kkw"), c("beta=1", "lambda=1"))
  expect_identical(at("bkw"), c("gamma=1", "beta=1,delta=0"))
  expect_identical(at("mc"), "delta=0")
  expect_identical(at("gkw"), c("delta=0", "beta=1", "gamma=1,lambda=1"))
  ## each stratum confounds two free shapes of its family
  for (f in c("ekw", "kkw", "bkw", "mc", "gkw")) {
    full <- gkwqreg:::.gkwq_family_spec(f)$full
    for (s in gkwqreg:::.gkwq_singular_set(f)) {
      expect_true(all(s$confounds %in% full), info = f)
      expect_true(all(names(s$at) %in% full), info = f)
    }
  }
})

test_that("the laws coincide along each stratum", {
  y <- c(0.07, 0.3, 0.55, 0.8, 0.96)
  p <- function(a, b, g, d, l) gkwdist::pgkw(y, a, b, g, d, l)
  ## beta = 1: alpha * lambda
  expect_equal(p(2, 1, 1.7, 0.6, 1.5), p(1.5, 1, 1.7, 0.6, 2), tolerance = 1e-10)
  ## delta = 0: gamma * lambda
  expect_equal(p(2, 1.4, 3, 0, 0.5), p(2, 1.4, 0.75, 0, 2), tolerance = 1e-10)
  ## gamma = lambda = 1: beta * (delta + 1)
  expect_equal(p(2, 3, 1, 0.5, 1), p(2, 1.5, 1, 2, 1), tolerance = 1e-10)
  ## bkw at beta = 1, delta = 0: alpha * gamma
  expect_equal(p(2, 1, 1.5, 0, 1), p(1.5, 1, 2, 0, 1), tolerance = 1e-10)
})

test_that("a family without singular set reports none", {
  set.seed(11)
  d <- data.frame(x = runif(200))
  d$y <- gkwdist::rkw(200, 2, exp(0.3 + d$x))
  f <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta")
  ic <- identifiability_check(f)
  expect_s3_class(ic, "gkwq_identifiability")
  expect_identical(nrow(ic$strata), 0L)
  expect_false(ic$near)
  expect_output(print(ic), "identified everywhere")
  expect_length(summary(f)$near_singular, 0L)
})

sim_ekw <- function(beta, n = 400, seed = 13) {
  set.seed(seed)
  d <- data.frame(x = runif(n))
  d$y <- gkwdist::rekw(n, alpha = exp(0.4 + 0.6 * d$x), beta = beta, lambda = 1.5)
  d
}

test_that("a fit on the stratum beta = 1 is flagged and one away from it is not", {
  ## alpha anchor: beta is an estimated constant
  f <- gkwqreg(y ~ x | 1 | 1, data = sim_ekw(1), family = "ekw", anchor = "alpha")
  expect_length(f$at_bound, 0L)
  ic <- identifiability_check(f, tol = 0.01)
  expect_identical(ic$strata$stratum, "beta = 1")
  expect_identical(ic$strata$confounds, "alpha, lambda")
  expect_identical(ic$information, "ok")
  b <- f$parameter_vectors$beta[1]
  expect_equal(ic$strata$max_dist, abs(log(b)), tolerance = 1e-10)
  expect_equal(ic$strata$min_dist, ic$strata$max_dist, tolerance = 1e-10)
  ## Wald statistic of log(beta) = 0, from the covariance of the fit
  z <- f$coef_list$beta[[1]] / sqrt(vcov(f)["beta:(Intercept)", "beta:(Intercept)"])
  expect_equal(ic$strata$z, z, tolerance = 1e-10)
  expect_lt(abs(z), qnorm(0.975))
  expect_gt(abs(log(b)), 0.01)         # flagged by the interval, not by `tol`
  expect_true(ic$strata$near)
  expect_true(ic$near)
  ## the level of the interval decides
  expect_false(identifiability_check(f, tol = 0.01, level = 0.2)$near)

  g <- gkwqreg(y ~ x | 1 | 1, data = sim_ekw(4), family = "ekw", anchor = "alpha")
  ig <- identifiability_check(g)
  expect_gt(abs(ig$strata$z), qnorm(0.975))
  expect_false(ig$near)
  expect_length(summary(g)$near_singular, 0L)
  ## a tolerance wider than the distance flags it whatever the Wald statistic
  wide <- identifiability_check(g, tol = ig$strata$max_dist + 1)
  expect_true(wide$near)
  expect_equal(wide$strata$share_near, 1)
})

test_that("a shape that varies or has no standard error gets no Wald statistic", {
  ## one coefficient, yet the shape varies with x
  set.seed(3)
  n <- 600
  D <- data.frame(x = runif(n, 0.3, 3))
  D$y <- gkwdist::rekw(n, 2, D$x, 1.5)
  f <- gkwqreg(y ~ x | 0 + x | 1, data = D, family = "ekw", anchor = "alpha",
               link = c(beta = "identity"))
  ic <- identifiability_check(f)
  expect_true(is.na(ic$strata$z))
  expect_gt(ic$strata$share_near, 0)
  expect_lt(ic$strata$share_near, 1)
  expect_false(ic$near)
  ## an intercept alone, yet the offset makes the shape vary
  D$o <- log(D$x)
  fo <- gkwqreg(y ~ x | offset(o) | 1, data = D, family = "ekw", anchor = "alpha")
  io <- identifiability_check(fo)
  expect_true(is.na(io$strata$z))
  expect_gt(io$strata$max_dist, io$strata$min_dist)
  ## no Hessian: the check still runs and says that it has no covariance
  h <- gkwqreg(y ~ x | 1 | 1, data = sim_ekw(1), family = "ekw", anchor = "alpha",
               control = gkwq_control(hessian = FALSE))
  ih <- identifiability_check(h, tol = 0.01)
  expect_identical(ih$information, "singular")
  expect_true(is.na(ih$strata$z))
  expect_output(print(ih), "no covariance matrix")
  expect_false(ih$near)
  expect_s3_class(summary(h), "summary.gkwqreg")
})

test_that("the Wald statistic follows the link and a constant offset", {
  d <- sim_ekw(1)
  ## identity link: the statistic is (beta - 1) / se
  f <- gkwqreg(y ~ x | 1 | 1, data = d, family = "ekw", anchor = "alpha",
               link = c(beta = "identity"))
  se <- sqrt(vcov(f)["beta:(Intercept)", "beta:(Intercept)"])
  expect_equal(identifiability_check(f)$strata$z,
               (f$coef_list$beta[[1]] - 1) / se, tolerance = 1e-8)
  ## constant offset on the log scale: log(beta) = coefficient + offset
  d$o <- 0.5
  g <- gkwqreg(y ~ x | offset(o) | 1, data = d, family = "ekw", anchor = "alpha")
  seg <- sqrt(vcov(g)["beta:(Intercept)", "beta:(Intercept)"])
  expect_equal(identifiability_check(g)$strata$z,
               (g$coef_list$beta[[1]] + 0.5) / seg, tolerance = 1e-8)
})

test_that("delta = 0 under a log link is judged by distance and bound alone", {
  set.seed(3)
  d <- data.frame(x = runif(100))
  d$y <- gkwdist::rmc(100, 2, 3, exp(0.4 + 0.6 * d$x))
  ## delta well away from zero, with a wide standard error on the log scale
  m <- gkwqreg(y ~ x | 1 | 1, data = d, family = "mc")
  ic <- identifiability_check(m)
  expect_identical(ic$strata$stratum, "delta = 0")
  expect_identical(ic$strata$confounds, "gamma, lambda")
  expect_equal(ic$strata$min_dist, m$parameter_vectors$delta[1], tolerance = 1e-10)
  expect_gt(ic$strata$min_dist, 1)
  expect_true(is.na(ic$strata$z))
  expect_false(ic$near)
  expect_length(summary(m)$near_singular, 0L)
  ## no statistic at the edge of the parameter space, whatever the link
  mi <- suppressWarnings(gkwqreg(y ~ x | 1 | 1, data = d, family = "mc",
                                 link = c(delta = "identity")))
  ii <- identifiability_check(mi)
  expect_true(is.na(ii$strata$z))
  expect_identical(ii$near, all(abs(mi$parameter_vectors$delta) < 0.1))
  ## held at a lower bound, which lies between the estimate and zero
  set.seed(7)
  M <- data.frame(x = runif(400))
  M$y <- rbeta(400, exp(0.4 + 0.6 * M$x), 1)     # Mc law with delta = 0
  mb <- suppressWarnings(gkwqreg(
    y ~ x | 1 | 1, data = M, family = "mc",
    ## a single search, which ends at the lower bound of delta
    control = gkwq_control(lower = c(delta = -3), upper = c(delta = 4, gamma = 4),
                           start_method = "ols")
  ))
  expect_true("delta:(Intercept)" %in% mb$at_bound)
  expect_equal(log(mb$parameter_vectors$delta[1]), -3, tolerance = 1e-6)
  ib <- identifiability_check(mb, tol = 1e-8)
  expect_true(is.na(ib$strata$z))
  expect_true(ib$near)
})

test_that("a bound counts only when it lies between the estimate and the stratum", {
  d <- sim_ekw(1)
  fit <- function(dd, ...) {
    suppressWarnings(gkwqreg(y ~ x | 1 | 1, data = dd, family = "ekw",
                             anchor = "alpha", control = gkwq_control(...)))
  }
  ## truth beta = 1, estimate kept above it by a lower bound. lambda is held at
  ## its true value: free, it takes up the change and beta runs to infinity
  L <- c(lambda = log(1.5))
  lo <- fit(d, lower = c(beta = 0.4, L), upper = L)
  expect_true("beta:(Intercept)" %in% lo$at_bound)
  il <- identifiability_check(lo)
  expect_true(is.na(il$strata$z))
  expect_equal(il$strata$max_dist, 0.4, tolerance = 1e-6)
  expect_true(il$near)
  ## truth beta = 4, estimate capped at 2: the bound is on the far side
  far <- fit(sim_ekw(4), upper = c(beta = log(2)))
  expect_identical(far$at_bound, "beta:(Intercept)")
  expect_false(identifiability_check(far)$near)
  ## a shape that varies through its offset is not held, bound or not
  set.seed(1)
  dv <- data.frame(x = runif(400), o = rnorm(400, 0, 0.4))
  dv$y <- gkwdist::rekw(400, exp(0.4 + 0.6 * dv$x), exp(0.6 + dv$o), 1.5)
  vo <- suppressWarnings(gkwqreg(y ~ x | offset(o) | 1, data = dv, family = "ekw",
                                 anchor = "alpha",
                                 control = gkwq_control(lower = c(beta = 1.2))))
  expect_identical(vo$at_bound, "beta:(Intercept)")
  expect_false(identifiability_check(vo)$near)
  ## equal bounds fix the shape; that is not the data pulling to the stratum
  fx <- fit(sim_ekw(4), lower = c(beta = 0.5), upper = c(beta = 0.5))
  expect_false(identifiability_check(fx)$near)
  ## a decreasing link turns the sides around: 1 / beta <= 1 / 1.5 keeps
  ## beta >= 1.5, between the estimate and the stratum
  inv <- function(dd, ...) {
    suppressWarnings(gkwqreg(y ~ x | 1 | 1, data = dd, family = "ekw",
                             anchor = "alpha", link = c(beta = "inverse"),
                             control = gkwq_control(...)))
  }
  hi <- inv(d, lower = c(beta = 0.01, L), upper = c(beta = 1 / 1.5, L))
  expect_true("beta:(Intercept)" %in% hi$at_bound)
  expect_equal(hi$parameter_vectors$beta[1], 1.5, tolerance = 1e-5)
  expect_true(identifiability_check(hi)$near)
  ## 1 / beta >= 0.5 caps beta at 2 with truth 4: the far side again
  cap <- inv(sim_ekw(4), lower = c(beta = 0.5), upper = c(beta = 10))
  expect_identical(cap$at_bound, "beta:(Intercept)")
  expect_false(identifiability_check(cap)$near)
})

test_that("a conjunction is as far as its farthest condition", {
  set.seed(9)
  n <- 500
  d <- data.frame(x = runif(n))
  d$y <- gkwdist::rkw(n, 2, exp(0.3 + d$x))
  b <- suppressWarnings(gkwqreg(y ~ x | 1 | 1 | 1, data = d, family = "bkw",
                                anchor = "alpha"))
  ic <- identifiability_check(b)
  expect_identical(ic$strata$stratum, c("gamma = 1", "beta = 1, delta = 0"))
  expect_identical(ic$strata$confounds, c("beta, delta", "alpha, gamma"))
  expect_identical(ic$strata$through, c("beta * (delta + 1)", "alpha * gamma"))
  pv <- b$parameter_vectors
  expect_equal(ic$strata$max_dist[1], abs(log(pv$gamma[1])), tolerance = 1e-10)
  expect_equal(ic$strata$max_dist[2], max(abs(log(pv$beta[1])), abs(pv$delta[1])),
               tolerance = 1e-10)
  ## delta = 0 has no statistic, so neither has the conjunction
  expect_true(is.na(ic$strata$z[2]))
})

test_that("the Wald statistic of a conjunction is the largest, and the covariance is screened", {
  set.seed(9)
  n <- 300
  d <- data.frame(x = runif(n))
  d$y <- gkwdist::rkw(n, 2, exp(0.3 + d$x))
  g <- suppressWarnings(gkwqreg(y ~ x | 1 | 1 | 1 | 1, data = d, family = "gkw",
                                anchor = "alpha"))
  ## a known covariance in place of that of the fit
  g$at_bound <- character(0)
  g$hessian <- NULL
  V <- diag(length(g$coefficients))
  dimnames(V) <- list(names(g$coefficients), names(g$coefficients))
  g$vcov <- V
  zg <- g$coef_list$gamma[[1]]         # log(gamma) / 1
  zl <- g$coef_list$lambda[[1]]        # log(lambda) / 1
  i1 <- identifiability_check(g, tol = 1e-12)
  expect_identical(i1$information, "ok")
  r <- which(i1$strata$stratum == "gamma = 1, lambda = 1")
  expect_equal(i1$strata$z[r], c(zg, zl)[which.max(abs(c(zg, zl)))], tolerance = 1e-8)
  expect_identical(i1$strata$near[r], max(abs(zg), abs(zl)) < qnorm(0.975))
  ## a small variance for one condition takes the conjunction out
  V["gamma:(Intercept)", "gamma:(Intercept)"] <- (1e-3 * max(abs(zg), 1e-3))^2
  g$vcov <- V
  i2 <- identifiability_check(g, tol = 1e-12)
  expect_gt(abs(i2$strata$z[r]), qnorm(0.975))
  expect_false(i2$strata$near[r])
  ## a variance that is not positive is reported, and gives no statistic
  V["lambda:(Intercept)", "lambda:(Intercept)"] <- -1
  g$vcov <- V
  i3 <- identifiability_check(g)
  expect_identical(i3$information, "indefinite")
  expect_true(is.na(i3$strata$z[r]))
  expect_output(print(i3), "not positive definite")
  ## so is a Hessian with a negative eigenvalue under positive variances
  g$vcov <- diag(length(g$coefficients)) |> `dimnames<-`(dimnames(V))
  g$hessian <- diag(c(-1, rep(1, length(g$coefficients) - 1)))
  expect_identical(identifiability_check(g)$information, "indefinite")
  ## unless the negative direction belongs to a coefficient on a bound
  g$at_bound <- names(g$coefficients)[1]
  expect_identical(identifiability_check(g)$information, "ok")
})

test_that("a coefficient on a bound does not make the information indefinite", {
  m <- gkwqreg(y ~ x | 1 | 1, data = sim_ekw(4), family = "ekw", anchor = "alpha",
               control = gkwq_control(lower = c(beta = log(100))))
  expect_identical(m$at_bound, "beta:(Intercept)")
  expect_identical(identifiability_check(m)$information, "ok")
})

test_that("an anchored shape is judged over the sample, not by a Wald statistic", {
  set.seed(13)
  n <- 300
  d <- data.frame(x = runif(n))
  d$y <- gkwdist::rekw(n, alpha = 2, beta = exp(-0.6 + 1.5 * d$x), lambda = 1.5)
  f <- suppressWarnings(gkwqreg(y ~ x | 1 | 1, data = d, family = "ekw",
                                anchor = "beta"))
  ic <- identifiability_check(f)
  dist <- abs(log(f$parameter_vectors$beta))
  expect_true(is.na(ic$strata$z))
  expect_equal(ic$strata$min_dist, min(dist), tolerance = 1e-10)
  expect_equal(ic$strata$max_dist, max(dist), tolerance = 1e-10)
  expect_equal(ic$strata$share_near, mean(dist < 0.1), tolerance = 1e-10)
  expect_identical(ic$strata$near, all(dist < 0.1))
  expect_output(print(ic), "Singular set of family")
})

test_that("summary() reports a stratum the fit is close to", {
  f <- gkwqreg(y ~ x | 1 | 1, data = sim_ekw(1), family = "ekw", anchor = "alpha")
  s <- summary(f)
  expect_length(s$near_singular, 1L)
  expect_match(s$near_singular, "beta = 1 (alpha, lambda enter the law through alpha * lambda)",
               fixed = TRUE)
  expect_output(print(s), "Near the singular set: beta = 1")
  ## the level of summary() is that of its intervals, not of the screening
  expect_identical(summary(f, level = 0.2)$near_singular, s$near_singular)
  g <- gkwqreg(y ~ x | 1 | 1, data = sim_ekw(4), family = "ekw", anchor = "alpha")
  expect_false(any(grepl("singular set", capture.output(print(summary(g))))))
})

test_that("identifiability_check() validates its input", {
  expect_error(identifiability_check(1), "gkwqreg")
  set.seed(1)
  d <- data.frame(x = runif(80)); d$y <- gkwdist::rkw(80, 2, 2)
  f <- gkwqreg(y ~ x | 1, data = d, family = "kw")
  expect_error(identifiability_check(f, tol = 0), "tol")
  expect_error(identifiability_check(f, tol = c(1, 2)), "tol")
  expect_error(identifiability_check(f, level = 1), "level")
})

sim_cov <- function(n = 500, seed = 21) {
  set.seed(seed)
  d <- data.frame(x = runif(n), g = factor(sample(c("a", "b"), n, TRUE)))
  d$y <- gkwdist::rkw(n, alpha = exp(0.2 + 0.8 * d$x), beta = 2)
  d
}

test_that("the coverage equals the share of responses below the fitted quantile", {
  d <- sim_cov()
  f <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta")
  taus <- c(0.1, 0.5, 0.9)
  ct <- coverage_table(f, taus = taus)
  expect_s3_class(ct, "gkwq_coverage")
  direct <- vapply(taus, function(t) {
    mean(d$y <= predict(f, type = "quantile", tau = t))
  }, numeric(1))
  expect_equal(ct$table$coverage, direct, tolerance = 1e-12)
  expect_identical(ct$table$group, rep("(all)", 3))
  expect_identical(ct$table$n, rep(nrow(d), 3))
  expect_equal(ct$table$se, sqrt(taus * (1 - taus) / nrow(d)), tolerance = 1e-12)
  expect_equal(ct$table$z, (direct - taus) / ct$table$se, tolerance = 1e-10)
  ## the PIT is the fitted distribution function at the response
  pv <- f$parameter_vectors
  expect_equal(ct$pit, gkwdist::pkw(d$y, pv$alpha, pv$beta), tolerance = 1e-8)
  expect_equal(ct$ks, unname(suppressWarnings(stats::ks.test(ct$pit, "punif"))$statistic),
               tolerance = 1e-10)
  expect_output(print(ct), "Coverage of the fitted quantiles")
})

test_that("groups are formed from a factor, a numeric variable or a vector", {
  d <- sim_cov()
  f <- gkwqreg(y ~ x + g | 1, data = d, family = "kw", anchor = "beta")
  q5 <- predict(f, type = "quantile", tau = 0.5)
  ## factor: one group per level
  cg <- coverage_table(f, taus = 0.5, by = ~ g)
  expect_identical(cg$table$group, c("(all)", "a", "b"))
  expect_equal(cg$table$coverage[2:3],
               as.numeric(tapply(d$y <= q5, d$g, mean)), tolerance = 1e-12)
  expect_identical(cg$table$n[2:3], as.integer(table(d$g)))
  ## numeric: cut at the terciles, every observation in one group
  cx <- coverage_table(f, taus = 0.5, by = "x")
  expect_identical(nrow(cx$table), 4L)
  expect_identical(sum(cx$table$n[-1]), nrow(d))
  br <- quantile(d$x, 0:3 / 3)
  gx <- cut(d$x, br, include.lowest = TRUE)
  expect_equal(cx$table$coverage[-1], as.numeric(tapply(d$y <= q5, gx, mean)),
               tolerance = 1e-12)
  ## a vector of the right length, and the same answer as the formula
  cv <- coverage_table(f, taus = 0.5, by = d$g)
  expect_equal(cv$table$coverage, cg$table$coverage)
  expect_identical(coverage_table(f, taus = 0.5, by = ~ x, groups = 5)$table$n[-1],
                   as.integer(table(cut(d$x, quantile(d$x, 0:5 / 5), include.lowest = TRUE))))
  ## the weighted mean of the groups is the overall coverage
  expect_equal(sum(cg$table$coverage[2:3] * cg$table$n[2:3]) / nrow(d),
               cg$table$coverage[1], tolerance = 1e-12)
})

test_that("coverage on new data and with case weights", {
  d <- sim_cov(600)
  tr <- d[1:400, ]; te <- d[401:600, ]
  f <- gkwqreg(y ~ x | 1, data = tr, family = "kw", anchor = "beta")
  cn <- coverage_table(f, taus = c(0.25, 0.75), newdata = te, by = ~ g)
  direct <- vapply(c(0.25, 0.75), function(t) {
    mean(te$y <= predict(f, newdata = te, type = "quantile", tau = t))
  }, numeric(1))
  expect_equal(cn$table$coverage[1:2], direct, tolerance = 1e-12)
  expect_identical(cn$table$n[1], nrow(te))
  expect_identical(unique(cn$table$group), c("(all)", "a", "b"))
  ## integer weights reproduce the replicated sample
  w <- rep(c(1, 2), length.out = nrow(tr))
  fw <- gkwqreg(y ~ x | 1, data = tr, weights = w, family = "kw", anchor = "beta")
  rep_d <- tr[rep(seq_len(nrow(tr)), w), ]
  fr <- gkwqreg(y ~ x | 1, data = rep_d, family = "kw", anchor = "beta")
  cw <- coverage_table(fw, taus = c(0.1, 0.5))
  cr <- coverage_table(fr, taus = c(0.1, 0.5))
  expect_equal(cw$table$coverage, cr$table$coverage, tolerance = 1e-5)
  ## weights are replication counts
  expect_equal(cw$table$se, cr$table$se, tolerance = 1e-12)
  expect_equal(cw$table$se, sqrt(c(0.09, 0.25) / sum(w)), tolerance = 1e-12)
  ## rows with zero weight are left out of everything
  w0 <- w; w0[1:50] <- 0
  f0 <- gkwqreg(y ~ x | 1, data = tr, weights = w0, family = "kw", anchor = "beta")
  fs <- gkwqreg(y ~ x | 1, data = tr[-(1:50), ], weights = w0[-(1:50)],
                family = "kw", anchor = "beta")
  c0 <- coverage_table(f0, taus = 0.5)
  cs <- coverage_table(fs, taus = 0.5)
  expect_equal(c0$table$coverage, cs$table$coverage, tolerance = 1e-5)
  expect_identical(c0$table$n, cs$table$n)
  expect_equal(c0$ks, cs$ks, tolerance = 1e-5)
  ## nor do they move the cuts of a numeric `by`
  shifted <- ifelse(w0 == 0, 100 + tr$x, tr$x)
  cb <- coverage_table(f0, taus = 0.5, by = shifted)
  expect_identical(cb$table$n[-1],
                   as.integer(table(cut(tr$x[w0 > 0], quantile(tr$x[w0 > 0], 0:3 / 3),
                                        include.lowest = TRUE))))
  ## training weights do not carry over to new data
  expect_equal(coverage_table(fw, taus = 0.5, newdata = te)$table$se,
               sqrt(0.25 / nrow(te)), tolerance = 1e-12)
})

test_that("a misspecified law shows in the coverage", {
  set.seed(31)
  n <- 3000
  d <- data.frame(x = runif(n))
  ## the spread changes with x; a common-shape fit cannot follow it
  d$y <- gkwdist::rkw(n, alpha = exp(-0.5 + 2 * d$x), beta = exp(1.5 - 1.5 * d$x))
  bad <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta")
  good <- gkwqreg(y ~ x | x, data = d, family = "kw", anchor = "beta")
  zb <- max(abs(coverage_table(bad, by = ~ x)$table$z))
  zg <- max(abs(coverage_table(good, by = ~ x)$table$z))
  expect_gt(zb, 4)
  expect_lt(zg, 3.5)
})

test_that("coverage_table() validates its input", {
  d <- sim_cov(120)
  f <- gkwqreg(y ~ x | 1, data = d, family = "kw")
  expect_error(coverage_table(1), "gkwqreg")
  expect_error(coverage_table(f, taus = c(0.5, 1)), "taus")
  expect_error(coverage_table(f, taus = numeric(0)), "taus")
  expect_error(coverage_table(f, groups = 0), "groups")
  expect_error(coverage_table(f, by = "nope"), "could not be matched")
  expect_error(coverage_table(f, by = ~ x + g), "one-sided formula")
  expect_error(coverage_table(f, by = 1:3), "could not be matched")
  expect_error(coverage_table(f, newdata = 1), "data frame")
  expect_error(coverage_table(f, newdata = data.frame(x = 1)), "lacks variable")
  ## nothing is taken from the workspace
  y <- d$y; z <- d$x
  expect_error(coverage_table(f, newdata = d[, "x", drop = FALSE]), "lacks variable")
  expect_error(coverage_table(f, by = ~ z), "could not be matched")
  bad <- d; bad$y[1] <- 1.2
  expect_error(coverage_table(f, newdata = bad), "must lie in \\(0, 1\\)")
  ## missing values in new data are left out, and counted
  na <- d; na$y[1:2] <- NA
  cn <- coverage_table(f, taus = 0.5, newdata = na)
  expect_identical(cn$table$n, nrow(d) - 2L)
  expect_equal(cn$table$coverage,
               mean(d$y[-(1:2)] <= predict(f, type = "quantile", tau = 0.5)[-(1:2)]),
               tolerance = 1e-12)
  expect_identical(cn$n_dropped, 2L)
  expect_identical(coverage_table(f, taus = 0.5)$n_dropped, 0L)
  edge <- d; edge$y[1] <- 1
  expect_error(coverage_table(f, newdata = edge), "must lie in")
  ## covariates are not taken from the workspace either
  x <- d$x
  expect_error(coverage_table(f, newdata = d[, "y", drop = FALSE]), "lacks variable")
  x <- 0.5                             # a scalar of the same name does not do
  expect_error(coverage_table(f, newdata = d[, "y", drop = FALSE]), "lacks variable")
  fz <- gkwqreg(y ~ g | x, data = d, family = "kw")
  expect_error(coverage_table(fz, newdata = d[, c("y", "g")]), "lacks variable")
  ## a vector constant of the formula is not a variable of the data
  kn <- c(0.3, 0.6)
  fs <- gkwqreg(y ~ splines::bs(x, knots = kn) | 1, data = d, family = "kw")
  expect_equal(coverage_table(fs, taus = 0.5, newdata = d)$table$coverage,
               coverage_table(fs, taus = 0.5)$table$coverage, tolerance = 1e-12)
  ## a single string is a name even with one row
  expect_error(coverage_table(f, taus = 0.5, by = "zz", newdata = d[1, ]),
               "could not be matched")
  ## a response written with a constant of the workspace
  K <- 100
  dk <- d; dk$pct <- 100 * dk$y
  fk <- gkwqreg(I(pct / K) ~ x | 1, data = dk, family = "kw")
  expect_equal(coverage_table(fk, taus = 0.5, newdata = dk)$table$coverage,
               coverage_table(fk, taus = 0.5)$table$coverage, tolerance = 1e-12)
  ## labels that would collide are made distinct
  lab <- rep(c("(all)", "(all).1", "other"), length.out = nrow(d))
  cl <- coverage_table(f, taus = 0.5, by = lab)
  expect_identical(anyDuplicated(cl$table$group), 0L)
  expect_output(print(cl), "other")
  ## a group named as the whole sample stays distinct, and prints
  ca <- coverage_table(f, taus = c(0.25, 0.5), by = ifelse(d$x > 0.5, "(all)", "other"))
  expect_identical(anyDuplicated(unique(ca$table$group)), 0L)
  expect_identical(length(unique(ca$table$group)), 3L)
  expect_output(print(ca), "other")
  f0 <- gkwqreg(y ~ x | 1, data = d, family = "kw", y = FALSE)
  expect_error(coverage_table(f0), "response was not retained")
})
