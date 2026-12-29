## Formula handling: transformed terms and offsets. Both of these were broken.

test_that("transformed terms in a formula work", {
  ## The per-part offset was read by rebuilding a model frame from that part's
  ## terms, which re-evaluates predvars against a frame whose columns are
  ## already named "log(z)" rather than "z". Every transformed term therefore
  ## died with "object 'z' not found" -- log(), I(), poly(), splines, all of it.
  d <- sim_kw(n = 250)
  d$z <- runif(250, 1, 5)
  d$g <- factor(rep(c("a", "b"), length.out = 250))

  for (fml in list(y ~ log(z), y ~ I(x^2), y ~ poly(x, 2),
                   y ~ x + log(z) + g, y ~ x | log(z))) {
    f <- gkwqreg(fml, data = d, tau = 0.5, family = "kw")
    expect_true(is.finite(f$loglik), info = deparse(fml))
    expect_true(all(fitted(f) > 0 & fitted(f) < 1), info = deparse(fml))
  }

  ## and prediction must survive the transformation too
  f <- gkwqreg(y ~ log(z), data = d, tau = 0.5, family = "kw")
  p <- predict(f, newdata = data.frame(z = c(2, 4)))
  expect_length(p, 2L)
  expect_true(all(p > 0 & p < 1))
})

test_that("an offset enters the likelihood exactly once", {
  ## offset() terms were collected per part AND again from the model frame, so
  ## the conditional quantile received the offset twice.
  d <- sim_kw(n = 250)
  d$w <- runif(250, -0.5, 0.5)          # must VARY: a constant offset is
                                        # absorbed by the intercept
  a <- gkwqreg(y ~ x, data = d, tau = 0.5, family = "kw")
  b <- gkwqreg(y ~ x + offset(w), data = d, tau = 0.5, family = "kw")
  expect_false(isTRUE(all.equal(a$loglik, b$loglik)))

  ## The stored linear predictor must equal X b + offset, exactly once.
  eta <- as.numeric(cbind(1, d$x) %*% b$coef_list$mu) + d$w
  expect_equal(eta, b$linear.predictors$mu, tolerance = 1e-12)

  ## The `offset =` argument and an offset() term must agree.
  cc <- gkwqreg(y ~ x, data = d, tau = 0.5, family = "kw", offset = w)
  expect_equal(cc$loglik, b$loglik, tolerance = 1e-6)

  ## An offset on a non-quantile part is honored as well.
  e <- gkwqreg(y ~ x | offset(w), data = d, tau = 0.5, family = "kw")
  expect_true(is.finite(e$loglik))
  expect_false(isTRUE(all.equal(e$loglik, a$loglik)))

  ## Length mismatches are refused rather than recycled.
  expect_error(gkwqreg(y ~ x, data = d, tau = 0.5, family = "kw",
                       offset = rep(0, 3)), "length")
})

test_that("an offset() term is resampled with the rows it belongs to", {
  ## The model frame stores an offset() term under its deparsed call --
  ## "offset(zz)", "offset(log(v))" -- which no formula can resolve on a refit.
  ## The bootstrap therefore used to re-evaluate the expression against the
  ## caller's environment, reaching past the resampled rows to the ORIGINAL
  ## variable, so replicate row i carried observation i's offset whatever row it
  ## had drawn. That produced replicates centered far from the estimate while
  ## every one of them reported convergence; when the variable happened not to
  ## be in scope it failed instead, under a message blaming the fit's stability.
  ##
  ## The invariant is that the two ways of supplying the same offset -- the
  ## argument and the term -- must bootstrap alike, since they fit alike.
  set.seed(77); n <- 150
  x <- stats::runif(n); zz <- stats::rnorm(n, 0, 0.6)
  mu <- stats::plogis(0.2 + 0.8 * x + zz)
  y <- pmin(pmax(stats::qbeta(stats::runif(n), 2, 3) * .15 + mu * .85,
                 1e-6), 1 - 1e-6)
  d <- data.frame(y = y, x = x, zz = zz, v = exp(zz))

  f_fml <- gkwqreg(y ~ x + offset(zz), data = d, tau = 0.5, family = "kw")
  f_arg <- gkwqreg(y ~ x, data = d, tau = 0.5, family = "kw", offset = zz)
  expect_equal(f_fml$loglik, f_arg$loglik, tolerance = 1e-8)

  b_fml <- suppressWarnings(gkwq_boot(f_fml, R = 40, seed = 5))
  b_arg <- suppressWarnings(gkwq_boot(f_arg, R = 40, seed = 5))
  expect_equal(b_fml$n_ok, b_arg$n_ok)
  expect_equal(unname(colMeans(b_fml$replicates, na.rm = TRUE)),
               unname(colMeans(b_arg$replicates, na.rm = TRUE)),
               tolerance = 1e-6)
  ## And it centers on the estimate. The broken version missed by 1.67 here.
  expect_lt(max(abs(colMeans(b_fml$replicates, na.rm = TRUE) - coef(f_fml))), 0.2)

  ## An offset() holding an expression rather than a bare name: the model frame
  ## column is "offset(log(v))", and log(v) must never be evaluated again.
  f_exp <- gkwqreg(y ~ x + offset(log(v)), data = d, tau = 0.5, family = "kw")
  expect_equal(f_exp$loglik, f_fml$loglik, tolerance = 1e-8)
  b_exp <- suppressWarnings(gkwq_boot(f_exp, R = 40, seed = 5))
  expect_equal(b_exp$n_ok, b_fml$n_ok)
  expect_equal(unname(colMeans(b_exp$replicates, na.rm = TRUE)),
               unname(colMeans(b_fml$replicates, na.rm = TRUE)),
               tolerance = 1e-6)

  ## An offset() on a nuisance part is reached too: the argument only ever
  ## attaches to mu, so this route has no substitute.
  f_nui <- gkwqreg(y ~ x | offset(zz), data = d, tau = 0.5, family = "kw")
  b_nui <- suppressWarnings(gkwq_boot(f_nui, R = 40, seed = 5))
  expect_gt(b_nui$n_ok, 30L)
  expect_lt(max(abs(colMeans(b_nui$replicates, na.rm = TRUE) - coef(f_nui))), 0.3)
})

test_that("the offset argument aligns with subset and na.action", {
  ## Passing `offset` outside model.frame() left it at nrow(data) while
  ## subset and na.omit shrank the model frame, causing a length error -- and
  ## NAs in `offset` itself were never filtered out.
  set.seed(12)
  d <- sim_kw(n = 200)
  d$off <- stats::rnorm(200, 0, 0.3)

  f_sub_arg <- gkwqreg(y ~ x, data = d, tau = 0.5, family = "kw",
                       offset = off, subset = x > 0)
  f_sub_fml <- gkwqreg(y ~ x + offset(off), data = d, tau = 0.5, family = "kw",
                       subset = x > 0)
  expect_equal(nobs(f_sub_arg), sum(d$x > 0))
  expect_equal(f_sub_arg$loglik, f_sub_fml$loglik, tolerance = 1e-8)
  expect_equal(coef(f_sub_arg), coef(f_sub_fml), tolerance = 1e-6)

  d_na <- d
  d_na$x[c(1L, 5L)] <- NA
  d_na$off[c(10L, 20L)] <- NA
  f_na_arg <- gkwqreg(y ~ x, data = d_na, tau = 0.5, family = "kw",
                      offset = off)
  f_na_fml <- gkwqreg(y ~ x + offset(off), data = d_na, tau = 0.5,
                      family = "kw")
  expect_equal(nobs(f_na_arg), 196L)
  expect_equal(f_na_arg$loglik, f_na_fml$loglik, tolerance = 1e-8)
  expect_equal(coef(f_na_arg), coef(f_na_fml), tolerance = 1e-6)
})

test_that("gkwq_boot handles transformed covariates without leaking caller scope", {
  ## Resampling rows of mf and re-evaluating the formula failed on log(z),
  ## I(x^2) or poly(x, 2) because mf columns are named "log(z)", not "z" --
  ## and if a variable named `z` happened to exist in the caller's environment,
  ## the bootstrap silently pulled the unresampled variable instead of failing.
  set.seed(21)
  d <- sim_kw(n = 180)
  d$z_priv <- stats::runif(180, 1, 5)
  ## Deliberately place a decoy in the calling environment to verify it is
  ## never consulted.
  z_priv <- rep(100, 180)

  f_log <- gkwqreg(y ~ log(z_priv) + I(x^2), data = d, tau = 0.5, family = "kw")
  b_log <- suppressWarnings(gkwq_boot(f_log, R = 25, seed = 9))
  expect_gt(b_log$n_ok, 20L)
  expect_lt(max(abs(colMeans(b_log$replicates, na.rm = TRUE) - coef(f_log))), 0.25)

  f_poly <- gkwqreg(y ~ poly(x, 2) | log(z_priv), data = d, tau = 0.5,
                    family = "kw")
  b_poly <- suppressWarnings(gkwq_boot(f_poly, R = 20, seed = 9))
  expect_gt(b_poly$n_ok, 15L)

  ## Also works when fitted with y = FALSE (model frame still holds response)
  ## and for parametric bootstrap on transformed covariates.
  f_noy <- gkwqreg(y ~ log(z_priv), data = d, tau = 0.5, family = "kw",
                   y = FALSE)
  b_noy <- suppressWarnings(gkwq_boot(f_noy, R = 15, seed = 9))
  expect_gt(b_noy$n_ok, 10L)
  b_par <- suppressWarnings(gkwq_boot(f_log, R = 15, type = "parametric", seed = 9))
  expect_gt(b_par$n_ok, 10L)

  ## Rare factor level + zero weights: rank check runs on positive-weight rows
  ## and skips resamples that drop the rare level rather than corrupting reps.
  d_rare <- d
  d_rare$rare <- factor(c(rep("r", 3L), rep("c", nrow(d) - 3L)))
  d_rare$w0 <- c(rep(1, 3L), rep(1, nrow(d) - 13L), rep(0, 10L))
  f_rare <- gkwqreg(y ~ x + rare, data = d_rare, tau = 0.5, family = "kw",
                    weights = w0)
  b_rare <- suppressWarnings(gkwq_boot(f_rare, R = 30, seed = 1))
  expect_equal(ncol(b_rare$replicates), length(coef(f_rare)))
  expect_gt(b_rare$n_ok, 15L)
})

test_that("no-intercept, factor-only, 0-column and rank-deficient formulas work safely", {
  set.seed(31)
  d <- sim_kw(n = 180)
  d$g <- factor(rep(c("a", "b", "c"), length.out = 180))
  d$z <- stats::runif(180, 0.5, 2)
  d$off <- stats::rnorm(180, 0, 0.2)

  ## No-intercept mu and no-intercept nuisance parts
  for (fml in list(y ~ 0 + x, y ~ 0 + g, y ~ x | 0 + z, y ~ x | 0 + g)) {
    f <- gkwqreg(fml, data = d, tau = 0.5, family = "kw")
    expect_equal(f$convergence, 0, info = deparse(fml))
    expect_true(all(is.finite(coef(f))), info = deparse(fml))
  }

  ## Factor-only nuisance with identity link and nuisance offsets
  f_id <- gkwqreg(y ~ x | 0 + g, data = d, tau = 0.5, family = "kw",
                  link = c(alpha = "identity"))
  expect_equal(f_id$convergence, 0)
  expect_true(all(is.finite(coef(f_id))))

  d$off_neg <- rep(-10, nrow(d))
  d$off_big <- rep(50, nrow(d))
  f_on <- gkwqreg(y ~ x | 1 + offset(off_neg), data = d, tau = 0.5,
                  family = "kw", link = c(alpha = "identity"))
  expect_equal(f_on$convergence, 0)
  f_ob <- gkwqreg(y ~ x | 1 + offset(off_big), data = d, tau = 0.5,
                  family = "kw", link = c(alpha = "log"))
  expect_equal(f_ob$convergence, 0)

  ## Single 0-column part (offset-only) works in fitting AND predict(newdata=)
  f_0mu <- gkwqreg(y ~ 0 + offset(off), data = d, tau = 0.5, family = "kw")
  expect_equal(names(coef(f_0mu)), "alpha:(Intercept)")
  expect_true(all(is.finite(coef(f_0mu))))
  expect_length(predict(f_0mu, newdata = d[1:5, ]), 5L)

  d$off_const <- rep(log(2), nrow(d))
  f_0nui <- gkwqreg(y ~ x | 0 + offset(off_const),
                    data = d, tau = 0.5, family = "kw")
  expect_equal(names(coef(f_0nui)), c("mu:(Intercept)", "mu:x"))
  expect_true(all(is.finite(coef(f_0nui))))
  expect_length(predict(f_0nui, newdata = d[1:5, ]), 5L)

  ## Wrong length in user-supplied start (especially on 0-column part) errors
  expect_error(
    gkwqreg(y ~ 0 + offset(off), data = d, tau = 0.5, family = "kw",
            control = gkwq_control(start_method = "user",
                                   start = list(mu = c(0, 1), alpha = 0.5))),
    "has length 2, expected 0"
  )

  ## Rank-deficient design matrix does not crash .gkwq_start()
  d_col <- d; d_col$x2 <- 2 * d_col$x
  f_rd <- suppressWarnings(gkwqreg(y ~ x + x2, data = d_col, tau = 0.5,
                                   family = "kw",
                                   control = gkwq_control(hessian = FALSE)))
  expect_true(is.finite(f_rd$loglik))

  ## 0-total-parameter model is refused cleanly (would segfault TMB otherwise)
  expect_error(gkwqreg(y ~ 0 | 0, data = d, tau = 0.5, family = "kw"),
               "no parameters to estimate")

  ## The further starts and the pre-fit both survive no-intercept parts
  for (m in c("auto", "intercept")) {
    f_kkw <- suppressWarnings(gkwqreg(y ~ 0 + g, data = d, tau = 0.5,
                                      family = "kkw",
                                      control = gkwq_control(start_method = m)))
    expect_true(is.finite(f_kkw$loglik), label = m)
  }

  ## n == 1 with offset() does not crash rowSums() in .gkwq_part_offset()
  f_n1 <- suppressWarnings(
    gkwqreg(y ~ 0 + offset(off), data = data.frame(y = 0.4, off = 0.2),
            tau = 0.5, family = "kw", control = gkwq_control(hessian = FALSE))
  )
  expect_true(is.finite(f_n1$loglik))
})

test_that("missing `data` resolves local weights/offset/subset even with base-function names", {
  d <- sim_kw(n = 120)
  y <- d$y; x <- d$x
  w <- rep(c(1, 5), each = 60)
  off <- stats::rnorm(120, 0, 0.25)
  sub <- x > 0

  fml <- y ~ x
  environment(fml) <- list2env(list(y = y, x = x), parent = globalenv())

  ## Caller variables literally named `weights`, `offset`, `subset` must NOT
  ## resolve to stats::weights / stats::offset / base::subset and get dropped.
  fit_w <- function(f, weights) gkwqreg(f, tau = 0.5, family = "kw", weights = weights)
  fit_o <- function(f, offset)  gkwqreg(f, tau = 0.5, family = "kw", offset = offset)
  fit_s <- function(f, subset)  gkwqreg(f, tau = 0.5, family = "kw", subset = subset)

  expect_equal(sum(fit_w(fml, weights = w)$weights), sum(w))
  expect_equal(fit_o(fml, offset = off)$offsets$mu, off)
  expect_equal(fit_s(fml, subset = sub)$nobs, sum(sub))
})

test_that("predict(newdata) re-evaluates the offset argument in newdata", {
  d <- sim_kw(n = 200, seed = 21)
  d$off <- stats::runif(nrow(d), -0.3, 0.3)
  f_arg <- gkwqreg(y ~ x, data = d, tau = 0.5, family = "kw", offset = off)
  f_frm <- gkwqreg(y ~ x + offset(off), data = d, tau = 0.5, family = "kw")
  nd <- d[c(5, 50, 150), ]
  expect_equal(predict(f_arg, newdata = d), fitted(f_arg), tolerance = 1e-10,
               ignore_attr = TRUE)
  expect_equal(predict(f_arg, newdata = nd), predict(f_frm, newdata = nd),
               tolerance = 1e-6, ignore_attr = TRUE)
  ## An offset vector that cannot follow the new rows is an error, not a guess.
  off_vec <- d$off
  f_vec <- gkwqreg(y ~ x, data = d, tau = 0.5, family = "kw", offset = off_vec)
  expect_error(predict(f_vec, newdata = nd), "offset")
})

test_that("a misspelled subset, weights or offset stops the fit", {
  d <- sim_kw(n = 80, seed = 22)
  expect_error(gkwqreg(y ~ x, data = d, family = "kw", offset = no_such_off),
               "offset")
  expect_error(gkwqreg(y ~ x, data = d, family = "kw", weights = no_such_w),
               "weights")
  expect_error(gkwqreg(y ~ x, data = d, family = "kw", subset = no_such_s),
               "subset")
  expect_error(gkwqreg(y ~ x, data = d, tau = c(0.25, 0.75), family = "kw",
                       weights = no_such_w), "weights")
})

test_that("newdata uses the basis of the fit", {
  d <- sim_kw(n = 200)
  d$z <- d$x^2 + seq(0, 1, length.out = 200)
  i <- c(3L, 50L, 120L, 7L)
  ns <- splines::ns; bs <- splines::bs
  for (fml in list(y ~ poly(x, 2), y ~ scale(x), y ~ ns(x, 3), y ~ bs(x, 3),
                   y ~ poly(x, 2):z, y ~ x | poly(x, 2), y ~ x | scale(z) + x,
                   y ~ poly(x, 2) + offset(z / 10) | offset(log(z + 1)),
                   I(y / 1.01) ~ scale(log(z + 1)))) {
    f <- suppressWarnings(gkwqreg(fml, data = d, family = "kw"))
    new <- predict(f, newdata = d[i, ], type = "parameter")
    fit <- predict(f, type = "parameter")[i, ]
    expect_equal(as.matrix(new), as.matrix(fit), tolerance = 1e-10,
                 ignore_attr = TRUE, info = deparse(fml))
  }
  ## a single row has no spread of its own to scale by
  f <- gkwqreg(y ~ scale(x), data = d, family = "kw")
  expect_equal(unname(predict(f, newdata = d[9L, ])), unname(fitted(f)[9L]),
               tolerance = 1e-10)
  expect_equal(pinball(f, newdata = d), pinball(f), tolerance = 1e-10)
})

test_that("factor() in the formula keeps its levels in newdata", {
  d <- sim_kw(n = 200)
  d$k <- rep(1:4, 50L)
  d$`a b` <- rep(c("u", "v"), each = 100L)
  f <- gkwqreg(y ~ factor(k) + `a b` | factor(k), data = d, family = "kw")
  for (type in c("quantile", "mean")) {
    expect_equal(unname(predict(f, newdata = d[5:6, ], type = type)),
                 unname(predict(f, type = type)[5:6]), tolerance = 1e-10)
  }
  expect_error(predict(f, newdata = data.frame(k = 4:7, `a b` = "u",
                                               check.names = FALSE)),
               "new levels")
})

test_that("terms() of the quantile part carries the response", {
  d <- sim_kw(n = 200)
  d$z <- rep(0:1, 100L)
  f0 <- gkwqreg(y ~ x, data = d, family = "kw")
  f1 <- gkwqreg(y ~ x + z | x, data = d, family = "kw")
  expect_equal(attr(terms(f1), "response"), 1L)
  expect_equal(attr(terms(f1, part = "alpha"), "response"), 0L)
  expect_equal(colnames(model.matrix(f1)), c("(Intercept)", "x", "z"))
  ## "." leaves the response out
  expect_named(coef(gkwqreg(y ~ ., data = d, family = "kw"), part = "mu"),
               c("(Intercept)", "x", "z"), ignore.order = TRUE)

  skip_if_not_installed("lmtest")
  fz <- gkwqreg(y ~ x + z, data = d, family = "kw")
  w <- lmtest::waldtest(f0, fz, test = "Chisq")
  expect_equal(w$Chisq[2L], unname(coef(fz)["mu:z"]^2 / vcov(fz)["mu:z", "mu:z"]),
               tolerance = 1e-8)
  ## Wald statistics keep the normal reference of summary()
  expect_match(attr(lmtest::coeftest(f1), "method"), "z test")
})
