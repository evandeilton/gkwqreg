## ---------------------------------------------------------------------------
## Diagnostics for coherence across quantile levels: the incoherence index of a
## fitted model, the stacked Wald test of equal slopes across levels, the
## likelihood-ratio test of level-varying effects under the canonical link, and
## a parametric bootstrap for likelihood-ratio tests.
## ---------------------------------------------------------------------------

## Response, designs, weights and offsets of a fit, in the layout the internal
## fitter takes. Works from the retained designs or from the model frame.
.gkwq_md <- function(object) {
  parts <- object$parts
  X <- stats::setNames(
    lapply(parts, function(p) stats::model.matrix(object, part = p)), parts
  )
  y <- if (!is.null(object$y)) {
    object$y
  } else {
    if (is.null(object$model)) {
      stop("the response was not retained; refit with model = TRUE or y = TRUE.",
           call. = FALSE)
    }
    .gkwq_validate_y(stats::model.response(object$model, "numeric"),
                     object$control$eps_y)
  }
  list(y = y, X = X, weights = object$weights %||% rep(1, length(y)),
       offsets = object$offsets, terms = object$terms)
}

## Warn that `what` assumes a maximum in the interior of the parameter space.
.gkwq_warn_bound <- function(object, what) {
  if (length(object$at_bound)) {
    warning("coefficient(s) on a bound (",
            paste(object$at_bound, collapse = ", "), "): ", what,
            " assumes a maximum inside the bounds.", call. = FALSE)
  }
  invisible(NULL)
}

## Refit on the same specification, optionally at another level or response.
## No Hessian is computed; callers that need one take it from the TMB object.
.gkwq_refit <- function(object, md, tau = object$tau, start = NULL) {
  ctrl <- object$control
  ctrl$hessian <- FALSE
  ctrl$silent <- TRUE
  suppressWarnings(try(
    .gkwq_fit_one(md$y, md, object$spec, tau, object$link, object$link_scale,
                  ctrl, start = start),
    silent = TRUE
  ))
}

## TRUE for a refit that ended at a proper optimum.
.gkwq_refit_ok <- function(f) {
  !inherits(f, "try-error") && isTRUE(f$opt$convergence == 0)
}

## Flat coefficient vector -> list by part, in the order of the parts.
.gkwq_split_coef <- function(par, md, parts) {
  out <- list()
  i <- 0L
  for (p in parts) {
    k <- ncol(md$X[[p]])
    out[[p]] <- par[i + seq_len(k)]
    i <- i + k
  }
  out
}

## Coefficients of `alternative` that reproduce the law of a smaller model with
## the coefficients `cl0`: a shape the smaller family fixes starts at its fixed
## value (delta close to zero), and a term it lacks at zero. NULL when the two
## models do not nest that way.
.gkwq_embed <- function(cl0, null, md0, alternative, md1) {
  if (null$anchor != alternative$anchor ||
      !all(null$parts %in% alternative$parts)) return(NULL)
  same <- vapply(null$parts, function(p) {
    identical(null$link[[p]], alternative$link[[p]]) &&
      isTRUE(all.equal(null$link_scale[[p]], alternative$link_scale[[p]])) &&
      isTRUE(all.equal(md0$offsets[[p]], md1$offsets[[p]])) &&
      all(colnames(md0$X[[p]]) %in% colnames(md1$X[[p]]))
  }, logical(1))
  if (!all(same)) return(NULL)
  fixed <- c(alpha = 1, beta = 1, gamma = 1, delta = 0.01, lambda = 1)
  out <- lapply(alternative$parts, function(p) {
    X <- md1$X[[p]]
    if (p %in% null$parts) {
      b <- stats::setNames(numeric(ncol(X)), colnames(X))
      b[colnames(md0$X[[p]])] <- cl0[[p]]
      b
    } else {
      .gkwq_start_part(X, md1$offsets[[p]], fixed[[p]], alternative$link[[p]],
                       alternative$link_scale[[p]])
    }
  })
  stats::setNames(out, alternative$parts)
}

## Shapes inside the canonical transform of each anchor.
.gkwq_inner_parts <- function(spec) {
  intersect(switch(spec$anchor, beta = "alpha", lambda = c("alpha", "beta"),
                   character(0)), spec$parts)
}

## g{Q_tau_k(x_i)}: the fitted quantiles at the grid, on the scale of the
## quantile link. An n by K matrix.
.gkwq_index_G <- function(par, md, spec, links, scales, tau, taus, control) {
  cl <- .gkwq_split_coef(par, md, spec$parts)
  ev <- .gkwq_eval_parts(cl, md, spec, links, scales, tiny = control$tiny)
  ## the canonical link is not clamped; the others are, as in the likelihood
  mu <- if (is.null(ev$eta_canon)) {
    pmin(pmax(ev$mu, control$eps_mu), 1 - control$eps_mu)
  } else {
    ev$mu
  }
  P <- .gkwq_reconstruct(mu, tau, spec, ev$theta, eta = ev$eta_canon,
                         tiny = control$tiny)
  G <- vapply(taus, function(t) {
    ## on the log scale, a quantile that rounds to 0 or 1 keeps its digits
    .gkwq_mu_linkfun_log(.gkwq_log_quantile(t, P), links[["mu"]],
                         scales[["mu"]], spec, ev$theta)
  }, numeric(length(mu)))
  if (is.null(dim(G))) G <- matrix(G, nrow = length(mu))
  ## an offset is a known part of the linear predictor, not a lack of fit
  G - md$offsets[["mu"]]
}

## Index from G: weighted least-squares residuals on the quantile design, by
## level. `w` sums to one and is strictly positive.
.gkwq_index_parts <- function(G, X, w, omega) {
  sw <- sqrt(w)
  E <- qr.resid(qr(X * sw), G * sw) / sw
  Gc <- sweep(G, 2L, colSums(w * G))
  num <- colSums(w * E^2)
  den <- colSums(w * Gc^2)
  N <- sum(omega * num)
  D <- sum(omega * den)
  ## a constant G has no slope to report: the index is zero by definition
  ## a spread of G below 1e-10 of its size is rounding in the quantiles
  tol <- 1e-20 * pmax(1, colSums(w * G^2))
  flat_k <- den <= tol
  flat <- D <= sum(omega * tol)
  list(E = E, Gc = Gc, num = num, den = den, N = N, D = D,
       iota2 = if (flat) 0 else N / D,
       profile2 = ifelse(flat_k, 0, num / pmax(den, .Machine$double.xmin)))
}

#' Incoherence index of a fitted model
#'
#' Measures how much the slopes of a fitted quantile regression would depend on
#' the quantile level if the fitted law were the truth. For each level
#' \eqn{\tau_k} of a grid, the fitted conditional quantile is taken to the scale
#' of the quantile link, \eqn{G_k(x) = g\{Q_{\tau_k}(x)\}}, and projected on the
#' columns of the quantile design, after removing any offset of the quantile
#' part. The index is the share of the variation of
#' the \eqn{G_k} that the projection leaves out,
#' \deqn{\iota^2 = \frac{\sum_k \omega_k E\{(G_k - \Pi G_k)^2\}}
#'                     {\sum_k \omega_k \mathrm{Var}(G_k)},}
#' with expectations over the rows of the data. \eqn{\iota = 0} means that the
#' fitted law is, at every level of the grid, a member of the same regression
#' model with the same link; \eqn{\iota > 0} means that a refit at another level
#' fits a different model.
#'
#' @details
#' The index is a property of the fitted model, not a test about the data. Under
#' the canonical link with constant outer shapes it is zero in every sample,
#' whatever the data, so a zero does not say that the data follow a coherent
#' law, and a logit fit to data from a coherent law has a positive index. Use
#' [heterogeneity_test()] for evidence on whether effects vary with the level.
#'
#' The standard error comes from the delta method on the influence function of
#' \eqn{\hat\iota^2}, which adds the sampling variation of the coefficients to
#' that of the design. It is valid for \eqn{\iota} away from zero. Near zero
#' slopes \eqn{\iota} behaves like the norm of the slope vector and is not
#' asymptotically normal, so the interval should not be read there. The standard
#' error is `NA` for weighted fits, for fits without the observed information,
#' and when the index is numerically zero.
#'
#' @param object A `"gkwqreg"` fit whose quantile design spans a constant.
#' @param taus Grid of quantile levels in (0, 1). The level of the fit need not
#'   be in the grid.
#' @param omega Positive weights of the levels, recycled and normalized to sum
#'   to one. Defaults to equal weights.
#' @param level Confidence level of the interval for \eqn{\iota}.
#' @param se Logical; compute the standard error? It needs the per-observation
#'   scores, which cost a numerical Jacobian of the log-likelihood. Coefficients
#'   on a bound set through [gkwq_control()] are held fixed in it, with a
#'   warning.
#'
#' @return An object of class `"gkwq_incoherence"`: a list with components
#' `iota` (the index), `iota2` (its square), `se` and `conf.int` (for
#' \eqn{\iota}), `level` (the confidence level of `conf.int`), `profile` (a data frame with one row per level: `tau`, `omega`
#' and the level index `iota_k`, the same ratio computed at that level alone),
#' `taus`, `link`, `family`, `anchor`, `tau` (the level of the fit) and
#' `single_law`.
#'
#' @seealso [slope_equality_test()], [heterogeneity_test()], [gkwqreg()].
#'
#' @examples
#' set.seed(1)
#' d <- data.frame(x = runif(200))
#' d$y <- gkwdist::rkw(200, alpha = 2, beta = exp(0.3 + 1.2 * d$x))
#' fit_logit <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta")
#' incoherence_index(fit_logit, se = FALSE)
#'
#' ## zero by construction under the canonical link
#' fit_canon <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta",
#'                      link = c(mu = "canonical"))
#' incoherence_index(fit_canon)$iota
#'
#' @export
incoherence_index <- function(object, taus = c(0.1, 0.25, 0.5, 0.75, 0.9),
                              omega = NULL, level = 0.95, se = TRUE) {
  stopifnot(inherits(object, "gkwqreg"))
  if (!is.numeric(taus) || !length(taus) || anyNA(taus) ||
      any(taus <= 0 | taus >= 1) || anyDuplicated(taus)) {
    stop("`taus` must be distinct quantile levels strictly inside (0, 1).",
         call. = FALSE)
  }
  K <- length(taus)
  if (is.null(omega)) omega <- rep(1, K)
  if (!is.numeric(omega) || !length(omega) %in% c(1L, K) || anyNA(omega) ||
      any(!is.finite(omega)) || any(omega <= 0)) {
    stop("`omega` must be positive and finite, of length 1 or length(taus).",
         call. = FALSE)
  }
  omega <- rep_len(omega, K)
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      level <= 0 || level >= 1) {
    stop("`level` must be a single number strictly inside (0, 1).", call. = FALSE)
  }
  omega <- omega / sum(omega)

  md <- .gkwq_md(object)
  X <- md$X[["mu"]]
  if (is.null(.gkwq_const_vec(X))) {
    stop("the quantile design must span a constant for the index to be defined.",
         call. = FALSE)
  }
  ## rows with zero weight carry no mass in the law of the design
  keep <- md$weights > 0
  w <- md$weights[keep] / sum(md$weights[keep])
  Xk <- X[keep, , drop = FALSE]

  spec <- object$spec
  ctrl <- object$control
  iota2_at <- function(par) {
    G <- .gkwq_index_G(par, md, spec, object$link, object$link_scale,
                       object$tau, taus, ctrl)[keep, , drop = FALSE]
    if (any(!is.finite(G))) {
      stop("the quantile link is not finite at some fitted quantile of the grid.",
           call. = FALSE)
    }
    .gkwq_index_parts(G, Xk, w, omega)
  }
  ip <- iota2_at(object$coefficients)
  ## under a single law the residuals are rounding error: report the exact zero
  if (isTRUE(object$single_law)) {
    ip$iota2 <- 0
    ip$profile2[] <- 0
  }
  iota <- sqrt(ip$iota2)

  se_iota <- NA_real_
  ci <- c(NA_real_, NA_real_)
  unit_w <- isTRUE(all.equal(md$weights, rep(1, length(md$weights))))
  if (isTRUE(se) && unit_w && !is.null(object$vcov) && !is.null(object$obj) &&
      iota > sqrt(.Machine$double.eps)) {
    if (length(object$at_bound)) {
      warning("coefficient(s) on a bound (",
              paste(object$at_bound, collapse = ", "), "): the standard ",
              "error of the index holds them fixed.", call. = FALSE)
    }
    n <- length(w)
    bs <- .gkwq_fit_basis(object)
    g <- crossprod(bs$Ti, numDeriv::grad(
      function(u) iota2_at(as.numeric(bs$T %*% u))$iota2,
      as.numeric(bs$Ti %*% object$coefficients)))
    S <- estfun.gkwqreg(object)
    ## influence of the coefficients, plus that of the law of the design
    psi <- n * as.numeric(S %*% (object$vcov %*% g)) +
      as.numeric((ip$E^2 - ip$iota2 * ip$Gc^2) %*% omega) / ip$D
    se2 <- stats::sd(psi) / sqrt(n)
    se_iota <- se2 / (2 * iota)
    z <- stats::qnorm(1 - (1 - level) / 2)
    ## the index lies in [0, 1]: clamp both ends of the Wald interval
    ci <- c(max(0, iota - z * se_iota), min(1, iota + z * se_iota))
  }

  structure(list(
    iota = iota, iota2 = ip$iota2, se = se_iota, conf.int = ci, level = level,
    profile = data.frame(tau = taus, omega = omega,
                         iota_k = sqrt(pmax(ip$profile2, 0))),
    taus = taus, link = object$link[["mu"]], anchor = object$anchor,
    family = object$family, tau = object$tau,
    single_law = isTRUE(object$single_law)
  ), class = "gkwq_incoherence")
}

#' @rdname incoherence_index
#' @param x A `"gkwq_incoherence"` object.
#' @param digits Number of significant digits to print.
#' @param ... Unused.
#' @export
print.gkwq_incoherence <- function(x, digits = 4, ...) {
  cat(sprintf("Incoherence index (family %s, anchor %s, link %s, fit at tau = %s)\n",
              x$family, x$anchor, x$link, format(x$tau)))
  cat(sprintf("  iota = %s", format(signif(x$iota, digits))))
  if (is.finite(x$se)) {
    cat(sprintf("  (SE %s; %s%% interval %s to %s)",
                format(signif(x$se, digits)), format(100 * x$level),
                format(signif(x$conf.int[1L], digits)),
                format(signif(x$conf.int[2L], digits))))
  }
  cat("\n\nBy level:\n")
  pr <- x$profile
  pr$iota_k <- signif(pr$iota_k, digits)
  pr$omega <- signif(pr$omega, digits)
  print(pr, row.names = FALSE)
  if (x$single_law) {
    cat("\nThe fit is a single law across levels: the index is zero by construction.\n")
  }
  invisible(x)
}

#' Test of equal slopes across quantile levels
#'
#' Refits the model at each level of a grid and tests, with a Wald statistic
#' built on the joint covariance of the separate fits, whether the slopes of the
#' quantile part are the same at every level. The covariance comes from the
#' stacked influence functions of the fits, so it accounts for their being
#' computed on the same data and does not assume that any of the models holds.
#'
#' @details
#' The hypothesis is about the best approximations to the data within each of
#' the `length(taus)` models: it says that their slopes coincide. With a link
#' that is not coherent, at most one of those models can contain a given law
#' with non-constant quantiles, so the statistic compares projections, not a
#' sequence of true quantile curves.
#'
#' Under the canonical link with constant outer shapes the estimated slopes are
#' the same at every level in every sample, the covariance of their differences
#' is zero and the statistic is undefined; the function stops in that case. Use
#' [heterogeneity_test()] there.
#'
#' With three or more levels and slopes close to zero, the covariance of the
#' contrasts is close to singular and the chi-squared reference with
#' `(K - 1) * q` degrees of freedom is not justified (`q` is the number of
#' slopes). `reduced = TRUE` keeps the `q` leading eigen-directions of that
#' covariance and refers the statistic to a chi-squared law with `q` degrees of
#' freedom; away from zero slopes it then tests `q` linear combinations of the
#' contrasts only. With two levels the two versions coincide. Slopes are put in
#' units of the standard deviation of their covariates before the statistic is
#' formed, so neither version depends on the unit or the origin of a covariate.
#'
#' @param object A `"gkwqreg"` fit with an intercept and at least one covariate
#'   in the quantile part.
#' @param taus Two or more distinct quantile levels in (0, 1).
#' @param reduced Logical; use the reduced-rank statistic?
#'
#' @section Bounds:
#' With bounds set through [gkwq_control()], a coefficient that ends on a bound
#' at some level is held fixed there and a warning names the level; the test
#' stops when the coefficient is one of the slopes under test.
#'
#' @return An object of class `"htest"` with the Wald statistic, its degrees of
#' freedom and p-value, and the additional components `estimates` (slopes by
#' level, one row per level), `covariance` (of the stacked contrasts, in the
#' scaled units),
#' `eigenvalues` (of that covariance), `rcond` (its reciprocal condition
#' number) and `taus`.
#'
#' @seealso [incoherence_index()], [heterogeneity_test()],
#'   [quantile_process()].
#'
#' @examples
#' set.seed(1)
#' d <- data.frame(x = runif(300))
#' d$y <- gkwdist::rkw(300, alpha = exp(0.2 + 0.8 * d$x), beta = exp(0.3 + d$x))
#' fit <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta")
#' slope_equality_test(fit, taus = c(0.25, 0.75))
#'
#' @export
slope_equality_test <- function(object, taus, reduced = FALSE) {
  stopifnot(inherits(object, "gkwqreg"))
  if (!is.numeric(taus) || length(taus) < 2L || anyNA(taus) ||
      any(taus <= 0 | taus >= 1) || anyDuplicated(taus)) {
    stop("`taus` must be two or more distinct levels strictly inside (0, 1).",
         call. = FALSE)
  }
  if (isTRUE(object$single_law)) {
    stop("the fit is a single law across levels: its slopes are the same at ",
         "every level by construction and the statistic is undefined. Use ",
         "heterogeneity_test() for level-varying effects.", call. = FALSE)
  }
  md <- .gkwq_md(object)
  nm <- colnames(md$X[["mu"]])
  sl <- which(nm != "(Intercept)")
  if (!("(Intercept)" %in% nm) || !length(sl)) {
    stop("the quantile part needs an explicit intercept and at least one ",
         "covariate.", call. = FALSE)
  }
  ## slopes are compared in units of the standard deviation of their columns,
  ## which a change of origin or of unit of a covariate leaves alone
  w <- md$weights
  sdv <- apply(md$X[["mu"]][, sl, drop = FALSE], 2L, function(x) {
    if (all(w == w[1L])) return(stats::sd(x))
    sqrt(.gkwq_wmean((x - .gkwq_wmean(x, w))^2, w))
  })
  sdv[!is.finite(sdv) | sdv <= 0] <- 1
  K <- length(taus)
  q <- length(sl)

  ## One refit per level; slopes, and their influence functions (n by q) in
  ## units of the standard deviations.
  B <- matrix(NA_real_, K, q, dimnames = list(.gkwq_tau_label(taus), nm[sl]))
  IF <- vector("list", K)
  bounded <- numeric(0)
  for (k in seq_len(K)) {
    f <- .gkwq_refit(object, md, tau = taus[k], start = object$coef_list)
    if (!.gkwq_refit_ok(f)) f <- .gkwq_refit(object, md, tau = taus[k])
    if (!.gkwq_refit_ok(f)) {
      stop("the fit at tau = ", format(taus[k]), " did not converge.",
           call. = FALSE)
    }
    par <- f$opt$par
    Tm <- f$basis$T
    H <- .gkwq_information(f$obj, par, f$basis)
    ## a coefficient on a bound is held fixed: zero influence, and the
    ## information of the others alone is inverted
    free <- !f$at_bound
    if (any(f$at_bound[sl])) {
      stop("a slope of the quantile part is on a bound at tau = ",
           format(taus[k]), ", so it has no sampling variation to test.",
           call. = FALSE)
    }
    if (!all(free)) bounded <- c(bounded, taus[k])
    Vf <- tryCatch(solve(H[free, free, drop = FALSE]), error = function(e) NULL)
    if (is.null(Vf)) {
      stop("the observed information at tau = ", format(taus[k]),
           " is singular.", call. = FALSE)
    }
    S <- numDeriv::jacobian(
      function(u) as.numeric(f$obj$report(as.numeric(Tm %*% u))$loglik_i),
      as.numeric(f$basis$Ti %*% par)
    )
    B[k, ] <- par[sl]
    IF[[k]] <- sweep(S[, free, drop = FALSE] %*% Vf %*%
                       t(Tm[sl, free, drop = FALSE]), 2L, sdv, `*`)
  }

  if (length(bounded)) {
    warning("the fit at tau = ", paste(format(bounded), collapse = ", "),
            " has coefficients on a bound; they are held fixed and the ",
            "chi-squared reference assumes a maximum inside the bounds.",
            call. = FALSE)
  }

  ## Contrasts with the first level, in scaled units, and their covariance.
  d <- unlist(lapply(seq_len(K)[-1L], function(k) (B[1L, ] - B[k, ]) * sdv))
  Dm <- do.call(cbind, lapply(seq_len(K)[-1L], function(k) IF[[1L]] - IF[[k]]))
  C <- crossprod(Dm)
  eg <- eigen(C, symmetric = TRUE)
  rc <- if (eg$values[1L] > 0) max(min(eg$values), 0) / eg$values[1L] else 0
  if (eg$values[1L] <= 0) {
    stop("the slopes do not vary across levels in this sample; the statistic ",
         "is undefined.", call. = FALSE)
  }

  if (isTRUE(reduced)) {
    r <- min(q, sum(eg$values > 0))
    u <- crossprod(eg$vectors[, seq_len(r), drop = FALSE], d)
    W <- sum(u^2 / eg$values[seq_len(r)])
    df <- r
    method <- "Reduced-rank Wald test of equal slopes across quantile levels"
  } else {
    if (rc < 1e-10) {
      stop("the covariance of the slope contrasts is numerically singular. ",
           "Use `reduced = TRUE` or two levels.", call. = FALSE)
    }
    W <- sum(crossprod(eg$vectors, d)^2 / eg$values)
    df <- (K - 1L) * q
    method <- "Stacked Wald test of equal slopes across quantile levels"
    if (K > 2L && rc < 1e-6) {
      warning("the covariance of the slope contrasts is close to singular, ",
              "as it is near zero slopes with three or more levels; the ",
              "chi-squared reference may not apply. Consider `reduced = TRUE`.",
              call. = FALSE)
    }
  }

  structure(list(
    statistic = c(W = W), parameter = c(df = df),
    p.value = stats::pchisq(W, df, lower.tail = FALSE),
    method = method,
    data.name = sprintf("%s; tau = %s", deparse1(object$call$formula %||% object$formula),
                        paste(.gkwq_tau_label(taus), collapse = ", ")),
    estimates = B, covariance = C, eigenvalues = eg$values, rcond = rc,
    taus = taus
  ), class = "htest")
}

#' Likelihood-ratio test of level-varying effects
#'
#' Under the canonical link, a covariate has the same effect on every quantile,
#' on the scale of the link, unless it also enters an inner shape of the anchor
#' (`alpha` under the `"beta"` anchor; `alpha` and `beta` under the `"lambda"`
#' anchor). This function tests the regressions in those inner shapes: the null
#' model keeps each of them constant, the alternative is the fit supplied. Both
#' are the same model at every quantile level, so the statistic does not depend
#' on `tau`.
#'
#' @details
#' The statistic is referred to a chi-squared law with as many degrees of
#' freedom as the dimension removed from the inner designs. That reference needs the null model to be
#' identified with a nonsingular information. It fails for the `"lambda"` anchor
#' at `beta = 1` when the covariates of `alpha` lie in the span of the quantile
#' design, where the regression in `alpha` is absorbed by the linear predictor.
#'
#' When an outer shape varies with the covariates the fit is not a single law
#' across levels; the test is still a valid comparison of nested models at the
#' level of the fit, and a warning says that it no longer bears on every level.
#'
#' @param object A `"gkwqreg"` fit with the canonical link and a regression in
#'   at least one inner shape. Each tested shape needs a design that spans a
#'   constant.
#'
#' @return An object of class `"htest"` with the likelihood-ratio statistic,
#' its degrees of freedom and p-value, and the additional components
#' `loglik` (null and alternative), `tested` (the shapes whose regressions are
#' tested) and `null.coefficients`.
#'
#' @seealso [incoherence_index()], [slope_equality_test()], [boot_lrtest()],
#'   [anova.gkwqreg()].
#'
#' @examples
#' set.seed(1)
#' d <- data.frame(x = runif(300))
#' d$y <- gkwdist::rkw(300, alpha = exp(0.2 + 0.8 * d$x), beta = exp(0.3 + d$x))
#' fit <- gkwqreg(y ~ x | x, data = d, family = "kw", anchor = "beta",
#'                link = c(mu = "canonical"))
#' heterogeneity_test(fit)
#'
#' @export
heterogeneity_test <- function(object) {
  stopifnot(inherits(object, "gkwqreg"))
  .gkwq_warn_bound(object, "the chi-squared reference")
  if (object$link[["mu"]] != "canonical") {
    stop("heterogeneity_test() needs a fit with the canonical quantile link.",
         call. = FALSE)
  }
  md <- .gkwq_md(object)
  n <- length(md$y)
  inner <- .gkwq_inner_parts(object$spec)
  ## a shape is tested when its design is more than a constant
  rk <- vapply(inner, function(p) ncol(md$X[[p]]), integer(1))
  is_const <- vapply(inner, function(p) {
    rk[[p]] <= 1 && (rk[[p]] == 0 || !is.null(.gkwq_const_vec(md$X[[p]])))
  }, logical(1))
  tested <- inner[!is_const]
  if (!length(tested)) {
    stop("no inner shape of the anchor carries a regression; there is nothing ",
         "to test.", call. = FALSE)
  }
  md0 <- md
  start0 <- object$coef_list
  for (p in tested) {
    if (is.null(.gkwq_const_vec(md$X[[p]]))) {
      stop("the design of `", p, "` does not span a constant, so the model ",
           "with a constant `", p, "` is not nested in the fit.", call. = FALSE)
    }
    md0$X[[p]] <- matrix(1, n, 1L, dimnames = list(NULL, "(Intercept)"))
    ## start the constant at the average linear predictor of the fit
    start0[[p]] <- c("(Intercept)" =
                       mean(as.numeric(md$X[[p]] %*% object$coef_list[[p]])))
  }

  ## Null fit from a warm and from the default starts; keep the better one.
  cand <- list(.gkwq_refit(object, md0, start = start0),
               .gkwq_refit(object, md0))
  ok <- vapply(cand, .gkwq_refit_ok, logical(1))
  if (!any(ok)) stop("the null model did not converge.", call. = FALSE)
  ll <- vapply(cand[ok], function(f) sum(f$report$loglik_i), numeric(1))
  f0 <- cand[ok][[which.max(ll)]]
  ll0 <- max(ll)
  if (any(f0$at_bound) && !length(object$at_bound)) {
    warning("the null model has coefficients on a bound: the chi-squared ",
            "reference assumes a maximum inside the bounds.", call. = FALSE)
  }

  ## dimension removed: columns of each tested design, minus its constant
  df <- sum(rk[tested] - 1)
  stat <- 2 * (object$loglik - ll0)
  ## two maxima that coincide differ by optimizer tolerance only
  if (stat < 0 && stat > -.GKWQ_LR_TOL) stat <- 0
  p <- stats::pchisq(stat, df, lower.tail = FALSE)
  if (stat < 0) {
    warning("the fit has a lower log-likelihood than its null model, so it has ",
            "not converged; the p-value is NA.", call. = FALSE)
    p <- NA_real_
  }
  if (!isTRUE(object$convergence == 0)) {
    warning("the fit did not report convergence; the statistic is provisional.",
            call. = FALSE)
  }
  if (!isTRUE(object$single_law)) {
    warning("the fit is not a single law across levels, so the test compares ",
            "nested models at tau = ", format(object$tau), " only.",
            call. = FALSE)
  }

  nm0 <- .gkwq_coef_names(md0$X, object$parts)
  structure(list(
    statistic = c(LR = stat), parameter = c(df = df), p.value = p,
    method = "Likelihood-ratio test of level-varying effects (canonical link)",
    data.name = sprintf("%s; constant %s under the null",
                        deparse1(object$call$formula %||% object$formula),
                        paste(tested, collapse = ", ")),
    loglik = c(null = ll0, alternative = object$loglik), tested = tested,
    null.coefficients = stats::setNames(f0$opt$par, nm0)
  ), class = "htest")
}

#' Parametric bootstrap likelihood-ratio test
#'
#' Compares two nested fits by the likelihood-ratio statistic and takes its
#' reference distribution from data simulated under the null fit, with both
#' models refitted to each simulated response. It is the route for hypotheses
#' on the boundary of the parameter space, such as a sub-family against the
#' family that contains it, where the chi-squared reference of [anova()] does
#' not apply.
#'
#' @details
#' Responses are drawn from the fitted null law given the observed covariates.
#' A draw that rounds to exactly 0 or 1 is moved to `eps_y` or `1 - eps_y`, the
#' limits of [gkwq_control()]. The replicate is dropped when the value stays at
#' 0 or 1: with `eps_y = 0`, or with a draw at 1 and an `eps_y` so small that
#' `1 - eps_y` is 1.
#' Without `starts`, each replicate refits the two models from the original
#' estimates, and from the default starting values if that fails or leaves the
#' larger model below the smaller one. A larger model that is still below the
#' smaller one, in a replicate or in the observed statistic, is refitted from the
#' estimates of the smaller one when the two share the anchor and the links, and
#' the likelihood that refit attains counts even without convergence. A
#' replicate in which a model converges
#' from none of its starting values is dropped; the p-value is
#' `(1 + #{LR* >= LR}) / (B + 1)` over the `B` replicates kept, and a warning
#' is issued when more than a tenth is dropped.
#'
#' The likelihood of the larger families can have several local maxima, one at
#' the null model and another far from it. `starts` gives further starting
#' values for the larger model, each a list like its `coef_list`, or one such
#' list. The larger model is then refitted from the default starting values and
#' from each element of `starts`, on the observed response and on every
#' simulated one, and the best maximum is kept. The observed statistic also
#' counts the maximum of `alternative` itself: when that fit did not come from
#' the default starting values, include its `coef_list` in `starts`, so that
#' the observed statistic and its replicates come from the same search. Do the
#' same when `alternative` is a `kkw`, `gkw` or `mc` fit: its default has three
#' searches, and without `starts` a replicate has one. Bounds
#' set through [gkwq_control()] in the two fits apply to every refit, and
#' starting values outside them are moved inside.
#'
#' The likelihood of the null model can have several local maxima too. By
#' default `null` is taken as its maximum on the observed response, and on each
#' simulated response the null model is refitted from the coefficients of
#' `null`, which generated it. `null_starts` gives the null model a search of
#' its own: it is refitted from the default starting values and from each
#' element of `null_starts`, on the observed response and on every simulated
#' one, where the coefficients of `null` are a further start. The simulated
#' responses are drawn from `null`, so the function stops when that search
#' reaches a higher log-likelihood on the observed response than `null` has:
#' refit `null` from the better start and call again.
#'
#' When the larger model converges to the null model, as it does with positive
#' probability on a boundary, the statistic is zero and the p-value is one.
#' Weighted fits are not supported.
#'
#' The bootstrap reproduces the limit law of the statistic when the null model
#' is regular at the truth. For an exponentiated Kumaraswamy null when the truth
#' is Kumaraswamy this is not established.
#'
#' @param null,alternative Two `"gkwqreg"` fits of the same response at the same
#'   quantile level, `null` nested in `alternative`: the same anchor, the same or
#'   a smaller family, and in every part covariates, links and offsets that
#'   `alternative` can reproduce. An error otherwise.
#' @param R Number of bootstrap replicates.
#' @param seed Optional seed; the state of the random number generator is
#'   restored on exit.
#' @param starts Optional list of additional starting values for `alternative`,
#'   each a named list of coefficient vectors by part, like its `coef_list`; a
#'   single such list is also accepted.
#' @param null_starts Optional list of additional starting values for `null`,
#'   in the same form. When given, the null model is searched from the default
#'   starting values and from each of them, on the observed response and on
#'   every replicate; see Details.
#'
#' @return An object of class `"htest"` with the observed statistic, the number
#' of replicates kept and the bootstrap p-value, and the additional components
#' `replicates` (the `R` bootstrap statistics, `NA` where a refit failed),
#' `loglik` (null and alternative) and `df` (the difference in dimension).
#'
#' @seealso [anova.gkwqreg()], [heterogeneity_test()], [gkwq_boot()].
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- data.frame(x = runif(150))
#' d$y <- gkwdist::rkw(150, alpha = 2, beta = exp(0.3 + d$x))
#' f0 <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta")
#' f1 <- gkwqreg(y ~ x | 1 | 1, data = d, family = "ekw", anchor = "beta")
#' boot_lrtest(f0, f1, R = 49, seed = 1)
#' }
#'
#' @export
boot_lrtest <- function(null, alternative, R = 199L, seed = NULL,
                        starts = NULL, null_starts = NULL) {
  stopifnot(inherits(null, "gkwqreg"), inherits(alternative, "gkwqreg"))
  if (!is.numeric(R) || length(R) != 1L || !is.finite(R) || R < 1 ||
      R != round(R) || R > .Machine$integer.max) {
    stop("`R` must be a single positive integer.", call. = FALSE)
  }
  R <- as.integer(R)
  if (!isTRUE(all.equal(null$tau, alternative$tau))) {
    stop("the two fits are at different quantile levels.", call. = FALSE)
  }
  if (null$npar >= alternative$npar) {
    stop("`null` must have fewer parameters than `alternative`.", call. = FALSE)
  }
  md0 <- .gkwq_md(null)
  md1 <- .gkwq_md(alternative)
  if (length(md0$y) != length(md1$y) || !isTRUE(all.equal(md0$y, md1$y)) ||
      !isTRUE(all.equal(md0$weights, md1$weights))) {
    stop("the two fits do not share the same response and weights.",
         call. = FALSE)
  }
  if (isFALSE(.gkwq_model_nested(null, alternative))) {
    stop("`null` is not nested in `alternative`: its family, covariates, links ",
         "or offsets are not a restriction of those of `alternative`, or the ",
         "anchors differ.", call. = FALSE)
  }
  if (!isTRUE(all.equal(md0$weights, rep(1, length(md0$weights))))) {
    stop("boot_lrtest() does not support weighted fits: one simulated response ",
         "per row does not reproduce a frequency-weighted sample.", call. = FALSE)
  }
  ## a single start may be given bare; each start has one vector per part
  check_starts <- function(starts, object, md, arg, model) {
    if (!is.null(starts) && !is.null(names(starts)) &&
        all(object$parts %in% names(starts))) {
      starts <- list(starts)
    }
    for (st in starts) {
      ok <- is.list(st) && all(object$parts %in% names(st)) &&
        all(vapply(object$parts, function(p) {
          is.numeric(st[[p]]) && length(st[[p]]) == ncol(md$X[[p]]) &&
            all(is.finite(st[[p]]))
        }, logical(1)))
      if (!ok) {
        stop("each element of `", arg, "` must hold one finite coefficient ",
             "vector per part of `", model, "`, as its `coef_list` does.",
             call. = FALSE)
      }
    }
    lapply(starts, function(st) st[object$parts])
  }
  starts <- check_starts(starts, alternative, md1, "starts", "alternative")
  null_starts <- check_starts(null_starts, null, md0, "null_starts", "null")

  ## best log-likelihood of a model on y, over the given list of starts, and
  ## the coefficients that reach it
  best <- function(object, md, starts, from = list(ll = -Inf, coef = NULL)) {
    for (st in starts) {
      f <- .gkwq_refit(object, md, start = st)
      if (!.gkwq_refit_ok(f)) next
      ll <- sum(f$report$loglik_i)
      if (is.finite(ll) && ll > from$ll) {
        from <- list(ll = ll,
                     coef = .gkwq_split_coef(f$opt$par, md, object$parts))
      }
    }
    from
  }
  ## The larger model contains the null one, so a maximum below that of the
  ## null model is not its maximum: search again from the null estimates.
  above <- function(l1, l0) {
    if (!is.finite(l0$ll) || l1$ll >= l0$ll - 1e-6) return(l1)
    st <- .gkwq_embed(l0$coef, null, md0, alternative, md1)
    if (is.null(st)) return(l1)
    ## any value it attains bounds the maximum from below, so the likelihood
    ## counts whether or not the optimizer reports convergence
    f <- .gkwq_refit(alternative, md1, start = st)
    ll <- if (inherits(f, "try-error")) NA_real_ else sum(f$report$loglik_i)
    if (!is.finite(ll) || ll <= l1$ll) return(l1)
    list(ll = ll, coef = .gkwq_split_coef(f$opt$par, md1, alternative$parts))
  }

  if (!isTRUE(alternative$convergence == 0) || !isTRUE(null$convergence == 0)) {
    warning("a fit did not report convergence; its log-likelihood enters the ",
            "observed statistic as it is.", call. = FALSE)
  }
  ## with `starts`, data and replicates share one search: the default start
  ## and each given start
  search <- if (length(starts)) c(list(NULL), starts) else NULL
  l1 <- best(alternative, md1, search,
             from = list(ll = alternative$loglik, coef = alternative$coef_list))
  ll1 <- above(l1, list(ll = null$loglik, coef = null$coef_list))$ll
  ## with `null_starts` the null model has its own search, shared by data and
  ## replicates. The replicates are drawn from `null`, so it must be the best
  ## maximum of that search: a higher one means `null` stopped short.
  null_search <- if (length(null_starts)) c(list(NULL), null_starts) else NULL
  if (length(null_search)) {
    ll0 <- best(null, md0, null_search)$ll
    if (is.finite(ll0) && ll0 > null$loglik + 1e-6) {
      stop("the search from the default start and `null_starts` reaches a ",
           "higher log-likelihood than `null` (by ",
           format(ll0 - null$loglik, digits = 3), "): `null` is not at its ",
           "maximum. Refit it from the better start and call again.",
           call. = FALSE)
    }
  }
  obs <- 2 * (ll1 - null$loglik)
  ## on the boundary the two maxima coincide up to optimizer tolerance
  if (obs < 0 && obs > -.GKWQ_LR_TOL) obs <- 0
  if (obs < 0) {
    stop("`alternative` has a lower log-likelihood than `null`: it has not ",
         "converged, or its bounds exclude `null`.", call. = FALSE)
  }

  if (!is.null(seed)) {
    if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      stats::runif(1)
    }
    old <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(assign(".Random.seed", old, envir = .GlobalEnv), add = TRUE)
    set.seed(seed)
  }

  pv <- .gkwq_shapes(null)
  eps_y <- null$control$eps_y

  stat <- rep(NA_real_, R)
  for (r in seq_len(R)) {
    ys <- .gkwq_sim_y(.gkwq_draw(pv), eps_y)
    if (is.null(ys)) next
    md0$y <- ys
    md1$y <- ys
    l0 <- best(null, md0, c(list(null$coef_list), null_search))
    l1 <- best(alternative, md1,
               if (length(starts)) search else list(alternative$coef_list))
    ## a warm start can stop short: retry both from the default starts
    if (!is.finite(l0$ll) || !is.finite(l1$ll) || l1$ll < l0$ll - 1e-6) {
      ## with `null_starts` the default start is already in the search
      if (!length(null_search)) l0 <- best(null, md0, list(NULL), from = l0)
      ## with `starts` the default start is already in the search
      if (!length(starts)) {
        l1 <- best(alternative, md1, list(NULL), from = l1)
      }
      l1 <- above(l1, l0)
    }
    if (is.finite(l0$ll) && is.finite(l1$ll)) {
      stat[r] <- max(0, 2 * (l1$ll - l0$ll))
    }
  }

  ok <- !is.na(stat)
  if (!any(ok)) stop("no bootstrap replicate converged.", call. = FALSE)
  if (sum(ok) < 0.9 * R) {
    warning(R - sum(ok), " of ", R, " bootstrap replicates failed to converge ",
            "and were dropped; the p-value describes the remaining ", sum(ok),
            ".", call. = FALSE)
  }
  ## a tolerance keeps ties from rounding out of the count
  p <- (1 + sum(stat[ok] >= obs - 1e-8)) / (sum(ok) + 1)

  structure(list(
    statistic = c(LR = obs), parameter = c(B = sum(ok)), p.value = p,
    method = "Parametric bootstrap likelihood-ratio test",
    data.name = sprintf("%s (%s) against %s (%s)",
                        deparse1(null$call$formula %||% null$formula), null$family,
                        deparse1(alternative$call$formula %||% alternative$formula),
                        alternative$family),
    replicates = stat,
    loglik = c(null = null$loglik, alternative = ll1),
    df = alternative$npar - null$npar
  ), class = "htest")
}
