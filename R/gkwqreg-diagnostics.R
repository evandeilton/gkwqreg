## ---------------------------------------------------------------------------
## Diagnostics of a fit: distance to the singular set of the family, and
## calibration of the fitted quantiles.
## ---------------------------------------------------------------------------

## Singular set of each family: a list of strata, each a named vector of the
## values that the shapes take on it, with the shapes it confounds and the
## function of them that the law still determines.
.gkwq_singular_set <- function(family) {
  st <- function(at, confounds, through) {
    list(at = at, confounds = confounds, through = through)
  }
  switch(family,
    ekw = list(st(c(beta = 1), c("alpha", "lambda"), "alpha * lambda")),
    kkw = list(st(c(beta = 1), c("alpha", "lambda"), "alpha * lambda"),
               st(c(lambda = 1), c("beta", "delta"), "beta * (delta + 1)")),
    bkw = list(st(c(gamma = 1), c("beta", "delta"), "beta * (delta + 1)"),
               st(c(beta = 1, delta = 0), c("alpha", "gamma"), "alpha * gamma")),
    mc  = list(st(c(delta = 0), c("gamma", "lambda"), "gamma * lambda")),
    gkw = list(st(c(delta = 0), c("gamma", "lambda"), "gamma * lambda"),
               st(c(beta = 1), c("alpha", "lambda"), "alpha * lambda"),
               st(c(gamma = 1, lambda = 1), c("beta", "delta"),
                  "beta * (delta + 1)")),
    list()
  )
}

## Distance of the fitted values of one shape to the value it takes on a
## stratum: |log p| for the value 1, p itself for the value 0.
.gkwq_stratum_dist <- function(p, target) {
  if (target == 0) abs(p) else abs(log(p))
}

## TRUE when the fitted values of a shape are the same for every observation.
.gkwq_shape_constant <- function(p) {
  p <- p[is.finite(p)]
  length(p) > 0L && diff(range(p)) <= 1e-10 * (1 + abs(p[1L]))
}

## Standard error of the coefficient `nm`, NA when the fit has none (Hessian
## not inverted, or not computed).
.gkwq_coef_se <- function(object, nm) {
  V <- object$vcov
  if (is.null(V) || !nm %in% rownames(V)) return(NA_real_)
  v <- V[nm, nm]
  if (is.finite(v) && v > 0) sqrt(v) else NA_real_
}

## Wald statistic of "shape = target", on the link scale, for an estimated
## shape that is constant over the sample: an intercept alone, with at most a
## constant offset. NA when it does not apply. No statistic is computed for a
## target of zero: delta = 0 is the edge of the parameter space.
.gkwq_stratum_wald <- function(object, par, target) {
  if (target == 0 || !par %in% object$parts) return(NA_real_)
  cf <- object$coef_list[[par]]
  if (length(cf) != 1L || !identical(names(cf), "(Intercept)")) return(NA_real_)
  if (!.gkwq_shape_constant(object$parameter_vectors[[par]])) return(NA_real_)
  nm <- paste0(par, ":(Intercept)")
  if (nm %in% object$at_bound) return(NA_real_)
  se <- .gkwq_coef_se(object, nm)
  if (!is.finite(se)) return(NA_real_)
  link <- object$link[[par]]
  sc <- object$link_scale[[par]]
  ## linear predictor of the shape: the coefficient plus a constant offset
  eta <- .gkwq_linkfun(object$parameter_vectors[[par]][1L], link, sc)
  eta0 <- suppressWarnings(.gkwq_linkfun(target, link, sc))
  if (!is.finite(eta) || !is.finite(eta0)) return(NA_real_)
  (eta - eta0) / se
}

## TRUE when the single coefficient of a constant shape sits on the bound
## that lies between its estimate and the value of the stratum, so that the
## bound, not the data, keeps the shape away from it.
.gkwq_stratum_held <- function(object, par, target) {
  if (!par %in% object$parts) return(FALSE)
  cf <- object$coef_list[[par]]
  if (length(cf) != 1L || !identical(names(cf), "(Intercept)")) return(FALSE)
  if (!paste0(par, ":(Intercept)") %in% object$at_bound) return(FALSE)
  if (!.gkwq_shape_constant(object$parameter_vectors[[par]])) return(FALSE)
  lo <- object$control$lower[par]
  up <- object$control$upper[par]
  lo <- if (length(lo) == 1L && is.finite(lo)) lo else -Inf
  up <- if (length(up) == 1L && is.finite(up)) up else Inf
  ## equal bounds fix the shape: a choice of the user, not a pull of the data
  if (lo == up) return(FALSE)
  link <- object$link[[par]]
  sc <- object$link_scale[[par]]
  ## side of the stratum on the link scale, which may be a decreasing one
  eta <- .gkwq_linkfun(object$parameter_vectors[[par]][1L], link, sc)
  eta0 <- suppressWarnings(.gkwq_linkfun(target, link, sc))
  if (!is.finite(eta) || is.na(eta0) || eta0 == eta) return(FALSE)
  b <- if (eta0 < eta) lo else up
  is.finite(b) && abs(cf[[1L]] - b) <= 1e-6 * (1 + abs(b))
}

## State of the covariance of a fit: "ok", "singular" when there is none,
## "indefinite" when the Hessian is not positive definite or an estimated
## coefficient has no positive finite variance.
.gkwq_information_state <- function(object) {
  V <- object$vcov
  if (is.null(V)) return("singular")
  free <- setdiff(rownames(V), object$at_bound)
  v <- diag(V)[free]
  if (any(!is.finite(v) | v <= 0)) return("indefinite")
  H <- object$hessian
  if (is.matrix(H) && all(is.finite(H))) {
    ## the Hessian carries no names: its order is that of the coefficients
    k <- names(object$coefficients) %in% free
    if (length(k) != nrow(H)) k <- rep(TRUE, nrow(H))
    ## in the basis of the designs, as the check made by gkwqreg()
    Tm <- .gkwq_fit_basis(object)$T
    if (nrow(Tm) == nrow(H)) H <- crossprod(Tm, H %*% Tm)
    H <- (H + t(H)) / 2
    ev <- tryCatch(eigen(H[k, k, drop = FALSE], symmetric = TRUE,
                         only.values = TRUE)$values, error = function(e) NULL)
    if (!is.null(ev) && length(ev) && min(ev) <= 0) return("indefinite")
  }
  "ok"
}

#' Distance of a fit to the singular set of its family
#'
#' @description
#' The sub-families of the generalized Kumaraswamy distribution are not
#' identified everywhere: on a singular set, two or more shapes enter the law
#' only through a function of them, and the information matrix is singular.
#' `identifiability_check()` lists the strata of that set for the family of a
#' fit and measures how far the fitted shapes are from each of them.
#'
#' @details
#' The singular sets are
#'
#' | Family | Singular set |
#' |:--|:--|
#' | `"kw"`, `"beta"` | empty |
#' | `"ekw"` | \eqn{\beta = 1} |
#' | `"kkw"` | \eqn{\beta = 1}; \eqn{\lambda = 1} |
#' | `"bkw"` | \eqn{\gamma = 1}; \eqn{\beta = 1} and \eqn{\delta = 0} |
#' | `"mc"` | \eqn{\delta = 0} |
#' | `"gkw"` | \eqn{\delta = 0}; \eqn{\beta = 1}; \eqn{\gamma = \lambda = 1} |
#'
#' At \eqn{\beta = 1} the law depends on \eqn{\alpha} and \eqn{\lambda} through
#' \eqn{\alpha\lambda}{alpha * lambda}; at \eqn{\delta = 0}, on \eqn{\gamma} and
#' \eqn{\lambda} through \eqn{\gamma\lambda}{gamma * lambda}; at
#' \eqn{\gamma = \lambda = 1} (or the one of the two that the family leaves
#' free), on \eqn{\beta} and \eqn{\delta} through
#' \eqn{\beta(\delta + 1)}{beta * (delta + 1)}; and in `"bkw"` at
#' \eqn{\beta = 1}, \eqn{\delta = 0}, on \eqn{\alpha} and \eqn{\gamma} through
#' \eqn{\alpha\gamma}{alpha * gamma}.
#'
#' When every observation is on a stratum the model is not identified. The
#' distance of observation \eqn{i} to a stratum is taken over the conditions
#' that define it, \eqn{|\log p_i|} for a condition \eqn{p = 1} and \eqn{p_i}
#' for \eqn{\delta = 0}, and the largest of them is kept; the function reports
#' the range of that distance over the sample and the share of the observations
#' within `tol`. Observations away from the stratum do not always rescue the
#' model: a group of observations that sits on the stratum and has coefficients
#' of its own in both confounded shapes leaves those coefficients undetermined,
#' whatever the rest of the sample does.
#'
#' A stratum is flagged as near when
#'
#' * every observation is within `tol` of it; or
#' * each of its conditions bears on an estimated shape that is constant over
#'   the sample (an intercept alone) and either the Wald interval of level
#'   `level` for that shape, on the link scale, contains the value of the
#'   condition, or the coefficient sits on the bound that lies between its
#'   estimate and that value (see [gkwq_control()]), so that the bound and not
#'   the data keeps it away.
#'
#' No Wald statistic is computed for \eqn{\delta = 0}, which is the edge of
#' the parameter space, where a Wald interval does not apply. That condition is
#' judged by the distance and by the bound alone, and the test of the smaller
#' family with [boot_lrtest()] is the way to settle it.
#'
#' The anchored shape has no coefficient of its own and is judged by the
#' distances alone, as is any shape with a regression.
#'
#' The Wald statistic is a screening device: close to the stratum the
#' information is nearly singular and the standard error it uses is itself
#' unstable. `information` says when the fit has no covariance matrix, or one
#' that is not positive definite; no Wald statistic should be read then. A flagged stratum means
#' that the shapes listed in `confounds` are weakly determined, that their
#' standard errors should not be trusted, and that a smaller family, or a test
#' against it with [boot_lrtest()], is the natural next step.
#'
#' A stratum that is not flagged is not a statement that the fit is well
#' determined. The larger families have directions of nearly flat likelihood
#' away from the singular set, along which an estimate can run to very large
#' or very small values; `cond_number` and bounds on the shapes (see
#' [gkwq_control()]) are the tools for those.
#'
#' With a quantile link that does not involve the shapes (`"logit"` and the
#' other fixed links) the quantile coefficients are identified on every
#' stratum. Under the `"canonical"` link, on a stratum that confounds a shape
#' entering the link, the intercept of the quantile part is not identified,
#' and neither are the coefficients of the regressors it shares with the
#' confounded shapes.
#'
#' @param object A fit of class `"gkwqreg"`.
#' @param tol Distance below which an observation counts as on a stratum.
#' @param level Level of the Wald interval used for the shapes that are
#'   constant over the sample.
#'
#' @return An object of class `"gkwq_identifiability"`, a list with
#' \describe{
#'   \item{`strata`}{a data frame with one row per stratum: `stratum`, the
#'     shapes it `confounds`, the function `through` which they enter the law,
#'     the smallest and largest distance over the sample (`min_dist`,
#'     `max_dist`), the weighted share of observations within `tol`
#'     (`share_near`; rows with zero weight are left out of all three), the
#'     Wald statistic `z` (the one of largest absolute value among the
#'     conditions, `NA` when one of them has none) and the flag `near`.}
#'   \item{`near`}{`TRUE` when some stratum is flagged.}
#'   \item{`cond_number`}{condition number of the information matrix, as in
#'     [gkwqreg()].}
#'   \item{`information`}{`"ok"`; `"singular"` when the fit carries no
#'     covariance matrix; `"indefinite"` when the Hessian is not positive
#'     definite or an estimated coefficient has no variance.}
#'   \item{`family`, `anchor`, `tol`, `level`}{as supplied.}
#' }
#'
#' @seealso [boot_lrtest()] to test a family against a smaller one;
#'   [gkwq_control()] for bounds on a weakly determined shape.
#'
#' @examples
#' set.seed(1)
#' d <- data.frame(x = runif(300))
#' ## beta = 1 for every observation: alpha and lambda are confounded
#' d$y <- gkwdist::rekw(300, alpha = 2, beta = 1, lambda = exp(0.3 + d$x))
#' fit <- gkwqreg(y ~ x | 1 | 1, data = d, family = "ekw", anchor = "lambda")
#' identifiability_check(fit)
#' @export
identifiability_check <- function(object, tol = 0.1, level = 0.95) {
  if (!inherits(object, "gkwqreg")) {
    stop("`object` must be a fit of class \"gkwqreg\".", call. = FALSE)
  }
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("`tol` must be a single positive number.", call. = FALSE)
  }
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1) {
    stop("`level` must be a single number in (0, 1).", call. = FALSE)
  }
  crit <- stats::qnorm(1 - (1 - level) / 2)
  pv <- object$parameter_vectors
  set <- .gkwq_singular_set(object$family)

  rows <- lapply(set, function(s) {
    ## distance of each observation: the farthest of the conditions
    dm <- vapply(names(s$at), function(p) {
      .gkwq_stratum_dist(pv[[p]], s$at[[p]])
    }, numeric(length(pv[[1L]])))
    dm <- matrix(dm, ncol = length(s$at))
    d <- apply(dm, 1L, max)
    ## rows without weight are not part of the sample
    w <- object$weights %||% rep(1, length(d))
    ok <- is.finite(d) & w > 0
    ## Wald route: every condition on a constant shape whose interval holds it
    zs <- vapply(names(s$at), function(p) {
      .gkwq_stratum_wald(object, p, s$at[[p]])
    }, numeric(1L))
    ## a shape held by a bound on the side of the stratum cannot be told from it
    held <- vapply(names(s$at), function(p) {
      .gkwq_stratum_held(object, p, s$at[[p]])
    }, logical(1L))
    wald_near <- all(held | (is.finite(zs) & abs(zs) < crit))
    share <- if (any(ok)) .gkwq_wmean(d[ok] < tol, w[ok]) else NA_real_
    data.frame(
      stratum = paste(names(s$at), s$at, sep = " = ", collapse = ", "),
      confounds = paste(s$confounds, collapse = ", "),
      through = s$through,
      min_dist = if (any(ok)) min(d[ok]) else NA_real_,
      max_dist = if (any(ok)) max(d[ok]) else NA_real_,
      share_near = share,
      z = if (all(is.finite(zs))) zs[[which.max(abs(zs))]] else NA_real_,
      near = isTRUE(share == 1) || wald_near,
      stringsAsFactors = FALSE
    )
  })
  strata <- if (length(rows)) do.call(rbind, rows) else {
    data.frame(stratum = character(0), confounds = character(0),
               through = character(0), min_dist = numeric(0),
               max_dist = numeric(0), share_near = numeric(0),
               z = numeric(0), near = logical(0), stringsAsFactors = FALSE)
  }
  structure(list(
    strata = strata, near = any(strata$near),
    cond_number = object$cond_number,
    information = .gkwq_information_state(object),
    family = object$family, anchor = object$anchor, tol = tol, level = level
  ), class = "gkwq_identifiability")
}

#' @export
print.gkwq_identifiability <- function(x, digits = 3L, ...) {
  cat("Singular set of family ", dQuote(x$family, FALSE), " (anchor ",
      dQuote(x$anchor, FALSE), ")\n", sep = "")
  if (!nrow(x$strata)) {
    cat("  empty: the family is identified everywhere.\n")
  } else {
    tab <- x$strata
    num <- c("min_dist", "max_dist", "share_near", "z")
    tab[num] <- lapply(tab[num], function(v) format(signif(v, digits)))
    print(tab, row.names = FALSE)
    cat("Distances within ", format(x$tol), " count as near; Wald level ",
        format(x$level), ".\n", sep = "")
    for (i in which(x$strata$near)) {
      cat("Near ", x$strata$stratum[i], ": ", x$strata$confounds[i],
          " enter the law through ", x$strata$through[i], " there.\n", sep = "")
    }
  }
  if (identical(x$information, "indefinite")) {
    cat("The information matrix of the fit is not positive definite: the ",
        "Wald statistics are not reliable.\n", sep = "")
  }
  if (identical(x$information, "singular")) {
    cat("The fit has no covariance matrix: no Wald statistic is available.\n")
  }
  if (is.finite(x$cond_number %||% NA_real_)) {
    cat("Condition number of the information: ",
        format(signif(x$cond_number, digits)), "\n", sep = "")
  }
  invisible(x)
}

## Variables of the model that `newdata` must supply and does not. Those are
## the variables of the formula that were columns of the data of the fit; when
## that data can no longer be reached, every variable that is not a
## non-function object of the formula environment.
.gkwq_newdata_missing <- function(object, newdata) {
  fo <- object$formula
  env <- environment(fo)
  tt <- object$terms
  vars <- unique(c(
    all.vars(fo),
    tryCatch(if (inherits(tt, "terms")) all.vars(tt) else
      unlist(lapply(tt, all.vars)), error = function(e) character(0))
  ))
  vars <- setdiff(vars, ".")
  cols <- tryCatch(names(eval(object$call$data, env)), error = function(e) NULL)
  need <- if (length(cols)) {
    ## "." stands for every column of the data of the fit
    if ("." %in% all.vars(fo)) union(intersect(vars, cols), cols) else
      intersect(vars, cols)
  } else {
    vars[!vapply(vars, function(v) {
      exists(v, envir = env, inherits = TRUE) &&
        !is.function(get(v, envir = env, inherits = TRUE))
    }, logical(1L))]
  }
  setdiff(need, names(newdata))
}

## Groups for coverage_table(): a factor as it is, a numeric vector with more
## distinct values than `groups` cut at its quantiles.
.gkwq_cov_groups <- function(by, groups) {
  if (is.numeric(by) && length(unique(by[!is.na(by)])) > groups) {
    br <- unique(stats::quantile(by, seq(0, 1, length.out = groups + 1L),
                                 na.rm = TRUE, names = FALSE))
    if (length(br) < 2L) return(factor(rep("all", length(by))))
    return(cut(by, br, include.lowest = TRUE, dig.lab = 3L))
  }
  droplevels(as.factor(by))
}

#' Coverage of the fitted quantiles
#'
#' @description
#' Compares the nominal level of the fitted conditional quantiles with the
#' share of the responses that fall at or below them, over the sample and
#' within groups of a covariate. A fit defines a conditional law for every
#' observation, so the comparison is available at any level, not only at the
#' level of the fit.
#'
#' @details
#' The function works with the probability integral transform
#' \eqn{u_i = F(y_i \mid x_i)}{u_i = F(y_i | x_i)} of the fitted law: the
#' response is at or below the fitted \eqn{\tau}-quantile exactly when
#' \eqn{u_i \le \tau}{u_i <= tau}. Under a correctly specified model the
#' \eqn{u_i} are close to uniform, and the coverage at level \eqn{\tau} has
#' standard error about \eqn{\sqrt{\tau(1-\tau)/n}}{sqrt(tau (1 - tau) / n)},
#' which is the `se` reported; it ignores the estimation of the parameters, and
#' so overstates the sampling variation of the in-sample coverage. `z` is the
#' deviation from the nominal level in units of `se`, to be read as a guide
#' rather than as a test.
#'
#' Coverage within groups shows where a model fails: a law that is calibrated
#' over the whole sample can still place its lower quantiles too low for small
#' values of a covariate and too high for large ones.
#'
#' Case weights are read as replication counts, as in the likelihood:
#' the shares are weighted and `n` in the standard error is the sum of the
#' weights. Observations with zero weight are left out throughout, including
#' from the quantiles that cut a numeric `by`.
#'
#' @param object A fit of class `"gkwqreg"`.
#' @param taus Levels at which the coverage is computed.
#' @param by Optional grouping: a vector with one value per observation, or a
#'   one-sided formula or character string naming a variable of the model frame
#'   (of `newdata` when it is given). A numeric variable with more than `groups`
#'   distinct values is cut at its quantiles; observations with a missing value
#'   of `by` enter the whole sample only.
#' @param groups Number of groups for a numeric `by`.
#' @param newdata Optional data frame on which the coverage is computed instead
#'   of the estimation sample. It must hold the response and every variable
#'   that the model took from its data; nothing is taken from the workspace in
#'   their place. The response must lie in
#'   (0, 1); rows with a missing value are left out. Case weights are not used
#'   with `newdata`.
#'
#' @return An object of class `"gkwq_coverage"`, a list with
#' \describe{
#'   \item{`table`}{a data frame with columns `group`, `n` (rows), `tau`,
#'     `coverage`, `se` and `z`; the group `"(all)"` is the whole sample.}
#'   \item{`pit`}{the values \eqn{u_i}.}
#'   \item{`ks`}{the Kolmogorov--Smirnov distance between the \eqn{u_i} and
#'     the uniform law (unweighted, over the rows with positive weight).}
#'   \item{`taus`, `by`}{the levels and the label of the grouping.}
#'   \item{`n_dropped`}{the number of observations with positive weight and no
#'     finite \eqn{u_i}, left out.}
#' }
#'
#' @seealso [residuals.gkwqreg()] for quantile residuals, which carry the same
#'   information on the normal scale.
#'
#' @examples
#' set.seed(1)
#' d <- data.frame(x = runif(400))
#' d$y <- gkwdist::rkw(400, alpha = exp(0.2 + 0.8 * d$x), beta = 2)
#' fit <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta")
#' coverage_table(fit, by = ~ x)
#' @export
coverage_table <- function(object, taus = c(0.1, 0.25, 0.5, 0.75, 0.9),
                           by = NULL, groups = 3L, newdata = NULL) {
  if (!inherits(object, "gkwqreg")) {
    stop("`object` must be a fit of class \"gkwqreg\".", call. = FALSE)
  }
  if (!is.numeric(taus) || !length(taus) || anyNA(taus) ||
      any(taus <= 0 | taus >= 1)) {
    stop("`taus` must be numbers in (0, 1).", call. = FALSE)
  }
  if (!is.numeric(groups) || length(groups) != 1L || !is.finite(groups) ||
      groups < 1 || groups != round(groups)) {
    stop("`groups` must be a positive whole number.", call. = FALSE)
  }
  taus <- sort(unique(taus))

  ## response, weights and the data in which `by` is looked up
  if (is.null(newdata)) {
    y <- object$y
    if (is.null(y)) {
      stop("the response was not retained; refit with y = TRUE or supply ",
           "`newdata`.", call. = FALSE)
    }
    w <- object$weights
    data <- object$model
    u <- .gkwq_predict(object, type = "probability", at = y, elementwise = TRUE)
  } else {
    if (!is.data.frame(newdata)) {
      stop("`newdata` must be a data frame.", call. = FALSE)
    }
    fo <- object$formula
    miss <- .gkwq_newdata_missing(object, newdata)
    if (length(miss)) {
      stop("`newdata` lacks variable(s) of the model: ",
           paste(miss, collapse = ", "), ".", call. = FALSE)
    }
    y <- tryCatch(eval(fo[[2L]], newdata, environment(fo)),
                  error = function(e) NULL)
    if (is.null(y) || !is.numeric(y) || length(y) != nrow(newdata)) {
      stop("the response could not be evaluated in `newdata`.", call. = FALSE)
    }
    if (any(!is.na(y) & (!is.finite(y) | y <= 0 | y >= 1))) {
      stop("the response in `newdata` must lie in (0, 1).", call. = FALSE)
    }
    w <- NULL
    data <- newdata
    u <- predict(object, newdata = newdata, type = "probability", at = y,
                 elementwise = TRUE)
  }
  u <- as.numeric(u)
  n <- length(u)
  if (is.null(w)) w <- rep(1, n)

  ## grouping variable
  by_label <- NULL
  g <- NULL
  if (!is.null(by)) {
    if (inherits(by, "formula")) {
      if (length(by) != 2L || length(all.vars(by)) != 1L) {
        stop("`by` must be a one-sided formula with one variable.",
             call. = FALSE)
      }
      by_label <- deparse(by[[2L]])
      ## a variable of the data, not one of the workspace
      v <- all.vars(by)
      by <- if (!is.null(data) && v %in% names(data)) {
        tryCatch(eval(by[[2L]], data, environment(by)), error = function(e) NULL)
      }
    } else if (is.character(by) && length(by) == 1L) {
      ## a single string is always a name, also when there is one observation
      by_label <- by
      by <- if (!is.null(data) && by %in% names(data)) data[[by]] else NULL
    } else {
      by_label <- "by"
    }
    if (is.null(by) || length(by) != n) {
      stop("`by` could not be matched to the ", n, " observations.",
           call. = FALSE)
    }
    ## rows without weight take no part in forming the groups
    by[!(is.finite(w) & w > 0)] <- NA
    g <- .gkwq_cov_groups(by, as.integer(groups))
  }

  ## coverage of one set of rows at every level
  one <- function(idx, label) {
    idx <- idx[is.finite(u[idx]) & is.finite(w[idx]) & w[idx] > 0]
    sw <- sum(w[idx])
    ## weights are replication counts: the sample size is their sum
    neff <- sw
    cov <- vapply(taus, function(t) {
      if (length(idx)) sum(w[idx] * (u[idx] <= t)) / sw else NA_real_
    }, numeric(1L))
    se <- if (neff > 0) sqrt(taus * (1 - taus) / neff) else rep(NA_real_, length(taus))
    data.frame(group = label, n = length(idx), tau = taus, coverage = cov,
               se = se, z = (cov - taus) / se, stringsAsFactors = FALSE)
  }
  tab <- one(seq_len(n), "(all)")
  if (!is.null(g)) {
    ## labels distinct from each other and from that of the whole sample
    labs <- make.unique(c("(all)", levels(g)))[-1L]
    for (k in seq_along(labs)) {
      tab <- rbind(tab, one(which(g == levels(g)[k]), labs[k]))
    }
  }
  rownames(tab) <- NULL

  uf <- u[is.finite(u) & is.finite(w) & w > 0]
  ks <- if (length(uf)) {
    us <- sort(uf)
    m <- length(us)
    max(abs(seq_len(m) / m - us), abs(us - (seq_len(m) - 1) / m))
  } else {
    NA_real_
  }
  structure(list(table = tab, pit = u, ks = ks, taus = taus, by = by_label,
                 n_dropped = sum(!is.finite(u) & is.finite(w) & w > 0)),
            class = "gkwq_coverage")
}

#' @export
print.gkwq_coverage <- function(x, digits = 3L, ...) {
  cat("Coverage of the fitted quantiles",
      if (!is.null(x$by)) paste0(", by ", x$by), "\n", sep = "")
  tab <- x$table
  ## one row per group, one column per level
  grp <- unique(tab$group)
  m <- t(vapply(grp, function(gr) tab$coverage[tab$group == gr],
                numeric(length(x$taus))))
  m <- matrix(m, nrow = length(grp),
              dimnames = list(grp, paste0("tau=", .gkwq_tau_label(x$taus))))
  out <- data.frame(n = tab$n[match(grp, tab$group)], round(m, digits),
                    check.names = FALSE)
  print(out)
  zmax <- suppressWarnings(max(abs(tab$z), na.rm = TRUE))
  if (is.finite(zmax)) {
    cat("Largest deviation from the nominal level: ",
        format(signif(zmax, digits)), " standard errors.\n", sep = "")
  }
  cat("Kolmogorov-Smirnov distance of the PIT from uniform: ",
      format(signif(x$ks, digits)), "\n", sep = "")
  if (isTRUE(x$n_dropped > 0)) {
    cat(x$n_dropped, " observation(s) without a finite PIT were left out.\n",
        sep = "")
  }
  invisible(x)
}
