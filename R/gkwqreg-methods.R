## ---------------------------------------------------------------------------
## S3 surface for class "gkwqreg".
##
## The class deliberately does NOT inherit from "gkwreg". Inheritance would make
## every missing method silently dispatch mean semantics on a quantile object,
## and the most dangerous case is fitted(): here it returns conditional
## quantiles, there conditional means. A missing method must error, not guess.
## ---------------------------------------------------------------------------

#' Extractor methods for a quantile regression fit
#'
#' The standard model accessors, adapted to a model whose coefficients are split
#' across several parts. `coef()`, `terms()` and `model.matrix()` therefore take
#' a `part` argument; the rest behave as their generics lead one to expect.
#'
#' @details
#' A `"gkwqreg"` object carries one linear predictor per modeled parameter. The
#' first part is always `mu`, the conditional \eqn{\tau}-quantile; the remaining
#' parts are the family's free parameters with the anchored one removed, as
#' reported by [gkwq_parts()]. Coefficients are stored in a single stacked
#' vector whose names have the form `"part:term"`, so `coef(object)` returns
#' everything at once and `coef(object, part = "mu")` returns just the quantile
#' block with its bare term names.
#'
#' `logLik()`, `AIC()` and `BIC()` describe the model at **one** quantile level.
#' They are comparable across families, anchors and covariate sets fitted at the
#' same `tau`, and are not comparable across levels: different levels answer
#' different questions of the same data and their likelihoods are not on a
#' common scale.
#'
#' `family()` returns a small description object rather than a
#' [stats::family()] object, because a Generalized Kumaraswamy quantile model has
#' no single variance function or canonical link to report. It records the
#' family, the anchor, the quantile level, the part names and the link used by
#' each part, and prints them compactly.
#'
#' Some accessors depend on what the fit was asked to retain.
#' `model.frame()` requires `model = TRUE` (the default) and errors otherwise;
#' `model.matrix()` uses the stored design matrices when the fit was made with
#' `x = TRUE`, and otherwise rebuilds them from the model frame, so it needs one
#' or the other. Each error message names the argument to set on the refit.
#'
#' @section What `update()` does and does not carry over:
#' `update()` modifies the recorded call and re-evaluates it, so any argument of
#' [gkwqreg()] can be replaced by name -- `tau`, `family`, `anchor`, `data`,
#' `control` and so on. Changing `tau` refits at the new level, which is a
#' different model and not the same thing as reading another level off the
#' present fit; see [predict.gkwqreg()] for that distinction. Changing `family`
#' or `anchor` may change the number of formula parts the model expects, in
#' which case the formula must be updated in the same call.
#'
#' @param object,x,formula A `"gkwqreg"` fit, as returned by [gkwqreg()]. The
#'   three names correspond to the argument names of the respective generics.
#' @param part Which model part to extract, named as in [gkwq_parts()]:
#'   `"mu"` for the conditional quantile, then the family's remaining
#'   parameters. Partial matching applies. `coef()` accepts a vector of parts
#'   and returns a named list in that case, and `part = NULL` (its default)
#'   returns the whole stacked coefficient vector. `terms()` and
#'   `model.matrix()` take exactly one part and default to `"mu"`.
#' @param k The penalty per parameter in `AIC()`. The default `k = 2` gives the
#'   usual Akaike criterion. `k = log(nobs(object))` reproduces `BIC()` for an
#'   unweighted fit; with prior weights the BIC penalty uses the effective
#'   sample size `sum(w)` rather than the row count, because the weights
#'   multiply the log-density and a weighted fit carries that much evidence.
#' @param level Confidence level stored on the `summary()` object for a caller
#'   that wants it. The printed table reports estimates, standard errors and
#'   p-values rather than an interval, so changing `level` does not change what
#'   `print()` shows; use [confint.gkwqreg()] for an interval at a chosen level.
#' @param vcov_type Which covariance estimator `summary()` should use for its
#'   standard errors, one of `"observed"`, its synonym `"expected"`, or `"sandwich"`; see
#'   [vcov.gkwqreg()]. `NULL`, the default, uses the type recorded in the fit's
#'   control object. If the requested type cannot be computed, `summary()` falls
#'   back to the stored matrix rather than failing.
#' @param formula. A formula update specification for `update()`, in the sense
#'   of [stats::update.formula()], applied to the multi-part model formula.
#' @param evaluate If `TRUE` (the default) `update()` evaluates the modified
#'   call and returns the new fit; if `FALSE` it returns the unevaluated call,
#'   which is useful for inspection or for deferred evaluation.
#' @param ... For `AIC()` and `BIC()`, further fits at the same quantile level.
#'   For `update()`, further named arguments replacing those of the
#'   original call; `NULL` restores a default. Their values are stored in the new
#'   call. `subset`, `weights` and `offset` are read in `data` first, and are
#'   stored as expressions when they name its columns; one that also uses local
#'   objects is stored as a one-sided formula that carries them. Unused by the
#'   other methods.
#'
#' @return
#' * `coef()`: a named numeric vector. The whole stacked vector, with names
#'   `"part:term"`, when `part` is `NULL`; a single part's coefficients, with
#'   bare term names, when one part is given; a named list of such vectors when
#'   several are given.
#' * `logLik()`: an object of class `"logLik"` with attributes `df`
#'   (the number of estimated coefficients) and `nobs`. Under prior weights the
#'   `nobs` attribute holds the effective sample size `sum(w)` -- the same
#'   adjustment described for the `k` argument's BIC penalty -- so it can
#'   differ from `nobs(object)`, which always counts rows.
#' * `nobs()`: a single integer, the number of observations used in the fit.
#' * `AIC()`, `BIC()`: a single number; with several fits, a data frame with one
#'   row per fit, as in [stats::AIC()]. Fits at different quantile levels are an
#'   error when the first one is a `"gkwqreg"` fit.
#' * `family()`: an object of class `"gkwq_family"`, a list with components
#'   `family`, `anchor`, `tau`, `parts` and `link`, with a `print` method.
#' * `formula()`: the multi-part model formula as supplied.
#' * `terms()`: the `"terms"` object of one part. That of the quantile part
#'   includes the response.
#' * `model.frame()`: the stored model frame.
#' * `model.matrix()`: the design matrix of one part, with an `"assign"`
#'   attribute and contrasts as recorded at fit time.
#' * `getCall()`: the matched call that produced the fit.
#' * `update()`: a new `"gkwqreg"` fit, or the unevaluated call when
#'   `evaluate = FALSE`.
#' * `summary()`: an object of class `"summary.gkwqreg"` carrying the
#'   coefficient table, the fit statistics, the pinball loss, the pseudo-R1, the
#'   empirical coverage, the information condition number, a
#'   `parameter_summary` component (a named numeric vector with the mean of
#'   each column of `fitted(object, type = "parameter")`) and `near_singular`,
#'   the strata of the singular set of the family that the fit is close to
#'   (see [identifiability_check()]), with a `print` method.
#'
#' @seealso [gkwqreg()] for the model, [gkwq_parts()] for the part contract,
#'   [vcov.gkwqreg()], [confint.gkwqreg()], [fitted.gkwqreg()].
#'
#' @rdname gkwqreg-extractors
#' @examples
#' set.seed(2024)
#' n   <- 300
#' x1  <- runif(n, -2, 2)
#' x2  <- rbinom(n, 1, 0.5)
#' mu  <- plogis(0.3 + 0.9 * x1 - 0.5 * x2)
#' bt  <- log1p(-0.5) / log1p(-mu^2)
#' y   <- gkwq_quantile(runif(n), alpha = 2, beta = bt)
#' dat <- data.frame(y = y, x1 = x1, x2 = factor(x2))
#'
#' fit <- gkwqreg(y ~ x1 + x2 | x1, data = dat, tau = 0.5, family = "kw")
#'
#' ## -- coefficients, whole and by part -------------------------------------
#' round(coef(fit), 4)                 # names are "part:term"
#' round(coef(fit, part = "mu"), 4)    # just the conditional-median equation
#' names(coef(fit, part = c("mu", "alpha")))
#'
#' ## -- what the model is -----------------------------------------------------
#' family(fit)
#' gkwq_parts("kw")                    # the part contract this fit obeys
#' formula(fit)
#'
#' ## -- fit statistics, all at this one quantile level ----------------------
#' c(logLik = as.numeric(logLik(fit)), df = attr(logLik(fit), "df"),
#'   n = nobs(fit), AIC = AIC(fit), BIC = BIC(fit))
#' all.equal(AIC(fit, k = log(nobs(fit))), BIC(fit))   # TRUE
#'
#' ## -- design matrices differ by part --------------------------------------
#' fitx <- gkwqreg(y ~ x1 + x2 | x1, data = dat, tau = 0.5, family = "kw",
#'                 x = TRUE)
#' colnames(model.matrix(fitx, part = "mu"))       # intercept, x1, x21
#' colnames(model.matrix(fitx, part = "alpha"))    # intercept, x1
#' ## This is why sandwich::vcovHC() cannot work here: there is no single
#' ## design matrix whose columns match the score matrix.
#'
#' ## -- summary, with a covariance estimator of your choosing ---------------
#' summary(fit, vcov_type = "sandwich")
#'
#' ## -- update() re-evaluates the call --------------------------------------
#' getCall(fit)
#' update(fit, . ~ x1 | x1, evaluate = FALSE)      # inspect before running
#' fit_simpler <- update(fit, . ~ x1 | x1)
#' c(full = AIC(fit), simpler = AIC(fit_simpler))
#' @export
coef.gkwqreg <- function(object, part = NULL, ...) {
  if (is.null(part)) return(object$coefficients)
  part <- match.arg(part, object$parts, several.ok = TRUE)
  if (length(part) == 1L) object$coef_list[[part]] else object$coef_list[part]
}

#' Covariance matrix of a quantile regression fit
#'
#' Returns the estimated covariance matrix of the full stacked coefficient
#' vector -- the quantile part and every nuisance part together -- either from
#' the observed information alone or in sandwich form.
#'
#' @details
#' All three types are built from the same observed information matrix
#' \deqn{\hat{H} \;=\; \left. \frac{\partial^2 \, (-\ell)}
#'   {\partial\theta \, \partial\theta^{\top}} \right|_{\theta = \hat\theta},}
#' evaluated by [stats::optimHess()] applied to the exact automatic-
#' differentiation gradient supplied by `TMB` and stored in the fit at
#' estimation time. Two routes that look shorter are deliberately not taken.
#' The Hessian is never read off `obj$he()`, which would require second-order
#' differentiation through the incomplete-beta atomic; and it is never obtained
#' from the naive \eqn{J^{\top} H J} transformation of the unreparametrized
#' Hessian, which omits the curvature term
#' \eqn{\sum_k g_k \, \nabla^2 \theta_k} and is simply wrong once the parameters
#' vary with covariates.
#'
#' @section The three types:
#'
#' | `type` | Estimator | Appropriate when |
#' | :----- | :-------- | :--------------- |
#' | `"observed"` (default) | \eqn{\hat{H}^{-1}} | the family is taken to be correctly specified |
#' | `"expected"` | \eqn{\hat{H}^{-1}}, identical to the above | a synonym, accepted for interface compatibility |
#' | `"sandwich"` | \eqn{\hat{H}^{-1} \left(\sum_i s_i s_i^{\top}\right) \hat{H}^{-1}} | the conditional distribution may be misspecified |
#'
#' `"observed"` and `"expected"` return **the same matrix**, the inverse of the
#' observed information. Nothing here evaluates a Fisher information by
#' expectation: `"expected"` is accepted so that code written for other
#' regression classes runs unchanged, and `summary()` labels the result
#' `"observed"` under either name.
#'
#' The sandwich form replaces the middle of the expression by the empirical
#' outer product of the per-observation scores \eqn{s_i} returned by
#' [estfun.gkwqreg()]. It is consistent for the covariance of the maximum
#' likelihood estimator when the family is wrong but the quantile equation is
#' right, at the cost of a noisier estimate in small samples. A large gap
#' between the two is itself informative: under correct specification the
#' information equality makes them agree up to sampling error, so a systematic
#' discrepancy is evidence against the family.
#'
#' With prior weights the score \eqn{s_i} includes \eqn{w_i} and each row is one
#' unit, so the sandwich form suits sampling weights and not replication
#' counts; see the section *Weights* of [gkwqreg()].
#'
#' @section Why the whole matrix matters:
#' The conditional quantile is **not** orthogonal to the remaining parameters in
#' the Cox-Reid sense. The information matrix has non-negligible off-diagonal
#' blocks linking \eqn{\beta_\mu} to the nuisance coefficients, so uncertainty in
#' the shape parameters propagates into the quantile coefficients and vice
#' versa. Two consequences follow. Any linear or non-linear function that mixes
#' parts -- a contrast, a marginal effect, a predicted quantile -- must be given
#' the full matrix, not a per-part block. And per-part standard errors reported
#' in isolation understate what is actually known jointly; use
#' [confint.gkwqreg()] with `method = "profile"` or `"boot"` when the Wald
#' approximation is doing too much work.
#'
#' @param object A `"gkwqreg"` fit, as returned by [gkwqreg()].
#' @param type Which covariance estimator to return: `"observed"`, `"expected"`
#'   or `"sandwich"`; see the table. Partial matching applies. `NULL`, the
#'   default, is the `vcov_type` set through [gkwq_control()] in the fit, which
#'   is `"observed"` unless changed. All three require that the fit carried out the
#'   Hessian computation, that is, `control = gkwq_control(hessian = TRUE)`,
#'   which is the default; otherwise the function errors with instructions to
#'   refit. Coefficients on a bound set through
#'   [gkwq_control()] are held fixed: their rows and columns are `NA`, and the
#'   rest is the covariance of the other coefficients given the bound; drop
#'   those rows and columns before passing the matrix to a Wald routine.
#' @param ... Currently unused; present for consistency with the generic.
#'
#' @return A symmetric numeric matrix of dimension `p` by `p`, where
#'   `p = object$npar` is the total number of estimated coefficients across all
#'   parts. Both dimnames are `names(coef(object))`, whose entries have the form
#'   `"part:term"` -- `"mu:(Intercept)"`, `"mu:x1"`, `"alpha:x1"` and so on --
#'   so blocks can be extracted by `grep()` on the part prefix.
#'
#' @seealso [estfun.gkwqreg()] and [bread.gkwqreg()] for the ingredients of the
#'   sandwich and for interoperability with the \pkg{sandwich} package,
#'   [confint.gkwqreg()] for intervals that do not rely on the Wald
#'   approximation, [summary.gkwqreg()] which uses this to build its coefficient
#'   table.
#'
#' @examples
#' set.seed(2024)
#' n   <- 300
#' x1  <- runif(n, -2, 2)
#' x2  <- rbinom(n, 1, 0.5)
#' mu  <- plogis(0.3 + 0.9 * x1 - 0.5 * x2)
#' bt  <- log1p(-0.5) / log1p(-mu^2)
#' y   <- gkwq_quantile(runif(n), alpha = 2, beta = bt)
#' dat <- data.frame(y = y, x1 = x1, x2 = factor(x2))
#'
#' fit <- gkwqreg(y ~ x1 + x2 | x1, data = dat, tau = 0.5, family = "kw")
#'
#' V <- vcov(fit)
#' dim(V)                                   # 5 x 5: three mu, two alpha
#' rownames(V)                              # "mu:(Intercept)" ... "alpha:x1"
#' identical(V, vcov(fit, type = "observed"))   # TRUE: the default of gkwq_control()
#'
#' ## -- the quantile block is NOT orthogonal to the nuisance block ----------
#' round(cov2cor(V), 3)
#' ## cor(mu:(Intercept), alpha:(Intercept)) = 0.319 and
#' ## cor(mu:x1, alpha:x1) = 0.468.  Uncertainty about the shape parameter is
#' ## not separable from uncertainty about the median; this is why anything
#' ## mixing parts must be handed the whole matrix.
#'
#' ## -- model-based versus sandwich standard errors -------------------------
#' Vs <- vcov(fit, type = "sandwich")
#' round(cbind(model = sqrt(diag(V)), sandwich = sqrt(diag(Vs)),
#'             ratio = sqrt(diag(Vs) / diag(V))), 4)
#' ## Ratios between 0.91 and 1.11 here.  The family is correctly specified in
#' ## this simulation, so the information equality holds and the two agree up
#' ## to sampling error, exactly as it should.
#'
#' ## -- a Wald table built by hand from whichever matrix you trust ----------
#' est <- coef(fit); se <- sqrt(diag(Vs))
#' round(cbind(Estimate = est, `Std. Error` = se, z = est / se,
#'             `Pr(>|z|)` = 2 * pnorm(-abs(est / se))), 4)
#' @export
vcov.gkwqreg <- function(object, type = NULL, ...) {
  type <- match.arg(type %||% object$control$vcov_type,
                    c("observed", "expected", "sandwich"))
  if (type != "sandwich") {
    if (is.null(object$vcov)) {
      stop("no covariance matrix available; refit with control = gkwq_control(hessian = TRUE).",
           call. = FALSE)
    }
    return(.gkwq_na_bound(object$vcov, object$at_bound))
  }
  bread <- object$vcov
  if (is.null(bread)) {
    stop("the sandwich estimator needs the observed information; refit with hessian = TRUE.",
         call. = FALSE)
  }
  S <- estfun.gkwqreg(object)
  meat <- crossprod(S)
  out <- bread %*% meat %*% bread
  dimnames(out) <- dimnames(bread)
  .gkwq_na_bound(out, object$at_bound)
}

## Standard errors from the covariance type chosen for the fit. NA where the
## variance is not positive or there is no covariance matrix.
.gkwq_se <- function(object) {
  V <- tryCatch(vcov(object), error = function(e) NULL)
  if (is.null(V)) return(object$se)
  d <- diag(V)
  s <- stats::setNames(rep(NA_real_, length(d)), names(object$coefficients))
  pos <- is.finite(d) & d > 0
  s[pos] <- sqrt(d[pos])
  s
}

## A coefficient on a bound has no sampling variance to report: its rows and
## columns are NA, so that no Wald table reads a zero variance as certainty.
.gkwq_na_bound <- function(V, at_bound) {
  if (length(at_bound)) {
    V[at_bound, ] <- NA_real_
    V[, at_bound] <- NA_real_
  }
  V
}

#' Per-observation score contributions
#'
#' Returns the empirical estimating functions of the fit: the gradient of each
#' observation's log-likelihood contribution with respect to the full stacked
#' coefficient vector. This is the "meat" of the sandwich covariance, and
#' supplying it in the conventional shape is what makes `sandwich::sandwich()`,
#' `sandwich::vcovCL()` and `lmtest::coeftest()` work on `"gkwqreg"` fits with no
#' further glue.
#'
#' @details
#' The `i`th row is
#' \deqn{s_i(\hat\theta) \;=\; \left. \frac{\partial \, \log f(y_i \mid x_i;
#'   \theta)}{\partial \theta} \right|_{\theta = \hat\theta},}
#' obtained by applying [numDeriv::jacobian()] to the vector of per-observation
#' log-likelihood contributions that the `TMB` object reports. Numerical
#' differentiation of the reported likelihood is used rather than a second
#' automatic-differentiation pass because the tape returns the summed objective;
#' the per-observation decomposition lives in the report, not on the tape.
#'
#' At the maximum the column sums are zero up to optimizer and differentiation
#' tolerance, which is a useful convergence check in its own right: column sums
#' that are not small say the reported optimum is not a stationary point.
#'
#' The computation goes through the fit's `TMB` object, held in `object$obj`. If
#' that component is absent -- it is dropped by anything that strips the fit down
#' for storage -- the function stops with a message asking for a refit in the
#' current session, rather than returning numbers it cannot stand behind.
#'
#' @section What does not work:
#' `sandwich::vcovHC()` is **not** supported and will error with "cannot match
#' dimension of model.matrix and estfun to obtain working residuals". It needs
#' working residuals and a single design matrix whose columns line up
#' one-for-one with the scores. This is a multi-part model with one design
#' matrix *per part*, so
#' `model.matrix()` returns the `mu` block while `estfun()` spans every
#' coefficient of every part, and the two cannot be made to line up. There is no
#' sensible thing for a heteroskedasticity-consistent correction to do here.
#' Use `vcov(object, type = "sandwich")`, which is the same estimator computed
#' correctly, or `sandwich::vcovCL()` for clustered data.
#'
#' @param x A `"gkwqreg"` fit, as returned by [gkwqreg()], still carrying its
#'   `TMB` object in `x$obj`.
#' @param ... Currently unused.
#'
#' @return A numeric matrix with `nobs(x)` rows and `length(coef(x))` columns,
#'   the columns named as `names(coef(x))` (`"part:term"`). Row `i` holds the
#'   score contribution of observation `i`.
#'
#' @seealso [bread.gkwqreg()] for the other half of the sandwich,
#'   [vcov.gkwqreg()] for the assembled estimator.
#'
#' @examples
#' set.seed(2024)
#' n   <- 300
#' x1  <- runif(n, -2, 2)
#' x2  <- rbinom(n, 1, 0.5)
#' mu  <- plogis(0.3 + 0.9 * x1 - 0.5 * x2)
#' bt  <- log1p(-0.5) / log1p(-mu^2)
#' y   <- gkwq_quantile(runif(n), alpha = 2, beta = bt)
#' dat <- data.frame(y = y, x1 = x1, x2 = factor(x2))
#'
#' fit <- gkwqreg(y ~ x1 + x2 | x1, data = dat, tau = 0.5, family = "kw")
#'
#' S <- estfun.gkwqreg(fit)
#' dim(S)                          # 300 x 5: one row per observation
#' round(colSums(S), 6)            # close to zero: a stationary point
#'
#' ## -- the sandwich, assembled by hand -------------------------------------
#' B <- bread.gkwqreg(fit)                       # n * H^{-1}
#' Vs <- B %*% crossprod(S) %*% B / nobs(fit)^2
#' all.equal(Vs, vcov(fit, type = "sandwich"), check.attributes = FALSE)
#' ## TRUE.  vcov(type = "sandwich") is exactly H^{-1} (sum s_i s_i') H^{-1},
#' ## and is also what sandwich::sandwich() returns for this class.
#'
#' ## -- the scores carry the clustering information -------------------------
#' grp <- rep(1:30, each = 10)
#' M   <- crossprod(rowsum(S, grp))              # clustered meat
#' Vcl <- (B %*% M %*% B) / nobs(fit)^2
#' round(sqrt(diag(Vcl)), 4)
#' ## The same construction sandwich::vcovCL() performs; shown here so the
#' ## estimator is legible without taking a dependency on that package.
#' @export
estfun.gkwqreg <- function(x, ...) {
  obj <- x$obj
  if (is.null(obj)) {
    stop("the fitted object does not carry its TMB object; refit in this session.",
         call. = FALSE)
  }
  ## differentiate in the orthogonal basis of the designs: the numerical steps
  ## are then right whatever the units and the origin of the covariates
  bs <- .gkwq_fit_basis(x)
  f <- function(u) as.numeric(obj$report(as.numeric(bs$T %*% u))$loglik_i)
  S <- numDeriv::jacobian(f, as.numeric(bs$Ti %*% x$coefficients)) %*% bs$Ti
  colnames(S) <- names(x$coefficients)
  S
}

#' Bread matrix for the sandwich covariance
#'
#' Returns the inverse observed information scaled by the sample size, in the
#' normalization the \pkg{sandwich} package expects. Together with
#' [estfun.gkwqreg()] this makes `sandwich::sandwich()`, `sandwich::vcovCL()` and
#' `lmtest::coeftest()` work on `"gkwqreg"` fits without any further glue.
#'
#' @details
#' The value is
#' \deqn{\widehat{\mathrm{bread}} \;=\; n \, \hat{H}^{-1}
#'   \;=\; \left(\frac{1}{n}\hat{H}\right)^{-1},}
#' where \eqn{\hat{H}} is the observed information matrix at the fitted
#' coefficients -- see [vcov.gkwqreg()] for its exact definition and how it is
#' computed. The expression above is the inverse of the *average* observed
#' information, which is the quantity that converges to a fixed matrix as
#' \eqn{n} grows. That normalization is what lets
#' \pkg{sandwich} assemble
#' \eqn{\widehat{\mathrm{bread}} \, \widehat{\mathrm{meat}} \,
#' \widehat{\mathrm{bread}} / n} and recover the same estimator as
#' `vcov(object, type = "sandwich")`.
#'
#' `sandwich::vcovHC()` is not supported for this class; see
#' [estfun.gkwqreg()] for why.
#'
#' @param x A `"gkwqreg"` fit that carries an observed information matrix, that
#'   is, one fitted with `gkwq_control(hessian = TRUE)` (the default). Otherwise
#'   the function errors.
#' @param ... Currently unused.
#'
#' @return A symmetric numeric matrix of dimension `p` by `p`, where
#'   `p = length(coef(x))`, with dimnames inherited from `vcov(x)`.
#'
#' @seealso [estfun.gkwqreg()], [vcov.gkwqreg()].
#'
#' @examples
#' set.seed(2024)
#' n   <- 300
#' x1  <- runif(n, -2, 2)
#' mu  <- plogis(0.3 + 0.9 * x1)
#' bt  <- log1p(-0.5) / log1p(-mu^2)
#' y   <- gkwq_quantile(runif(n), alpha = 2, beta = bt)
#' dat <- data.frame(y = y, x1 = x1)
#'
#' fit <- gkwqreg(y ~ x1, data = dat, tau = 0.5, family = "kw")
#'
#' B <- bread.gkwqreg(fit)
#' all.equal(B / nobs(fit), vcov(fit), check.attributes = FALSE)   # TRUE
#'
#' ## The bread alone gives the model-based standard errors back:
#' round(sqrt(diag(B / nobs(fit))), 4)
#' round(sqrt(diag(vcov(fit))), 4)
#' @export
bread.gkwqreg <- function(x, ...) {
  if (is.null(x$vcov)) stop("no observed information available.", call. = FALSE)
  if (length(x$at_bound)) {
    warning("coefficient(s) on a bound (", paste(x$at_bound, collapse = ", "),
            ") are held fixed: their rows of the bread are zero, and a ",
            "covariance built from it reports a zero variance for them. ",
            "vcov(type = \"sandwich\") marks them NA.", call. = FALSE)
  }
  x$vcov * x$nobs
}

#' @rdname gkwqreg-extractors
#' @export
logLik.gkwqreg <- function(object, ...) {
  ## The `nobs` attribute of a logLik exists so that BIC.default can build the
  ## right penalty, and for a frequency-weighted likelihood that is sum(w).
  ## nobs() itself keeps counting rows, because that is what sizes the
  ## residuals, the scores and a simulated sample.
  structure(object$loglik, df = object$npar,
            nobs = object$nobs_eff %||% object$nobs, class = "logLik")
}

#' @rdname gkwqreg-extractors
#' @export
nobs.gkwqreg <- function(object, ...) object$nobs

#' @rdname gkwqreg-extractors
#' @export
AIC.gkwqreg <- function(object, ..., k = 2) {
  if (...length()) {
    .gkwq_check_levels(object, ...)
    return(NextMethod())
  }
  -2 * object$loglik + k * object$npar
}

#' @rdname gkwqreg-extractors
#' @export
BIC.gkwqreg <- function(object, ...) {
  if (...length()) {
    .gkwq_check_levels(object, ...)
    return(NextMethod())
  }
  object$bic
}

## Likelihoods at different quantile levels are not on a common scale.
.gkwq_check_levels <- function(...) {
  taus <- unlist(lapply(list(...), function(m) {
    if (inherits(m, "gkwqreg")) m$tau
  }))
  if (diff(range(taus)) > 1e-12) {
    stop("the fits are at different quantile levels, so their likelihoods ",
         "cannot be compared.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Fitted conditional quantiles
#'
#' **Returns the fitted conditional \eqn{\tau}-quantile, not the conditional
#' mean.** This is the single most consequential difference between a
#' `"gkwqreg"` object and the mean-parametrized `gkwreg` fits it otherwise
#' resembles, and the class deliberately does not inherit from that one so that
#' the confusion cannot happen by silent dispatch.
#'
#' @details
#' The default value is
#' \deqn{\hat{y}_i \;=\; \widehat{Q}(\tau \mid x_i) \;=\; \hat\mu_\tau(x_i),}
#' the fitted \eqn{\tau}-quantile for observation \eqn{i}, taken straight from
#' the quantile part of the linear predictor through its inverse link. It is not
#' a prediction of \eqn{y_i} in the least-squares sense and should not be
#' averaged, differenced against \eqn{y_i}, or fed to a residual routine that
#' assumes a mean. Use [residuals.gkwqreg()] for residuals defined on the right
#' scale.
#'
#' The operational meaning is a coverage statement: a fraction \eqn{\tau} of the
#' observations should fall at or below their own fitted value. That check is
#' one line and worth running, and `summary()` reports it as the empirical
#' coverage. A conditional mean satisfies no such property, which is what the
#' examples make concrete.
#'
#' @section Values of `type`:
#'
#' | `type` | What is returned | Shape |
#' | :----- | :--------------- | :---- |
#' | `"quantile"` (default) | the fitted conditional tau-quantile | numeric vector of length `nobs(object)` |
#' | `"mean"` | the conditional mean by 64-node Gauss-Legendre quadrature of the fitted quantile function | numeric vector of length `nobs(object)` |
#' | `"parameter"` | the reconstructed distribution parameters, one row per observation | data frame with columns `alpha`, `beta`, `gamma`, `delta`, `lambda` |
#'
#' `type = "mean"` exists so that a quantile fit can be placed beside a
#' mean-parametrized one, and so that a mean-based diagnostic borrowed from
#' elsewhere can be reproduced deliberately rather than by accident. It is never
#' the default, and it is never what the model was estimated to get right.
#'
#' `type = "parameter"` returns the fitted conditional law itself. For each row
#' the anchored parameter has been solved so that the distribution has
#' \eqn{\hat\mu_\tau(x_i)} as its exact \eqn{\tau}-quantile, so these values can
#' be handed directly to the `gkwdist` density, distribution and random-number
#' functions.
#'
#' @param object A `"gkwqreg"` fit, as returned by [gkwqreg()].
#' @param type Which fitted quantity to return; see the table below. Partial
#'   matching applies.
#' @param ... Currently unused; present for consistency with the generic.
#'
#' @return For `type = "quantile"` and `type = "mean"`, a numeric vector of
#'   length `nobs(object)`, aligned with the rows retained after `na.action`;
#'   with [stats::na.exclude()], the rows left out come back as `NA`, as in
#'   `residuals()` and `predict()`.
#'   For `type = "parameter"`, a data frame with `nobs(object)` rows and the
#'   five columns `alpha`, `beta`, `gamma`, `delta`, `lambda` in `gkwdist`
#'   order.
#'
#' @seealso [predict.gkwqreg()] for the same quantities at new covariate values
#'   and for further quantile levels, [residuals.gkwqreg()] for quantile
#'   residuals, [gkwqreg()] for the model.
#'
#' @examples
#' set.seed(2024)
#' n   <- 300
#' x1  <- runif(n, -2, 2)
#' x2  <- rbinom(n, 1, 0.5)
#' mu  <- plogis(0.3 + 0.9 * x1 - 0.5 * x2)
#' bt  <- log1p(-0.5) / log1p(-mu^2)
#' y   <- gkwq_quantile(runif(n), alpha = 2, beta = bt)
#' dat <- data.frame(y = y, x1 = x1, x2 = factor(x2))
#'
#' ## Fit the ninth decile, where quantile and mean are far apart.
#' fit90 <- gkwqreg(y ~ x1 + x2 | x1, data = dat, tau = 0.9, family = "kw")
#'
#' ## -- what fitted() actually promises -------------------------------------
#' mean(dat$y <= fitted(fit90))                  # 0.8900, target tau = 0.9
#' mean(dat$y <= fitted(fit90, type = "mean"))   # 0.5067
#' ## Ninety percent of the sample lies below its own fitted value, as a 0.9
#' ## quantile must. The conditional mean covers only about half. Reading
#' ## fitted() as a mean would misstate the estimand by four deciles here.
#'
#' mean(fitted(fit90))                # 0.6991
#' mean(fitted(fit90, "mean"))        # 0.4736
#'
#' ## -- the fitted conditional distribution ---------------------------------
#' pv <- fitted(fit90, type = "parameter")
#' head(pv, 3)
#' ## Each row is a Kumaraswamy law (gamma = 1, delta = 0, lambda = 1) whose
#' ## 0.9-quantile is exactly the corresponding fitted value:
#' all.equal(gkwq_quantile(0.9, pv$alpha, pv$beta, pv$gamma, pv$delta,
#'                         pv$lambda),
#'           fitted(fit90))
#' ## TRUE. beta varies across rows because it is the anchor: it is recomputed
#' ## from the fitted quantile rather than estimated.
#' @export
fitted.gkwqreg <- function(object, type = c("quantile", "mean", "parameter"),
                           ...) {
  type <- match.arg(type)
  .gkwq_pad(object, switch(type,
    quantile = object$fitted.values,
    mean = .gkwq_moment(.gkwq_shapes(object), order = 1L),
    parameter = object$parameter_vectors
  ))
}

#' @rdname gkwqreg-extractors
#' @export
family.gkwqreg <- function(object, ...) {
  structure(list(family = object$family, anchor = object$anchor,
                 tau = object$tau, parts = object$parts,
                 link = object$link),
            class = "gkwq_family")
}

#' @export
print.gkwq_family <- function(x, ...) {
  cat(sprintf("Generalized Kumaraswamy quantile family\n  family %s | tau %s | anchor %s\n  parts  %s\n",
              x$family, format(x$tau), x$anchor, paste(x$parts, collapse = " | ")))
  invisible(x)
}

#' @rdname gkwqreg-extractors
#' @export
formula.gkwqreg <- function(x, ...) x$formula

#' @rdname gkwqreg-extractors
#' @export
terms.gkwqreg <- function(x, part = "mu", ...) {
  part <- match.arg(part, x$parts)
  x$terms[[part]]
}

#' @rdname gkwqreg-extractors
#' @export
model.frame.gkwqreg <- function(formula, ...) {
  if (is.null(formula$model)) {
    stop("the model frame was not retained; refit with model = TRUE.",
         call. = FALSE)
  }
  formula$model
}

#' @rdname gkwqreg-extractors
#' @export
model.matrix.gkwqreg <- function(object, part = "mu", ...) {
  part <- match.arg(part, object$parts)
  if (!is.null(object$x)) return(object$x[[part]])
  if (is.null(object$model)) {
    stop("neither design matrices nor the model frame were retained; refit with x = TRUE.",
         call. = FALSE)
  }
  stats::model.matrix(object$terms[[part]], object$model,
                      contrasts.arg = object$contrasts[[part]])
}

#' @rdname gkwqreg-extractors
#' @export
getCall.gkwqreg <- function(x, ...) x$call

## The value of an expression read in `data` first and then in `env`, and
## whether it read a column. Active bindings record the access, since the names
## in the expression do not tell: with(dd, w) and dd$w use no column `w`.
.gkwq_read_in_data <- function(e, data, env) {
  used <- FALSE
  mask <- new.env(parent = env)
  for (v in setdiff(names(data), "")) {
    makeActiveBinding(v, local({
      name <- v
      function() {
        used <<- TRUE
        data[[name]]
      }
    }), mask)
  }
  value <- tryCatch(eval(e, mask), error = identity)
  list(value = value, used = used, ok = !inherits(value, "error"))
}

## An expression together with the objects of `env` that it names, as a one-sided
## formula. Names in `columns` and names that the search path gives are left to
## be looked up; without other objects the expression itself is returned.
.gkwq_carry <- function(e, columns, env) {
  path <- parent.env(globalenv())
  own <- new.env(parent = globalenv())
  for (v in setdiff(all.names(e, unique = TRUE), c(columns, ""))) {
    ## a missing argument of the calling function has no value to carry
    x <- tryCatch(list(get(v, envir = env)), error = function(err) NULL)
    if (is.null(x)) next
    if (exists(v, envir = path) && identical(x[[1L]], get(v, envir = path))) next
    assign(v, x[[1L]], envir = own)
  }
  if (!length(ls(own, all.names = TRUE))) return(e)
  stats::as.formula(call("~", e), env = own)
}

#' @rdname gkwqreg-extractors
#' @export
update.gkwqreg <- function(object, formula., ..., evaluate = TRUE) {
  call <- object$call
  if (!missing(formula.)) {
    ## a part that the fit left out is ~ 1, which is what `.` stands for there
    old <- .gkwq_pad_formula(Formula::as.Formula(object$formula),
                             length(Formula::as.Formula(formula.))[2L])
    call$formula <- stats::update(old, formula.)
  }
  ## The call keeps the value of each argument, so that a fit updated inside a
  ## function can be refitted outside it. `subset`, `weights` and `offset` are
  ## read in `data` first: an expression that reads a column stays, with the
  ## other objects it uses, and follows a later change of `data`.
  env <- parent.frame()
  extras <- as.list(substitute(list(...)))[-1L]
  if (length(extras)) {
    nms <- names(extras)
    if (is.null(nms) || any(nms == "")) {
      stop("the arguments of update() after the formula must be named.",
           call. = FALSE)
    }
    i <- match("data", nms)
    data <- if (is.na(i)) {
      tryCatch(eval(call$data, env), error = function(e) NULL)
    } else {
      ...elt(i)
    }
    ## arguments that reach update() through the dots of another function come
    ## from an unknown environment, so only their columns can stay unevaluated
    written <- names(sys.call())
    for (k in seq_along(extras)) {
      e <- extras[[k]]
      vars <- all.vars(e)
      value <- if (!nms[k] %in% c("subset", "weights", "offset") ||
                   !any(vars %in% names(data))) {
        ...elt(k)
      } else if (nms[k] %in% written) {
        read <- .gkwq_read_in_data(e, data, env)
        if (read$used) {
          .gkwq_carry(e, names(data), env)
        } else if (read$ok) {
          read$value
        } else {
          stop(read$value)
        }
      } else if (all(vars %in% names(data))) {
        e
      } else {
        ...elt(k)
      }
      ## NULL removes the argument, which restores its default
      if (!is.null(value)) {
        call[nms[k]] <- list(value)
      } else if (nms[k] %in% names(call)) {
        call[[nms[k]]] <- NULL
      }
    }
  }
  if (evaluate) eval(call, parent.frame()) else call
}

#' Confidence intervals for a quantile regression fit
#'
#' Computes confidence intervals for the coefficients of a `"gkwqreg"` fit by
#' the Wald approximation, by inverting the profile likelihood, or by the
#' bootstrap.
#'
#' @details
#' The intervals are for coefficients on the **link scale**: under the default
#' logit link an interval for a `mu` coefficient is an interval for an effect on
#' the log quantile odds. Exponentiating the limits gives an interval for the
#' multiplicative effect on the quantile odds \eqn{\mu_\tau/(1-\mu_\tau)}, which
#' is legitimate because the transformation is monotone. An interval for the
#' effect on the quantile itself is a different object, since it involves the
#' link derivative as well; use [marginal_effects()] for that.
#'
#' @section The three methods:
#'
#' | `method` | Construction | Cost | Use when |
#' | :------- | :----------- | :--- | :------- |
#' | `"wald"` (default) | estimate plus or minus `z * se`, from the standard errors of `vcov(object)` | free | the sample is large and the log-likelihood is close to quadratic |
#' | `"profile"` | inversion of the `TMB` profile likelihood, one coefficient at a time | one profile per coefficient | the Wald approximation is suspect and the sample is small |
#' | `"boot"` | percentile interval from [gkwq_boot()] | `R` refits | the family may be misspecified, or the profile does not resolve |
#'
#' Wald intervals use the standard errors of `vcov(object)`, which follow the
#' `vcov_type` chosen in [gkwq_control()], and are therefore always symmetric
#' about the estimate. This matters more here than in an ordinary generalized linear
#' model: the conditional quantile is not orthogonal to the remaining parameters
#' in the Cox-Reid sense, so the profile log-likelihood in a `mu` coefficient
#' inherits curvature from the nuisance parameters and can be visibly
#' asymmetric in small samples. Neither `"profile"` nor `"boot"` imposes
#' symmetry.
#'
#' `"boot"` passes `...` through to [gkwq_boot()], whose default resampling
#' scheme is `type = "pairs"`. That default is the right one for interval
#' construction: the appeal of parametric quantile regression is that it buys
#' efficiency under a distributional assumption, and a parametric bootstrap that
#' re-imposes the same assumption cannot say anything about whether it holds.
#' Set `type = "parametric"` only when the family is not in question.
#'
#' `"profile"` is the most accurate of the three when it succeeds. It is
#' not always able to interpolate the likelihood cut-off from the profile it
#' obtains -- the profile may simply not extend far enough on one side. Limits
#' that cannot be obtained come back as `NA` and the function warns, naming how
#' many coefficients were affected, rather than reporting a silently wrong
#' number. Fall back on `"wald"` or `"boot"` when that happens.
#'
#' @param object A `"gkwqreg"` fit, as returned by [gkwqreg()].
#' @param parm Coefficients to report, given either as a character vector of
#'   names from `names(coef(object))` -- which have the form `"part:term"`, as
#'   in `"mu:x1"` or `"alpha:(Intercept)"` -- or as integer positions into that
#'   vector. Defaults to every coefficient of every part.
#' @param level Confidence level, a single number in `(0,1)`. The default,
#'   `0.95`, gives equal-tailed limits at the 2.5th and 97.5th percentiles.
#' @param method How to construct the interval; see the table below. Partial
#'   matching applies. With bounds set through [gkwq_control()], a coefficient
#'   on a bound has no interval (`NA`), and `"profile"` is not available.
#' @param R Number of bootstrap replicates, used only when `method = "boot"`.
#'   The default of 200 is adequate for a percentile interval at the usual
#'   levels; raise it for tail levels or for publication.
#' @param ... Passed to [gkwq_boot()] when `method = "boot"`, which is where
#'   `type` and `seed` are set. Ignored by the other methods.
#'
#' @return A numeric matrix with one row per entry of `parm` and two columns,
#'   the lower and upper limits. Row names are the coefficient names; column
#'   names are the percentages of the limits, for example `"2.5 %"` and
#'   `"97.5 %"`. Entries that could not be computed are `NA`.
#'
#' @seealso [vcov.gkwqreg()] for the covariance matrices behind the Wald
#'   interval, [gkwq_boot()] for the bootstrap, [marginal_effects()] for
#'   intervals on the scale of the response, [summary.gkwqreg()] for the
#'   accompanying coefficient table.
#'
#' @examples
#' set.seed(2024)
#' n   <- 300
#' x1  <- runif(n, -2, 2)
#' x2  <- rbinom(n, 1, 0.5)
#' mu  <- plogis(0.3 + 0.9 * x1 - 0.5 * x2)
#' bt  <- log1p(-0.5) / log1p(-mu^2)
#' y   <- gkwq_quantile(runif(n), alpha = 2, beta = bt)
#' dat <- data.frame(y = y, x1 = x1, x2 = factor(x2))
#'
#' fit <- gkwqreg(y ~ x1 + x2 | x1, data = dat, tau = 0.5, family = "kw")
#'
#' ## -- Wald intervals for every coefficient of every part ------------------
#' round(confint(fit), 4)
#' ## mu:x1 lies in (0.7660, 0.9496); the true value used to simulate was 0.9.
#'
#' ## -- on the quantile-odds scale ------------------------------------------
#' round(exp(confint(fit, parm = "mu:x1")), 4)
#' ## (2.1512, 2.5847): a one-unit rise in x1 multiplies the odds of the median
#' ## by between 2.15 and 2.58. The transformation is monotone, so the limits
#' ## carry over; the effect on the median itself is marginal_effects().
#'
#' ## -- a narrower selection and a different level --------------------------
#' round(confint(fit, parm = c("mu:x1", "mu:x21"), level = 0.9), 4)
#'
#' \donttest{
#' ## -- percentile bootstrap, resampling observations -----------------------
#' round(confint(fit, parm = c("mu:x1", "mu:x21"), method = "boot",
#'               R = 100, seed = 7), 4)
#' ##          2.5 %  97.5 %
#' ## mu:x1   0.7829  0.9529
#' ## mu:x21 -0.7060 -0.2651
#' ## For mu:x1 these sit almost on top of the Wald limits, as they should when
#' ## the family is correctly specified and n = 300. For the factor mu:x21 the
#' ## upper limit is visibly further out; with R = 100 a percentile limit is
#' ## itself an estimate, so raise R before reading much into a single
#' ## discrepancy of this size.
#' }
#' @export
confint.gkwqreg <- function(object, parm, level = 0.95,
                            method = c("wald", "profile", "boot"), R = 200L,
                            ...) {
  method <- match.arg(method)
  cf <- object$coefficients
  if (missing(parm)) parm <- names(cf) else if (is.numeric(parm)) parm <- names(cf)[parm]
  a <- (1 - level) / 2
  if (method == "wald") {
    se <- .gkwq_se(object)[parm]
    z <- stats::qnorm(1 - a)
    ci <- cbind(cf[parm] - z * se, cf[parm] + z * se)
  } else if (method == "boot") {
    ## The `percentile` component of a gkwq_boot object is fixed at 2.5/97.5,
    ## which is its own documented contract. Reading it here would ignore
    ## `level` while the dimnames below still label the result with it, so the
    ## quantiles are taken from the surviving replicates at the level asked for.
    b <- gkwq_boot(object, R = R, ...)
    ok <- stats::complete.cases(b$replicates)
    ci <- t(apply(b$replicates[ok, parm, drop = FALSE], 2L,
                  stats::quantile, probs = c(a, 1 - a), names = FALSE))
    ## a coefficient on a bound stays there in the refits: no interval
    ci[parm %in% object$at_bound, ] <- NA_real_
  } else {
    ## The profile is taken without the box, so it is not the profile of a
    ## fit with bounds, on a bound or not.
    if (any(is.finite(c(object$control$lower, object$control$upper)))) {
      stop("profile intervals are not available for a fit with bounds; use ",
           "method = \"wald\" or \"boot\".", call. = FALSE)
    }
    ## Profile the TMB objective one coefficient at a time. Worth the cost here:
    ## the conditional quantile is not orthogonal to the nuisance parameters, so
    ## Wald intervals can be noticeably off in small samples.
    idx <- match(parm, names(cf))
    ## The profile itself can succeed and the interpolation onto the likelihood
    ## cut-off still fail, when the profile does not reach the cut-off on one
    ## side. Both stages must be guarded, and a failure has to be visible rather
    ## than silently NA.
    ci <- t(vapply(idx, function(i) {
      tryCatch(.gkwq_profile_ci(object, i, level),
               error = function(e) c(NA_real_, NA_real_))
    }, numeric(2)))
    if (anyNA(ci)) {
      warning("the profile did not reach the likelihood cut-off for ",
              sum(!stats::complete.cases(ci)), " coefficient(s); those limits ",
              "are NA. Widen the profile or use method = \"wald\".",
              call. = FALSE)
    }
  }
  dimnames(ci) <- list(parm, paste0(format(100 * c(a, 1 - a), trim = TRUE), " %"))
  ci
}

## ---------------------------------------------------------------------------
## Moments by Gauss-Legendre quadrature of the quantile function.
##
## E[Y] = int_0^1 Q(u) du.  Q is smooth on (0,1) and available in closed form,
## so integrating the quantile function is both simpler and better conditioned
## than integrating the density -- no boundary singularity to work around.
## ---------------------------------------------------------------------------

.gkwq_gauss_legendre <- function(n = 64L) {
  ## Newton iteration on the Legendre polynomial roots.
  i <- seq_len(n)
  x <- cos(pi * (i - 0.25) / (n + 0.5))
  for (it in 1:100) {
    p0 <- rep(1, n); p1 <- x
    for (k in 2:n) {
      p2 <- p1
      p1 <- ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
      p0 <- p2
    }
    dp <- n * (x * p1 - p0) / (x^2 - 1)
    dx <- -p1 / dp
    x <- x + dx
    if (max(abs(dx)) < 1e-15) break
  }
  p0 <- rep(1, n); p1 <- x
  for (k in 2:n) { p2 <- p1; p1 <- ((2 * k - 1) * x * p1 - (k - 1) * p0) / k; p0 <- p2 }
  dp <- n * (x * p1 - p0) / (x^2 - 1)
  w <- 2 / ((1 - x^2) * dp^2)
  list(nodes = (x + 1) / 2, weights = w / 2)   # mapped to (0,1)
}

.gkwq_moment <- function(pv, order = 1L, n_nodes = 64L) {
  gl <- .gkwq_gauss_legendre(n_nodes)
  n <- nrow(pv)
  out <- numeric(n)
  for (i in seq_len(n)) {
    q <- .gkwq_q(gl$nodes, pv$alpha[i], pv$gamma[i], pv$delta[i],
                 pv$lambda[i], pv$log_beta[i])
    out[i] <- sum(gl$weights * q^order)
  }
  out
}

.gkwq_variance <- function(pv, n_nodes = 64L) {
  m1 <- .gkwq_moment(pv, 1L, n_nodes)
  m2 <- .gkwq_moment(pv, 2L, n_nodes)
  pmax(m2 - m1^2, 0)
}

## ---------------------------------------------------------------------------
## summary / print
## ---------------------------------------------------------------------------

#' @rdname gkwqreg-extractors
#' @export
summary.gkwqreg <- function(object, level = 0.95,
                            vcov_type = NULL, ...) {
  vt <- vcov_type %||% object$control$vcov_type
  ## "expected" is a synonym: the matrix is the inverse observed information.
  ## Abbreviations are resolved here so that the label printed is the full name.
  m <- pmatch(vt, c("observed", "expected", "sandwich"))
  if (length(m) == 1L && !is.na(m)) vt <- c("observed", "observed", "sandwich")[m]
  V <- tryCatch(vcov(object, type = vt), error = function(e) object$vcov)
  cf <- object$coefficients
  ## A non-positive diagonal entry means the information matrix was not
  ## positive definite, so that coefficient has no standard error. Flooring the
  ## variance at 0 instead reports se = 0, hence z = +-Inf and p = 0: a fit too
  ## degenerate to have an interval reads as overwhelmingly significant. The
  ## fit itself already returns NA here (R/gkwqreg-core.R), and the two must
  ## not disagree.
  se <- if (is.null(V)) object$se else {
    d <- diag(V)
    s <- rep(NA_real_, length(d))
    pos <- is.finite(d) & d > 0
    s[pos] <- sqrt(d[pos])
    s
  }
  names(se) <- names(cf)
  z <- cf / se
  p <- 2 * stats::pnorm(-abs(z))
  tab <- cbind(Estimate = cf, `Std. Error` = se, `z value` = z,
               `Pr(>|z|)` = p)

  part_of <- sub(":.*$", "", names(cf))

  ## Everything from here needs the response. It is optional (y = FALSE), so
  ## summary() reports what it can rather than refusing to print a coefficient
  ## table it already has.
  y <- object$y
  if (is.null(y)) {
    rq <- NA_real_
    pseudo_r1 <- NA_real_
    coverage <- NA_real_
    resid_summary <- rep(NA_real_, 5L)
  } else {
    rq <- .gkwq_residuals(object, "quantile")
    ## Koenker-Machado style goodness of fit on the scale the quantile actually
    ## targets: check loss against the best constant quantile.
    ## object$pinball comes from the tape, where it is weighted and divided by
    ## sum(w). The null loss it is compared against, and the coverage reported
    ## beside it, have to use the same weights: a Pseudo-R1 built from a
    ## weighted numerator and an unweighted denominator is not a ratio of
    ## anything. With unit weights this is the plain mean, as before.
    w <- object$weights
    if (is.null(w)) w <- rep(1, length(y))
    null_q <- .gkwq_wquantile(y, w, object$tau)
    e0 <- y - null_q
    pin0 <- sum(w * e0 * (object$tau - (e0 < 0))) / sum(w)
    pseudo_r1 <- if (is.finite(pin0) && pin0 > 0) 1 - object$pinball / pin0 else NA_real_
    coverage <- sum(w * (y <= object$fitted.values)) / sum(w)
    pr <- c(0, .25, .5, .75, 1)
    resid_summary <- if (all(w == w[1L])) {
      stats::quantile(rq[is.finite(rq)], pr, names = FALSE)
    } else {
      .gkwq_wquantile(rq, w, pr)
    }
  }

  ## strata of the singular set of the family that the fit is close to
  ic <- tryCatch(identifiability_check(object)$strata,
                 error = function(e) NULL)
  near_singular <- if (is.null(ic)) character(0) else {
    sprintf("%s (%s enter the law through %s)", ic$stratum, ic$confounds,
            ic$through)[ic$near]
  }

  structure(list(
    call = object$call, family = object$family, tau = object$tau,
    anchor = object$anchor, parts = object$parts, link = object$link,
    single_law = isTRUE(object$single_law),
    at_bound = object$at_bound,
    near_singular = near_singular,
    coefficients = tab, part = part_of, level = level, vcov_type = vt,
    loglik = object$loglik, npar = object$npar, nobs = object$nobs,
    aic = object$aic, bic = object$bic, pinball = object$pinball,
    pseudo_r1 = pseudo_r1, cond_number = object$cond_number,
    coverage = coverage,
    residual_summary = resid_summary,
    convergence = object$convergence,
    parameter_summary = vapply(object$parameter_vectors, .gkwq_wmean,
                               numeric(1), w = object$weights)
  ), class = "summary.gkwqreg")
}

#' @export
print.summary.gkwqreg <- function(x, digits = max(3L, getOption("digits") - 3L),
                                  ...) {
  cat("\nGeneralized Kumaraswamy quantile regression\n")
  cat(sprintf("family: %s   tau: %s   anchor: %s\n",
              x$family, format(x$tau), x$anchor))
  cat("\nCall:\n"); print(x$call)

  if (!all(is.na(x$residual_summary))) {
    cat("\nQuantile residuals:\n")
    print(stats::setNames(round(x$residual_summary, digits),
                          c("Min", "1Q", "Median", "3Q", "Max")))
  }

  for (p in x$parts) {
    idx <- which(x$part == p)
    if (!length(idx)) next
    lab <- if (p == "mu" && identical(x$link[[p]], "logit")) {
      sprintf("\nConditional %s-quantile (link %s) -- coefficients are effects on the LOG QUANTILE ODDS log(mu/(1-mu)):\n",
              format(x$tau), x$link[[p]])
    } else if (p == "mu" && identical(x$link[[p]], "canonical")) {
      ## The canonical link is log-linear in the anchored shape, with the
      ## opposite sign, and the same coefficients hold at every level.
      sprintf("\nConditional %s-quantile (link %s) -- coefficients are effects on -log(%s)%s:\n",
              format(x$tau), x$link[[p]], x$anchor,
              if (isTRUE(x$single_law)) "; slopes and contrasts are common to all quantile levels"
              else " at fixed outer shapes")
    } else if (p == "mu") {
      ## Only the logit link makes "log-odds" a true description of the
      ## coefficients. For any other link (probit, cauchy, cloglog, ...) that
      ## claim is simply false, so the label must name the actual link instead
      ## of asserting a log-odds interpretation that does not hold.
      sprintf("\nConditional %s-quantile (link %s) -- coefficients are effects on g(quantile) for link g = %s:\n",
              format(x$tau), x$link[[p]], x$link[[p]])
    } else {
      sprintf("\n%s (link %s):\n", p, x$link[[p]])
    }
    cat(lab)
    stats::printCoefmat(x$coefficients[idx, , drop = FALSE], digits = digits,
                        signif.stars = getOption("show.signif.stars"))
  }

  cat(sprintf("\nAnchored parameter: %s (computed from the quantile, not estimated)\n",
              x$anchor))
  if (isTRUE(x$single_law)) {
    cat("Single law: slopes and contrasts, log-likelihood and fitted distribution do not depend on tau\n")
  }
  if (length(x$at_bound)) {
    cat("On a bound: ", paste(x$at_bound, collapse = ", "),
        " (held fixed; the other standard errors are conditional on it)\n",
        sep = "")
  }
  for (ns in x$near_singular) {
    cat("Near the singular set: ", ns, "; see identifiability_check()\n",
        sep = "")
  }
  cat(sprintf("Log-likelihood: %s on %d Df   AIC: %s   BIC: %s\n",
              format(x$loglik, digits = digits), x$npar,
              format(x$aic, digits = digits), format(x$bic, digits = digits)))
  cat(sprintf("Pinball loss: %s   Pseudo-R1: %s\n",
              format(x$pinball, digits = digits),
              format(x$pseudo_r1, digits = digits)))
  if (is.na(x$coverage)) {
    cat("Empirical coverage: unavailable (refit with y = TRUE)\n")
  } else {
    cat(sprintf("Empirical coverage: %s (target %s)\n",
                format(x$coverage, digits = digits), format(x$tau)))
  }
  cat(sprintf("Covariance: %s   Information condition number: %s\n",
              x$vcov_type, format(x$cond_number, digits = 4)))

  if (is.finite(x$cond_number) && x$cond_number > 1e8) {
    cat("\nNote: the information matrix is ill-conditioned (condition number above 1e8).\n")
    cat("      Standard errors are unreliable; consider a smaller sub-family.\n")
  }
  if (!identical(x$convergence, 0L) && !identical(x$convergence, 0)) {
    cat("\nWarning: the optimizer did not report convergence.\n")
  }
  invisible(x)
}

#' @export
print.gkwqreg <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat(sprintf("\nGeneralized Kumaraswamy Quantile Regression  (family: %s, tau = %s, anchor: %s)\n",
              x$family, format(x$tau), x$anchor))
  cat("\nCall:\n"); print(x$call)
  cat("\nCoefficients:\n")
  for (p in x$parts) {
    cat(sprintf("  %s:\n", p))
    print(round(x$coef_list[[p]], digits))
  }
  cat(sprintf("\nLog-likelihood: %s   AIC: %s   n: %d\n",
              format(x$loglik, digits = digits), format(x$aic, digits = digits),
              x$nobs))
  cat("fitted() returns conditional quantiles, not means.\n")
  invisible(x)
}

#' @export
print.gkwqregs <- function(x, ...) {
  cat(sprintf("\n%d Generalized Kumaraswamy quantile regressions (family: %s, anchor: %s)\n",
              length(x$taus), x$family, x$anchor))
  cat("\nCall:\n"); print(x$call)
  cf <- coef(x)
  cat("\nCoefficients by tau:\n")
  print(round(cf, 4))
  invisible(x)
}

#' Methods for a set of quantile regression fits
#'
#' Accessors for the `"gkwqregs"` container returned by [gkwqreg()] when `tau`
#' has length greater than one. The container holds one entirely independent fit
#' per quantile level in `object$fits`, and these methods arrange their output
#' with one column per level.
#'
#' @details
#' Levels are stored sorted and de-duplicated, and each fit is estimated on its
#' own. Nothing ties the levels together, which is what makes quantile crossing
#' possible and worth testing for; see [check_crossing()] and [rearrange()].
#'
#' `logLik()` deliberately fails. The container holds one log-likelihood per
#' level, and those are neither comparable across levels nor additive: summing
#' them would treat the same observations as independent evidence several times
#' over, and comparing them would compare answers to different questions. Take
#' the likelihood of an individual fit instead, as the error message says.
#'
#' @param object A `"gkwqregs"` container, as returned by [gkwqreg()] with a
#'   vector-valued `tau`.
#' @param newdata Used by `predict()` only: an optional data frame in which to
#'   evaluate every fit, with the same requirements as
#'   [predict.gkwqreg()]. `NULL`, the default, uses the estimation data.
#' @param ... Passed on to the corresponding method for each individual fit,
#'   except for `logLik()`, which always errors and never touches `...`; see
#'   Details.
#'
#' @return
#' * `coef()`: a numeric matrix with one row per coefficient and one column per
#'   quantile level, the columns named by level, whenever each level returns a
#'   plain numeric vector (the default `part = NULL` or a single `part`). When
#'   multiple parts are requested (`part = c(...)`), returns a named list (by
#'   `"tau=<level>"`) matching `object$fits`.
#' * `fitted()`: a numeric matrix with one row per observation and one column
#'   per level for `"quantile"` and `"mean"`; a named list (by `"tau=<level>"`)
#'   of parameter data frames for `type = "parameter"`.
#' * `logLik()`: never returns; it raises an error explaining why.
#' * `summary()`: a list of `"summary.gkwqreg"` objects, one per level.
#' * `predict()`: runs `predict()` on each fit and binds the results into a
#'   numeric matrix, one row per prediction and one column per level (named
#'   after the level, e.g. `"0.25"`) -- but **only when every level's result is
#'   a plain, dim-less numeric vector of the same length** (true for the
#'   default `type` with `tau` left `NULL`, for `type = "mu"`/`"mean"`/
#'   `"variance"`, and for `"density"`/`"probability"` under the default
#'   `elementwise = TRUE`). Otherwise it returns a plain list instead, one
#'   element per level holding whatever [predict.gkwqreg()] returns for that
#'   call, named by `object$fits`'s own `"tau=<level>"` convention (e.g.
#'   `"tau=0.25"`) -- note this differs from the matrix's plain `"<level>"`
#'   column names.
#' * `residuals()`: a numeric matrix with one row per observation and one column
#'   per level.
#'
#' @seealso [gkwqreg()], [quantile_process()] for the quantile process on a
#'   grid, [check_crossing()] for crossing diagnostics,
#'   [predict.gkwqreg()] for reading several levels off a *single* fit.
#'
#' @rdname gkwqregs-methods
#' @examples
#' set.seed(2024)
#' n   <- 300
#' x1  <- runif(n, -2, 2)
#' mu  <- plogis(0.3 + 0.9 * x1)
#' bt  <- log1p(-0.5) / log1p(-mu^2)
#' y   <- gkwq_quantile(runif(n), alpha = 2, beta = bt)
#' dat <- data.frame(y = y, x1 = x1)
#'
#' fits <- gkwqreg(y ~ x1, data = dat, tau = c(0.25, 0.5, 0.75),
#'                 family = "kw")
#' fits
#'
#' round(coef(fits), 4)
#' ## One column per level. The mu:x1 row is the covariate effect on the log
#' ## quantile odds at each level; its drift across columns is what a quantile
#' ## regression is for.
#'
#' Q <- fitted(fits)
#' dim(Q)
#' colnames(Q)                   # the levels, as written: "0.25" "0.5" "0.75"
#' colMeans(dat$y <= Q)          # 0.25, 0.46, 0.73: coverage at each level
#'
#' ## Each level is a separate fit, so nothing forces the columns to be
#' ## ordered; check rather than assume.
#' mean(Q[, 1] <= Q[, 2] & Q[, 2] <= Q[, 3])   # 1: no crossing in this sample
#' @export
coef.gkwqregs <- function(object, ...) {
  ## Dispatch through coef() rather than reading $coefficients directly, so
  ## that `...` (e.g. part = "mu") reaches coef.gkwqreg() for each individual
  ## fit, exactly as residuals.gkwqregs() and predict.gkwqregs() already do.
  ## Bind with do.call(cbind, ...) rather than sapply(): when a selected part
  ## has a single coefficient (e.g. an intercept-only alpha), sapply() drops
  ## to a 1-D vector and colnames<- fails; when multiple parts are requested,
  ## each fit returns a list and is kept as a list rather than mangled into a
  ## list-matrix.
  out <- lapply(object$fits, coef, ...)
  vec <- vapply(out, function(z) is.numeric(z) && is.null(dim(z)), logical(1))
  if (all(vec) && length(unique(lengths(out))) == 1L) {
    cf <- do.call(cbind, out)
    colnames(cf) <- .gkwq_tau_label(object$taus)
    return(cf)
  }
  out
}

#' @rdname gkwqregs-methods
#' @export
fitted.gkwqregs <- function(object, ...) {
  out <- lapply(object$fits, fitted, ...)
  vec <- vapply(out, function(z) is.numeric(z) && is.null(dim(z)), logical(1))
  if (all(vec) && length(unique(lengths(out))) == 1L) {
    res <- do.call(cbind, out)
    colnames(res) <- .gkwq_tau_label(object$taus)
    return(res)
  }
  out
}

#' @rdname gkwqregs-methods
#' @export
logLik.gkwqregs <- function(object, ...) {
  stop("a `gkwqregs` container holds one likelihood per tau, and they are not ",
       "comparable or additive. Take logLik() of an individual fit, e.g. ",
       "logLik(object$fits[[1]]).", call. = FALSE)
}

#' @rdname gkwqregs-methods
#' @export
summary.gkwqregs <- function(object, ...) {
  lapply(object$fits, summary, ...)
}

## Profile-likelihood interval for one coefficient.
##
## TMB::tmbprofile() is used for the profile itself, but its confint() method is
## not: for these models it returns a two-column frame whose columns are named
## "value" and NA, with the PARAMETER grid under "value" and the objective under
## the NA name. TMB:::confint.tmbprofile() reads them the other way round and
## every interval comes back NA. The columns are therefore identified by
## content: the parameter grid is the monotone one.
##
## The interval is the usual likelihood-ratio set
##   {theta : 2 (l_max - l_profile(theta)) <= qchisq(level, 1)},
## found by linear interpolation on each side of the minimum of the profiled
## negative log-likelihood.
##
## The objective is profiled in coordinates of unit information whose first one
## is the coefficient over its standard error. The steps of the profile and the
## maximizations along it are then well scaled for any origin and unit of the
## covariates.
.gkwq_profile_ci <- function(object, i, level = 0.95) {
  obj <- object$obj
  bs <- .gkwq_fit_basis(object)
  k <- length(object$coefficients)
  L <- if (!is.null(bs$information)) {
    tryCatch(backsolve(chol(bs$information), diag(k)), error = function(e) NULL)
  }
  A <- bs$T %*% (L %||% diag(k))
  se <- sqrt(sum(A[i, ]^2))
  ## orthogonal matrix with first column A[i, ] / se
  Q <- qr.Q(qr(cbind(A[i, ] / se, diag(k))), complete = TRUE)[, seq_len(k),
                                                             drop = FALSE]
  if (sum(Q[, 1L] * A[i, ]) < 0) Q[, 1L] <- -Q[, 1L]
  A <- A %*% Q
  at <- function(r) as.numeric(object$coefficients + A %*% r)
  par0 <- stats::setNames(numeric(k), paste0("r", seq_len(k)))
  env <- list2env(list(last.par.best = par0, last.par = par0, random = NULL,
                       random.start = NULL, value.best = Inf,
                       inner.control = list(), tracemgc = FALSE))
  local <- list(par = par0, env = env,
                fn = function(r) as.numeric(obj$fn(at(r))),
                gr = function(r) as.numeric(obj$gr(at(r))) %*% A)
  pr <- TMB::tmbprofile(local, 1L, trace = FALSE)
  if (!is.data.frame(pr) || ncol(pr) < 2L) return(c(NA_real_, NA_real_))

  mono <- vapply(pr, function(z) !is.unsorted(z) || !is.unsorted(rev(z)),
                 logical(1))
  par_col <- which(mono)[1L]
  if (is.na(par_col)) return(c(NA_real_, NA_real_))
  obj_col <- setdiff(seq_len(ncol(pr)), par_col)[1L]

  x <- as.numeric(pr[[par_col]])
  f <- as.numeric(pr[[obj_col]])
  ok <- is.finite(x) & is.finite(f)
  x <- x[ok]; f <- f[ok]
  if (length(x) < 3L) return(c(NA_real_, NA_real_))

  o <- order(x); x <- x[o]; f <- f[o]
  k <- which.min(f)
  cut <- f[k] + stats::qchisq(level, df = 1) / 2

  ## Interpolate x as a function of f on each side of the minimum. The
  ## objective DECREASES with x on the left branch, so the pairs must be put in
  ## ascending f order first; `ties = "ordered"` would assert an ordering that
  ## the left branch does not have, and silently return NA.
  branch <- function(ix) {
    if (length(ix) < 2L) return(NA_real_)
    ff <- f[ix]; xx <- x[ix]
    if (max(ff) < cut) return(NA_real_)
    o <- order(ff)
    stats::approx(ff[o], xx[o], xout = cut, ties = mean)$y
  }
  unname(object$coefficients[i]) + se * c(branch(seq_len(k)), branch(k:length(x)))
}
