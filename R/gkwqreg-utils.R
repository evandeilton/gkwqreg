## ---------------------------------------------------------------------------
## Links, formulas, model frames.
##
## Reimplemented rather than borrowed from gkwreg: every equivalent there is a
## dot-prefixed internal, so reuse would mean `gkwreg:::` (a check NOTE CRAN
## rejects for new submissions) or growing that package's API to serve a
## sibling.
## ---------------------------------------------------------------------------

## Link codes match gkwreg's .convert_links_to_int, so link names stay portable
## between the two packages.
.GKWQ_LINKS <- c(log = 1L, logit = 2L, probit = 3L, cauchy = 4L, cloglog = 5L,
                 identity = 6L, sqrt = 7L, inverse = 8L, `inverse-square` = 9L,
                 loglog = 10L, canonical = 11L)

## Links mapping to (0,1): admissible for the conditional quantile.
.GKWQ_UNIT_LINKS <- c("logit", "probit", "cauchy", "cloglog", "loglog",
                      "canonical")
## Anchors with a canonical link. The implicit gamma anchor has none.
.GKWQ_CANON_ANCHORS <- c("alpha", "beta", "lambda")
## Links mapping to (0, Inf): admissible for the remaining parameters.
.GKWQ_POS_LINKS <- c("log", "identity", "sqrt", "inverse", "inverse-square")

.gkwq_links <- function(link, parts, anchor) {
  out <- stats::setNames(
    c("logit", rep("log", length(parts) - 1L)), parts
  )
  if (!is.null(link)) {
    if (is.null(names(link))) {
      if (length(link) == 1L) {
        ## A single unnamed link applies to the nuisance parts only: silently
        ## overriding the quantile's link is never what a user means.
        out[parts[-1L]] <- link
      } else if (length(link) == length(parts)) {
        out[] <- link
      } else {
        stop("`link` must be named, or of length 1 or ", length(parts),
             " (one per part: ", paste(parts, collapse = ", "), ").",
             call. = FALSE)
      }
    } else {
      unknown <- setdiff(names(link), parts)
      if (length(unknown)) {
        stop("`link` names unknown parts: ", paste(sQuote(unknown), collapse = ", "),
             ". This model has parts ", paste(sQuote(parts), collapse = ", "), ".",
             call. = FALSE)
      }
      out[names(link)] <- unlist(link)
    }
  }
  bad <- setdiff(out, names(.GKWQ_LINKS))
  if (length(bad)) {
    stop("unknown link(s): ", paste(sQuote(bad), collapse = ", "),
         ". Available: ", paste(names(.GKWQ_LINKS), collapse = ", "), ".",
         call. = FALSE)
  }
  ## The conditional quantile lives in (0,1) and its link must respect that.
  if (!out[["mu"]] %in% .GKWQ_UNIT_LINKS) {
    stop("link for the conditional quantile must map to (0,1); got ",
         sQuote(out[["mu"]]), ". Use one of ",
         paste(sQuote(.GKWQ_UNIT_LINKS), collapse = ", "), ".", call. = FALSE)
  }
  ## Under the alpha anchor loglog IS the canonical link; fitting it as such
  ## keeps it off the eps_mu clamp, which would otherwise make it a different
  ## model once a fitted quantile reaches the clamp.
  if (out[["mu"]] == "loglog" && identical(anchor, "alpha")) {
    out[["mu"]] <- "canonical"
  }
  ## The canonical link is defined by the anchor, so it needs one that has it.
  if (out[["mu"]] == "canonical" && !anchor %in% .GKWQ_CANON_ANCHORS) {
    stop("link \"canonical\" needs anchor ",
         paste(sQuote(.GKWQ_CANON_ANCHORS), collapse = ", "),
         "; the ", sQuote(anchor), " anchor has no canonical link.",
         call. = FALSE)
  }
  ## And the remaining parameters are positive, so their links must map to
  ## (0, Inf). .GKWQ_POS_LINKS existed for this and was never consulted, so a
  ## unit link on a shape was accepted in silence: link = c(alpha = "logit")
  ## confines alpha to (0,1) and the fit converges onto the boundary at 1.
  bad_pos <- setdiff(out[parts[-1L]], .GKWQ_POS_LINKS)
  if (length(bad_pos)) {
    nm <- parts[-1L][out[parts[-1L]] %in% bad_pos]
    stop("link for ", paste(sQuote(nm), collapse = ", "),
         " must map to (0, Inf); got ",
         paste(sQuote(unique(bad_pos)), collapse = ", "), ". Use one of ",
         paste(sQuote(.GKWQ_POS_LINKS), collapse = ", "), ".", call. = FALSE)
  }
  out
}

.gkwq_link_scales <- function(link_scale, links, parts) {
  out <- stats::setNames(rep(1, length(parts)), parts)
  if (!is.null(link_scale)) {
    if (is.null(names(link_scale))) {
      out[] <- rep_len(link_scale, length(parts))
    } else {
      out[names(link_scale)] <- unlist(link_scale)
    }
  }
  out[["mu"]] <- 1  # the quantile is a probability; never rescaled
  out
}

## Inverse link and its derivative, mirroring inv_link() in src/gkwqreg.cpp.
.gkwq_linkinv <- function(eta, link, scale = 1) {
  switch(link,
    log = exp(eta),
    logit = scale * stats::plogis(eta),
    probit = scale * stats::pnorm(eta),
    cauchy = scale * stats::pcauchy(eta),
    cloglog = scale * (1 - exp(-exp(eta))),
    identity = eta,
    sqrt = eta^2,
    inverse = 1 / eta,
    `inverse-square` = 1 / sqrt(eta),
    loglog = scale * exp(-exp(eta)),
    stop("unknown link: ", sQuote(link), call. = FALSE)
  )
}

.gkwq_linkfun <- function(mu, link, scale = 1) {
  switch(link,
    log = log(mu),
    logit = stats::qlogis(mu / scale),
    probit = stats::qnorm(mu / scale),
    cauchy = stats::qcauchy(mu / scale),
    cloglog = log(-log1p(-mu / scale)),
    identity = mu,
    sqrt = sqrt(mu),
    inverse = 1 / mu,
    `inverse-square` = 1 / mu^2,
    loglog = log(-log(mu / scale)),
    stop("unknown link: ", sQuote(link), call. = FALSE)
  )
}

## d mu / d eta -- the chain-rule factor in marginal effects.
.gkwq_mu_eta <- function(eta, link, scale = 1) {
  switch(link,
    log = exp(eta),
    logit = scale * stats::dlogis(eta),
    probit = scale * stats::dnorm(eta),
    cauchy = scale * stats::dcauchy(eta),
    cloglog = scale * exp(eta - exp(eta)),
    identity = rep_len(1, length(eta)),
    sqrt = 2 * eta,
    inverse = -1 / eta^2,
    `inverse-square` = -0.5 * eta^(-1.5),
    loglog = -scale * exp(eta - exp(eta)),
    stop("unknown link: ", sQuote(link), call. = FALSE)
  )
}

## ---------------------------------------------------------------------------
## The canonical link of each anchor, mirroring apply_canonical() in
## src/gkwqreg.cpp:
##   alpha  : T(mu) = log(-log mu)
##   beta   : T(mu) = log{-log(1 - mu^alpha)}
##   lambda : T(mu) = log[-log{1 - (1 - mu^alpha)^beta}]
## T{Q(tau)} = -log(anchored shape) + q_tau(outer shapes), so the model is
## log-linear in the anchored shape and one fit holds at every level.
## ---------------------------------------------------------------------------

## alpha and beta as the canonical link reads them: modeled value if the part
## exists, the family constant otherwise.
.gkwq_canon_ab <- function(spec, theta) {
  list(a = theta[["alpha"]] %||% spec$fixed_val[[1L]],
       b = theta[["beta"]] %||% spec$fixed_val[[2L]])
}

## log(mu) for a linear predictor eta; kept in the log domain for both tails.
.gkwq_canon_logmu <- function(eta, anchor, a = 1, b = 1) {
  switch(anchor,
    alpha  = -exp(eta),
    beta   = .log1mexpexp(eta) / a,
    lambda = .log1mexpexp(.cloglogexp(-exp(eta)) - log(b)) / a,
    stop("anchor ", sQuote(anchor), " has no canonical link.", call. = FALSE)
  )
}

.gkwq_canon_linkinv <- function(eta, anchor, a = 1, b = 1) {
  exp(.gkwq_canon_logmu(eta, anchor, a, b))
}

.gkwq_canon_linkfun <- function(mu, anchor, a = 1, b = 1, lmu = log(mu)) {
  switch(anchor,
    alpha  = log(-lmu),
    beta   = .cloglogexp(a * lmu),
    lambda = .cloglogexp(-exp(log(b) + .cloglogexp(a * lmu))),
    stop("anchor ", sQuote(anchor), " has no canonical link.", call. = FALSE)
  )
}

## d mu / d eta with the shapes held fixed. Negative for the alpha and lambda
## anchors (T decreasing in mu), positive for beta.
.gkwq_canon_mu_eta <- function(eta, anchor, a = 1, b = 1) {
  mu <- .gkwq_canon_linkinv(eta, anchor, a, b)
  e <- exp(eta)
  ## r(x) = x / (e^x - 1), the ratio exp(-x) / (1 - exp(-x)) times x
  r <- function(x) ifelse(x < 1e-8, 1 - x / 2, x / expm1(x))
  out <- switch(anchor,
    alpha  = -e * mu,
    beta   = mu * r(e) / a,
    lambda = {
      ## with v = exp(-e) and u = -log(1 - v) / b = -log(1 - mu^a); the ratio
      ## e v / {-(1 - v) log(1 - v)} is taken on the log scale, where v can
      ## underflow
      lu <- .cloglogexp(-e)
      -mu * exp(eta - e - .log1mexp(-e) - lu) * r(exp(lu) / b) / a
    },
    stop("anchor ", sQuote(anchor), " has no canonical link.", call. = FALSE)
  )
  ## Both tails have derivative 0; the products above give Inf * 0 or 0 / 0
  ## once exp(eta) overflows or log(1 - mu^a) underflows. Missing inputs stay
  ## missing.
  ok <- !is.na(eta + a + b)
  out[ok & !is.finite(out)] <- 0
  out
}

## d log(mu) / d alpha and d log(mu) / d beta at fixed eta: how the quantile
## moves through the inner shapes of the canonical link.
.gkwq_canon_dlogmu <- function(eta, anchor, a = 1, b = 1) {
  lmu <- .gkwq_canon_logmu(eta, anchor, a, b)
  zero <- rep_len(0, length(lmu))
  da <- if (anchor == "alpha") zero else -lmu / a
  db <- zero
  if (anchor == "lambda") {
    u <- -.log1mexpexp(eta) / b          # -log(1 - mu^a) > 0
    db <- -ifelse(u < 1e-8, 1 - u / 2, u / expm1(u)) / (a * b)
    db[!is.na(eta + a + b) & !is.finite(db)] <- 0
  }
  list(a = da, b = db)
}

## TRUE when the quantile link is decreasing in mu.
.gkwq_mu_link_decreasing <- function(link, anchor) {
  link == "loglog" || (link == "canonical" && anchor %in% c("alpha", "lambda"))
}

## The anchored shape straight from eta: exp(q_tau - eta).
.gkwq_canon_anchor <- function(eta, tau, anchor, alpha = 1, beta = 1,
                               gamma = 1, delta = 0, lambda = 1,
                               z_mode = 3L, tiny = 1e-12) {
  lz <- .gkwq_log_z(tau, gamma, delta, z_mode)
  s <- exp(-eta)
  ## floored at `tiny`, as pos_clamp() does in the template
  out <- switch(anchor,
    log_beta = return(pmax(.cloglogexp(lz / lambda) - eta, log(tiny))),
    beta   = exp(.cloglogexp(lz / lambda) - eta),
    alpha  = -.log1mexpexp(.cloglogexp(lz / lambda) - log(beta)) * s,
    lambda = -lz * s,
    stop("anchor ", sQuote(anchor), " has no canonical link.", call. = FALSE)
  )
  pmax(out, tiny)
}

## Link of the quantile part, dispatching on whether it needs the shapes.
.gkwq_mu_linkfun <- function(mu, link, scale, spec, shapes = list()) {
  if (link != "canonical") return(.gkwq_linkfun(mu, link, scale))
  ab <- .gkwq_canon_ab(spec, shapes)
  .gkwq_canon_linkfun(mu, spec$anchor, ab$a, ab$b)
}

## The same link as a function of log(mu), exact also where mu rounds to 0 or 1.
.gkwq_mu_linkfun_log <- function(lmu, link, scale, spec, shapes = list()) {
  if (link == "canonical") {
    ab <- .gkwq_canon_ab(spec, shapes)
    return(.gkwq_canon_linkfun(NULL, spec$anchor, ab$a, ab$b, lmu = lmu))
  }
  if (link == "log") return(lmu)
  if (!link %in% c("logit", "probit", "cauchy", "cloglog", "loglog")) {
    return(.gkwq_linkfun(exp(lmu), link, scale))
  }
  ## mu / scale and its complement; a value above the scale has no link
  lp <- lmu - log(scale)
  lp[!is.na(lp) & lp > 0] <- NaN
  lq <- .log1mexp(lp)
  up <- !is.na(lp) & lp > log(0.5)
  tails <- function(qf) {
    out <- suppressWarnings(qf(lp, log.p = TRUE))
    out[up] <- qf(lq[up], lower.tail = FALSE, log.p = TRUE)
    out
  }
  switch(link,
    logit = lp - lq,
    probit = tails(stats::qnorm),
    cauchy = tails(stats::qcauchy),
    ## -log(1 - m) is m itself once m is negligible
    cloglog = ifelse(!is.na(lp) & lp < -40, lp, log(-lq)),
    loglog = log(-lp)
  )
}

## ---------------------------------------------------------------------------
## Formula handling.
## ---------------------------------------------------------------------------

## Supplying MORE parts than the model has is an error naming the expected
## parts. gkwreg silently ignores the extras, which hides a real mistake.
.gkwq_check_parts <- function(fobj, parts, family, anchor) {
  n_rhs <- length(attr(fobj, "rhs"))
  if (n_rhs > length(parts)) {
    stop(sprintf(
      "formula has %d right-hand parts but family %s with anchor %s takes at most %d: %s.\n  Parts are separated by `|`, in the order given by gkwq_parts(\"%s\", \"%s\").",
      n_rhs, sQuote(family), sQuote(anchor), length(parts),
      paste(parts, collapse = " | "), family, anchor
    ), call. = FALSE)
  }
  n_rhs
}

## Build the model frame once from the union of all parts, then one design
## matrix per part. Parts beyond those supplied default to ~ 1.
.gkwq_model_data <- function(formula, data, parts, subset, na.action, weights,
                             offset, contrasts, family, anchor) {
  fobj <- Formula::as.Formula(formula)
  .gkwq_check_parts(fobj, parts, family, anchor)

  ## Pad missing parts with ~ 1 so the frame covers every part we will fit.
  ## The rebuilt formula must keep the ORIGINAL environment: variables that live
  ## in the caller rather than in `data` are resolved through it, and dropping it
  ## would make `y ~ x` behave differently from `y ~ x | 1`.
  fobj <- .gkwq_pad_formula(fobj, length(parts))

  ## Only pass weights/offset when they exist: passing NULL still makes
  ## model.frame look the symbol up, and in the formula's environment `weights`
  ## finds stats::weights. Passing `offset` into model.frame ensures it is
  ## subsetted, NA-filtered and length-checked alongside y and the covariates;
  ## it lands in column "(offset)", separate from any formula offset() terms,
  ## so reading mf[["(offset)"]] directly avoids the double-counting that
  ## model.offset(mf) would cause.
  args <- list(formula = fobj, data = data, na.action = na.action,
               drop.unused.levels = TRUE)
  if (!is.null(subset)) args$subset <- subset
  if (!is.null(weights)) args$weights <- weights
  if (!is.null(offset)) args$offset <- offset
  mf <- do.call(stats::model.frame, args)

  y <- stats::model.response(mf, "numeric")
  n <- length(y)

  X <- vector("list", length(parts))
  terms_list <- vector("list", length(parts))
  offs <- vector("list", length(parts))
  names(X) <- names(terms_list) <- names(offs) <- parts

  for (k in seq_along(parts)) {
    mtk <- .gkwq_part_terms(fobj, data, k, mf)
    X[[k]] <- stats::model.matrix(mtk, mf, contrasts.arg = contrasts)
    terms_list[[k]] <- mtk
    ## Read this part's offset BY NAME out of the model frame that already
    ## exists. Rebuilding a frame here -- model.frame(mtk, mf) -- re-evaluates
    ## the terms' predvars against mf, and mf holds a column literally named
    ## "log(z)" rather than a column "z", so ANY transformed term
    ## (log(), I(), poly(), splines) died with "object 'z' not found".
    offs[[k]] <- .gkwq_part_offset(mtk, mf, n)
  }

  if (sum(vapply(X, ncol, integer(1))) == 0L) {
    stop("the model has no parameters to estimate (every part has 0 columns).",
         call. = FALSE)
  }

  w <- stats::model.weights(mf)
  if (is.null(w)) w <- rep(1, n)
  if (!all(is.finite(w))) stop("the weights must be finite.", call. = FALSE)
  if (any(w < 0)) stop("negative weights are not allowed.", call. = FALSE)
  if (n > 0L && all(w == 0)) stop("all weights are zero.", call. = FALSE)

  ## Coefficients of linearly dependent columns are not identified.
  if (n > 0L) for (p in parts) {
    bad <- colnames(X[[p]])[colSums(!is.finite(X[[p]])) > 0]
    if (length(bad)) {
      stop("the design of part ", sQuote(p), " has values that are not finite in ",
           paste(sQuote(bad), collapse = ", "), ".", call. = FALSE)
    }
    dep <- if (ncol(X[[p]])) .gkwq_ortho(X[[p]], w)$dependent
    if (length(dep)) {
      stop("the design of part ", sQuote(p), " is rank deficient",
           if (any(w == 0)) " over the rows with positive weight" else "", ": ",
           paste(sQuote(dep), collapse = ", "),
           if (length(dep) > 1L) " are linear combinations" else
             " is a linear combination",
           " of its other columns. Remove ",
           if (length(dep) > 1L) "them." else "it.", call. = FALSE)
    }
  }

  ## An `offset` ARGUMENT, as opposed to an offset() term inside the formula,
  ## attaches to the conditional quantile: it is the part an offset is normally
  ## meant for. model.frame() stored the subsetted, NA-aligned vector under
  ## "(offset)", distinct from the per-part offset() columns already collected
  ## above, so this adds the argument once without double-counting.
  if ("(offset)" %in% names(mf)) {
    offs[[1L]] <- offs[[1L]] + as.numeric(mf[["(offset)"]])
  }

  list(y = y, X = X, weights = as.numeric(w), offsets = offs,
       terms = terms_list, mf = mf, formula = fobj,
       levels = .getXlevels(stats::terms(fobj, data = data), mf),
       contrasts = lapply(X, function(m) attr(m, "contrasts")))
}

## A Formula with at least `k` right-hand sides, the missing ones being ~ 1.
.gkwq_pad_formula <- function(fobj, k) {
  n_rhs <- length(fobj)[2L]
  if (n_rhs >= k) return(fobj)
  env <- environment(fobj)
  dep <- function(e) paste(deparse(e, width.cutoff = 500L), collapse = " ")
  rhs <- vapply(seq_len(n_rhs),
                function(j) dep(formula(fobj, lhs = 0, rhs = j)[[2L]]),
                character(1))
  rhs <- c(rhs, rep("1", k - n_rhs))
  Formula::as.Formula(stats::as.formula(
    paste(dep(fobj[[2L]]), "~", paste(rhs, collapse = " | ")), env = env))
}

## Orthogonal basis of one design matrix over the rows with positive weight.
## The columns of X %*% T are uncorrelated with weighted mean square one, so
## coef = T %*% u removes both the scale and the location of the covariates.
## With an intercept the other columns are centered first: a covariate far from
## zero is nearly collinear with the constant, and the rank is judged without
## that. `rank` is the number of independent columns, `dependent` the names of
## the others; `T` and its inverse `Ti` are NULL when the rank is not full.
.gkwq_ortho <- function(X, w = rep(1, nrow(X))) {
  k <- ncol(X)
  cn <- colnames(X) %||% as.character(seq_len(k))
  use <- w > 0
  w <- w[use] / sum(w[use])
  M <- unname(X[use, , drop = FALSE])
  ## units first, so that the squares below neither overflow nor underflow
  unit <- if (nrow(M)) apply(abs(M), 2L, max) else rep(1, k)
  unit[!is.finite(unit) | unit == 0] <- 1
  M <- sweep(M, 2L, unit, `/`)
  int <- match("(Intercept)", cn)
  C <- Ci <- diag(k)
  raw <- sqrt(colSums(w * M^2))
  if (!is.na(int) && k > 1L) {
    center <- colSums(w * M)
    center[int] <- 0
    M <- sweep(M, 2L, center)
    C[int, -int] <- -center[-int]
    Ci[int, -int] <- center[-int]
  }
  s <- sqrt(colSums(w * M^2))
  ## a column that is constant up to rounding is the intercept again
  zero <- !is.finite(s) | s <= 1e-10 * raw
  s[zero] <- 1
  M <- sweep(M, 2L, s, `/`)
  M[, zero] <- 0
  q <- qr(sqrt(w) * M, tol = 1e-7)
  if (q$rank < k) {
    return(list(rank = q$rank, dependent = cn[sort(q$pivot[seq_len(k) > q$rank])],
                T = NULL, Ti = NULL))
  }
  R <- qr.R(q)
  R <- R * sign(diag(R))
  list(rank = k, dependent = character(0),
       T = C %*% (backsolve(R, diag(k)) / s) / unit,
       Ti = sweep(sweep(R, 2L, s, `*`) %*% Ci, 2L, unit, `*`))
}

## Basis of all coefficients, block diagonal by part. The parts named in
## `boxed` have bounds on their coefficients, which only a diagonal block keeps
## as bounds; those are scaled by the size of their columns.
.gkwq_basis <- function(md, parts, boxed = character(0)) {
  p <- sum(vapply(parts, function(q) ncol(md$X[[q]]), integer(1)))
  Tm <- Ti <- matrix(0, p, p)
  i <- 0L
  for (part in parts) {
    Xp <- md$X[[part]]
    k <- ncol(Xp)
    if (!k) next
    b <- if (part %in% boxed) list(T = NULL) else .gkwq_ortho(Xp, md$weights)
    if (is.null(b$T) || !all(is.finite(b$T)) || !all(is.finite(b$Ti))) {
      s <- sqrt(colSums(md$weights * Xp^2) / sum(md$weights))
      s[!is.finite(s) | s <= 0] <- 1
      b <- list(T = diag(1 / s, k), Ti = diag(s, k))
    }
    j <- i + seq_len(k)
    Tm[j, j] <- b$T
    Ti[j, j] <- b$Ti
    i <- i + k
  }
  list(T = Tm, Ti = Ti)
}

## The basis stored in a fit; the identity when there is none.
.gkwq_fit_basis <- function(object) {
  object$basis %||% {
    I <- diag(length(object$coefficients))
    list(T = I, Ti = I)
  }
}

## Names of the variables of a terms object as model.frame() labels them:
## "x", "log(x)", "factor(k)".
.gkwq_term_vars <- function(tt) {
  vapply(as.list(attr(tt, "variables"))[-1L], deparse1, character(1))
}

## Terms of one part. The quantile part carries the response, as terms() does
## for other models. `predvars` comes from the model frame, so that poly(),
## scale() and splines keep the basis of the fit when evaluated in new data.
.gkwq_part_terms <- function(fobj, data, k, mf) {
  mtk <- stats::terms(fobj, data = data, rhs = k, lhs = as.integer(k == 1L))
  full <- attr(mf, "terms")
  idx <- match(.gkwq_term_vars(mtk), .gkwq_term_vars(full))
  pv <- as.list(attr(full, "predvars"))[-1L]
  if (length(pv) && !anyNA(idx)) {
    attr(mtk, "predvars") <- as.call(c(quote(list), pv[idx]))
  }
  mtk
}

.getXlevels <- function(Terms, m) stats::.getXlevels(Terms, m)

.gkwq_validate_y <- function(y, eps_y) {
  if (!is.numeric(y)) stop("the response must be numeric.", call. = FALSE)
  if (!length(y)) {
    stop("no observations remain after subsetting and na.action.", call. = FALSE)
  }
  if (anyNA(y)) stop("the response contains NA after na.action.", call. = FALSE)
  if (any(y <= 0 | y >= 1)) {
    n_bad <- sum(y <= 0 | y >= 1)
    stop(sprintf(
      "the response must lie strictly in (0,1); %d value%s at or outside the boundary. Exact 0s and 1s are outside the family's support and cannot be clamped away honestly.",
      n_bad, if (n_bad == 1L) "" else "s"), call. = FALSE)
  }
  pmin(pmax(y, eps_y), 1 - eps_y)
}

## A simulated response on the scale of the fit. A draw beyond the last double
## next to 0 or 1 arrives as exactly 0 or 1, so it goes to the eps_y limit as
## every other draw outside it does. NULL when a draw is missing or outside
## [0,1], or when a value stays at 0 or 1, where there is no density: eps_y = 0,
## or an eps_y of 2^-54 or less, for which 1 - eps_y is 1.
.gkwq_sim_y <- function(y, eps_y) {
  if (!is.numeric(y) || !length(y) || anyNA(y) || any(y < 0 | y > 1)) {
    return(NULL)
  }
  y <- pmin(pmax(y, eps_y), 1 - eps_y)
  if (any(y <= 0 | y >= 1)) NULL else y
}

## Coefficient names are "part:term", and the order here IS the order the tape
## stacks its ADREPORTs, so sdreport's covariance needs no reordering.
.gkwq_coef_names <- function(X, parts) {
  unlist(lapply(parts, function(p) {
    cn <- colnames(X[[p]])
    if (is.null(cn) || !length(cn)) character(0) else paste0(p, ":", cn)
  }), use.names = FALSE)
}

## Offsets declared as offset() terms inside one formula part. attr(, "offset")
## indexes the part's own variable list, so the expressions are matched by name
## against the columns of the already-built model frame; nothing is re-evaluated.
.gkwq_part_offset <- function(mtk, mf, n) {
  idx <- attr(mtk, "offset")
  if (is.null(idx) || !length(idx)) return(rep(0, n))
  vars <- as.character(attr(mtk, "variables"))[-1L]
  cols <- match(vars[idx], names(mf))
  cols <- cols[!is.na(cols)]
  if (!length(cols)) return(rep(0, n))
  Reduce(`+`, lapply(mf[cols], as.numeric))
}

## Exact weighted quantile minimizing sum(w_i * rho_tau(x_i - q)).
## Drops non-positive or non-finite weights; scales weights by max(w) to avoid
## overflow, short-circuits boundary probabilities 0 and 1, and breaks flat
## interior ties symmetrically at the midpoint (matching type = 2).
.gkwq_wquantile <- function(x, w, probs) {
  keep <- is.finite(x) & is.finite(w) & w > 0
  x <- x[keep]; w <- w[keep]
  m <- length(x)
  if (m == 0L) return(rep(NA_real_, length(probs)))
  ord <- order(x)
  x <- x[ord]; w <- w[ord]
  w <- w / max(w)
  cw <- cumsum(w) / sum(w)
  vapply(probs, function(p) {
    if (!is.finite(p)) return(NA_real_)
    if (p <= 0) return(x[1L])
    if (p >= 1) return(x[m])
    idx <- which(cw >= p)[1L]
    if (is.na(idx)) idx <- m
    if (idx < m && cw[idx] == p) 0.5 * (x[idx] + x[idx + 1L]) else x[idx]
  }, numeric(1))
}

## Results over the sample, with NA in the rows that na.exclude left out. Data
## frames and attributes are kept; without na.exclude `x` comes back as it is.
.gkwq_pad <- function(object, x) {
  omit <- object$na.action
  if (!inherits(omit, "exclude")) return(x)
  if (is.list(x) && !is.data.frame(x)) return(lapply(x, .gkwq_pad, object = object))
  k <- rep(NA_integer_, NROW(x) + length(omit))
  k[-omit] <- seq_len(NROW(x))
  if (is.null(dim(x))) {
    out <- x[k]
    if (!is.null(names(x))) names(out)[omit] <- names(omit)
    return(out)
  }
  out <- x[k, , drop = FALSE]
  if (is.data.frame(x)) {
    rownames(out) <- NULL
  } else if (!is.null(rownames(x))) {
    rownames(out)[omit] <- names(omit)
  }
  out
}

## Mean with prior weights; the plain mean when the weights are all equal.
.gkwq_wmean <- function(x, w = NULL) {
  if (is.null(w) || all(w == w[1L])) return(mean(x))
  sum((w * x)[w > 0]) / sum(w)
}

`%||%` <- function(x, y) if (is.null(x)) y else x

## Name of a quantile level, each formatted on its own so that 0.5 is "0.5" also
## beside 0.25. Levels that seven digits do not tell apart are written in full.
.gkwq_tau_label <- function(tau) {
  out <- vapply(tau, function(t) format(t, digits = 7L), character(1))
  if (anyDuplicated(out[!duplicated(tau)])) {
    out <- vapply(tau, function(t) format(t, digits = 17L), character(1))
  }
  out
}
