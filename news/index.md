# Changelog

## gkwqreg 1.0.0

### Changes that can affect existing code

- A rank-deficient design is an error that names the columns to remove.
  Before, the fit was returned with a warning and without usable
  standard errors. This includes a factor level found only in rows with
  zero weight.
- [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`marginal_effects()`](https://evandeilton.github.io/gkwqreg/reference/marginal_effects.md)
  and
  [`quantile_process()`](https://evandeilton.github.io/gkwqreg/reference/quantile_process.md)
  use the `vcov_type` of
  [`gkwq_control()`](https://evandeilton.github.io/gkwqreg/reference/gkwq_control.md),
  as [`summary()`](https://rdrr.io/r/base/summary.html) did. Results
  change for fits with `vcov_type = "sandwich"`.
- [`vuong_test()`](https://evandeilton.github.io/gkwqreg/reference/vuong_test.md)
  stops when one model is contained in the other through its covariates,
  as `y ~ x` in `y ~ x + z`; it returned a p-value that favored the
  smaller model too often. It also stops when two anchors give the same
  model or nested ones. The help page explains overlapping models.
- [`anova()`](https://rdrr.io/r/stats/anova.html) checks that
  covariates, links and offsets are nested, and gives `NA` with a
  warning when they are not. It refuses fits with different responses or
  weights.
  [`boot_lrtest()`](https://evandeilton.github.io/gkwqreg/reference/boot_lrtest.md)
  stops when the models are not nested.
- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html) return `NA` in the
  rows left out by `na.action = na.exclude`, so that they line up with
  the data.
- With unequal weights,
  [`marginal_effects()`](https://evandeilton.github.io/gkwqreg/reference/marginal_effects.md),
  the parameter and residual summaries of
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`identifiability_check()`](https://evandeilton.github.io/gkwqreg/reference/identifiability_check.md),
  [`check_crossing()`](https://evandeilton.github.io/gkwqreg/reference/check_crossing.md)
  and the starting values of the quantile part use weighted averages.
  [`?gkwqreg`](https://evandeilton.github.io/gkwqreg/reference/gkwqreg.md)
  has a section on weights.
- [`formula()`](https://rdrr.io/r/stats/formula.html) returns the
  formula as it was given. For `y ~ x`, it returned `y ~ x | 1`.
- [`update()`](https://rdrr.io/r/stats/update.html) reads `subset`,
  `weights` and `offset` in `data` first, as
  [`gkwqreg()`](https://evandeilton.github.io/gkwqreg/reference/gkwqreg.md)
  does, so a column comes before a local variable of the same name. An
  extra argument without a name is an error.
- [`terms()`](https://rdrr.io/r/stats/terms.html) of the quantile part
  includes the response, so
  [`lmtest::waldtest()`](https://rdrr.io/pkg/lmtest/man/waldtest.html)
  works. A response that is also a term of that part is dropped with a
  warning.
- All weights equal to zero, infinite weights, and values of `maxit`,
  `reltol`, `eps_y`, `eps_mu` and `tiny` out of range are errors.

### Fixes

- [`predict()`](https://rdrr.io/r/stats/predict.html) and every function
  that takes `newdata` evaluate the terms
  [`poly()`](https://rdrr.io/r/stats/poly.html),
  [`scale()`](https://rdrr.io/r/base/scale.html), `ns()` and `bs()` with
  the basis of the fit. Before, the basis was computed again from the
  new rows and the predictions were wrong, mostly without a warning.
  Coefficients and in-sample results are unaffected.
- [`predict()`](https://rdrr.io/r/stats/predict.html) works with
  `factor(k)` in the formula when `newdata` has only some of the levels,
  and stops at a level that the fit has not seen.
- The likelihood is right when `y^alpha` or `mu^alpha` is below the
  smallest double, which happens for a response concentrated around its
  quantile (a coefficient of variation well below 1%) or for a large
  `alpha`. The search stopped at that point, below the maximum, in every
  family but `beta` and `mc`, and `kw` usually reported convergence.
  With a constant response, `kw` now reports that it did not converge,
  as the other families did.
- Fits of `mc` and `gkw` with a small `gamma`, typical of U-shaped
  responses, use the right quantile of the beta generator when it is
  below the smallest double. Before, the fitted values of such a fit
  were not the `tau`-quantile. The log-likelihood of an affected fit can
  be lower than before.
- Residuals, [`simulate()`](https://rdrr.io/r/stats/simulate.html) and
  predictions use `log(beta)`, so they stay finite when `beta` is too
  large for a double. Upper-tail probabilities below 1e-308 are no
  longer cut off.
- A covariate far from zero, such as a calendar year or a time stamp,
  gives the same log-likelihood, slopes, standard errors and profile
  intervals as the centered one, without a warning about the information
  matrix. `cond_number` is smaller for such designs. An origin more than
  about 1e7 times the spread of the covariate can still give a false
  warning of non-convergence.
- Standard errors of narrow likelihoods are computed with a smaller
  step, and a failure to compute the information matrix gives a warning.
- The covariate values of rows with zero weight, if finite, have no
  effect on the fit. An extreme value there could leave the
  log-likelihood as `NaN`.
- A likelihood-ratio statistic that is negative only by optimizer
  tolerance, common when `delta = 0`, is zero instead of a warning.
- [`update()`](https://rdrr.io/r/stats/update.html) accepts `subset` and
  `weights` that name columns of `data`, and can change the formula and
  move to a smaller family in the same call. The fits inside a
  multi-level object carry their own level in the call, so
  [`update()`](https://rdrr.io/r/stats/update.html) and
  [`compare_families()`](https://evandeilton.github.io/gkwqreg/reference/compare_families.md)
  work on each of them.
- [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) of several fits return a
  table with one row per fit. Before, they returned the value of the
  first fit only.
- `gkwq_boot(type = "parametric")` and
  [`boot_lrtest()`](https://evandeilton.github.io/gkwqreg/reference/boot_lrtest.md)
  keep a replicate in which a simulated response rounds to exactly 0 or
  1, as happens when the fitted density is unbounded at that end.
  Before, the replicate was dropped and counted as not converged.
- [`compare_families()`](https://evandeilton.github.io/gkwqreg/reference/compare_families.md)
  shows the error message of a family that could not be fitted.
- The documentation states when two anchors give the same model: when
  the nuisance parameters have a free value at every distinct covariate
  pattern. Regressing them on the same continuous covariates as the
  quantile brings the two models closer but does not make them equal.

## gkwqreg 0.2.4

- The log-likelihood keeps its precision when `delta` is very large, and
  so do its derivatives, although they can still be non-finite at
  extreme values, above all in the `beta` and `bkw` families. The error
  in the value was about 0.001 per observation at `delta = 1e11` and
  several units above 1e14, so a search that ran off to such values
  could report a likelihood it did not have. Fits with moderate
  parameter values are unaffected.
- The default starting values lead to a lower maximum of the likelihood
  much less often. Fits of `kkw`, `gkw` and `mc` now search from the
  usual start and from two fixed points, and keep the best result; `bkw`
  and `beta` search once, without the intercept-only pre-fit. Estimates
  of these five families can change where an earlier fit had stopped at
  a lower maximum, which can still happen, above all for `gkw`.
  `start_method = "ols"` runs a single search.

## gkwqreg 0.2.3

- The fit no longer depends on the units of the covariates. A covariate
  with very large or very small values could stop the search short of
  the maximum, or leave the fit without standard errors, often without a
  warning. The condition number of the information matrix is now free of
  units too, so its value differs from the one of earlier versions.
- When `nlminb` stops without convergence, L-BFGS-B continues from its
  last point and `nlminb` runs once more. Fits with bounds gain most:
  they could end well below the maximum.
- [`gkwqreg()`](https://evandeilton.github.io/gkwqreg/reference/gkwqreg.md)
  warns when fitted quantiles are at the limit set by `eps_mu`, and
  reports a fit with all of them there as not converged (code 98). It
  also warns when the information matrix is singular.
- [`boot_lrtest()`](https://evandeilton.github.io/gkwqreg/reference/boot_lrtest.md)
  refits a larger model that ends below the null one from the null
  estimates. Before, the statistic of such a replicate was set to zero.
- [`incoherence_index()`](https://evandeilton.github.io/gkwqreg/reference/incoherence_index.md)
  keeps its precision for quantiles that round to 0 or 1.

## gkwqreg 0.2.2

- [`vuong_test()`](https://evandeilton.github.io/gkwqreg/reference/vuong_test.md)
  reads weights as replication counts, as the rest of the package does:
  a weighted fit now gives the statistic of the replicated rows. Before,
  the statistic of a weighted fit was only approximate. Unweighted fits
  are unaffected.
- [`vuong_test()`](https://evandeilton.github.io/gkwqreg/reference/vuong_test.md)
  warns when a fit did not report convergence.
- [`compare_families()`](https://evandeilton.github.io/gkwqreg/reference/compare_families.md)
  lists the families that did not converge after the converged ones and
  names them in a warning. Before, such a fit could take a place in the
  ranking by AIC.
- [`marginal_effects()`](https://evandeilton.github.io/gkwqreg/reference/marginal_effects.md)
  returns `NA`, with a warning, for the standard error of an effect
  without a positive variance. Before, it returned zero.
- Quantile levels are named as they are written: `"tau=0.5"` and `"0.5"`
  also beside `0.25`, where they were `"tau=0.50"` and `"0.50"`. Code
  that selects a fit or a column by the padded name needs the new one.

## gkwqreg 0.2.1

- The model-based covariance is now named for what it is: `"observed"`
  is the default `type` of [`vcov()`](https://rdrr.io/r/stats/vcov.html)
  and `vcov_type` of
  [`gkwq_control()`](https://evandeilton.github.io/gkwqreg/reference/gkwq_control.md),
  and [`summary()`](https://rdrr.io/r/base/summary.html) prints that
  label. `"expected"` is still accepted as a synonym and returns the
  same matrix, so existing code runs unchanged.
- [`boot_lrtest()`](https://evandeilton.github.io/gkwqreg/reference/boot_lrtest.md)
  gains `null_starts`, additional starting values for the null model,
  used on the observed response and on every replicate. It stops when
  that search reaches a higher log-likelihood than the null fit, which
  would otherwise inflate the observed statistic.
- The confidence interval of
  [`incoherence_index()`](https://evandeilton.github.io/gkwqreg/reference/incoherence_index.md)
  no longer exceeds one.

## gkwqreg 0.2.0

- [`identifiability_check()`](https://evandeilton.github.io/gkwqreg/reference/identifiability_check.md)
  lists the strata of the singular set of the family of a fit, where two
  shapes enter the law only through a function of them, and measures how
  far the fitted shapes are from each.
  [`summary()`](https://rdrr.io/r/base/summary.html) reports the strata
  a fit is close to.
- [`coverage_table()`](https://evandeilton.github.io/gkwqreg/reference/coverage_table.md)
  compares the nominal level of the fitted quantiles with the share of
  responses at or below them, over the sample and within groups of a
  covariate, and returns the probability integral transform of the fit.
- [`gkwq_control()`](https://evandeilton.github.io/gkwqreg/reference/gkwq_control.md)
  gains `lower` and `upper`, box constraints on the coefficients of a
  part on the link scale. They stop a weakly identified shape from
  drifting without limit; the fit lists the coefficients that end on a
  bound in `at_bound`. Those coefficients are held fixed in the
  covariance: [`vcov()`](https://rdrr.io/r/stats/vcov.html) returns `NA`
  for them and the remaining standard errors are conditional on the
  bound. A bound on the quantile part sets `single_law` to `FALSE`,
  profile intervals are not available for a bounded fit, and the tests
  with a chi-squared reference warn when a coefficient is on a bound.
- [`boot_lrtest()`](https://evandeilton.github.io/gkwqreg/reference/boot_lrtest.md)
  gains `starts`, additional starting values for the larger model, used
  for the observed statistic and for every replicate. It now warns when
  one of the two fits did not report convergence.
- New diagnostics for coherence across quantile levels:
  [`incoherence_index()`](https://evandeilton.github.io/gkwqreg/reference/incoherence_index.md)
  measures how much the slopes of a fitted model would depend on the
  level if the fitted law were true;
  [`slope_equality_test()`](https://evandeilton.github.io/gkwqreg/reference/slope_equality_test.md)
  is a Wald test of equal slopes across separate fits, built on their
  joint covariance;
  [`heterogeneity_test()`](https://evandeilton.github.io/gkwqreg/reference/heterogeneity_test.md)
  is the likelihood-ratio test of level-varying effects under the
  canonical link.
- [`boot_lrtest()`](https://evandeilton.github.io/gkwqreg/reference/boot_lrtest.md)
  compares nested fits by a parametric bootstrap of the likelihood-ratio
  statistic, for hypotheses on the boundary of the parameter space.
- New quantile links `"loglog"` and `"canonical"`. The canonical link of
  the `alpha`, `beta` and `lambda` anchors makes the model log-linear in
  the anchored shape, so one fit gives the same slopes, log-likelihood
  and conditional law at every `tau`, and `predict(fit, tau = )` returns
  the quantiles of a refit at another level. Inner shapes may carry
  regressions. Under the `alpha` anchor `"loglog"` is the canonical link
  and is fitted as such. See *Coherent links* in
  [`?gkwqreg`](https://evandeilton.github.io/gkwqreg/reference/gkwqreg.md).
  This needs a constant in the quantile part and no regression on an
  outer shape; the new component `single_law` of the fit, reported by
  [`summary()`](https://rdrr.io/r/base/summary.html), says whether both
  hold.
- [`marginal_effects()`](https://evandeilton.github.io/gkwqreg/reference/marginal_effects.md)
  supports the new links. Under `"canonical"` it reports the total
  derivative of the quantile, including the path through the inner
  shapes and covariates that enter only there.

## gkwqreg 0.1.0

First release. Fixed-level parametric quantile regression for the seven
Generalized Kumaraswamy families.

### Features

- [`gkwqreg()`](https://evandeilton.github.io/gkwqreg/reference/gkwqreg.md)
  fits the conditional `tau`-quantile directly, for `kw`, `ekw`, `kkw`,
  `bkw`, `gkw`, `mc` and `beta`. A vector `tau` returns a `gkwqregs`
  container of independent fits.
- `anchor` selects which parameter is eliminated in favor of the
  quantile. It is a documented modeling argument, not an internal
  detail: two anchors give non-nested models of equal dimension unless
  the nuisance parameters are saturated.
- Full S3 surface.
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) returns
  conditional quantiles, not means; the class does not inherit from
  `gkwreg`, so a missing method errors rather than applying mean
  semantics.
- Quantile-specific diagnostics: `"tau-sign"` and `"check"` residuals, a
  calibration panel in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), and
  empirical coverage in
  [`summary()`](https://rdrr.io/r/base/summary.html).
- [`marginal_effects()`](https://evandeilton.github.io/gkwqreg/reference/marginal_effects.md),
  [`pinball()`](https://evandeilton.github.io/gkwqreg/reference/pinball.md),
  [`check_crossing()`](https://evandeilton.github.io/gkwqreg/reference/check_crossing.md),
  [`rearrange()`](https://evandeilton.github.io/gkwqreg/reference/rearrange.md),
  [`quantile_process()`](https://evandeilton.github.io/gkwqreg/reference/quantile_process.md),
  [`vuong_test()`](https://evandeilton.github.io/gkwqreg/reference/vuong_test.md),
  [`compare_families()`](https://evandeilton.github.io/gkwqreg/reference/compare_families.md),
  [`gkwq_boot()`](https://evandeilton.github.io/gkwqreg/reference/gkwq_boot.md),
  [`simulate()`](https://rdrr.io/r/stats/simulate.html),
  [`lrtest()`](https://evandeilton.github.io/gkwqreg/reference/lrtest.md).
- Wald, likelihood-ratio, profile, bootstrap and sandwich inference.
  `estfun()` and `bread()` are registered when `sandwich` is installed,
  so
  [`sandwich::sandwich()`](https://zeileis.codeberg.page/sandwich/reference/sandwich.html),
  [`sandwich::vcovCL()`](https://zeileis.codeberg.page/sandwich/reference/vcovCL.html)
  and
  [`lmtest::coeftest()`](https://rdrr.io/pkg/lmtest/man/coeftest.html)
  work directly.
  [`sandwich::vcovHC()`](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html)
  is not supported: it needs working residuals and a single design
  matrix aligned with the scores, which a multi-part model does not
  have. Use `vcov(type = "sandwich")` instead.

### Numerical notes

- Ships its own incomplete-beta atomic (`inst/include/gkwq_atomic.hpp`).
  In TMB before 1.9.27, the shape derivatives of `qbeta` are zero at
  some whole-number shapes; an optimizer reading that gradient leaves
  `delta` at its starting value and reports convergence.
  [`vignette("gkwqreg-design")`](https://evandeilton.github.io/gkwqreg/articles/gkwqreg-design.md)
  checks the package’s derivatives.
- One TMB template for all seven families, compiled at install time. No
  C++ toolchain is needed at run time and no template is compiled during
  `R CMD check`.
- The log-likelihood is a log-domain cascade, never routed through
  [`gkwdist::dgkw`](https://evandeilton.github.io/gkwdist/reference/dgkw.html),
  which returns `-Inf` for responses within about `1e-10` of 1 where the
  true log-density is finite.
- No branch on `asDouble()` of anything parameter-dependent. Such a
  branch is frozen into the tape at the starting values, so the gradient
  the optimizer later reads belongs to a different function.
- Observed information from `optimHess` on the AD gradient, never
  `obj$he()` and never the naive `J'HJ` sandwich of the unreparametrized
  Hessian.
- Weights and offsets are applied inside the likelihood.

### Hardening and fixes

- `inst/include/gkwq_atomic.hpp`: factored `exp(L)` out of the
  incomplete-beta series derivatives so `L - log_dbeta` cancels
  algebraically (`x*(1-x)/peff`), avoiding `0 * Inf` NaNs in far tails
  and cancellation at large shapes, and guarded `qbeta_safe` against
  underflow to `0` or `1`.
- `src/gkwqreg.cpp`: aligned `hoisted` clamping with the observation
  loop, clamped `delta >= 0` for non-log links (mirrored in
  [`predict()`](https://rdrr.io/r/stats/predict.html)), guarded 0-column
  quantile design matrices and `delta * log(1 - v^lambda)` underflow,
  and aligned `REPORT(bic)` with `log(sum(w))`.
- [`gkwqreg()`](https://evandeilton.github.io/gkwqreg/reference/gkwqreg.md):
  safely handles no-intercept, factor-only, rank-deficient and single
  0-column formula parts; rejects 0-total-parameter models (`y ~ 0 | 0`)
  before reaching TMB; aligns the `offset` argument with `subset` and
  `na.action` inside
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html); validates
  `start_method = "user"` lengths; maps `reltol` to `factr` for
  `method = "L-BFGS-B"`; checks gradient finiteness at candidate starts
  and reported optima; removes spurious `NaNs produced` warnings on
  non-PD information matrices; and fixes double evaluation of
  `subset`/`weights`/`offset` in multi-`tau` fits.
- [`gkwq_boot()`](https://evandeilton.github.io/gkwqreg/reference/gkwq_boot.md):
  resamples per-part design matrices, offsets, weights and response
  directly via `.gkwq_fit_one()` (with `hessian = FALSE`), supporting
  inline transformations ([`log()`](https://rdrr.io/r/base/Log.html),
  [`I()`](https://rdrr.io/r/base/AsIs.html),
  [`poly()`](https://rdrr.io/r/stats/poly.html)) without leaking caller
  scope and checking column rank on positive-weight rows.
- [`summary()`](https://rdrr.io/r/base/summary.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`pinball()`](https://evandeilton.github.io/gkwqreg/reference/pinball.md),
  [`coef.gkwqregs()`](https://evandeilton.github.io/gkwqreg/reference/gkwqregs-methods.md),
  [`fitted.gkwqregs()`](https://evandeilton.github.io/gkwqreg/reference/gkwqregs-methods.md),
  [`vuong_test()`](https://evandeilton.github.io/gkwqreg/reference/vuong_test.md)
  and
  [`plot.gkwq_process()`](https://evandeilton.github.io/gkwqreg/reference/plot.gkwq_process.md):
  exact weighted null quantile for `pseudo_r1` and weighted diagnostic
  panels 4–5, with the panel 5 band on the Kish effective bin size;
  cached
  [`pinball()`](https://evandeilton.github.io/gkwqreg/reference/pinball.md)
  when `y = FALSE`; safe matrix/list returns for single-coefficient and
  multi-part `gkwqregs` extractors;
  [`vuong_test()`](https://evandeilton.github.io/gkwqreg/reference/vuong_test.md)
  allows link/offset and cross-anchor comparisons while rejecting
  mismatched weights or observations; and
  [`plot.gkwq_process()`](https://evandeilton.github.io/gkwqreg/reference/plot.gkwq_process.md)
  handles `hessian = FALSE` and named `reference` vectors cleanly.
- [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`marginal_effects()`](https://evandeilton.github.io/gkwqreg/reference/marginal_effects.md)
  and the other `newdata` methods evaluate the `offset` argument of
  [`gkwqreg()`](https://evandeilton.github.io/gkwqreg/reference/gkwqreg.md)
  in `newdata`; it was previously dropped there.
- [`gkwqreg()`](https://evandeilton.github.io/gkwqreg/reference/gkwqreg.md)
  stops when `subset`, `weights` or `offset` cannot be evaluated,
  instead of fitting without them.
- Incomplete-beta derivatives (`beta` family anchor and `qbeta_safe`)
  switch to the reflected series when the direct one would need more
  terms than it runs, which gave wrong gradients for a large first shape
  near the mode.
- `log(1 - v^lambda)` in the log-density stays exact, with a finite
  gradient, once `log v` underflows (large `beta` with small `y^alpha`).
