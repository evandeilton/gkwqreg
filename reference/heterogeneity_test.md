# Likelihood-ratio test of level-varying effects

Under the canonical link, a covariate has the same effect on every
quantile, on the scale of the link, unless it also enters an inner shape
of the anchor (`alpha` under the `"beta"` anchor; `alpha` and `beta`
under the `"lambda"` anchor). This function tests the regressions in
those inner shapes: the null model keeps each of them constant, the
alternative is the fit supplied. Both are the same model at every
quantile level, so the statistic does not depend on `tau`.

## Usage

``` r
heterogeneity_test(object)
```

## Arguments

- object:

  A `"gkwqreg"` fit with the canonical link and a regression in at least
  one inner shape. Each tested shape needs a design that spans a
  constant.

## Value

An object of class `"htest"` with the likelihood-ratio statistic, its
degrees of freedom and p-value, and the additional components `loglik`
(null and alternative), `tested` (the shapes whose regressions are
tested) and `null.coefficients`.

## Details

The statistic is referred to a chi-squared law with as many degrees of
freedom as the dimension removed from the inner designs. That reference
needs the null model to be identified with a nonsingular information. It
fails for the `"lambda"` anchor at `beta = 1` when the covariates of
`alpha` lie in the span of the quantile design, where the regression in
`alpha` is absorbed by the linear predictor.

When an outer shape varies with the covariates the fit is not a single
law across levels; the test is still a valid comparison of nested models
at the level of the fit, and a warning says that it no longer bears on
every level.

## See also

[`incoherence_index()`](https://evandeilton.github.io/gkwqreg/reference/incoherence_index.md),
[`slope_equality_test()`](https://evandeilton.github.io/gkwqreg/reference/slope_equality_test.md),
[`boot_lrtest()`](https://evandeilton.github.io/gkwqreg/reference/boot_lrtest.md),
[`anova.gkwqreg()`](https://evandeilton.github.io/gkwqreg/reference/anova.gkwqreg.md).

## Examples

``` r
set.seed(1)
d <- data.frame(x = runif(300))
d$y <- gkwdist::rkw(300, alpha = exp(0.2 + 0.8 * d$x), beta = exp(0.3 + d$x))
fit <- gkwqreg(y ~ x | x, data = d, family = "kw", anchor = "beta",
               link = c(mu = "canonical"))
heterogeneity_test(fit)
#> 
#>  Likelihood-ratio test of level-varying effects (canonical link)
#> 
#> data:  y ~ x | x; constant alpha under the null
#> LR = 6.7491, df = 1, p-value = 0.00938
#> 
```
