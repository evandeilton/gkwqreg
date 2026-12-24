# Test of equal slopes across quantile levels

Refits the model at each level of a grid and tests, with a Wald
statistic built on the joint covariance of the separate fits, whether
the slopes of the quantile part are the same at every level. The
covariance comes from the stacked influence functions of the fits, so it
accounts for their being computed on the same data and does not assume
that any of the models holds.

## Usage

``` r
slope_equality_test(object, taus, reduced = FALSE)
```

## Arguments

- object:

  A `"gkwqreg"` fit with an intercept and at least one covariate in the
  quantile part.

- taus:

  Two or more distinct quantile levels in (0, 1).

- reduced:

  Logical; use the reduced-rank statistic?

## Value

An object of class `"htest"` with the Wald statistic, its degrees of
freedom and p-value, and the additional components `estimates` (slopes
by level, one row per level), `covariance` (of the stacked contrasts, in
the scaled units), `eigenvalues` (of that covariance), `rcond` (its
reciprocal condition number) and `taus`.

## Details

The hypothesis is about the best approximations to the data within each
of the `length(taus)` models: it says that their slopes coincide. With a
link that is not coherent, at most one of those models can contain a
given law with non-constant quantiles, so the statistic compares
projections, not a sequence of true quantile curves.

Under the canonical link with constant outer shapes the estimated slopes
are the same at every level in every sample, the covariance of their
differences is zero and the statistic is undefined; the function stops
in that case. Use
[`heterogeneity_test()`](https://evandeilton.github.io/gkwqreg/reference/heterogeneity_test.md)
there.

With three or more levels and slopes close to zero, the covariance of
the contrasts is close to singular and the chi-squared reference with
`(K - 1) * q` degrees of freedom is not justified (`q` is the number of
slopes). `reduced = TRUE` keeps the `q` leading eigen-directions of that
covariance and refers the statistic to a chi-squared law with `q`
degrees of freedom; away from zero slopes it then tests `q` linear
combinations of the contrasts only. With two levels the two versions
coincide. Slopes are put in units of the standard deviation of their
covariates before the statistic is formed, so neither version depends on
the unit or the origin of a covariate.

## Bounds

With bounds set through
[`gkwq_control()`](https://evandeilton.github.io/gkwqreg/reference/gkwq_control.md),
a coefficient that ends on a bound at some level is held fixed there and
a warning names the level; the test stops when the coefficient is one of
the slopes under test.

## See also

[`incoherence_index()`](https://evandeilton.github.io/gkwqreg/reference/incoherence_index.md),
[`heterogeneity_test()`](https://evandeilton.github.io/gkwqreg/reference/heterogeneity_test.md),
[`quantile_process()`](https://evandeilton.github.io/gkwqreg/reference/quantile_process.md).

## Examples

``` r
set.seed(1)
d <- data.frame(x = runif(300))
d$y <- gkwdist::rkw(300, alpha = exp(0.2 + 0.8 * d$x), beta = exp(0.3 + d$x))
fit <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta")
slope_equality_test(fit, taus = c(0.25, 0.75))
#> 
#>  Stacked Wald test of equal slopes across quantile levels
#> 
#> data:  y ~ x | 1; tau = 0.25, 0.75
#> W = 0.26478, df = 1, p-value = 0.6069
#> sample estimates:
#>                x
#> 0.25 -0.08937963
#> 0.75 -0.14066932
#> 
```
