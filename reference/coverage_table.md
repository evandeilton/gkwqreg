# Coverage of the fitted quantiles

Compares the nominal level of the fitted conditional quantiles with the
share of the responses that fall at or below them, over the sample and
within groups of a covariate. A fit defines a conditional law for every
observation, so the comparison is available at any level, not only at
the level of the fit.

## Usage

``` r
coverage_table(
  object,
  taus = c(0.1, 0.25, 0.5, 0.75, 0.9),
  by = NULL,
  groups = 3L,
  newdata = NULL
)
```

## Arguments

- object:

  A fit of class `"gkwqreg"`.

- taus:

  Levels at which the coverage is computed.

- by:

  Optional grouping: a vector with one value per observation, or a
  one-sided formula or character string naming a variable of the model
  frame (of `newdata` when it is given). A numeric variable with more
  than `groups` distinct values is cut at its quantiles; observations
  with a missing value of `by` enter the whole sample only.

- groups:

  Number of groups for a numeric `by`.

- newdata:

  Optional data frame on which the coverage is computed instead of the
  estimation sample. It must hold the response and every variable that
  the model took from its data; nothing is taken from the workspace in
  their place. The response must lie in (0, 1); rows with a missing
  value are left out. Case weights are not used with `newdata`.

## Value

An object of class `"gkwq_coverage"`, a list with

- `table`:

  a data frame with columns `group`, `n` (rows), `tau`, `coverage`, `se`
  and `z`; the group `"(all)"` is the whole sample.

- `pit`:

  the values \\u_i\\.

- `ks`:

  the Kolmogorov–Smirnov distance between the \\u_i\\ and the uniform
  law (unweighted, over the rows with positive weight).

- `taus`, `by`:

  the levels and the label of the grouping.

- `n_dropped`:

  the number of observations with positive weight and no finite \\u_i\\,
  left out.

## Details

The function works with the probability integral transform \\u_i = F(y_i
\mid x_i)\\ of the fitted law: the response is at or below the fitted
\\\tau\\-quantile exactly when \\u_i \le \tau\\. Under a correctly
specified model the \\u_i\\ are close to uniform, and the coverage at
level \\\tau\\ has standard error about \\\sqrt{\tau(1-\tau)/n}\\, which
is the `se` reported; it ignores the estimation of the parameters, and
so overstates the sampling variation of the in-sample coverage. `z` is
the deviation from the nominal level in units of `se`, to be read as a
guide rather than as a test.

Coverage within groups shows where a model fails: a law that is
calibrated over the whole sample can still place its lower quantiles too
low for small values of a covariate and too high for large ones.

Case weights are read as replication counts, as in the likelihood: the
shares are weighted and `n` in the standard error is the sum of the
weights. Observations with zero weight are left out throughout,
including from the quantiles that cut a numeric `by`.

## See also

[`residuals.gkwqreg()`](https://evandeilton.github.io/gkwqreg/reference/residuals.gkwqreg.md)
for quantile residuals, which carry the same information on the normal
scale.

## Examples

``` r
set.seed(1)
d <- data.frame(x = runif(400))
d$y <- gkwdist::rkw(400, alpha = exp(0.2 + 0.8 * d$x), beta = 2)
fit <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta")
coverage_table(fit, by = ~ x)
#> Coverage of the fitted quantiles, by x
#>                  n tau=0.1 tau=0.25 tau=0.5 tau=0.75 tau=0.9
#> (all)          400   0.095    0.218   0.498    0.765   0.900
#> [0.0131,0.333] 134   0.149    0.261   0.575    0.754   0.866
#> (0.333,0.644]  133   0.098    0.203   0.496    0.752   0.902
#> (0.644,0.996]  133   0.038    0.188   0.421    0.789   0.932
#> Largest deviation from the nominal level: 2.4 standard errors.
#> Kolmogorov-Smirnov distance of the PIT from uniform: 0.0437
```
