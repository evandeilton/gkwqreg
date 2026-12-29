# Incoherence index of a fitted model

Measures how much the slopes of a fitted quantile regression would
depend on the quantile level if the fitted law were the truth. For each
level \\\tau_k\\ of a grid, the fitted conditional quantile is taken to
the scale of the quantile link, \\G_k(x) = g\\Q\_{\tau_k}(x)\\\\, and
projected on the columns of the quantile design, after removing any
offset of the quantile part. The index is the share of the variation of
the \\G_k\\ that the projection leaves out, \$\$\iota^2 = \frac{\sum_k
\omega_k E\\(G_k - \Pi G_k)^2\\} {\sum_k \omega_k
\mathrm{Var}(G_k)},\$\$ with expectations over the rows of the data.
\\\iota = 0\\ means that the fitted law is, at every level of the grid,
a member of the same regression model with the same link; \\\iota \> 0\\
means that a refit at another level fits a different model.

## Usage

``` r
incoherence_index(
  object,
  taus = c(0.1, 0.25, 0.5, 0.75, 0.9),
  omega = NULL,
  level = 0.95,
  se = TRUE
)

# S3 method for class 'gkwq_incoherence'
print(x, digits = 4, ...)
```

## Arguments

- object:

  A `"gkwqreg"` fit whose quantile design spans a constant.

- taus:

  Grid of quantile levels in (0, 1). The level of the fit need not be in
  the grid.

- omega:

  Positive weights of the levels, recycled and normalized to sum to one.
  Defaults to equal weights.

- level:

  Confidence level of the interval for \\\iota\\.

- se:

  Logical; compute the standard error? It needs the per-observation
  scores, which cost a numerical Jacobian of the log-likelihood.
  Coefficients on a bound set through
  [`gkwq_control()`](https://evandeilton.github.io/gkwqreg/reference/gkwq_control.md)
  are held fixed in it, with a warning.

- x:

  A `"gkwq_incoherence"` object.

- digits:

  Number of significant digits to print.

- ...:

  Unused.

## Value

An object of class `"gkwq_incoherence"`: a list with components `iota`
(the index), `iota2` (its square), `se` and `conf.int` (for \\\iota\\),
`level` (the confidence level of `conf.int`), `profile` (a data frame
with one row per level: `tau`, `omega` and the level index `iota_k`, the
same ratio computed at that level alone), `taus`, `link`, `family`,
`anchor`, `tau` (the level of the fit) and `single_law`.

## Details

The index is a property of the fitted model, not a test about the data.
Under the canonical link with constant outer shapes it is zero in every
sample, whatever the data, so a zero does not say that the data follow a
coherent law, and a logit fit to data from a coherent law has a positive
index. Use
[`heterogeneity_test()`](https://evandeilton.github.io/gkwqreg/reference/heterogeneity_test.md)
for evidence on whether effects vary with the level.

The standard error comes from the delta method on the influence function
of \\\hat\iota^2\\, which adds the sampling variation of the
coefficients to that of the design. It is valid for \\\iota\\ away from
zero. Near zero slopes \\\iota\\ behaves like the norm of the slope
vector and is not asymptotically normal, so the interval should not be
read there. The standard error is `NA` for weighted fits, for fits
without the observed information, and when the index is numerically
zero.

## See also

[`slope_equality_test()`](https://evandeilton.github.io/gkwqreg/reference/slope_equality_test.md),
[`heterogeneity_test()`](https://evandeilton.github.io/gkwqreg/reference/heterogeneity_test.md),
[`gkwqreg()`](https://evandeilton.github.io/gkwqreg/reference/gkwqreg.md).

## Examples

``` r
set.seed(1)
d <- data.frame(x = runif(200))
d$y <- gkwdist::rkw(200, alpha = 2, beta = exp(0.3 + 1.2 * d$x))
fit_logit <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta")
incoherence_index(fit_logit, se = FALSE)
#> Incoherence index (family kw, anchor beta, link logit, fit at tau = 0.5)
#>   iota = 0.02668
#> 
#> By level:
#>   tau omega    iota_k
#>  0.10   0.2 2.565e-02
#>  0.25   0.2 1.521e-02
#>  0.50   0.2 8.569e-16
#>  0.75   0.2 1.851e-02
#>  0.90   0.2 3.704e-02

## zero by construction under the canonical link
fit_canon <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta",
                     link = c(mu = "canonical"))
incoherence_index(fit_canon)$iota
#> [1] 0
```
