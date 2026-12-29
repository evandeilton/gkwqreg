# Parametric bootstrap likelihood-ratio test

Compares two nested fits by the likelihood-ratio statistic and takes its
reference distribution from data simulated under the null fit, with both
models refitted to each simulated response. It is the route for
hypotheses on the boundary of the parameter space, such as a sub-family
against the family that contains it, where the chi-squared reference of
[`anova()`](https://rdrr.io/r/stats/anova.html) does not apply.

## Usage

``` r
boot_lrtest(
  null,
  alternative,
  R = 199L,
  seed = NULL,
  starts = NULL,
  null_starts = NULL
)
```

## Arguments

- null, alternative:

  Two `"gkwqreg"` fits of the same response at the same quantile level,
  `null` nested in `alternative`: the same anchor, the same or a smaller
  family, and in every part covariates, links and offsets that
  `alternative` can reproduce. An error otherwise.

- R:

  Number of bootstrap replicates.

- seed:

  Optional seed; the state of the random number generator is restored on
  exit.

- starts:

  Optional list of additional starting values for `alternative`, each a
  named list of coefficient vectors by part, like its `coef_list`; a
  single such list is also accepted.

- null_starts:

  Optional list of additional starting values for `null`, in the same
  form. When given, the null model is searched from the default starting
  values and from each of them, on the observed response and on every
  replicate; see Details.

## Value

An object of class `"htest"` with the observed statistic, the number of
replicates kept and the bootstrap p-value, and the additional components
`replicates` (the `R` bootstrap statistics, `NA` where a refit failed),
`loglik` (null and alternative) and `df` (the difference in dimension).

## Details

Responses are drawn from the fitted null law given the observed
covariates. A draw that rounds to exactly 0 or 1 is moved to `eps_y` or
`1 - eps_y`, the limits of
[`gkwq_control()`](https://evandeilton.github.io/gkwqreg/reference/gkwq_control.md).
The replicate is dropped when the value stays at 0 or 1: with
`eps_y = 0`, or with a draw at 1 and an `eps_y` so small that
`1 - eps_y` is 1. Without `starts`, each replicate refits the two models
from the original estimates, and from the default starting values if
that fails or leaves the larger model below the smaller one. A larger
model that is still below the smaller one, in a replicate or in the
observed statistic, is refitted from the estimates of the smaller one
when the two share the anchor and the links, and the likelihood that
refit attains counts even without convergence. A replicate in which a
model converges from none of its starting values is dropped; the p-value
is `(1 + #{LR* >= LR}) / (B + 1)` over the `B` replicates kept, and a
warning is issued when more than a tenth is dropped.

The likelihood of the larger families can have several local maxima, one
at the null model and another far from it. `starts` gives further
starting values for the larger model, each a list like its `coef_list`,
or one such list. The larger model is then refitted from the default
starting values and from each element of `starts`, on the observed
response and on every simulated one, and the best maximum is kept. The
observed statistic also counts the maximum of `alternative` itself: when
that fit did not come from the default starting values, include its
`coef_list` in `starts`, so that the observed statistic and its
replicates come from the same search. Do the same when `alternative` is
a `kkw`, `gkw` or `mc` fit: its default has three searches, and without
`starts` a replicate has one. Bounds set through
[`gkwq_control()`](https://evandeilton.github.io/gkwqreg/reference/gkwq_control.md)
in the two fits apply to every refit, and starting values outside them
are moved inside.

The likelihood of the null model can have several local maxima too. By
default `null` is taken as its maximum on the observed response, and on
each simulated response the null model is refitted from the coefficients
of `null`, which generated it. `null_starts` gives the null model a
search of its own: it is refitted from the default starting values and
from each element of `null_starts`, on the observed response and on
every simulated one, where the coefficients of `null` are a further
start. The simulated responses are drawn from `null`, so the function
stops when that search reaches a higher log-likelihood on the observed
response than `null` has: refit `null` from the better start and call
again.

When the larger model converges to the null model, as it does with
positive probability on a boundary, the statistic is zero and the
p-value is one. Weighted fits are not supported.

The bootstrap reproduces the limit law of the statistic when the null
model is regular at the truth. For an exponentiated Kumaraswamy null
when the truth is Kumaraswamy this is not established.

## See also

[`anova.gkwqreg()`](https://evandeilton.github.io/gkwqreg/reference/anova.gkwqreg.md),
[`heterogeneity_test()`](https://evandeilton.github.io/gkwqreg/reference/heterogeneity_test.md),
[`gkwq_boot()`](https://evandeilton.github.io/gkwqreg/reference/gkwq_boot.md).

## Examples

``` r
# \donttest{
set.seed(1)
d <- data.frame(x = runif(150))
d$y <- gkwdist::rkw(150, alpha = 2, beta = exp(0.3 + d$x))
f0 <- gkwqreg(y ~ x | 1, data = d, family = "kw", anchor = "beta")
f1 <- gkwqreg(y ~ x | 1 | 1, data = d, family = "ekw", anchor = "beta")
boot_lrtest(f0, f1, R = 49, seed = 1)
#> 
#>  Parametric bootstrap likelihood-ratio test
#> 
#> data:  y ~ x | 1 (kw) against y ~ x | 1 | 1 (ekw)
#> LR = 5.7378, B = 49, p-value = 0.04
#> 
# }
```
