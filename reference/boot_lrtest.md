# Parametric bootstrap likelihood-ratio test

Compares two nested fits by the likelihood-ratio statistic and takes its
reference distribution from data simulated under the null fit, with both
models refitted to each simulated response. It is the route for
hypotheses on the boundary of the parameter space, such as a sub-family
against the family that contains it, where the chi-squared reference of
[`anova()`](https://rdrr.io/r/stats/anova.html) does not apply.

## Usage

``` r
boot_lrtest(null, alternative, R = 199L, seed = NULL)
```

## Arguments

- null, alternative:

  Two `"gkwqreg"` fits of the same response at the same quantile level,
  `null` nested in `alternative`.

- R:

  Number of bootstrap replicates.

- seed:

  Optional seed; the state of the random number generator is restored on
  exit.

## Value

An object of class `"htest"` with the observed statistic, the number of
replicates kept and the bootstrap p-value, and the additional components
`replicates` (the `R` bootstrap statistics, `NA` where a refit failed),
`loglik` (null and alternative) and `df` (the difference in dimension).

## Details

Responses are drawn from the fitted null law given the observed
covariates. Each replicate refits the two models from the original
estimates, and from the default starting values if that fails or leaves
the larger model below the smaller one. A replicate in which either
refit does not converge is dropped; the p-value is
`(1 + #{LR* >= LR}) / (B + 1)` over the `B` replicates kept, and a
warning is issued when more than a tenth is dropped.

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
