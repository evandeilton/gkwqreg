# Distance of a fit to the singular set of its family

The sub-families of the generalized Kumaraswamy distribution are not
identified everywhere: on a singular set, two or more shapes enter the
law only through a function of them, and the information matrix is
singular. `identifiability_check()` lists the strata of that set for the
family of a fit and measures how far the fitted shapes are from each of
them.

## Usage

``` r
identifiability_check(object, tol = 0.1, level = 0.95)
```

## Arguments

- object:

  A fit of class `"gkwqreg"`.

- tol:

  Distance below which an observation counts as on a stratum.

- level:

  Level of the Wald interval used for the shapes that are constant over
  the sample.

## Value

An object of class `"gkwq_identifiability"`, a list with

- `strata`:

  a data frame with one row per stratum: `stratum`, the shapes it
  `confounds`, the function `through` which they enter the law, the
  smallest and largest distance over the sample (`min_dist`,
  `max_dist`), the weighted share of observations within `tol`
  (`share_near`; rows with zero weight are left out of all three), the
  Wald statistic `z` (the one of largest absolute value among the
  conditions, `NA` when one of them has none) and the flag `near`.

- `near`:

  `TRUE` when some stratum is flagged.

- `cond_number`:

  condition number of the information matrix, as in
  [`gkwqreg()`](https://evandeilton.github.io/gkwqreg/reference/gkwqreg.md).

- `information`:

  `"ok"`; `"singular"` when the fit carries no covariance matrix;
  `"indefinite"` when the Hessian is not positive definite or an
  estimated coefficient has no variance.

- `family`, `anchor`, `tol`, `level`:

  as supplied.

## Details

The singular sets are

|                  |                                                         |
|------------------|---------------------------------------------------------|
| Family           | Singular set                                            |
| `"kw"`, `"beta"` | empty                                                   |
| `"ekw"`          | \\\beta = 1\\                                           |
| `"kkw"`          | \\\beta = 1\\; \\\lambda = 1\\                          |
| `"bkw"`          | \\\gamma = 1\\; \\\beta = 1\\ and \\\delta = 0\\        |
| `"mc"`           | \\\delta = 0\\                                          |
| `"gkw"`          | \\\delta = 0\\; \\\beta = 1\\; \\\gamma = \lambda = 1\\ |

At \\\beta = 1\\ the law depends on \\\alpha\\ and \\\lambda\\ through
\\\alpha\lambda\\; at \\\delta = 0\\, on \\\gamma\\ and \\\lambda\\
through \\\gamma\lambda\\; at \\\gamma = \lambda = 1\\ (or the one of
the two that the family leaves free), on \\\beta\\ and \\\delta\\
through \\\beta(\delta + 1)\\; and in `"bkw"` at \\\beta = 1\\, \\\delta
= 0\\, on \\\alpha\\ and \\\gamma\\ through \\\alpha\gamma\\.

When every observation is on a stratum the model is not identified. The
distance of observation \\i\\ to a stratum is taken over the conditions
that define it, \\\|\log p_i\|\\ for a condition \\p = 1\\ and \\p_i\\
for \\\delta = 0\\, and the largest of them is kept; the function
reports the range of that distance over the sample and the share of the
observations within `tol`. Observations away from the stratum do not
always rescue the model: a group of observations that sits on the
stratum and has coefficients of its own in both confounded shapes leaves
those coefficients undetermined, whatever the rest of the sample does.

A stratum is flagged as near when

- every observation is within `tol` of it; or

- each of its conditions bears on an estimated shape that is constant
  over the sample (an intercept alone) and either the Wald interval of
  level `level` for that shape, on the link scale, contains the value of
  the condition, or the coefficient sits on the bound that lies between
  its estimate and that value (see
  [`gkwq_control()`](https://evandeilton.github.io/gkwqreg/reference/gkwq_control.md)),
  so that the bound and not the data keeps it away.

No Wald statistic is computed for \\\delta = 0\\, which is the edge of
the parameter space, where a Wald interval does not apply. That
condition is judged by the distance and by the bound alone, and the test
of the smaller family with
[`boot_lrtest()`](https://evandeilton.github.io/gkwqreg/reference/boot_lrtest.md)
is the way to settle it.

The anchored shape has no coefficient of its own and is judged by the
distances alone, as is any shape with a regression.

The Wald statistic is a screening device: close to the stratum the
information is nearly singular and the standard error it uses is itself
unstable. `information` says when the fit has no covariance matrix, or
one that is not positive definite; no Wald statistic should be read
then. A flagged stratum means that the shapes listed in `confounds` are
weakly determined, that their standard errors should not be trusted, and
that a smaller family, or a test against it with
[`boot_lrtest()`](https://evandeilton.github.io/gkwqreg/reference/boot_lrtest.md),
is the natural next step.

A stratum that is not flagged is not a statement that the fit is well
determined. The larger families have directions of nearly flat
likelihood away from the singular set, along which an estimate can run
to very large or very small values; `cond_number` and bounds on the
shapes (see
[`gkwq_control()`](https://evandeilton.github.io/gkwqreg/reference/gkwq_control.md))
are the tools for those.

With a quantile link that does not involve the shapes (`"logit"` and the
other fixed links) the quantile coefficients are identified on every
stratum. Under the `"canonical"` link, on a stratum that confounds a
shape entering the link, the intercept of the quantile part is not
identified, and neither are the coefficients of the regressors it shares
with the confounded shapes.

## See also

[`boot_lrtest()`](https://evandeilton.github.io/gkwqreg/reference/boot_lrtest.md)
to test a family against a smaller one;
[`gkwq_control()`](https://evandeilton.github.io/gkwqreg/reference/gkwq_control.md)
for bounds on a weakly determined shape.

## Examples

``` r
set.seed(1)
d <- data.frame(x = runif(300))
## beta = 1 for every observation: alpha and lambda are confounded
d$y <- gkwdist::rekw(300, alpha = 2, beta = 1, lambda = exp(0.3 + d$x))
fit <- gkwqreg(y ~ x | 1 | 1, data = d, family = "ekw", anchor = "lambda")
identifiability_check(fit)
#> Singular set of family "ekw" (anchor "lambda")
#>   stratum     confounds        through min_dist max_dist share_near      z near
#>  beta = 1 alpha, lambda alpha * lambda    0.119    0.119          0 -0.707 TRUE
#> Distances within 0.1 count as near; Wald level 0.95.
#> Near beta = 1: alpha, lambda enter the law through alpha * lambda there.
#> Condition number of the information: 1940
```
