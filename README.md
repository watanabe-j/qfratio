
<!-- README.md is generated from README.Rmd. Please edit that file -->

# qfratio: R Package for Distributions and Moments of Ratios of Quadratic Forms

<!-- badges: start -->

[![R-CMD-check](https://github.com/watanabe-j/qfratio/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/watanabe-j/qfratio/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

This package provides functionalities for evaluating probability
distributions and moments of ratios of quadratic forms in normal
variables. Distribution-related functionalities involve evaluation of
density, distribution function, quantile function, and random
generation, whose usage mimics that of regular distribution-related
functions, e.g., `dnorm()` (see below). A few different algorithms are
available for the density and distribution functions, including the
methods of Imhof ([1961](#ref-Imhof1961)), Hillier
([2001](#ref-Hillier2001)), Forchini ([2002](#ref-Forchini2002),
[2005](#ref-Forchini2005)), Butler and Paolella
([2008](#ref-ButlerPaolella2008)), and Broda and Paolella
([2009](#ref-BrodaPaolella2009)).

The moment evaluation can be done using series expressions (default) or
numerical integration; the former is based on the recursive algorithms
of Bao and Kan ([2013](#ref-BaoKan2013)) and Hillier et al.
([2014](#ref-HillierEtAl2014)). This functionality accommodates both
simple ratios with one denominator quadratic form and multiple ratios
with two denominator quadratic forms (e.g., correlation coefficient of
linearly dependent variables; see below). The series expressions have
theoretical connections to the top-order zonal and invariant polynomials
of matrix arguments ([Smith, 1989](#ref-Smith1989),
[1993](#ref-Smith1993)).

There exist a couple of `Matlab` programs developed by Raymond Kan
(available from <https://www-2.rotman.utoronto.ca/~kan/>) for evaluating
the moments of the simple ratio, but the implementation in this `R`
package is independent of them (not a fork or translation) and has more
functionalities, including evaluation of moments of multiple ratios of a
particular form and internal scaling algorithms to avoid numerical
overflow. Many of the distribution-related functionalities are new to
`R`. This project was originally developed for a biological application,
specifically for analysis of evolvability measures in evolutionary
quantitative genetics ([Watanabe, 2023](#ref-Watanabe2023cevo),
[2024](#ref-Watanabe2024evol_qf)), but can be used fo a broader class of
statistics.

## Installation

***WARNING*** Installation size of this package can be very large (\>100
MB on Linux and macOS; ~3 MB on Windows with a recent version (`>= 4.2`)
of `Rtools`), as it involves lots of `RcppEigen` functions.

### From CRAN (stable version)

``` r
install.packages("qfratio")
```

### From GitHub (development version)

``` r
## Install devtools first:
# install.packages("devtools")

## Recommended installation (pandoc required):
devtools::install_github("watanabe-j/qfratio", dependencies = TRUE, build_vignettes = TRUE)

## Minimal installation:
# devtools::install_github("watanabe-j/qfratio")

## Note 2026-12-29 ##
## devtools insists devtools::install_github() is deprecated and
## we should use pak::pkg_install() instead.  To build vignettes with that,
## we need to set the undocumented (!) option "pkg.build_vignettes" to TRUE.
## If you wish this super professional approach:
# install.packages("pak")
# options(pkg.build_vignettes = TRUE)
# pak::pkg_install("watanabe-j/qfratio", dependencies = TRUE)
## Let's see how long this approach remains alive
```

### Dependencies

    Imports: Rcpp, MASS, stats
    LinkingTo: Rcpp, RcppEigen
    Suggests: mvtnorm, CompQuadForm, graphics, testthat (>= 3.0.0),
              knitr, rmarkdown

If installing from source, you also need [`pandoc`](https://pandoc.org)
for correctly building the vignettes. For `pandoc < 2.11`,
`pandoc-citeproc` is required as well. (Never mind if you use `RStudio`,
which appears to have them bundled.)

## Examples

### Distributions

The main functionality of this package is evaluation of the probability
density, (cumulative) distribution function, quantile function, random
generation, and moments of (power of) the ratio
$\left( \mathbf{x}^T \mathbf{A} \mathbf{x} /
        \mathbf{x}^T \mathbf{B} \mathbf{x} \right) ^ p$, where
$\mathbf{x} \sim N_n \left(\boldsymbol{\mu}, \boldsymbol{\Sigma}\right)$.

The main front-end functions are `dqfr(quantile, A, B, power, ...)`,
`pqfr(quantile, A, B, power, ...)`,
`qqfr(probability, A, B, power, ...)`, `rqfr(nit, A, B, power, ...)`,
and `mqfr(power, A, B, ...)`, whose names and usage mimic those of
regular distribution-related functions, e.g., `dnorm()`. (For more
details on the moments, see below.)

`A` and `B` are arbitrarily structured square matrices that specify the
numerator and denominator quadratic forms (default identity matrix).
Power transformation is possible with the argument `power` (the exponent
$p$ above; default `1`). The optional arguments `mu` and `Sigma` specify
the mean and covariance of the random vector $\mathbf{x}$, which by
default is a standard multivariate normal variable. A few different
evaluation algorithms are available within `dqfr()` and `pqfr()` through
the optional argument `method` (see `vignette("qfratio_distr")` for
details).

``` r
## Arbitrary example parameters
nv <- 4
A <- diag(1:nv)
B <- diag(sqrt(nv:1))
mu <- 1:nv * 0.2
quantiles <- 0:nv + 0.5

## Distribution function and density of
## (x^T A x) / (x^T B x) where x ~ N(0, I)
pqfr(quantiles, A, B)
#> [1] 0.0000000 0.4349385 0.8570354 0.9816503 1.0000000
dqfr(quantiles, A, B)
#> [1] 0.00000000 0.57079928 0.21551262 0.06123152 0.00000000

## 95, 99, and 99.9 percentiles of the same
qqfr(c(0.05, 0.01, 0.001), A, B, lower.tail = FALSE)
#> [1] 3.111025 3.654857 3.921405

## Graphical examples
## Generate and plot p-value sequences for
## (x^T A x) / (x^T B x) where x ~ N(0, I) vs
## (x^T A x) / (x^T B x) where x ~ N(mu, I)
qseq <- seq.int(1 / sqrt(nv) - 0.2, nv + 0.2, length.out = 100)
pseq_central <- pqfr(qseq, A, B)
pseq_noncent <- pqfr(qseq, A, B, mu = mu)

plot(qseq, type = "n", xlim = c(1 / sqrt(nv), nv), ylim = c(0, 1),
     xlab = "q", ylab = "F(q)",
     panel.first = abline(h = c(0, 1), col = "gray"))
lines(qseq, pseq_central, col = "royalblue4", lty = 1)
lines(qseq, pseq_noncent, col = "tomato", lty = 2)
abline(h = c(0.95, 0.99, 0.999), col = "#27408B46", lty = 3)
abline(v = qqfr(c(0.95, 0.99, 0.999), A, B), col = "#27408B46", lty = 3)
legend("topleft", legend = c("central", "noncentral", "quantiles (central)"),
       col = c("royalblue4", "tomato", "#27408B46"), lty = 1:3)
```

<img src="man/figures/README-examples_distr-1.png" alt="" width="100%" />

``` r

## Generate and plot density sequences for
## (x^T A x) / (x^T B x) where x ~ N(0, I) vs
## (x^T A x) / (x^T B x) where x ~ N(mu, I)
dseq_central <- dqfr(qseq, A, B)
dseq_noncent <- dqfr(qseq, A, B, mu = mu)

plot(qseq, type = "n", xlim = c(1 / sqrt(nv), nv), ylim = c(0, 0.7),
     xlab = "q", ylab = "f(q)")
lines(qseq, dseq_central, col = "royalblue4", lty = 1)
lines(qseq, dseq_noncent, col = "tomato", lty = 2)
legend("topright", legend = c("central", "noncentral"),
       col = c("royalblue4", "tomato"), lty = 1:2)
```

<img src="man/figures/README-examples_distr-2.png" alt="" width="100%" />

``` r

## Random sample of (x^T A x) / (x^T B x) where x ~ N(0, I)
sample_central <- rqfr(10000, A, B)

## Sample mean and variance
mean(sample_central)
#> [1] 1.724903
var(sample_central)
#> [1] 0.4865079

## Analytic mean and variance
(mean_central <- mqfr(1, A, B))
#> [1] 1.724404
(var_central <- mqfr(2, A, B) - mean_central ^ 2)
#> [1] 0.4943017

## Compare analytic and Monte Carlo distributions
hist(sample_central, freq = FALSE, col = "#FF634770",
     xlim = c(1 / sqrt(nv), nv), ylim = c(0, 0.7), xlab = "q",
     main = "Analytic (blue) vs Monte Carlo (red)")
lines(qseq, dseq_central, col = "royalblue4")
abline(v = mean_central, lty = 2, col = "royalblue4")
abline(v = mean(sample_central), lty = 3, col = "tomato")
```

<img src="man/figures/README-examples_distr-3.png" alt="" width="100%" />

### Moments

This functionality concerns evaluation of the following moments:
$\mathrm{E} \left( \left( \mathbf{x}^T \mathbf{A} \mathbf{x} \right)^p /
\left( \mathbf{x}^T \mathbf{B} \mathbf{x} \right)^q \right)$ and
$\mathrm{E} \left( \left( \mathbf{x}^T \mathbf{A} \mathbf{x} \right)^p /
\left[ \left( \mathbf{x}^T \mathbf{B} \mathbf{x} \right)^q
\left( \mathbf{x}^T \mathbf{D} \mathbf{x} \right)^r \right] \right)$,
where
$\mathbf{x} \sim N_n \left(\boldsymbol{\mu}, \boldsymbol{\Sigma}\right)$.

These moments can be evaluated by either series expression ([Smith,
1989](#ref-Smith1989), [1993](#ref-Smith1993); [Hillier et al.,
2009](#ref-HillierEtAl2009), [2014](#ref-HillierEtAl2014); [Bao and Kan,
2013](#ref-BaoKan2013)) or numerical integration. The former is the
default method in this package, as it typically allows for better
control of numerical error and faster evaluation.

To handle numerical error in series expression, there is a custom class
associated with a `print` and `plot` methods. This functionality can be
used with `qfrm(A, B, p, q, ...)` and `qfmrm(A, B, D, p, q, r, ...)`,
which concern the simple and multiple ratios, respectively, of the above
forms.

In fact, `mqfr()` introduced above is just a vectorized wrapper of
`qfrm()` omitting this inspection functionality (though convergence is
by default checked when `qfrm()` is called within `mqfr()`, throwing
warnings for detected non-convergence).

Here are some example uses, with some focus on application in
evolutionary quantitative genetics ([Watanabe,
2023](#ref-Watanabe2023cevo)).

``` r
## Arbitrary example matrices
nv <- 4
A <- diag(1:nv)
B <- diag(sqrt(nv:1))

## Expectation of (x^T A x)^2 / (x^T x)^2 where x ~ N(0, I)
qfrm(A, p = 2)
#> 6.666667
#> This value is exact

## Compare with Monte Carlo mean
mean(rqfr(1000, A = A, p = 2))
#> [1] 6.727566

## Expectation of (x^T A x)^1/2 / (x^T x)^1/2
(mom_A0.5 <- qfrm(A, p = 1/2))
#> 1.567224 with error bound = -6.335806e-19 (one-sided)
#> Possible range: 1.567224 1.567224

## Monte Carlo mean
mean(rqfr(1000, A = A, p = 1/2))
#> [1] 1.566541

## plot method for inspecting convergence and error bound
plot(mom_A0.5)
```

<img src="man/figures/README-examples-1.png" alt="" width="100%" />

``` r

## Expectation of (x^T x) / (x^T A^-1 x)
##   = "average conditional evolvability" in quantitative genetics
(avr_cevoA <- qfrm(diag(nv), solve(A)))
#> 2.11678 with error bound = 2.775558e-15 (one-sided)
#> Possible range: 2.11678 2.11678

mean(rqfr(1000, A = diag(nv), B = solve(A), p = 1))
#> [1] 2.157476
plot(avr_cevoA)
```

<img src="man/figures/README-examples-2.png" alt="" width="100%" />

``` r

## Expectation of (x^T x)^2 / (x^T A x) (x^T A^-1 x)
##   = "average autonomy" in quantitative genetics
(avr_autoA <- qfmrm(diag(nv), A, solve(A), p = 2, q = 1, r = 1))
#> 0.8416553
#> Error bound unavailable; recommended to inspect plot() of this object

mean(rqfmr(1000, A = diag(nv), B = A, D = solve(A), p = 2, q = 1, r = 1))
#> [1] 0.8399772
plot(avr_autoA)
```

<img src="man/figures/README-examples-3.png" alt="" width="100%" />

``` r

## Expectation of (x^T A B x) / ((x^T A^2 x) (x^T B^2 x))^1/2
##   = "average response correlation" in quantitative genetics
## whose Monte Carlo evaluation is called the "random skewers" analysis,
## while this is essentially an analytic solution (with slight truncation error)
(avr_rcorA <- qfmrm(crossprod(A, B), crossprod(A), crossprod(B),
                    p = 1, q = 1/2, r = 1/2))
#> 0.8462192
#> Error bound unavailable; recommended to inspect plot() of this object

mean(rqfmr(1000, A = crossprod(A, B), B = crossprod(A), D = crossprod(B),
           p = 1, q = 1/2, r = 1/2))
#> [1] 0.8445891
plot(avr_rcorA)
```

<img src="man/figures/README-examples-4.png" alt="" width="100%" />

``` r


## More complex (but arbitrary) example
## Expectation of (x^T A x)^2 / (x^T B x)^3 where x ~ N(mu, Sigma)
mu <- 1:nv / nv
Sigma <- diag(runif(nv) * 3)
(mom_A2B3 <- qfrm(A, B, p = 2, q = 3, mu = mu, Sigma = Sigma,
                  m_ser = 500, use_cpp = TRUE))
#> 0.9418176 with error bound = 6.106227e-16 (two-sided)
#> Possible range: 0.9418176 0.9418176
plot(mom_A2B3)
```

<img src="man/figures/README-examples-5.png" alt="" width="100%" />

## Copyright notice

This package bundles selected `C` codes and part of `config.ac` from the
[GNU Scientific Library](https://www.gnu.org/software/gsl/), whose
copyright belongs to the original authors. See `DESCRIPTION` and
individual code files in `src/gsl` for details. The redistribution
complies with the GNU General Public License version 3.

## References

<div id="refs" class="references csl-bib-body hanging-indent"
entry-spacing="0" line-spacing="2">

<div id="ref-BaoKan2013" class="csl-entry">

Bao, Y. and Kan, R. (2013) On the moments of ratios of quadratic forms
in normal random variables. *Journal of Multivariate Analysis*, **117**,
229–245.
doi:[10.1016/j.jmva.2013.03.002](https://doi.org/10.1016/j.jmva.2013.03.002).

</div>

<div id="ref-BrodaPaolella2009" class="csl-entry">

Broda, S. and Paolella, M. S. (2009) Evaluating the density of ratios of
noncentral quadratic forms in normal variables. *Computational
Statistics and Data Analysis*, **53**, 1264–1270.
doi:[10.1016/j.csda.2008.10.035](https://doi.org/10.1016/j.csda.2008.10.035).

</div>

<div id="ref-ButlerPaolella2008" class="csl-entry">

Butler, R. W. and Paolella, M. S. (2008) Uniform saddlepoint
approximations for ratios of quadratic forms. *Bernoulli*, **14**,
140–154. doi:[10.3150/07-BEJ6169](https://doi.org/10.3150/07-BEJ6169).

</div>

<div id="ref-Forchini2002" class="csl-entry">

Forchini, G. (2002) The exact cumulative distribution function of a
ratio of quadratic forms in normal variables, with application to the
AR(1) model. *Econometric Theory*, **18**, 823–852.
doi:[10.1017/s0266466602184015](https://doi.org/10.1017/s0266466602184015).

</div>

<div id="ref-Forchini2005" class="csl-entry">

Forchini, G. (2005) The distribution of a ratio of quadratic forms in
noncentral normal variables. *Communications in Statistics—Theory and
Methods*, **34**, 999–1008.
doi:[10.1081/STA-200056855](https://doi.org/10.1081/STA-200056855).

</div>

<div id="ref-Hillier2001" class="csl-entry">

Hillier, G. (2001) The density of a quadratic form in a vector uniformly
distributed on the *n*-sphere. *Econometric Theory*, **17**, 1–28.
doi:[10.1017/S026646660117101X](https://doi.org/10.1017/S026646660117101X).

</div>

<div id="ref-HillierEtAl2009" class="csl-entry">

Hillier, G., Kan, R. and Wang, X. (2009) Computationally efficient
recursions for top-order invariant polynomials with applications.
*Econometric Theory*, **25**, 211–242.
doi:[10.1017/S0266466608090075](https://doi.org/10.1017/S0266466608090075).

</div>

<div id="ref-HillierEtAl2014" class="csl-entry">

Hillier, G., Kan, R. and Wang, X. (2014) Generating functions and short
recursions, with applications to the moments of quadratic forms in
noncentral normal vectors. *Econometric Theory*, **30**, 436–473.
doi:[10.1017/S0266466613000364](https://doi.org/10.1017/S0266466613000364).

</div>

<div id="ref-Imhof1961" class="csl-entry">

Imhof, J. P. (1961) Computing the distribution of quadratic forms in
normal variables. *Biometrika*, **48**, 419–426.
doi:[10.2307/2332763](https://doi.org/10.2307/2332763).

</div>

<div id="ref-Smith1989" class="csl-entry">

Smith, M. D. (1989) On the expectation of a ratio of quadratic forms in
normal variables. *Journal of Multivariate Analysis*, **31**, 244–257.
doi:[10.1016/0047-259X(89)90065-1](https://doi.org/10.1016/0047-259X(89)90065-1).

</div>

<div id="ref-Smith1993" class="csl-entry">

Smith, M. D. (1993) Expectations of ratios of quadratic forms in normal
variables: Evaluating some top-order invariant polynomials. *Australian
Journal of Statistics*, **35**, 271–282.
doi:[10.1111/j.1467-842X.1993.tb01335.x](https://doi.org/10.1111/j.1467-842X.1993.tb01335.x).

</div>

<div id="ref-Watanabe2023cevo" class="csl-entry">

Watanabe, J. (2023) Exact expressions and numerical evaluation of
average evolvability measures for characterizing and comparing **G**
matrices. *Journal of Mathematical Biology*, **86**, 95.
doi:[10.1007/s00285-023-01930-8](https://doi.org/10.1007/s00285-023-01930-8).

</div>

<div id="ref-Watanabe2024evol_qf" class="csl-entry">

Watanabe, J. (2024) Distribution theories for genetic line of least
resistance and evolvability measures. *Journal of Evolutionary Biology*,
**37**, 1576–1590.
doi:[10.1093/jeb/voae049](https://doi.org/10.1093/jeb/voae049).

</div>

</div>
