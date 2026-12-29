## Documentation of the package
#' qfratio: Distributions and Moments of Ratios of Quadratic Forms
#'
#' This package provides functionalities for evaluating probability
#' distributions and moments of ratios of quadratic forms in normal
#' variables.  Distribution-related functionalities involve evaluation of
#' density, distribution function, quantile function, and random
#' generation.  Moment-related functionalities accommodate both simple ratios
#' with one denominator quadratic form and multiple ratios with two denominator
#' quadratic forms (e.g., correlation coefficient of linearly dependent
#' variables).  The package was originally developed as a supplement to
#' Watanabe (2023) for evaluating average evolvability measures in evolutionary
#' quantitative genetics, but can be used for a broader class of
#' statistics.
#'
#' There are distribution-related functions which follow the regular naming
#' convention: \code{\link{dqfr}()} for density, \code{\link{pqfr}()} for
#' distribution function, \code{\link{qqfr}()} for quantile function,
#' \code{\link{rqfr}()} for random generation, and \code{\link{mqfr}()} for
#' moments.  They concern the ratio
#' \eqn{\left( \frac{ \mathbf{x^{\mathit{T}} A x} }{
#'                    \mathbf{x^{\mathit{T}} B x} } \right) ^ p
#' }{ ((x^T A x) / (x^T B x))^p }, where
#' \eqn{\mathbf{x} \sim N_n(\bm{\mu}, \mathbf{\Sigma})}{x ~ N_n(\mu, \Sigma)}.
#' (\code{rqfr()} in addition accommodates potentially different exponents
#' for the numerator and denominator.)  The user is to provide two
#' arbitrarily structured square matrices \eqn{\mathbf{A}}{A} and
#' \eqn{\mathbf{B}}{B}, and optionally the mean vector \eqn{\bm{\mu}}{\mu} and
#' covariance matrix \eqn{\mathbf{\Sigma}}{\Sigma}.
#'
#' A few evaluation algorithms are available within \code{dqfr()} and
#' \code{pqfr()}, including the numerical inversion (Imhof 1961; Broda &
#' Paolella 2009), series expression (Hillier 2001; Forchini 2005), and
#' saddlepoint approximation (Butler & Paolella 2008).
#'
#' The moment evaluation can be done by either series expression (Bao & Kan
#' 2013; Hillier et al. 2014) or numerical integration (Bao & Kan 2013).  As
#' the former method typically requires careful check of convergence, there is a
#' dedicated function \code{\link{qfrm}()} that returns a structured
#' \code{\link[=new_qfrm]{qfrm}} object designed for evaluation of error
#' bound and visual inspection via
#' \code{\link[=plot.qfrm]{plot}()}.  Technically, this function accommodates
#' a slightly broader class of statistic with potentially different exponents
#' between the numerator and denominator, i.e.,
#' \eqn{ \mathrm{E} \left(
#'   \frac{(\mathbf{x^\mathit{T} A x})^p }{(\mathbf{x^\mathit{T} B x})^q}
#'   \right) }{E( (x^T A x)^p / (x^T B x)^q )}.
#'
#' Both methods for moment evaluation can be extended to multiple ratios of
#' the following form:
#' \eqn{ \mathrm{E} \left(
#'   \frac{(\mathbf{x^\mathit{T} A x})^p }
#'        {(\mathbf{x^\mathit{T} B x})^q (\mathbf{x^\mathit{T} D x})^r}
#'   \right) }{E( (x^T A x)^p / ( (x^T B x)^q (x^T D x)^r ) )}.  This moment
#' is handled by \code{\link{qfmrm}()}.  (Historically, one of the
#' motivations for developing this package is to evaluate moments of
#' correlation coefficients between linearly dependent variables in this form,
#' where \eqn{q = r = p/2} and
#' \eqn{\mathbf{A} = \mathbf{B}^{1/2} \mathbf{D}^{1/2}
#' }{A = B^(1/2) D^(1/2)}.  This is why the package has such a specialized
#' functionality.)  In addition, there are a few functions to calculate moments
#' of products of quadratic forms using the same theory (Hillier et al. 2014)
#' (integer exponents only; \code{\link{qfpm}}).
#'
#' There are many internal functions for calculating coefficients in
#' power-series expansion of generating functions for the moments
#' (\code{\link{d1_i}}, \code{\link{d2_ij}}, \code{\link{d3_ijk}},
#' \code{\link{dtil2_pq}}) using \dQuote{super-short} recursions
#' (Bao and Kan, 2013; Hillier et al. 2014).  Some of these coefficients are
#' related to the top-order zonal and invariant
#' polynomials of matrix arguments.
#'
#' See package vignettes (\code{vignette("qfratio")} and
#' \code{vignette("qfratio_distr")}) for more details.
#'
#' The DESCRIPTION file:
#' \packageDESCRIPTION{qfratio}
#' \packageIndices{qfratio}
#'
#' @references
#' Bao, Y. and Kan, R. (2013) On the moments of ratios of quadratic forms in
#'   normal random variables. *Journal of Multivariate Analysis*, **117**,
#'   229--245.
#'   \doi{10.1016/j.jmva.2013.03.002}.
#'
#' Broda, S. and Paolella, M. S. (2009) Evaluating the density of ratios of
#'   noncentral quadratic forms in normal variables.
#'   *Computational Statistics and Data Analysis*, **53**, 1264--1270.
#'   \doi{10.1016/j.csda.2008.10.035}
#'
#' Butler, R. W. and Paolella, M. S. (2008) Uniform saddlepoint approximations
#'   for ratios of quadratic forms. *Bernoulli*, **14**, 140--154.
#'   \doi{10.3150/07-BEJ6169}
#'
#' Forchini, G. (2005) The distribution of a ratio of quadratic forms in
#'   noncentral normal variables.
#'   *Communications in Statistics---Theory and Methods*, **34**, 999--1008.
#'   \doi{10.1081/STA-200056855}.
#'
#' Hillier, G. (2001) The density of quadratic form in a vector uniformly
#'   distributed on the \eqn{n}-sphere.
#'   *Econometric Theory*, **17**, 1--28.
#'   \doi{10.1017/S026646660117101X}.
#'
#' Hillier, G., Kan, R. and Wang, X. (2014) Generating functions and
#'   short recursions, with applications to the moments of quadratic forms
#'   in noncentral normal vectors. *Econometric Theory*, **30**, 436--473.
#'   \doi{10.1017/S0266466613000364}.
#'
#' Imhof, J. P. (1961) Computing the distribution of quadratic forms in normal
#'   variables.
#'   *Biometrika*, **48**, 419--426.
#'   \doi{10.1093/biomet/48.3-4.419}.
#'
#' Watanabe, J. (2023) Exact expressions and numerical evaluation of average
#'   evolvability measures for characterizing and comparing **G** matrices.
#'   *Journal of Mathematical Biology*, **86**, 95.
#'   \doi{10.1007/s00285-023-01930-8}.
#'
#' @seealso
#'   \code{\link{dqfr}}: Probability distribution of ratio of quadratic forms
#'
#'   \code{\link{rqfr}}: Random generation of ratio/product of
#'                       quadratic forms
#'
#'   \code{\link{qfrm}}: Moment of simple and multiple ratios of quadratic forms
#'
#'   \code{\link{qfpm}}: Moment of product of quadratic forms
#'
#' @examples
#' ## Prepare arbitrary symmetric matrices and parameters
#' nv <- 4
#' A <- diag(nv:1)
#' B <- diag(sqrt(1:nv))
#' D <- diag((1:nv)^2 / nv)
#' mu <- nv:1 / nv
#' Sigma <- matrix(0.5, nv, nv)
#' diag(Sigma) <- 1
#'
#' ## Distribution and quantile functions, and density of
#' ## (x^T A x) / (x^T B x), where x ~ N(0, I) (default)
#' quantiles <- 0:nv + 0.5
#' (probs <- pqfr(quantiles, A, B))
#' qqfr(probs, A, B)     # p = 1 yields maximum of ratio
#' dqfr(quantiles, A, B)
#'
#' ## Any of above can have arbitrary mean and covariance for x
#' (probs2 <- pqfr(quantiles, A, B, mu = mu, Sigma = Sigma))
#' qqfr(probs2, A, B, mu = mu, Sigma = Sigma)
#' dqfr(quantiles, A, B, mu = mu, Sigma = Sigma)
#'
#' ## Expectation of (x^T A x)^2 / (x^T x)^2 where x ~ N(0, I)
#' qfrm(A, p = 2)
#' ## And a Monte Carlo mean of the same
#' mean(rqfr(1000, A = A, p = 2))
#'
#' ## Expectation of (x^T A x)^1/2 / (x^T x)^1/2 where x ~ N(0, I)
#' (res1 <- qfrm(A, p = 1/2))
#' plot(res1)
#' ## A Monte Carlo mean
#' mean(rqfr(1000, A = A, p = 1/2))
#'
#' ## (x^T A x)^2 / (x^T B x)^3 where x ~ N(mu, Sigma)
#' (res2 <- qfrm(A, B, p = 2, q = 3, mu = mu, Sigma = Sigma))
#' plot(res2)
#' ## A Monte Carlo mean
#' mean(rqfr(1000, A = A, B = B, p = 2, q = 3, mu = mu, Sigma = Sigma))
#'
#' ## Expectation of (x^T A x)^2 / (x^T B x) (x^T x) where x ~ N(0, I)
#' (res3 <- qfmrm(A, B, p = 2, q = 1, r = 1))
#' plot(res3)
#' ## A Monte Carlo mean
#' mean(rqfmr(1000, A = A, B = B, p = 2, q = 1, r = 1))
#'
#' ## Expectation of (x^T A x)^2 where x ~ N(0, I)
#' qfm_Ap_int(A, 2)
#' ## A Monte Carlo mean
#' mean(rqfp(1000, A = A, p = 2, q = 0, r = 0))
#'
#' ## Expectation of (x^T A x) (x^T B x) (x^T D x) where x ~ N(mu, I)
#' qfpm_ABDpqr_int(A, B, D, 1, 1, 1, mu = mu)
#' ## A Monte Carlo mean
#' mean(rqfp(1000, A = A, B = B, D = D, p = 1, q = 1, r = 1, mu = mu))
#'
#' @keywords internal
#'
"_PACKAGE"

## Setting Rcpp-related import
#' @useDynLib qfratio, .registration = TRUE
#' @importFrom Rcpp evalCpp
#'
NULL

## Documentation of C++ functions
#' Internal C++ functions
#'
#' These are internal \proglang{C++} functions called from corresponding \R
#' functions when \code{use_cpp = TRUE}.  Direct access by the user is **not**
#' assumed.  All parameters are assumed to be appropriately structured.
#'
#' \code{ApIq_int_nmE()} calls the \proglang{C} function
#' \code{gsl_sf_hyperg_1F1()} from \proglang{GSL} via \pkg{RcppGSL}.
#'
#' @param A,B,D
#'   Argument matrices passed as \code{Eigen::Matrix}.
#'   Symmetry is assumed.
#' @param LA,LB
#'   Eigenvalues of the argument matrices passed as \code{Eigen::Array}
#' @param bA,bB,bD
#'   Scaling coefficients for \eqn{\mathbf{A}}{A}, \eqn{\mathbf{B}}{B},
#'   and \eqn{\mathbf{D}}{D}.  Passed as \code{double} or \code{long double}.
#' @param mu
#'   Mean vector \eqn{\bm{\mu}}{\mu} for \eqn{\mathbf{x}}{x}
#'   passed as \code{Eigen::Array}.  For \code{d_broda_Ed()},
#'   assumed to be rotated by the eigenvectors of
#'   \eqn{\mathbf{A} - q \mathbf{B}}{A - q B}
#' @param Sigma
#'   Covariance matrix \eqn{\mathbf{\Sigma}}{\Sigma} for \eqn{\mathbf{x}}{x}.
#'   Passed as \code{Eigen::Matrix}.
#' @param p_,q_,r_
#'   Exponents for \eqn{\mathbf{A}}{A}, \eqn{\mathbf{B}}{B}, and
#'   \eqn{\mathbf{D}}{D}.
#'   Passed as \code{double} or \code{long double}.
#' @param m
#'   Integer to specify the order of polynomials at which the series
#'   expression is truncated.  Passed as \code{Eigen::Index}
#'   (aka \code{std::ptrdiff_t} or \code{long long int})
#' @param error_bound
#'   \code{bool} to specify whether the error bound is returned
#' @param nthreads
#'   \code{int} to specify the number of threads in \proglang{OpenMP}-enabled
#'   functions.  See \dQuote{Multithreading} in \code{\link{qfrm}}.
#' @param thr_margin
#'   Optional argument to adjust the threshold for scaling.  See
#'   \dQuote{Scaling} in \code{\link{d1_i}}.
#' @param tol_zero
#'   Tolerance against which numerical zero is determined
#' @param nit
#'   \code{int} to specify the number of iteration or sample size
#' @param quantile
#'   Scalar of quantile \eqn{q}, passed as \code{double}
#' @param autoscale_args
#'   Factor to which the largest absolute eigenvalue of
#'   \eqn{\mathbf{A} - q \mathbf{B}}{A - q B} is scaled, passed as \code{double}
#' @param order_spa
#'   \code{int} to specify order of saddlepoint approximation
#' @param stop_on_error
#'   \code{bool} to specify whether execution is stopped upon error in
#'   numerical integration or root finding
#' @param epsrel,epsabs,limit,maxiter
#'   Optional arguments passed to \code{gsl_integration_qagi()} or
#'   \code{gsl_root_test_delta()}
#'
#' @return
#'   All return a list via \code{Rcpp::List} of the following (as appropriate):
#'   \describe{
#'      \item{\code{$ans}}{Exact moment, from \code{double} or
#'                           \code{long double}}
#'      \item{\code{$ansseq}}{Series for the moment, from
#'                              \code{Eigen::Array}}
#'      \item{\code{$errseq}}{Series of errors, from \code{Eigen::Array}}
#'      \item{\code{$twosided}}{Logical, from \code{bool}}
#'      \item{\code{$dimnished}}{Logical, from \code{bool}}
#'   }
#'
#' @name qfrm_cpp
#'
NULL

## Documentation of wrapper of gsl_sf_hyperg
#' Internal C++ wrappers for \proglang{GSL}
#'
#' These are internal \proglang{C++} functions which wrap hypergeometric
#' functions from \proglang{GSL} with vectorization.  These are for
#' particular use cases in this package, and direct access by the user is
#' **not** assumed.
#'
#' @param a,b
#'   Parameters of hypergeometric functions; passed as \code{double}
#' @param bvec,cvec
#'   Parameters of hypergeometric functions; passed as
#'   \code{Rcpp::NumericVector}
#' @param Amat
#'   Parameter of hypergeometric functions; passed as
#'   \code{Rcpp::NumericMatrix}.  Dimension must be square of the length of
#'   \code{cvec}.
#' @param x
#'   Argument of hypergeometric functions; passed as \code{double}
#'
#' @return
#'   Return a list via \code{Rcpp::List} of the following:
#'   \describe{
#'      \item{\code{$val}}{Evaluation result, numeric}
#'      \item{\code{$err}}{Absolute error, numeric}
#'      \item{\code{$status}}{Error code, integer}
#'   }
#'   In \code{hyperg_1F1_vec_b}, these are vectors from
#'   \code{Rcpp::NumericVector} and \code{Rcpp::IntegerVector}, whereas in
#'   \code{hyperg_2F1_mat_a_vec_c}, they are matrices
#'   from \code{Rcpp::NumericMatrix} and \code{Rcpp::IntegerMatrix}.
#'
#' @name gsl_wrap
#'
NULL
