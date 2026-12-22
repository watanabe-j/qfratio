##### qfrm #####
#' Moment of ratio of quadratic forms in normal variables
#'
#' \code{qfrm()} is a front-end function to obtain the (compound) moment
#' of a ratio of quadratic forms in normal variables, i.e.,
#' \eqn{ \mathrm{E} \left(
#'   \frac{(\mathbf{x^\mathit{T} A x})^p }{(\mathbf{x^\mathit{T} B x})^q}
#'   \right) }{E( (x^T A x)^p / (x^T B x)^q )}, where
#' \eqn{\mathbf{x} \sim N_n(\bm{\mu}, \mathbf{\Sigma})}{x ~
#'      N_n(\mu, \Sigma)}.  Internally, \code{qfrm()} calls one of
#' the following functions which does the actual calculation, depending on
#' \eqn{\mathbf{A}}{A}, \eqn{\mathbf{B}}{B}, and \eqn{p}.  Usually
#' the best one is automatically selected.
#'
#' These functions by default use infinite series expressions based on the joint
#' moment-generating function (with the top-order zonal/invariant polynomials)
#' (see Smith 1989, Hillier et al. 2009, 2014; Bao and Kan 2013), and the
#' results are typically partial (truncated) sums from these infinite series,
#' which necessarily involve truncation errors.  (An exception is when
#' \eqn{\mathbf{B} = \mathbf{I}_n}{B = I_n} and \eqn{p} is
#' a positive integer, the case handled by \code{qfrm_ApIq_int()}.)
#'
#' The returned value is a list consisting of the truncated sequence
#' up to the order specified by \code{m}, its sum,
#' and error bounds corresponding to these (see \dQuote{Values}).  The
#' \code{print} method only displays the terminal partial sum and its
#' error bound (when available).  Use \code{plot()} for visual inspection,
#' or the ordinary list element access as required.
#'
#' Alternatively, with \code{method = "integration"}, the integral expressions
#' of Bao and Kan (2013, section 3) are evaluated with numerical integration
#' using \code{\link[stats]{integrate}()} or its equivalent in
#' \proglang{gsl}.  The computation is typically slow but can be useful when
#' the series evaluation is too slow to converge.
#'
#' In most cases, \code{p} and \code{q} must be nonnegative
#' (in addition, \code{p} must be an integer in
#' \code{qfrm_ApIq_int()} and \code{qfrm_ApBq_int()} when used directly),
#' and an error is thrown otherwise.  The only exception is
#' \code{qfrm_ApIq_npi()} which accepts negative exponents to accommodate
#' \eqn{\frac{(\mathbf{x^\mathit{T} x})^q }{(\mathbf{x^\mathit{T} A x})^p}
#'      }{(x^T x)^q / (x^T A x)^p }.  Even in the latter case,
#' the exponents must have the same sign.  (Technically, not all of
#' these conditions are necessary for the mathematical
#' results to hold, but they are enforced for simplicity).
#'
#' When \code{error_bound = TRUE} (default), \code{qfrm_ApBq_int()} evaluates
#' a truncation error bound following Hillier et al. (2009: theorem 6) or
#' Hillier et al. (2014: theorem 7) (for zero and nonzero means,
#' respectively).  \code{qfrm_ApIq_npi()} implements similar error bounds.  No
#' error bound is known for \code{qfrm_ApBq_npi()} to the
#' author's knowledge.
#'
#' For situations when the error bound is unavailable, a *very rough* check of
#' numerical convergence is also conducted; a warning is thrown if
#' the magnitude of the last term does not look small enough.  By default,
#' its relative magnitude to the sum is compared with
#' the tolerance controlled by \code{tol_conv}, whose default is
#' \code{.Machine$double.eps^(1/4)} (= ~\code{1.2e-04})
#' (see \code{check_convergence}).
#'
#' When \code{Sigma} is provided, the quadratic forms are transformed into
#' a canonical form; that is, using the decomposition
#' \eqn{\mathbf{\Sigma} = \mathbf{K} \mathbf{K}^T}{\Sigma = K K^T}, where the
#' number of columns \eqn{m} of \eqn{\mathbf{K}}{K} equals the rank of
#' \eqn{\mathbf{\Sigma}}{\Sigma},
#' \eqn{\mathbf{A}_\mathrm{new} = \mathbf{K^\mathit{T} A K}}{A_new = K^T A K},
#' \eqn{\mathbf{B}_\mathrm{new} = \mathbf{K^\mathit{T} B K}}{B_new = K^T B K},
#' and \eqn{\mathbf{x}_\mathrm{new} = \mathbf{K}^{-} \mathbf{x}
#'          \sim N_m(\mathbf{K}^{-} \bm{\mu}, \mathbf{I}_m)
#'          }{x_new = K^- x ~ N_m(K^- \mu, I_m)}.  \code{qfrm()} handles this
#' by transforming \code{A}, \code{B}, and \code{mu} and calling itself
#' recursively with these new arguments.  Note that the \dQuote{internal}
#' functions do not accommodate \code{Sigma} (the error for unused arguments
#' will happen).  For singular \eqn{\mathbf{\Sigma}}{\Sigma}, one of the
#' following conditions must be met for the above transformation to be valid:
#' **1**) \eqn{\bm{\mu}}{\mu} is in the range of \eqn{\mathbf{\Sigma}}{\Sigma};
#' **2**) \eqn{\mathbf{A}}{A} and \eqn{\mathbf{B}}{B} are in the range of
#' \eqn{\mathbf{\Sigma}}{\Sigma}; or
#' **3**) \eqn{\mathbf{A} \bm{\mu} = \mathbf{B} \bm{\mu} = \mathbf{0}_n
#'             }{A \mu = B \mu = 0_n}.  An error is thrown
#' if none is met with a singular \code{Sigma}.
#'
#' The existence of the moment is assessed by the eigenstructures of
#' \eqn{\mathbf{A}}{A} and \eqn{\mathbf{B}}{B}, \eqn{p}, and \eqn{q}, according
#' to Bao and Kan (2013: proposition 1).  An error will result if the conditions
#' are not met.
#'
#' Straightforward implementation of the original recursive algorithms can
#' suffer from numerical overflow when the problem is large.  Internal
#' functions (\code{\link{d1_i}}, \code{\link{d2_ij}}, \code{\link{d3_ijk}})
#' are designed to avoid overflow by order-wise scaling.  However,
#' when evaluation of multiple series is required
#' (\code{qfrm_ApIq_npi()} with nonzero \code{mu} and \code{qfrm_ApBq_npi()}),
#' the scaling occasionally yields underflow/diminishing of some terms to
#' numerical \code{0}, causing inaccuracy.  A warning is
#' thrown in this case.  (See also \dQuote{Scaling} in \code{\link{d1_i}}.)
#' To avoid this problem, the \proglang{C++} versions of these functions have two
#' workarounds, as controlled by \code{cpp_method}.  **1**)
#' The \code{"long_double"} option uses the \code{long double} variable
#' type instead of the regular \code{double}.  This is generally slow and
#' most memory-inefficient.  **2**) The \code{"coef_wise"} option uses
#' a coefficient-wise scaling algorithm with the \code{double}
#' variable type.  This is generally robust against
#' underflow issues.  Computational time varies a lot with conditions;
#' generally only modestly slower than the \code{"double"} option, but can be
#' the slowest in some extreme conditions.
#'
#' For the sake of completeness (only), the scaling parameters \eqn{\beta}
#' (see the package vignette) can be modified via
#' the arguments \code{alphaA} and \code{alphaB}.  These are the factors for
#' the inverses of the largest eigenvalues of \eqn{\mathbf{A}}{A} and
#' \eqn{\mathbf{B}}{B}, respectively, and must be between 0 and 2.  The
#' default is 1, which should suffice for most purposes.  Values larger than 1
#' often yield faster convergence, but are *not*
#' recommended as the error bound will not strictly hold
#' (see Hillier et al. 2009, 2014).
#'
#' Numerical integration algorithms involve single (\code{qfrm_integ_int()})
#' or multiple (\code{qfrm_integ_npi()}) integration.  Multiple integration
#' involves many numerical interations inside, each of which comes with
#' numerical errors.  But there is no simple way to evaluate the propagated
#' errors in the final result.  Thus, by default, \code{qfrm_integ_npi()}
#' returns \code{NA} as error bound.  Turn \code{error_bound = TRUE}
#' to get the error bound of the outermost integral but remember that this
#' will be too optimistic as an estimated error bound of the final result.
#'
#' ## Multithreading
#' All these functions use \proglang{C++} versions to speed up computation
#' by default.  Furthermore, some of the \proglang{C++} functions, in particular
#' those using more than one matrix arguments, are parallelized with
#' \proglang{OpenMP} (when available).  Use the argument \code{nthreads} to
#' control the number of \proglang{OpenMP} threads.  By default
#' (\code{nthreads = 0}), one-half of the processors detected with
#' \code{omp_get_num_procs()} are used.  This is except when all the
#' argument matrices share the same eigenvectors and hence the calculation
#' only involves element-wise operations of eigenvalues.  In that case,
#' the calculation is typically fast without
#' parallelization, so \code{nthreads} is automatically set to \code{1}
#' unless explicitly specified otherwise; the user can still specify
#' a larger value or \code{0} for (typically marginal) speed gains in large
#' problems.
#'
#' @param A,B
#'   Numerator and denominator argument matrices, respectively, of quadratic
#'   forms.  Should be square.  Will be automatically symmetrized.
#' @param p,q
#'   Exponents corresponding to \eqn{\mathbf{A}}{A} and \eqn{\mathbf{B}}{B},
#'   respectively.  When only one is provided, the other is set to the same
#'   value.  Should be length-one numeric (see \dQuote{Details} for further
#'   conditions).
#' @param m
#'   Order of polynomials at which the series expression is truncated.  \eqn{M}
#'   in Hillier et al. (2009, 2014).
#' @param mu
#'   Mean vector \eqn{\bm{\mu}}{\mu} of \eqn{\mathbf{x}}{x}.  Default zero
#'   vector.
#' @param Sigma
#'   Covariance matrix \eqn{\mathbf{\Sigma}}{\Sigma} of
#'   \eqn{\mathbf{x}}{x}.  Default identity matrix.  Accommodated only by
#'   the front-end \code{qfrm()}.  See \dQuote{Details}.
#' @param method
#'   Specifies whether the moment is evaluated with \code{"series"} (default)
#'   or \code{"integration"}.  See \dQuote{Details}.
#' @param tol_zero
#'   Tolerance with which numerical zero is determined.  Used to determine,
#'   e.g., whether \code{mu} is a zero vector, \code{A} or \code{B} equals
#'   the identity matrix, etc.
#' @param tol_sing
#'   Tolerance with which matrix singularity and rank are determined.  The
#'   eigenvalues smaller than this are considered zero.
#' @param simplify_ratio
#'   Optional logical: with this being \code{TRUE} (default) and if
#'   \code{A == B} or the problem is univariate, \code{qfrm()} tries to
#'   simplify the problem by cancelling the exponents and modifying the
#'   argument matrices so that exact evaluation is possible.  Specifically,
#'   \code{p} is set as the smallest nonnegative integer that ensures \code{q}
#'   to be non-negative.
#' @param ...
#'   Additional arguments in the front-end \code{qfrm()} will be passed to
#'   the appropriate \dQuote{internal} function.
#' @param alphaA,alphaB
#'   Factors for the scaling constants for \eqn{\mathbf{A}}{A} and
#'   \eqn{\mathbf{B}}{B}, respectively.  See \dQuote{Details}.
#' @param use_cpp
#'   Logical to specify whether the calculation is done with \proglang{C++}
#'   functions via \pkg{Rcpp}.  \code{TRUE} by default.
#' @param exact_method
#'   Logical to specify whether the exact method is used in
#'   \code{qfrm_ApIq_int()} (see \dQuote{Details}).
#' @param cpp_method
#'   Method used in \proglang{C++} calculations to avoid numerical
#'   overflow/underflow (see \dQuote{Details}).  Options:
#'   \describe{
#'     \item{\code{"double"}}{default; fastest but prone to underflow in
#'           some conditions}
#'     \item{\code{"long_double"}}{same algorithm but using the
#'           \code{long double} variable type; robust but slow and
#'           memory-inefficient}
#'     \item{\code{"coef_wise"}}{coefficient-wise scaling algorithm;
#'           most robust but variably slow}
#'    }
#' @param integ_method
#'   Method used in numerical integration with \proglang{C++}
#'   (see \dQuote{Details}).  Options:
#'   \describe{
#'     \item{\code{"univariate"}}{default; recursive univariate integration
#'           after Bao and Kan (2013); numerical error unavailable}
#'     \item{\code{"cubature"}}{*experimental*: multidimensional cubature
#'           with \pkg{RcppNumerical}; numerical error available, but
#'           slow and prone to failure}
#'    }
#' @param error_bound
#'   Logical to specify whether an error bound is returned (if available).
#' @param check_convergence
#'   Specifies how numerical convergence is checked (see \dQuote{Details}).
#'   Options:
#'   \describe{
#'     \item{\code{"relative"}}{default; magnitude of the last term of
#'           the series relative to the sum is compared with \code{tol_conv}}
#'     \item{\code{"strict_relative"} or \code{TRUE}}{same, but stricter than
#'           default by setting \code{tol_conv = .Machine$double.eps}
#'           (unless a smaller value is specified by the user)}
#'     \item{\code{"absolute"}}{absolute magnitude of the last term is
#'           compared with \code{tol_conv}}
#'     \item{\code{"none"} or \code{FALSE}}{skips convergence check}
#'   }
#' @param tol_conv
#'   Tolerance with which numerical convergence of series is checked.  Used
#'   with \code{check_convergence}.
#' @param thr_margin
#'   Optional argument to adjust the threshold for scaling (see \dQuote{Scaling}
#'   in \code{\link{d1_i}}).  Passed to internal functions (\code{\link{d1_i}},
#'   \code{\link{d2_ij}}, \code{\link{d3_ijk}}) or their \proglang{C++}
#'   equivalents.
#' @param nthreads
#'   Number of threads used in \proglang{OpenMP}-enabled \proglang{C++}
#'   functions.  If \code{<= 0} (default), one-half of the number of processors
#'   detected is used.  See \dQuote{Multithreading} in \dQuote{Details}.
#' @param stop_on_error
#'   If \code{TRUE}, execution is stopped upon an error (including
#'   non-convergence) in numerical integration.  If \code{FALSE}, further
#'   execution is attempted regardless.
#' @param epsabs,epsrel,limit
#'   Optional arguments used in numerical integration.  In multiple integration,
#'   these are passed to all inner integrations as well.  See \dQuote{Details}
#'   for caveat in multiple integration.
#'
#' @return
#' A \code{\link[=new_qfrm]{qfrm}} object consisting of the following:
#' \describe{
#'   \item{\code{$statistic}}{evaluation result (\code{sum(terms)})}
#'   \item{\code{$terms}}{vector of \eqn{0}th to \eqn{m}th order terms, or same
#'                        as \code{statistic} in case of non-series evaluation}
#'   \item{\code{$error_bound}}{error bound of \code{statistic}}
#'   \item{\code{$seq_error}}{vector of error bounds corresponding to
#'                            partial sums (\code{cumsum(terms)})}
#'   \item{\code{$range}}{possible range of moment}
#'  }
#' \code{error_bound} can be one- or two-sided.  In case of one-sided bound,
#' the exact value is between \eqn{x} and \eqn{x + \delta}, with \eqn{x} being
#' \code{statistic} and \eqn{\delta} being \code{error_bound} (which can be
#' negative in this case).  In case of two-sided bound, it should be between
#' \eqn{x - \delta} and \eqn{x + \delta}.
#'
#' @references
#' Bao, Y. and Kan, R. (2013) On the moments of ratios of quadratic forms in
#'   normal random variables. *Journal of Multivariate Analysis*, **117**,
#'   229--245.
#'   \doi{10.1016/j.jmva.2013.03.002}.
#'
#' Hillier, G., Kan, R. and Wang, X. (2009) Computationally efficient recursions
#'   for top-order invariant polynomials with applications.
#'   *Econometric Theory*, **25**, 211--242.
#'   \doi{10.1017/S0266466608090075}.
#'
#' Hillier, G., Kan, R. and Wang, X. (2014) Generating functions and
#'   short recursions, with applications to the moments of quadratic forms
#'   in noncentral normal vectors. *Econometric Theory*, **30**, 436--473.
#'   \doi{10.1017/S0266466613000364}.
#'
#' Smith, M. D. (1989) On the expectation of a ratio of quadratic forms
#'   in normal variables. *Journal of Multivariate Analysis*, **31**, 244--257.
#'   \doi{10.1016/0047-259X(89)90065-1}.
#'
#' Smith, M. D. (1993) Expectations of ratios of quadratic forms in normal
#'   variables: evaluating some top-order invariant polynomials.
#'   *Australian Journal of Statistics*, **35**, 271--282.
#'   \doi{10.1111/j.1467-842X.1993.tb01335.x}.
#'
#' @seealso \code{\link{qfmrm}} for multiple ratio
#'
#' @name qfrm
#'
#' @export
#'
#' @examples
#' ## Some symmetric matrices and parameters
#' nv <- 4
#' A <- diag(nv:1)
#' B <- diag(sqrt(1:nv))
#' mu <- nv:1 / nv
#' Sigma <- matrix(0.5, nv, nv)
#' diag(Sigma) <- 1
#'
#' ## Expectation of (x^T A x)^2 / (x^T x)^2 where x ~ N(0, I)
#' ## An exact expression is available
#' (res1 <- qfrm(A, p = 2))
#'
#' # The above internally calls the following:
#' qfrm_ApIq_int(A, p = 2) ## The same
#'
#' # Similar result with different expression
#' # This is a suboptimal option and throws a warning
#' qfrm_ApIq_npi(A, p = 2)
#'
#' ## Expectation of (x^T A x)^1/2 / (x^T x)^1/2 where x ~ N(0, I)
#' ## Note how quickly the series converges in this case
#' (res2 <- qfrm(A, p = 1/2))
#' plot(res2)
#'
#' # The above calls:
#' qfrm_ApIq_npi(A, p = 0.5)
#'
#' # This is not allowed (throws an error):
#' try(qfrm_ApIq_int(A, p = 0.5))
#'
#' ## (x^T A x)^2 / (x^T B x)^3 where x ~ N(0, I)
#' (res3 <- qfrm(A, B, 2, 3))
#' plot(res3)
#'
#' ## (x^T A x)^2 / (x^T B x)^2 where x ~ N(mu, I)
#' ## Note the two-sided error bound
#' (res4 <- qfrm(A, B, 2, 2, mu = mu))
#' plot(res4)
#'
#' ## (x^T A x)^2 / (x^T B x)^2 where x ~ N(mu, Sigma)
#' (res5 <- qfrm(A, B, p = 2, q = 2, mu = mu, Sigma = Sigma))
#' plot(res5)
#'
#' # Sigma is not allowed in the "internal" functions:
#' try(qfrm_ApBq_int(A, B, p = 2, q = 2, Sigma = Sigma))
#'
#' # In res5 above, the error bound didn't converge
#' # Use larger m to evaluate higher-order terms
#' plot(print(qfrm(A, B, p = 2, q = 2, mu = mu, Sigma = Sigma, m = 300)))
#'
qfrm <- function(A, B, p = 1, q = p, m = 100L,
                 mu = rep.int(0, n), Sigma = diag(n),
                 method = c("series", "integration"),
                 tol_zero = .Machine$double.eps * 100,
                 tol_sing = tol_zero, simplify_ratio = TRUE, ...) {
    method <- match.arg(method)
    ## If A or B is missing, let it be an identity matrix
    ## If they are given, symmetrize
    if (missing(A)) {
        if (missing(B)) stop("Provide at least one of A and B")
        n <- dim(B)[1L]
        In <- diag(n)
        A <- In
    } else {
        n <- dim(A)[1L]
        In <- diag(n)
        A <- (A + t(A)) / 2
    }
    if (missing(B)) {
        B <- In
    } else {
        B <- (B + t(B)) / 2
    }
    if (missing(p) && !missing(q)) p <- q
    zeros <- rep.int(0, n)
    ## If Sigma is given, transform A, B, and mu, and
    ## call this function recursively with new arguments
    if (!missing(Sigma) && !iseq(Sigma, In, tol_zero)) {
        KiKS <- KiK(Sigma, tol_sing)
        K <- KiKS$K
        iK <- KiKS$iK
        KtAK <- t(K) %*% A %*% K
        KtBK <- t(K) %*% B %*% K
        iKmu <- iK %*% mu
        ## If Sigma is singular, check conditions for A, B, mu, and Sigma
        if (ncol(K) != n) {
            okay <- (iseq(K %*% iKmu, mu, tol_zero)) ||
                    (iseq(A %*% mu, zeros, tol_zero) &&
                     iseq(B %*% mu, zeros, tol_zero)) ||
                    (iseq(crossprod(iK, KtAK %*% iK), A) &&
                     iseq(crossprod(iK, KtBK %*% iK), B))
            if (!okay) {
                stop("For singular Sigma, certain condition must be met ",
                     "for A, B, mu.\n  ",
                     "Function for situations not satisfying this has not ",
                     "developed.\n  See documentation for details")
            }
        }
        return(qfrm(KtAK, KtBK, p, q, m = m, mu = iKmu,
                    tol_zero = tol_zero, tol_sing = tol_sing, ...))
    }
    ## When A == B, partially cancel numerator and denominator, so that
    ## new p is as small an integer as possible while q is nonnegative
    ## Do the same in univariate case to simplify evaluation
    if (simplify_ratio && (iseq(A, B, tol_zero) || n == 1)) {
        if (n == 1) {
            dif_pq <- max(ceiling(p - q), 1)
            A <- A^(p / dif_pq) / B^(q / dif_pq)
            B <- In
        } else {
            dif_pq <- max(ceiling(p - q), 0)
        }
        q <- q - p + dif_pq
        p <- dif_pq
    }
    ## Safeguard against vectorization where options may or may not be needed:
    ## Final result is obtained from one of internals with do.call()
    ## Arguments are stored in a list and unrequired ones are eraced
    arg_list <- list(A = A, p = p, q = q, mu = mu,
                     tol_zero = tol_zero, tol_sing = tol_sing)
    arg_list <- c(arg_list, list(...))
    if (method == "integration") {
        arg_list[["B"]] <- B
        arg_list[c("check_convergence", "cpp_method", "nthreads",
                   "alphaA", "alphaB", "tol_conv", "thr_margin")] <- NULL
        if ((p %% 1) == 0) {
            return(do.call(qfrm_integ_int, arg_list))
        } else {
            return(do.call(qfrm_integ_npi, arg_list))
        }
    }
    arg_list[["m"]] <- m
    arg_list[c("epsabs", "epsrel", "limit")] <- NULL
    if (iseq(B, In, tol_zero) || q == 0) {
        ## When q == 0, B can be replaced by In
        arg_list[c("alphaB")] <- NULL
        if ((p %% 1) == 0 && p >= 0) {
            arg_list[c("tol_sing", "error_bound", "check_convergence",
                       "cpp_method", "alphaA", "tol_conv")] <- NULL
            return(do.call(qfrm_ApIq_int, arg_list))
        } else {
            return(do.call(qfrm_ApIq_npi, arg_list))
        }
    } else {
        if (iseq(A, In, tol_zero)) {
            arg_list[c("A", "p", "q")] <- list(B, -q, -p)
            return(do.call(qfrm_ApIq_npi, arg_list))
        }
    }
    arg_list[["B"]] <- B
    if ((p %% 1) == 0) {
        arg_list["alphaA"] <- NULL
        return(do.call(qfrm_ApBq_int, arg_list))
    } else {
        arg_list["error_bound"] <- NULL
        return(do.call(qfrm_ApBq_npi, arg_list))
    }
}

##### qfmrm #####
#' Moment of multiple ratio of quadratic forms in normal variables
#'
#' \code{qfmrm()} is a front-end function to obtain the (compound) moment
#' of a multiple ratio of quadratic forms in normal variables in the following
#' special form:
#' \eqn{ \mathrm{E} \left(
#'   \frac{(\mathbf{x^\mathit{T} A x})^p }
#'        {(\mathbf{x^\mathit{T} B x})^q (\mathbf{x^\mathit{T} D x})^r}
#'   \right) }{E( (x^T A x)^p / ( (x^T B x)^q (x^T D x)^r ) )}, where
#' \eqn{\mathbf{x} \sim N_n(\bm{\mu}, \mathbf{\Sigma})}{x ~
#'      N_n(\mu, \Sigma)}.  Like \code{qfrm()}, this function calls one of
#' the following \dQuote{internal} functions for actual calculation,
#' as appropriate.
#'
#' The usage of these functions is similar to \code{\link{qfrm}}, to which
#' the user is referred for documentation.  It is assumed that
#' \eqn{\mathbf{B} \neq \mathbf{D}}{B != D}
#' (otherwise, the problem reduces to a simple ratio).
#'
#' When \code{B} is identity or missing, this and its exponent \code{q} will
#' be swapped with \code{D} and \code{r}, respectively, before
#' \code{qfmrm_ApBIqr_***()} is called.
#'
#' The existence conditions for the moments of this multiple ratio can be
#' reduced to those for a simple ratio, provided that one of the null spaces
#' of \eqn{\mathbf{B}}{B} and \eqn{\mathbf{D}}{D} is a subspace of the other
#' (including the case they are null).  The conditions of Bao and Kan
#' (2013: proposition 1) can then be
#' applied by replacing \eqn{q} and \eqn{m} there by \eqn{q + r} and
#' \eqn{\min{( \mathrm{rank}(\mathbf{B}), \mathrm{rank}(\mathbf{D}) )}
#'      }{min(rank B, rank D)},
#' respectively (see also Smith 1989: p. 258 for
#' nonsingular \eqn{\mathbf{B}}{B}, \eqn{\mathbf{D}}{D}).  An error is
#' thrown if these conditions are not met in this case.  Otherwise
#' (i.e., \eqn{\mathbf{B}}{B} and \eqn{\mathbf{D}}{D} are both
#' singular and neither of their null spaces is a subspace of the other), it
#' seems difficult to define general moment existence conditions.  A sufficient
#' condition can be obtained by applying the same proposition with a new
#' denominator matrix whose null space is union of those of \eqn{\mathbf{B}}{B}
#' and \eqn{\mathbf{D}}{D} (Watanabe, 2023).  A warning is thrown if that
#' condition is not met in this case.
#'
#' Most of these functions, excepting \code{qfmrm_ApBIqr_int()} with zero
#' \code{mu}, involve evaluation of multiple series, which can suffer
#' from numerical overflow and underflow (see \dQuote{Scaling} in
#' \code{\link{d1_i}} and \dQuote{Details} in \code{\link{qfrm}}).  To avoid
#' this, \code{cpp_method = "long_double"} or \code{"coef_wise"} options can be
#' used (see \dQuote{Details} in \code{\link{qfrm}}).
#'
#' Both \code{qfmrm_integ_int()} and \code{qfmrm_integ_npi()} involve multiple
#' numerical integration, thus exact error bounds are unavailable.  See
#' \dQuote{Details} of \code{\link{qfrm}()} for more details.
#'
#' @inheritParams qfrm
#'
#' @param A,B,D
#'   Argument matrices.  Should be square.  Will be automatically symmetrized.
#' @param p,q,r
#'   Exponents for \eqn{\mathbf{A}}{A}, \eqn{\mathbf{B}}{B}, and
#'   \eqn{\mathbf{D}}{D}, respectively.  By default, \code{q} equals \code{p/2}
#'   and \code{r} equals \code{q}.  If unsure, specify all explicitly.
#' @param Sigma
#'   Covariance matrix \eqn{\mathbf{\Sigma}}{\Sigma} of
#'   \eqn{\mathbf{x}}{x}.  Default identity matrix.  Accommodated only by
#'   the front-end \code{qfmrm()}.  See \dQuote{Details}.
#' @param simplify_ratio
#'   Optional logical: if \code{TRUE} (default), tries to simplify the multiple
#'   ratio into a simple ratio when possible, e.g., when any pair of argument
#'   matrices are equal to each other or an exponent is \code{0}.
#' @param alphaA,alphaB,alphaD
#'   Factors for the scaling constants for \eqn{\mathbf{A}}{A},
#'   \eqn{\mathbf{B}}{B}, and \eqn{\mathbf{D}}{D}, respectively.  See
#'   \dQuote{Details} in \code{\link{qfrm}}.
#' @param nthreads
#'   Number of threads used in OpenMP-enabled \proglang{C++} functions.  See
#'   \dQuote{Multithreading} in \code{\link{qfrm}}.
#' @param ...
#'   Additional arguments in the front-end \code{qfmrm()} will be passed to
#'   the appropriate \dQuote{internal} function.
#'
#' @return
#' A \code{\link[=new_qfrm]{qfrm}} object, as in \code{\link{qfrm}()} functions.
#'
#' @references
#' Bao, Y. and Kan, R. (2013) On the moments of ratios of quadratic forms in
#'   normal random variables. *Journal of Multivariate Analysis*, **117**,
#'   229--245.
#'   \doi{10.1016/j.jmva.2013.03.002}.
#'
#' Smith, M. D. (1989). On the expectation of a ratio of quadratic forms
#'   in normal variables. *Journal of Multivariate Analysis*, **31**, 244--257.
#'   \doi{10.1016/0047-259X(89)90065-1}.
#'
#' Watanabe, J. (2023) Exact expressions and numerical evaluation of average
#'   evolvability measures for characterizing and comparing **G** matrices.
#'   *Journal of Mathematical Biology*, **86**, 95.
#'   \doi{10.1007/s00285-023-01930-8}.
#'
#' @seealso \code{\link{qfrm}} for simple ratio
#'
#' @name qfmrm
#'
#' @export
#'
#' @examples
#' ## Some symmetric matrices and parameters
#' nv <- 4
#' A <- diag(nv:1)
#' B <- diag(sqrt(1:nv))
#' D <- diag((1:nv)^2 / nv)
#' mu <- nv:1 / nv
#' Sigma <- matrix(0.5, nv, nv)
#' diag(Sigma) <- 1
#'
#' ## Expectation of (x^T A x)^2 / (x^T B x) (x^T x) where x ~ N(0, I)
#' (res1 <- qfmrm(A, B, p = 2, q = 1, r = 1))
#' plot(res1)
#'
#' # The above internally calls the following:
#' qfmrm_ApBIqr_int(A, B, p = 2, q = 1, r = 1) ## The same
#'
#' # Similar result with different expression
#' # This is a suboptimal option and throws a warning
#' qfmrm_ApBIqr_npi(A, B, p = 2, q = 1, r = 1)
#'
#' ## Expectation of (x^T A x) / (x^T B x)^(1/2) (x^T D x)^(1/2) where x ~ N(0, I)
#' (res2 <- qfmrm(A, B, D, p = 1, q = 1/2, r = 1/2))
#' plot(res2)
#'
#' # The above internally calls the following:
#' qfmrm_ApBDqr_int(A, B, D, p = 1, q = 1/2, r = 1/2) ## The same
#'
#' ## Average response correlation between A and B
#' (res3 <- qfmrm(crossprod(A, B), crossprod(A), crossprod(B),
#'                p = 1, q = 1/2, r = 1/2))
#' plot(res3)
#'
#' ## Same, but with x ~ N(mu, Sigma)
#' (res4 <- qfmrm(crossprod(A, B), crossprod(A), crossprod(B),
#'                p = 1, q = 1/2, r = 1/2, mu = mu, Sigma = Sigma))
#' plot(res4)
#'
#' ## Average autonomy of D
#' (res5 <- qfmrm(B = D, D = solve(D), p = 2, q = 1, r = 1))
#' plot(res5)
#'
qfmrm <- function(A, B, D, p = 1, q = p / 2, r = q, m = 100L,
                  mu = rep.int(0, n), Sigma = diag(n),
                  method = c("series", "integration"),
                  tol_zero = .Machine$double.eps * 100,
                  tol_sing = tol_zero, simplify_ratio = TRUE, ...) {
    method <- match.arg(method)
    ## If A, B, or D is missing, let it be an identity matrix
    ## If they are given, symmetrize
    if (missing(A)) {
        if (missing(B)) {
            if (missing(D)) {
                stop("Provide at least one of A, B, and D")
            } else {
                n <- dim(D)[1L]
            }
        } else {
            n <- dim(B)[1L]
        }
        In <- diag(n)
        A <- In
    } else {
        n <- dim(A)[1L]
        In <- diag(n)
        A <- (A + t(A)) / 2
    }
    if (missing(B)) {
        B <- In
    } else {
        B <- (B + t(B)) / 2
    }
    if (missing(D)) {
        D <- In
    } else {
        D <- (D + t(D)) / 2
    }
    if (missing(p) && (!missing(q) || !missing(r))) p <- q + r
    zeros <- rep.int(0, n)
    if (simplify_ratio) {
        ## If any pair of argument matrices are equal or q or r equals 0,
        ## reduce the problem to a simple ratio
        B_equals_D <- iseq(B, D, tol_zero)
        A_equals_D <- iseq(A, D, tol_zero) && p >= r
        A_equals_B <- iseq(A, B, tol_zero) && p >= q
        r_equals_0 <- r == 0
        q_equals_0 <- q == 0
        n_equals_1 <- n == 1
        if (B_equals_D || A_equals_D || A_equals_B || r_equals_0 ||
            q_equals_0 || n_equals_1) {
            arg_qfrm <- list(A = A, B = B, p = p, q = q, m = m, mu = mu,
                             Sigma = Sigma, tol_zero = tol_zero,
                             tol_sing = tol_sing)
            arg_qfrm <- c(arg_qfrm, list(...))
            ## Modify args; when only r_equals_0, above default is used;
            ## it's still benign to do below when conditions hold.
            ## "else if" used to avoid complication when more than one holds
            if (A_equals_B || q_equals_0) {
                ## A partially cancelled with B; put D in place of B
                arg_qfrm[["p"]] <- p - q
                arg_qfrm[["q"]] <- r
                arg_qfrm[["B"]] <- D
                if (!(q_equals_0) && ("alphaB" %in% names(arg_qfrm))) {
                    warning("B cancels with A; alphaB is ignored")
                }
                arg_qfrm[["alphaB"]] <- arg_qfrm[["alphaD"]]
            } else if (B_equals_D) { ## Merge B and D
                arg_qfrm[["q"]] <- q + r
                if ("alphaD" %in% names(arg_qfrm)) {
                    if ("alphaB" %in% names(arg_qfrm)) {
                        ## If both alphaB and alphaD exist, use alphaB but warn
                        warning("With B == D, the denominator factors are ",
                                "merged; alphaD is ignored")
                    } else {
                        ## When only alphaD exists, copy it into alphaB
                        arg_qfrm[["alphaB"]] <- arg_qfrm[["alphaD"]]
                    }
                }
            } else if (A_equals_D) {
                arg_qfrm[["p"]] <- p - r
                if ("alphaD" %in% names(arg_qfrm)) {
                    warning("D cancels with A; alphaD is ignored")
                }
            } else if (n_equals_1) {
                q_new <- q + r
                arg_qfrm[["q"]] <- q_new
                arg_qfrm[["B"]] <- B^(q / q_new) * D^(r / q_new)
            }
            arg_qfrm["alphaD"] <- NULL
            return(do.call(qfrm, arg_qfrm))
        }
    }
    ## If Sigma is given, transform A, B, D, and mu, and
    ## call this function recursively with new arguments
    if (!missing(Sigma) && !iseq(Sigma, In, tol_zero)) {
        KiKS <- KiK(Sigma, tol_sing)
        K <- KiKS$K
        iK <- KiKS$iK
        KtAK <- t(K) %*% A %*% K
        KtBK <- t(K) %*% B %*% K
        KtDK <- t(K) %*% D %*% K
        iKmu <- iK %*% mu
        ## If Sigma is singular, check conditions for A, B, D, mu, and Sigma
        if (ncol(K) != n) {
            okay <- (iseq(K %*% iKmu, mu, tol_zero)) ||
                    (iseq(A %*% mu, zeros, tol_zero) &&
                     iseq(B %*% mu, zeros, tol_zero) &&
                     iseq(D %*% mu, zeros, tol_zero)) ||
                    (iseq(crossprod(iK, KtAK %*% iK), A) &&
                     iseq(crossprod(iK, KtBK %*% iK), B) &&
                     iseq(crossprod(iK, KtDK %*% iK), D))
            if (!okay) {
                stop("For singular Sigma, certain condition must be met ",
                     "for A, B, D, mu.\n  ",
                     "Function for situations not satisfying this has not ",
                     "developed.\n  See documentation for details")
            }
        }
        return(qfmrm(KtAK, KtBK, KtDK, p, q, r, m = m, mu = iKmu,
                     tol_zero = tol_zero, tol_sing = tol_sing, ...))
    }
    if (iseq(A, In, tol_zero)) {
        arg_list <- list(B = B, D = D, p = p, q = q, r = r, m = m, mu = mu,
                         tol_zero = tol_zero, tol_sing = tol_sing)
        arg_list <- c(arg_list, list(...))
        arg_list[c("error_bound", "alphaA")] <- NULL
        return(do.call(qfmrm_IpBDqr_gen, arg_list))
    }
    ## If B == In, swap B and D
    if (iseq(B, In, tol_zero)) {
        B <- D
        D <- In
        qtemp <- q
        q <- r
        r <- qtemp
    }
    arg_list <- list(A = A, B = B, p = p, q = q, r = r, mu = mu,
                     tol_zero = tol_zero, tol_sing = tol_sing)
    arg_list <- c(arg_list, list(...))
    if (method == "integration") {
        arg_list[["D"]] <- D
        arg_list[c("check_convergence", "cpp_method", "nthreads", "alphaA",
                   "alphaB", "alphaD", "tol_conv", "thr_margin")] <- NULL
        if ((p %% 1) == 0) {
            return(do.call(qfmrm_integ_int, arg_list))
        } else {
            return(do.call(qfmrm_integ_npi, arg_list))
        }
    }
    arg_list[["m"]] <- m
    arg_list[c("epsabs", "epsrel", "limit")] <- NULL
    if (iseq(D, In, tol_zero)) {
        arg_list["alphaD"] <- NULL
        if ((p %% 1) == 0 && p >= 0) {
            arg_list["alphaA"] <- NULL
            return(do.call(qfmrm_ApBIqr_int, arg_list))
        } else {
            arg_list["error_bound"] <- NULL
            return(do.call(qfmrm_ApBIqr_npi, arg_list))
        }
    }
    arg_list[["D"]] <- D
    arg_list["error_bound"] <- NULL
    if ((p %% 1) == 0) {
        arg_list["alphaA"] <- NULL
        return(do.call(qfmrm_ApBDqr_int, arg_list))
    } else {
        return(do.call(qfmrm_ApBDqr_npi, arg_list))
    }
}


###############################
## Function for positive integer moment of a quadratic form
###############################
##### qfpm (documentation) #####
#' Moment of (product of) quadratic forms in normal variables
#'
#' Functions to obtain (compound) moments
#' of a product of quadratic forms in normal variables, i.e.,
#' \eqn{ \mathrm{E} \left(
#'   (\mathbf{x^\mathit{T} A x})^p (\mathbf{x^\mathit{T} B x})^q
#'   (\mathbf{x^\mathit{T} D x})^r \right)
#'      }{E( (x^T A x)^p (x^T B x)^q (x^T D x)^r )}, where
#' \eqn{\mathbf{x} \sim N_n(\bm{\mu}, \mathbf{\Sigma})}{x ~ N_n(\mu, \Sigma)}.
#'
#' These functions implement the super-short recursion algorithms described in
#' Hillier et al. (2014: sec. 3.1--3.2 and 4).  At present,
#' only positive integers are accepted as exponents
#' (negative exponents yield ratios, of course).  All these yield exact results.
#'
#' @inheritParams qfmrm
#'
#' @param p,q,r
#'   Exponents for \eqn{\mathbf{A}}{A}, \eqn{\mathbf{B}}{B}, and
#'   \eqn{\mathbf{D}}{D}, respectively.  By default, these are set to the same
#'   value.  If unsure, specify all explicitly.
#' @param Sigma
#'   Covariance matrix \eqn{\mathbf{\Sigma}}{\Sigma} for \eqn{\mathbf{x}}{x}
#' @param cpp_method
#'   Variable type used in \proglang{C++} calculations.
#'   In these functions this is ignored.
#'
#' @return
#' A \code{\link[=new_qfrm]{qfpm}} object which has the same elements as those
#' returned by the \code{\link{qfrm}} functions.  Use
#' \code{$statistic} to access the value of the moment.
#'
#' @seealso
#' \code{\link{qfrm}} and \code{\link{qfmrm}} for moments of ratios
#'
#' @name qfpm
#'
#' @examples
#' ## Some symmetric matrices and parameters
#' nv <- 4
#' A <- diag(nv:1)
#' B <- diag(sqrt(1:nv))
#' D <- diag((1:nv)^2 / nv)
#' mu <- nv:1 / nv
#' Sigma <- matrix(0.5, nv, nv)
#' diag(Sigma) <- 1
#'
#' ## Expectation of (x^T A x)^2 where x ~ N(0, I)
#' qfm_Ap_int(A, 2)
#'
#' ## This is the same but obviously less efficient
#' qfpm_ABpq_int(A, p = 2, q = 0)
#'
#' ## Expectation of (x^T A x) (x^T B x) (x^T D x) where x ~ N(0, I)
#' qfpm_ABDpqr_int(A, B, D, 1, 1, 1)
#'
#' ## Expectation of (x^T A x) (x^T B x) (x^T D x) where x ~ N(mu, Sigma)
#' qfpm_ABDpqr_int(A, B, D, 1, 1, 1, mu = mu, Sigma = Sigma)
#'
#' ## Expectations of (x^T x)^2 where x ~ N(0, I) and x ~ N(mu, I)
#' ## i.e., roundabout way to obtain moments of
#' ## central and noncentral chi-square variables
#' qfm_Ap_int(diag(nv), 2)
#' qfm_Ap_int(diag(nv), 2, mu = mu)
#'
NULL

##### qfm_Ap_int #####
#' Moment of quadratic forms in normal variables
#'
#' \code{qfm_Ap_int()} is for \eqn{q = r = 0} (simple moment)
#'
#' @rdname qfpm
#'
#' @export
#'
qfm_Ap_int <- function(A, p = 1, mu = rep.int(0, n), Sigma = diag(n),
                       use_cpp = TRUE, cpp_method = "double",
                       tol_zero = .Machine$double.eps * 100,
                       tol_sing = tol_zero) {
    if (!missing(cpp_method)) use_cpp <- TRUE
    n <- ncol(A)
    stopifnot(
        "A must be a square matrix" = all(c(dim(A)) == n),
        "p must be a nonnegative integer" = {
            length(p) == 1 &&
            (p %% 1) == 0 &&
            p >= 0
        },
        "mu must be an n-vector" = length(mu) == n
    )
    zeros <- rep.int(0, n)
    ## If Sigma is given, transform A, B, D, and mu, and
    ## call this function recursively with new arguments
    if (!missing(Sigma) && !iseq(Sigma, diag(n), tol_zero)) {
        KiKS <- KiK(Sigma, tol_sing)
        K <- KiKS$K
        iK <- KiKS$iK
        KtAK <- t(K) %*% A %*% K
        iKmu <- iK %*% mu
        ## If Sigma is singular, check conditions for A, B, D, mu, and Sigma
        if (ncol(K) != n) {
            okay <- (iseq(K %*% iKmu, mu, tol_zero)) ||
                    (iseq(A %*% mu, zeros, tol_zero)) ||
                    (iseq(crossprod(iK, KtAK %*% iK), A))
            if (!okay) {
                stop("For singular Sigma, certain condition must be met ",
                     "for A and mu.\n  ",
                     "Function for situations not satisfying this has not ",
                     "developed.\n  See documentation for details")
            }
        }
        return(qfm_Ap_int(KtAK, p, mu = iKmu, use_cpp = use_cpp,
                          cpp_method = cpp_method, tol_zero = tol_zero))
    }
    A <- (A + t(A)) / 2
    if (use_cpp) {
        cppres <- Ap_int_E(A, mu, p, tol_zero = tol_zero)
        ans <- cppres$ans
    } else {
        central <- iseq(mu, rep.int(0, n), tol = tol_zero)
        eigA <- eigen(A, symmetric = TRUE)
        LA <- eigA$values
        if (central) {
            dp <- d1_i(LA, m = p)[p + 1]
        } else {
            mu <- c(crossprod(eigA$vectors, c(mu)))
            dp <- dtil1_i_v(LA, mu, m = p)[p + 1]
        }
        ans <- 2 ^ p * factorial(p) * dp
    }
    new_qfpm(ans)
}

###############################
## Function for product of quadratic forms
###############################
##### qfpm_ABpq_int #####
#' Moment of product of quadratic forms in normal variables
#'
#' \code{qfpm_ABpq_int()} is for \eqn{r = 0}
#'
#' @rdname qfpm
#'
#' @export
#'
qfpm_ABpq_int <- function(A, B, p = 1, q = 1,
                          mu = rep.int(0, n), Sigma = diag(n),
                          use_cpp = TRUE, cpp_method = "double",
                          tol_zero = .Machine$double.eps * 100,
                          tol_sing = tol_zero) {
    if (!missing(cpp_method)) use_cpp <- TRUE
    ## If A or B is missing, let it be an identity matrix
    if (missing(A)) {
        if (missing(B)) stop("Provide at least one of A and B")
        n <- dim(B)[1L]
        In <- diag(n)
        A <- In
    } else {
        n <- dim(A)[1L]
        In <- diag(n)
        A <- (A + t(A)) / 2
    }
    if (missing(B)) {
        B <- In
    } else {
        B <- (B + t(B)) / 2
    }
    ## Check basic requirements for arguments
    stopifnot(
        "A and B must be square matrices" = all(c(dim(A), dim(B)) == n),
        "p and q must be nonnegative integers" = {
            length(p) == 1 &&
            (p %% 1) == 0 &&
            p >= 0 &&
            length(q) == 1 &&
            (q %% 1) == 0 &&
            q >= 0
        },
        "mu must be an n-vector" = length(mu) == n
    )
    ## When p = 0 and use_cpp = FALSE, out of bound error happens in d2_pj_*
    if (p == 0) {
        return(qfm_Ap_int(A = B, p = q, mu = mu, Sigma = Sigma,
                          use_cpp = use_cpp, cpp_method = cpp_method,
                          tol_zero = tol_zero, tol_sing = tol_sing))
    }
    zeros <- rep.int(0, n)
    ## If Sigma is given, transform A, B, D, and mu, and
    ## call this function recursively with new arguments
    if (!missing(Sigma) && !iseq(Sigma, In, tol_zero)) {
        KiKS <- KiK(Sigma, tol_sing)
        K <- KiKS$K
        iK <- KiKS$iK
        KtAK <- t(K) %*% A %*% K
        KtBK <- t(K) %*% B %*% K
        iKmu <- iK %*% mu
        ## If Sigma is singular, check conditions for A, B, D, mu, and Sigma
        if (ncol(K) != n) {
            okay <- (iseq(K %*% iKmu, mu, tol_zero)) ||
                    (iseq(A %*% mu, zeros, tol_zero) &&
                     iseq(B %*% mu, zeros, tol_zero)) ||
                    (iseq(crossprod(iK, KtAK %*% iK), A) &&
                     iseq(crossprod(iK, KtBK %*% iK), B))
            if (!okay) {
                stop("For singular Sigma, certain condition must be met ",
                     "for A, B, mu\n  ",
                     "Function for situations not satisfying this has not ",
                     "developed\n  See documentation for details")
            }
        }
        return(qfpm_ABpq_int(KtAK, KtBK, p, q, mu = iKmu,
                             use_cpp = use_cpp, cpp_method = cpp_method,
                             tol_zero = tol_zero))
    }
    eigB <- eigen(B, symmetric = TRUE)
    LB <- eigB$values
    ## Rotate A and mu with eigenvectors of B
    A <- with(eigB, crossprod(crossprod(A, vectors), vectors))
    mu <- c(crossprod(eigB$vectors, c(mu)))
    if (use_cpp) {
        cppres <- ABpq_int_E(A, LB, mu, p, q, tol_zero = tol_zero)
        ans <- cppres$ans
    } else {
        use_vec <- is_diagonal(A, tol_zero, TRUE)
        central <- iseq(mu, rep.int(0, n), tol = tol_zero)
        if (use_vec) LA <- diag(A)
        if (central) {
            if (use_vec) {
                dpq <- d2_pj_v(LA, LB, m = p + q, p)[p + 1, q + 1]
            } else {
                dpq <- d2_pj_m(A, diag(LB), m = p + q, p)[p + 1, q + 1]
            }
        } else {
            if (use_vec) {
                dpq <- dtil2_pq_v(LA, LB, mu, p, q)[p + 1, q + 1]
            } else {
                dpq <- dtil2_pq_m(A, diag(LB), mu, p, q)[p + 1, q + 1]
            }
        }
        ans <- 2 ^ (p + q) * factorial(p) * factorial(q) * dpq
    }
    new_qfpm(ans)
}

##### qfpm_ABDpqr_int #####
#' Moment of product of quadratic forms in normal variables
#'
#' \code{qfpm_ABDpqr_int()} is for the product of all three powers
#'
#' @rdname qfpm
#'
#' @export
#'
qfpm_ABDpqr_int <- function(A, B, D, p = 1, q = 1, r = 1,
                            mu = rep.int(0, n), Sigma = diag(n),
                            use_cpp = TRUE, cpp_method = "double",
                            tol_zero = .Machine$double.eps * 100,
                            tol_sing = tol_zero) {
    if (!missing(cpp_method)) use_cpp <- TRUE
    ## If A, B, or D is missing, let it be an identity matrix
    if (missing(A)) {
        if (missing(B)) {
            if (missing(D)) {
                stop("Provide at least one of A, B and D")
            } else {
                n <- dim(D)[1L]
            }
        } else {
            n <- dim(B)[1L]
        }
        In <- diag(n)
        A <- In
    } else {
        n <- dim(A)[1L]
        In <- diag(n)
        A <- (A + t(A)) / 2
    }
    if (missing(B)) {
        B <- In
    } else {
        B <- (B + t(B)) / 2
    }
    if (missing(D)) {
        D <- In
    } else {
        D <- (D + t(D)) / 2
    }
    ## Check basic requirements for arguments
    stopifnot(
        "A, B, and D must be square matrices" =
            all(c(dim(A), dim(B), dim(D)) == n),
        "p, q, and r must be nonnegative integers" = {
            length(p) == 1 &&
            (p %% 1) == 0 &&
            p >= 0 &&
            length(q) == 1 &&
            (q %% 1) == 0 &&
            q >= 0 &&
            length(r) == 1 &&
            (r %% 1) == 0 &&
            r >= 0
        },
        "mu must be an n-vector" = length(mu) == n
    )
    ## When (p = 0 or q = r = 0) and use_cpp = FALSE, out of bound error happens
    if (p == 0) {
        return(qfpm_ABpq_int(A = B, B = D, p = q, q = r, mu = mu, Sigma = Sigma,
                             use_cpp = use_cpp, cpp_method = cpp_method,
                             tol_zero = tol_zero, tol_sing = tol_sing))
    }
    if (q == 0 && r == 0) {
        return(qfm_Ap_int(A = A, p = p, mu = mu, Sigma = Sigma,
                          use_cpp = use_cpp, cpp_method = cpp_method,
                          tol_zero = tol_zero, tol_sing = tol_sing))
    }
    zeros <- rep.int(0, n)
    ## If Sigma is given, transform A, B, D, and mu, and
    ## call this function recursively with new arguments
    if (!missing(Sigma) && !iseq(Sigma, In, tol_zero)) {
        KiKS <- KiK(Sigma, tol_sing)
        K <- KiKS$K
        iK <- KiKS$iK
        KtAK <- t(K) %*% A %*% K
        KtBK <- t(K) %*% B %*% K
        KtDK <- t(K) %*% D %*% K
        iKmu <- iK %*% mu
        ## If Sigma is singular, check conditions for A, B, D, mu, and Sigma
        if (ncol(K) != n) {
            okay <- (iseq(K %*% iKmu, mu, tol_zero)) ||
                    (iseq(A %*% mu, zeros, tol_zero) &&
                     iseq(B %*% mu, zeros, tol_zero) &&
                     iseq(D %*% mu, zeros, tol_zero)) ||
                    (iseq(crossprod(iK, KtAK %*% iK), A) &&
                     iseq(crossprod(iK, KtBK %*% iK), B) &&
                     iseq(crossprod(iK, KtDK %*% iK), D))
            if (!okay) {
                stop("For singular Sigma, certain condition must be met ",
                     "for A, B, D, mu\n  ",
                     "Function for situations not satisfying this has not ",
                     "developed\n  See documentation for details")
            }
        }
        return(qfpm_ABDpqr_int(KtAK, KtBK, KtDK, p, q, r, mu = iKmu,
                               use_cpp = use_cpp, cpp_method = cpp_method,
                               tol_zero = tol_zero))
    }
    eigB <- eigen(B, symmetric = TRUE)
    LB <- eigB$values
    ## Rotate A and mu with eigenvectors of B
    A <- with(eigB, crossprod(crossprod(A, vectors), vectors))
    D <- with(eigB, crossprod(crossprod(D, vectors), vectors))
    mu <- c(crossprod(eigB$vectors, c(mu)))
    if (use_cpp) {
        cppres <- ABDpqr_int_E(A, LB, D, mu, p, q, r, tol_zero = tol_zero)
        ans <- cppres$ans
    } else {
        use_vec <- (is_diagonal(A, tol_zero, TRUE) &&
                    is_diagonal(D, tol_zero, TRUE))
        central <- iseq(mu, rep.int(0, n), tol = tol_zero)
        if (use_vec) {
            LA <- diag(A)
            LD <- diag(D)
        }
        if (central) {
            if (use_vec) {
                dpqr <- d3_pjk_v(LA, LB, LD, q + r, p)[p + 1, q + 1, r + 1]
            } else {
                dpqr <- d3_pjk_m(A, diag(LB), D, q + r, p)[p + 1, q + 1, r + 1]
            }
        } else {
            if (use_vec) {
                dpqr <- dtil3_pqr_v(LA, LB, LD, mu,
                                    p, q, r)[p + 1, q + 1, r + 1]
            } else {
                dpqr <- dtil3_pqr_m(A, diag(LB), D, mu,
                                    p, q, r)[p + 1, q + 1, r + 1]
            }
        }
        ans <- 2 ^ (p + q + r) *
               factorial(p) * factorial(q) * factorial(r) * dpqr
    }
    new_qfpm(ans)
}




###############################
## Functions for simple ratio
###############################

##### qfrm_ApIq_int #####
## The use_cpp part for the noncentral case used to call
## gsl::hyperg_1F1 from R.  The original C function from the bundled GSL is
## used now. Alternatively, the GSL version could be accessed via RcppGSL,
## but this requires "LinkingTo: RcppGSL" and separate
## installation of the library itself.
## To turn this on, do the following:
## - DESCRIPTION: LinkingTo: RcppGSL (and SystemRequirements: GNU GSL?)
## - src/ratio_funs.cpp: Turn on preprocessor directives (around lines 7-9) and
##     relevant lines in ApIq_int_nEd
## - src/Makevars(.win): Turn flags in PKG_CXXFLAGS and PKG_LIBS
##
#' Positive integer moment of ratio of quadratic forms in normal variables
#'
#' \code{qfrm_ApIq_int()}: Series method for
#' \eqn{\mathbf{B} = \mathbf{I}_n}{B = I_n} and positive-integral \eqn{p}.
#'
#' ## Exact method for \code{qfrm_ApIq_int()}
#' An exact expression of the moment is available when
#' \eqn{p} is integer and \eqn{\mathbf{B} = \mathbf{I}_n}{B = I_n}
#' (handled by \code{qfrm_ApIq_int()}), whose expression involves
#' a confluent hypergeometric function when \eqn{\bm{\mu}}{\mu} is nonzero
#' (Hillier et al. 2014: theorem 4).  There is an option
#' (\code{exact_method = FALSE}) to use the ordinary infinite series expression
#' (Hillier et al. 2009), which is less accurate and slow.
#'
#' @rdname qfrm
#'
#' @export
#'
qfrm_ApIq_int <- function(A, p = 1, q = p, m = 100L, mu = rep.int(0, n),
                          use_cpp = TRUE, exact_method = TRUE,
                          cpp_method = "double", nthreads = 1,
                          tol_zero = .Machine$double.eps * 100,
                          thr_margin = 100) {
    if (!exact_method) use_cpp <- FALSE
    if (!missing(cpp_method)) use_cpp <- TRUE
    n <- ncol(A)
    stopifnot(
        "A must be a square matrix" = all(c(dim(A)) == n),
        "p must be a nonnegative integer" = {
            length(p) == 1 &&
            (p %% 1) == 0 &&
            p >= 0
        },
        "q must be a nonnegative real number" = {
            length(q) == 1 &&
            q >= 0
        },
        "mu must be an n-vector" = length(mu) == n
    )
    A <- (A + t(A)) / 2
    central <- iseq(mu, rep.int(0, n), tol = tol_zero)
    exact <- TRUE
    if (use_cpp) {
        if (central) {
            cppres <- ApIq_int_cE(A, p, q)
            ans <- cppres$ans
            ansseq <- ans
        } else {
            cppres <- ApIq_int_nE(A, mu, p, q)
            ansseq <- cppres$ansseq
            ans <- sum(ansseq)
        }
    } else {
        eigA <- eigen(A, symmetric = TRUE)
        LA <- eigA$values
        if (central) {
            dp <- d1_i(LA, m = p)[p + 1]
            ans <- exp((p - q) * log(2) + lgamma(p + 1) + lgamma(n/2 + p - q)
                       - lgamma(n/2 + p)) * dp
            ansseq <- ans
        } else {
            mu <- c(mu)
            if (exact_method) {
                ## This is an exact expression (Hillier et al. 2014, (58))
                mu <- c(crossprod(eigA$vectors, c(mu)))
                aps <- a1_pk(LA, mu, m = p)[p + 1, ]
                hgres <- hyperg_1F1_vec_b(q, seq.int(n/2 + p, n/2 + p + p),
                                          -crossprod(mu) / 2)
                ansseq <-
                    exp((p - q) * log(2) + lgamma(p + 1)
                        + lgamma(seq.int(n/2 + p - q, n/2 + p - q + p))
                        - 0:p * log(2) - lgamma(seq_len(p + 1))
                        - lgamma(seq.int(n/2 + p, n/2 + p + p))) *
                    hgres$val * aps
            } else {
                ## This is a recursive alternative (Hillier et al. 2014, (53))
                ## which is less accurate (by truncation) and slower
                dks <- d2_ij_m(A, tcrossprod(mu), m, p = p,
                               thr_margin = thr_margin)[p + 1, ]
                ansseq <-
                    exp((p - q) * log(2) + lgamma(1 + p) - c(crossprod(mu)) / 2
                        + lgamma(seq.int(n/2 + p - q, n/2 + p - q + m))
                        - 0:m * log(2) - lgamma(seq.int(1/2, 1/2 + m))
                        + lgamma(1/2) - lgamma(seq.int(n/2 + p, n/2 + p + m))
                        + log(dks))
                exact <- FALSE
            }
            ans <- sum(ansseq)
        }
    }
    if (exact) {
        errseq <- ans - cumsum(ansseq)
    } else {
        errseq <- NA_real_
    }
    new_qfrm(statistic = ans, terms = ansseq, seq_error = errseq, exact = exact)
}

##### qfrm_ApIq_npi #####
#' Non-positive-integer moment of ratio of quadratic forms in normal variables
#'
#' \code{qfrm_ApIq_npi()}: Series method for
#' \eqn{\mathbf{B} = \mathbf{I}_n}{B = I_n} and
#' non-positive-integral \eqn{p} (fraction or negative).
#'
#' @rdname qfrm
#'
#' @export
#'
qfrm_ApIq_npi <- function(A, p = 1, q = p, m = 100L, mu = rep.int(0, n),
                          error_bound = TRUE,
                          check_convergence = c("relative", "strict_relative",
                                                "absolute", "none"),
                          use_cpp = TRUE,
                          cpp_method = c("double", "long_double", "coef_wise"),
                          nthreads = 1, alphaA = 1,
                          tol_conv = .Machine$double.eps ^ 0.25,
                          tol_zero = .Machine$double.eps * 100,
                          tol_sing = tol_zero, thr_margin = 100) {
    if (isTRUE(check_convergence)) check_convergence <- "strict_relative"
    if (isFALSE(check_convergence)) check_convergence <- "none"
    check_convergence <- match.arg(check_convergence)
    if (!missing(cpp_method)) use_cpp <- TRUE
    cpp_method <- match.arg(cpp_method)
    n <- ncol(A)
    stopifnot(
        "A must be a square matrix" = all(c(dim(A)) == n),
        # "mu must be an n-vector" = length(mu) == n,
        "p must be a real number" = length(p) == 1,
        "q must be a real number" = length(q) == 1,
        "p and q must have the same sign" = p * q >= 0
    )
    if ((p %% 1) == 0 && p > 0) {
        warning("For integral p, qfrm_ApIq_int() works better")
    }
    A <- (A + t(A)) / 2
    eigA <- eigen(A, symmetric = TRUE)
    LA <- eigA$values
    if (any(LA < -tol_sing) && ((p %% 1) != 0 || p < 0)) {
        stop("Detected negative eigenvalue(s) of A (< -tol_sing), ",
             "with which\n  non-integer power of quadratic form is not ",
             "well defined.\n  If you know them to be 0, use larger tol_sing ",
             "to suppress this")
    }
    ## Check condition for existence of moment (Bao & Kan, 2013, prop. 1)
    cond_exist <- n / 2 + p > q ## condition(1)
    stopifnot("Moment does not exist in this combination of p, q, rank(B)" =
                  cond_exist)
    central <- iseq(mu, rep.int(0, n), tol_zero)
    bA <- alphaA / max(abs(LA))
    mu <- c(crossprod(eigA$vectors, c(mu)))
    if (use_cpp) {
        if (central) {
            cppres <- ApIq_npi_cE(LA, bA, p, q, m, error_bound, thr_margin)
        } else {
            if (cpp_method == "coef_wise") {
                cppres <- ApIq_npi_nEc(LA, bA, mu, p, q, m,
                                       thr_margin, nthreads)
            } else if (cpp_method == "long_double") {
                cppres <- ApIq_npi_nEl(LA, bA, mu, p, q, m,
                                       thr_margin, nthreads)
            } else {
                cppres <- ApIq_npi_nEd(LA, bA, mu, p, q, m,
                                       thr_margin, nthreads)
            }
        }
        ansseq <- cppres$ansseq
    } else {
        LAh <- rep.int(1, n) - bA * LA
        if (central) {
            dks <- d1_i(LAh, m = m, thr_margin = thr_margin)
            lscf <- attr(dks, "logscale")
            attributes(dks) <- NULL
            ansseq <- hgs_1d(dks, -p, n / 2, ((p - q) * log(2) - p * log(bA)
                             + lgamma(n/2 + p - q) - lgamma(n/2) - lscf))
        } else {
            # ## This is based on recursion for d as in Hillier et al. (2009)
            # dks <- d2_ij_m(diag(LAh), tcrossprod(mu), m)
            # ansmat <- hgs_dmu_2d(dks, -p, n / 2 + p - q, n / 2,
            #                      ((p - q) * log(2) - c(crossprod(mu)) / 2
            #                       - p * log(bA) + lgamma(n/2 + p - q)
            #                       - lgamma(n/2)))
            ## This is based on recursion for h as in Hillier et al. (2014)
            dks <- h2_ij_v(LAh, rep.int(0, n), mu, m, thr_margin = thr_margin)
            lscf <- attr(dks, "logscale")
            ansmat <- hgs_2d(dks, -p, q, n / 2, ((p - q) * log(2) - p * log(bA)
                             + lgamma(n/2 + p - q) - lgamma(n/2) - lscf))
            ansseq <- sum_counterdiag(ansmat)
        }
    }
    ## If there's any NaN, truncate series before summing up
    nans_ansseq <- is.nan(ansseq) | is.infinite(ansseq)
    if (any(nans_ansseq)) {
        warning("NaNs detected at k = ", which(nans_ansseq)[1L],
                if (sum(nans_ansseq) > 1) " ..." else NULL,
                "\n  Result truncated before first NaN")
        ansseq <- ansseq[-(which(nans_ansseq)[1L]:length(ansseq))]
        m <- length(ansseq) - 1L
        attr(ansseq, "truncated") <- TRUE
    }
    .run_check_conv(ansseq, check_convergence, tol_conv)
    singularA <- any(LA < tol_sing)
    alphaout <- alphaA > 1
    if (error_bound && central) {
        if (use_cpp) {
            errseq <- cppres$errseq
            twosided <- FALSE
        } else {
            Lp <- LAh
            dkst <- dks
            twosided <- FALSE
            lcoefe <- (lgamma(seq.int(-p + 1, -p + 1 + m)) - lgamma(-p)
                       - lgamma(seq.int(n/2 + 1, n/2 + 1 + m))
                       + lgamma(n/2 + p - q) + (p - q) * log(2) - p * log(bA))
            errseq <- exp(lcoefe - sum(log(1 - Lp)) / 2) -
                      exp((lcoefe + log(cumsum(dkst[seq_len(m + 1)] /
                                        exp(lscf[seq_len(m + 1)] -
                                            lscf[m + 1])))) - lscf[m + 1])
            errseq <- errseq * cumprod(sign(seq.int(-p, -p + m)))
        }
        if (singularA) {
            warning("Argument matrix is numerically close to singular.\n  ",
                    "If it is singular, this error bound is invalid.")
        }
        if (alphaout) {
            warning("Error bound is unreliable when alphaA > 1\n  ",
                    "It is returned purely for heuristic purpose")
        }
    } else {
        if (error_bound) {
            errseq <- NA_real_
        } else {
            errseq <- NULL
        }
        twosided <- NULL
    }
    new_qfrm(terms = ansseq, seq_error = errseq, twosided = twosided,
             alphaout = alphaout, singular_arg = singularA)
}


##### qfrm_ApBq_int #####
#' Positive integer moment of ratio of quadratic forms
#'
#' \code{qfrm_ApBq_int()}: Series method for general \eqn{\mathbf{B}}{B} and
#' positive-integral \eqn{p}.
#'
#'
#' @rdname qfrm
#'
#' @export
#'
qfrm_ApBq_int <- function(A, B, p = 1, q = p, m = 100L, mu = rep.int(0, n),
                          error_bound = TRUE,
                          check_convergence = c("relative", "strict_relative",
                                                "absolute", "none"),
                          use_cpp = TRUE, cpp_method = "double", nthreads = 1,
                          alphaB = 1,
                          tol_conv = .Machine$double.eps ^ 0.25,
                          tol_zero = .Machine$double.eps * 100,
                          tol_sing = tol_zero, thr_margin = 100) {
    if (isTRUE(check_convergence)) check_convergence <- "strict_relative"
    if (isFALSE(check_convergence)) check_convergence <- "none"
    check_convergence <- match.arg(check_convergence)
    if (!missing(cpp_method)) use_cpp <- TRUE
    ## If A or B is missing, let it be an identity matrix
    if (missing(A)) {
        if (missing(B)) stop("Provide at least one of A and B")
        n <- dim(B)[1L]
        In <- diag(n)
        A <- In
    } else {
        n <- dim(A)[1L]
        In <- diag(n)
        A <- (A + t(A)) / 2
    }
    if (missing(B)) {
        B <- In
    } else {
        B <- (B + t(B)) / 2
    }
    ## Check basic requirements for arguments
    stopifnot(
        "A and B must be square matrices" = all(c(dim(A), dim(B)) == n),
        "p must be a nonnegative integer" = {
            length(p) == 1 &&
            (p %% 1) == 0 &&
            p >= 0
        },
        "q must be a nonnegative real number" = {
            length(q) == 1 &&
            q >= 0
        },
        "alphaB must be a scalar with 0 < alphaB < 2" = {
            is.numeric(alphaB) &&
            length(alphaB) == 1 &&
            alphaB > 0 &&
            alphaB < 2
        },
        "mu must be an n-vector" = length(mu) == n
    )
    if (iseq(B, In, tol_zero)) {
        warning("For B = I, qfrm_ApIq_int() works better")
    }
    eigB <- eigen(B, symmetric = TRUE)
    LB <- eigB$values
    bB <- alphaB / max(LB)
    ## Rotate A and mu with eigenvectors of B
    A <- with(eigB, crossprod(crossprod(A, vectors), vectors))
    mu <- c(crossprod(eigB$vectors, c(mu)))
    ## Check condition for existence of moment (Bao & Kan, 2013, prop. 1)
    rB <- sum(LB > tol_sing)
    if (rB == n) {
        cond_exist <- n / 2 + p > q ## condition(1)
    } else {
        A12z <- all(abs(A[seq_len(rB), (rB + 1):n]) < tol_zero)
        A22z <- all(abs(A[(rB + 1):n, (rB + 1):n]) < tol_zero)
        cond_exist <- if (!A22z) {
                    rB / 2 > q              ## condition(2)(iii)
                } else {
                    if (!A12z) {
                        (rB + p) / 2 > q    ## condition(2)(ii)
                    } else {
                        rB / 2 + p > q      ## condiiton(2)(i)
                    }
                }
    }
    stopifnot(
        "B must be nonnegative definite" = all(LB >= -tol_sing),
        "Moment does not exist in this combination of p, q, rank(B)" =
            cond_exist)
    if (use_cpp) {
        cppres <- ApBq_int_E(A, LB, bB, mu, p, q, m, error_bound,
                             thr_margin, tol_zero)
        ansseq <- cppres$ansseq
    } else {
        use_vec <- is_diagonal(A, tol_zero, TRUE)
        central <- iseq(mu, rep.int(0, n), tol_zero)
        if (use_vec) {
            LA <- diag(A)
            LBh <- rep.int(1, n) - bB * LB
            if (central) {
                dksm <- d2_pj_v(LA, LBh, m, p = p, thr_margin = thr_margin)
            } else {
                dksm <- htil2_pj_v(LA, LBh, mu, m, p = p,
                                   thr_margin = thr_margin)
            }
        } else {
            eigA <- eigen(A, symmetric = TRUE)
            UA <- eigA$vectors
            LA <- eigA$values
            Bh <- In - bB * diag(LB, nrow = n)
            if (central) {
                dksm <- d2_pj_m(A, Bh, m, p = p, thr_margin = thr_margin)
            } else {
                dksm <- htil2_pj_m(A, Bh, mu, m, p = p, thr_margin = thr_margin)
            }
        }
        dks <- dksm[p + 1, seq_len(m + 1)]
        lscf <- attr(dksm, "logscale")[p + 1, seq_len(m + 1)]
        ansseq <- hgs_1d(dks, q, n/2 + p,
                         ((p - q) * log(2) + q * log(bB) + lgamma(p + 1)
                          + lgamma(n/2 + p - q) - lgamma(n/2 + p) - lscf))
    }
    ## If there's any NaN, truncate series before summing up
    nans_ansseq <- is.nan(ansseq) | is.infinite(ansseq)
    if (any(nans_ansseq)) {
        warning("NaNs detected at k = ", which(nans_ansseq)[1L],
                if (sum(nans_ansseq) > 1) " ..." else NULL,
                "\n  Result truncated before first NaN")
        ansseq <- ansseq[-(which(nans_ansseq)[1L]:length(ansseq))]
        m <- length(ansseq) - 1L
        attr(ansseq, "truncated") <- TRUE
    }
    .run_check_conv(ansseq, check_convergence, tol_conv)
    singularB <- any(LB < tol_sing)
    alphaout <- alphaB > 1
    if (error_bound) {
        if (singularB) {
            warning("Argument matrix B is numerically close to singular.\n  ",
                    "When it is singular, this error bound is invalid.\n  ",
                    "If you know it to be, set \"error_bound = FALSE\"")
        }
        if (alphaout) {
            warning("Error bound is unreliable ",
                    "when alphaB > 1\n  ",
                    "It is returned purely for heuristic purpose")
        }
        if (use_cpp) {
            errseq <- cppres$errseq
            twosided <- cppres$twosided
        } else {
            LAp <- abs(LA)
            if (central) {
                twosided <- any(LA < 0) && ((p %% 2) == 1)
                deldif2 <- 0
                if (twosided) {
                    if (use_vec) {
                        dkstm <- d2_ij_v(LAp, LBh, m, p = p,
                                         thr_margin = thr_margin)
                    } else {
                        Ap <- S_fromUL(UA, LAp)
                        dkstm <- d2_ij_m(Ap, Bh, m, p = p,
                                         thr_margin = thr_margin)
                    }
                } else {
                    Ap <- A
                    dkstm <- dksm
                }
                if (use_vec) {
                    dp <- d1_i(LAp / LB / bB, p, thr_margin = thr_margin)[p + 1]
                } else {
                    Bisqr <- 1 / sqrt(LB)
                    dp <- d1_i(eigen(t(t(Ap * Bisqr) * Bisqr), symmetric = TRUE,
                                     only.values = TRUE)$values / bB, p,
                               thr_margin = thr_margin)[p + 1]
                }
            } else {
                twosided <- TRUE
                mub <- sqrt(2 / bB) * mu / sqrt(LB)
                deldif2 <- (sum(mub ^ 2) - sum(mu ^ 2)) / 2
                if (use_vec) {
                    dkstm <- hhat2_pj_v(LAp, LBh, mu, m, p = p,
                                        thr_margin = thr_margin)
                    dp <- dtil1_i_v(LAp / LB / bB, mub, p,
                                    thr_margin = thr_margin)[p + 1]
                } else {
                    Ap <- S_fromUL(UA, LAp)
                    dkstm <- hhat2_pj_m(Ap, Bh, mu, m, p = p,
                                        thr_margin = thr_margin)
                    Bisqr <- 1 / sqrt(LB)
                    dp <- dtil1_i_m(t(t(Ap * Bisqr) * Bisqr) / bB,
                                    mub, p, thr_margin = thr_margin)[p + 1]
                }
            }
            dkst <- dkstm[p + 1, seq_len(m + 1)]
            lscft <- attr(dkstm, "logscale")[p + 1, seq_len(m + 1)]
            lBdet <- sum(log(LB * bB))
            lcoefe <- (lgamma(seq.int(q + 1, q + 1 + m)) - lgamma(q)
                        - lgamma(seq.int(n/2 + p + 1, n/2 + p + 1 + m))
                        + lgamma(n/2 + p - q) + (p - q) * log(2) + q * log(bB)
                        + lgamma(p + 1))
            errseq <- exp(lcoefe + (deldif2 + log(dp) - lBdet / 2)) -
                      exp(lcoefe + log(cumsum(dkst / exp(lscft - lscft[m + 1])))
                          - lscft[m + 1])
        }
    } else {
        errseq <- NULL
        twosided <- NULL
    }
    new_qfrm(terms = ansseq, seq_error = errseq, twosided = twosided,
             alphaout = alphaout, singular_arg = singularB)
}

##### qfrm_ApBq_npi #####
#' Non-positive-integer moment of ratio of quadratic forms
#'
#' \code{qfrm_ApBq_npi()}: Series method for general \eqn{\mathbf{B}}{B} and
#' non-integral \eqn{p}.
#'
#' @rdname qfrm
#'
#' @export
#'
qfrm_ApBq_npi <- function(A, B, p = 1, q = p, m = 100L, mu = rep.int(0, n),
                          check_convergence = c("relative", "strict_relative",
                                                "absolute", "none"),
                          use_cpp = TRUE,
                          cpp_method = c("double", "long_double", "coef_wise"),
                          nthreads = 0, alphaA = 1, alphaB = 1,
                          tol_conv = .Machine$double.eps ^ 0.25,
                          tol_zero = .Machine$double.eps * 100,
                          tol_sing = tol_zero, thr_margin = 100) {
    if (isTRUE(check_convergence)) check_convergence <- "strict_relative"
    if (isFALSE(check_convergence)) check_convergence <- "none"
    check_convergence <- match.arg(check_convergence)
    if (!missing(cpp_method)) use_cpp <- TRUE
    cpp_method <- match.arg(cpp_method)
    ## If A or B is missing, let it be an identity matrix
    if (missing(A)) {
        if (missing(B)) stop("Provide at least one of A and B")
        n <- dim(B)[1L]
        In <- diag(n)
        A <- In
    } else {
        n <- dim(A)[1L]
        In <- diag(n)
        A <- (A + t(A)) / 2
    }
    if (missing(B)) {
        B <- In
    } else {
        B <- (B + t(B)) / 2
    }
    ## Check basic requirements for arguments
    stopifnot(
        "A and B must be square matrices" = all(c(dim(A), dim(B)) == n),
        "p and q must be nonnegative real numbers" = {
            length(p) == 1 &&
            length(q) == 1 &&
            p >= 0 &&
            q >= 0
        },
        "alphaA must be a scalar with 0 < alphaA < 2" = {
            is.numeric(alphaA) &&
            length(alphaA) == 1 &&
            alphaA > 0 &&
            alphaA < 2
        },
        "alphaB must be a scalar with 0 < alphaB < 2" = {
            is.numeric(alphaB) &&
            length(alphaB) == 1 &&
            alphaB > 0 &&
            alphaB < 2
        },
        "mu must be an n-vector" = length(mu) == n
    )
    if ((p %% 1) == 0) {
        warning("For integral p, qfrm_ApBq_int() works better")
    }
    eigB <- eigen(B, symmetric = TRUE)
    LB <- eigB$values
    bB <- alphaB / max(LB)
    ## Rotate A and mu with eigenvectors of B
    A <- with(eigB, crossprod(crossprod(A, vectors), vectors))
    mu <- c(crossprod(eigB$vectors, c(mu)))
    ## Check condition for existence of moment (Bao & Kan, 2013, prop. 1)
    rB <- sum(LB > tol_sing)
    if (rB == n) {
        cond_exist <- n / 2 + p > q ## condition(1)
    } else {
        A12z <- all(abs(A[seq_len(rB), (rB + 1):n]) < tol_zero)
        A22z <- all(abs(A[(rB + 1):n, (rB + 1):n]) < tol_zero)
        cond_exist <- if (!A22z) {
                    rB / 2 > q              ## condition(2)(iii)
                } else {
                    if (!A12z) {
                        (rB + p) / 2 > q    ## condition(2)(ii)
                    } else {
                        rB / 2 + p > q      ## condiiton(2)(i)
                    }
                }
    }
    stopifnot(
        "B must be nonnegative definite" = all(LB >= -tol_sing),
        "Moment does not exist in this combination of p, q, rank(B)" =
            cond_exist)
    use_vec <- is_diagonal(A, tol_zero, TRUE)
    if (use_vec && missing(nthreads)) nthreads <- 1
    diminished <- FALSE
    LA <- if (use_vec) diag(A) else eigen(A, symmetric = TRUE, only.values = TRUE)$values
    bA <- alphaA / max(abs(LA))
    if (any(LA < -tol_sing) && (p %% 1) != 0) {
        stop("Detected negative eigenvalue(s) of A (< -tol_sing), ",
             "with which\n  non-integer power of quadratic form is not ",
             "well defined.\n  If you know them to be 0, use larger tol_sing ",
             "to suppress this")
    }
    if (use_cpp) {
        if (cpp_method == "coef_wise") {
            cppres <- ApBq_npi_Ec(A, LB, bA, bB, mu, p, q, m,
                                  thr_margin, nthreads, tol_zero)
        } else if (cpp_method == "long_double") {
            cppres <- ApBq_npi_El(A, LB, bA, bB, mu, p, q, m,
                                  thr_margin, nthreads, tol_zero)
        } else {
            cppres <- ApBq_npi_Ed(A, LB, bA, bB, mu, p, q, m,
                                  thr_margin, nthreads, tol_zero)
        }
        ansseq <- cppres$ansseq
        diminished <- cppres$diminished
    } else {
        central <- iseq(mu, rep.int(0, n), tol_zero)
        if (use_vec) {
            LAh <- rep.int(1, n) - bA * LA
            LBh <- rep.int(1, n) - bB * LB
            if (central) {
                dksm <- d2_ij_v(LAh, LBh, m, thr_margin = thr_margin)
            } else {
                dksm <- h2_ij_v(LAh, LBh, mu, m, thr_margin = thr_margin)
            }
        } else {
            Ah <- In - bA * A
            Bh <- In - bB * diag(LB, nrow = n)
            if (central) {
                dksm <- d2_ij_m(Ah, Bh, m, thr_margin = thr_margin)
            } else {
                dksm <- h2_ij_m(Ah, Bh, mu, m, thr_margin = thr_margin)
            }
        }
        lscf <- attr(dksm, "logscale")
        ansmat <- hgs_2d(dksm, -p, q, n / 2,
                         ((p - q) * log(2) - p * log(bA) + q * log(bB)
                          + lgamma(n/2 + p - q) - lgamma(n/2) - lscf))
        ansseq <- sum_counterdiag(ansmat)
        diminished <- any(lscf < 0) && any(diag(dksm[(m + 1):1, ]) == 0)
    }
    ## If there's any NaN, truncate series before summing up
    nans_ansseq <- is.nan(ansseq) | is.infinite(ansseq)
    if (any(nans_ansseq)) {
        warning("NaNs detected at k = ", which(nans_ansseq)[1L],
                if (sum(nans_ansseq) > 1) " ..." else NULL,
                "\n  Result truncated before first NaN")
        ansseq <- ansseq[-(which(nans_ansseq)[1L]:length(ansseq))]
        # m <- length(ansseq) - 1L
        attr(ansseq, "truncated") <- TRUE
    }
    if (diminished) {
        warning("Some terms in multiple series numerically diminished to 0 ",
                "as\n  scaled to avoid numerical overflow. ",
                "Result will be inaccurate",
                if (cpp_method != "coef_wise")
                    paste0(".\n  Consider using cpp_method = ",
                           if (cpp_method != "long_double") "\"long_double\" or ",
                           "\"coef_wise\"."))
    }
    .run_check_conv(ansseq, check_convergence, tol_conv)
    new_qfrm(terms = ansseq, seq_error = NA_real_, diminished = diminished)
}



##### qfrm_integ_int #####
#' Positive integer moment of ratio of quadratic forms
#'
#' \code{qfrm_integ_int()}: Integration method for general \eqn{\mathbf{B}}{B}
#' and positive-integral \eqn{p}.
#'
#'
#' @rdname qfrm
#'
#' @export
#'
qfrm_integ_int <- function(A, B, p = 1, q = p, mu = rep.int(0, n),
                           integ_method = c("univariate", "cubature"),
                           error_bound = TRUE,
                           use_cpp = TRUE, stop_on_error = TRUE,
                           tol_zero = .Machine$double.eps * 100,
                           tol_sing = tol_zero,
                           epsabs = epsrel, epsrel = 1e-6, limit = 1e4) {
    integ_method <- match.arg(integ_method)
    bao_fun_c_m <- function(t_, A, LB) {
        Delta <- 1 / sqrt(1 + 2 * t_ * LB)
        Ar <- Delta * t(Delta * A)
        LAr <- eigen(Ar, symmetric = TRUE, only.values = TRUE)$values
        d_til <- d1_i(LAr, m = p_c)[p_c + 1]
        t_ ^ (q - 1) * prod(Delta) * d_til
    }
    bao_fun_c_v <- function(t_, LA, LB) {
        Delta2 <- 1 / (1 + 2 * t_ * LB)
        Delta <- sqrt(Delta2)
        LAr <- Delta2 * LA
        d_til <- d1_i(LAr, m = p_c)[p_c + 1]
        t_ ^ (q - 1) * prod(Delta) * d_til
    }
    bao_fun_nc_m <- function(t_, A, LB, mu) {
        Delta <- 1 / sqrt(1 + 2 * t_ * LB)
        Ar <- Delta * t(Delta * A)
        mu_til <- Delta * mu
        d_til <- dtil1_i_m(Ar, mu_til, m = p_c)[p_c + 1]
        t_ ^ (q - 1) * prod(Delta) * exp(c(crossprod(mu_til)) / 2) * d_til
    }
    bao_fun_nc_v <- function(t_, LA, LB, mu) {
        Delta2 <- 1 / (1 + 2 * t_ * LB)
        Delta <- sqrt(Delta2)
        LAr <- Delta2 * LA
        mu_til <- Delta * mu
        d_til <- dtil1_i_v(LAr, mu_til, m = p_c)[p_c + 1]
        t_ ^ (q - 1) * prod(Delta) * exp(c(crossprod(mu_til)) / 2) * d_til
    }
    ## If A or B is missing, let it be an identity matrix
    if (missing(A)) {
        if (missing(B)) stop("Provide at least one of A and B")
        n <- dim(B)[1L]
        In <- diag(n)
        A <- In
    } else {
        n <- dim(A)[1L]
        In <- diag(n)
        A <- (A + t(A)) / 2
    }
    if (missing(B)) {
        B <- In
    } else {
        B <- (B + t(B)) / 2
    }
    ## Check basic requirements for arguments
    stopifnot(
        "A and B must be square matrices" = all(c(dim(A), dim(B)) == n),
        "p must be a nonnegative integer" = {
            length(p) == 1 &&
            (p %% 1) == 0 &&
            p >= 0
        },
        "q must be a nonnegative real number" = {
            length(q) == 1 &&
            q >= 0
        },
        "mu must be an n-vector" = length(mu) == n
    )
    if (iseq(B, In, tol_zero)) {
        warning("For B = I, qfrm_ApIq_int() works better")
    }
    eigB <- eigen(B, symmetric = TRUE)
    LB <- eigB$values
    ## Rotate A and mu with eigenvectors of B
    A <- with(eigB, crossprod(crossprod(A, vectors), vectors))
    mu <- c(crossprod(eigB$vectors, c(mu)))
    ## Check condition for existence of moment (Bao & Kan, 2013, prop. 1)
    rB <- sum(LB > tol_sing)
    if (rB == n) {
        cond_exist <- n / 2 + p > q ## condition(1)
    } else {
        A12z <- all(abs(A[seq_len(rB), (rB + 1):n]) < tol_zero)
        A22z <- all(abs(A[(rB + 1):n, (rB + 1):n]) < tol_zero)
        cond_exist <- if (!A22z) {
                    rB / 2 > q              ## condition(2)(iii)
                } else {
                    if (!A12z) {
                        (rB + p) / 2 > q    ## condition(2)(ii)
                    } else {
                        rB / 2 + p > q      ## condiiton(2)(i)
                    }
                }
    }
    stopifnot(
        "B must be nonnegative definite" = all(LB >= -tol_sing),
        "Moment does not exist in this combination of p, q, rank(B)" =
            cond_exist)
    if (use_cpp) {
        if (integ_method == "cubature") {
            cppres <- integ_r_int_Nc(A, LB, mu, p, q, stop_on_error, tol_zero,
                                     epsabs, epsrel, limit)
        } else {
            cppres <- integ_r_int_Ed(A, LB, mu, p, q, stop_on_error, tol_zero,
                                     epsabs, epsrel, limit)
        }
        value <- cppres$value
        abserr <- cppres$abs.error
    } else {
        use_vec <- is_diagonal(A, tol_zero, TRUE)
        central <- iseq(mu, rep.int(0, n), tol_zero)
        p_c <- p
        const <- exp(-c(crossprod(mu)) / 2 + p_c * log(2) + lfactorial(p_c) -
                     lgamma(q))
        if (use_vec) LA <- diag(A)
        integrand <-
            if (use_vec) {
                if (central) {
                    Vectorize(function(t) bao_fun_c_v(t, LA, LB))
                } else {
                    Vectorize(function(t) bao_fun_nc_v(t, LA, LB, mu))
                }
            } else {
                if (central) {
                    Vectorize(function(t) bao_fun_c_m(t, A, LB))
                } else {
                    Vectorize(function(t) bao_fun_nc_m(t, A, LB, mu))
                }
            }
        ans <- stats::integrate(integrand, 0, Inf,
                                rel.tol = epsrel, abs.tol = epsabs / const,
                                stop.on.error = stop_on_error)
        value <- ans$value * const
        abserr <- ans$abs.error * const
    }
    if (!error_bound) {
        abserr <- NULL
    }
    new_qfrm(statistic = value, error_bound = abserr, twosided = TRUE,
             outer_only = FALSE)
}

##### qfrm_integ_npi #####
#' Non-positive-integer moment of ratio of quadratic forms
#'
#' \code{qfrm_integ_npi()}: Integration method for general \eqn{\mathbf{B}}{B}
#' and non-integral \eqn{p}.
#'
#' @rdname qfrm
#'
#' @export
#'
qfrm_integ_npi <- function(A, B, p = 0.5, q = p, mu = rep.int(0, n),
                           integ_method = c("univariate", "cubature"),
                           error_bound = integ_method == "cubature",
                           use_cpp = TRUE, stop_on_error = TRUE,
                           tol_zero = .Machine$double.eps * 100,
                           tol_sing = tol_zero,
                           epsabs = epsrel, epsrel = 1e-6, limit = 1e4) {
    integ_method <- match.arg(integ_method)
    s_fun_c <- function(s, LA) {
        Delta2_sA <- 1 / (1 + 2 * s * LA)
        Delta_sA <- sqrt(Delta2_sA)
        R <- Delta2_sA * LA
        d_til <- d1_i(R, m = p_c)[p_c + 1]
        s ^ (p_r - 1) * prod(Delta_sA) * d_til
    }
    s_fun_nc <- function(s, LA, mu) {
        Delta2_sA <- 1 / (1 + 2 * s * LA)
        Delta_sA <- sqrt(Delta2_sA)
        mu_til_sA <- mu * Delta_sA
        R <- Delta2_sA * LA
        d_til <- dtil1_i_v(R, mu_til_sA, m = p_c)[p_c + 1]
        (s ^ (p_r - 1) * prod(Delta_sA) * exp(c(crossprod(mu_til_sA)) / 2) *
         d_til)
    }
    bao_fun_c_m <- function(t_, A, LB) {
        Delta_tB <- 1 / sqrt(1 + 2 * t_ * LB)
        Ar <- Delta_tB * t(Delta_tB * A)
        eigAr <- eigen(Ar, symmetric = TRUE, only.values = TRUE)
        LAr <- eigAr$values
        ans_s <- stats::integrate(Vectorize(function(s) s_fun_c(s, LAr)),
                                  0, Inf, stop.on.error = stop_on_error)
        t_ ^ (q - 1) * prod(Delta_tB) * ans_s$value
    }
    bao_fun_c_v <- function(t_, LA, LB) {
        Delta2_tB <- 1 / (1 + 2 * t_ * LB)
        Delta_tB <- sqrt(Delta2_tB)
        LAr <- Delta2_tB * LA
        ans_s <- stats::integrate(Vectorize(function(s) s_fun_c(s, LAr)),
                                  0, Inf, stop.on.error = stop_on_error)
        t_ ^ (q - 1) * prod(Delta_tB) * ans_s$value
    }
    bao_fun_nc_m <- function(t_, A, LB, mu) {
        Delta_tB <- 1 / sqrt(1 + 2 * t_ * LB)
        Ar <- Delta_tB * t(Delta_tB * A)
        eigAr <- eigen(Ar, symmetric = TRUE)
        LAr <- eigAr$values
        mu_til_tB <- crossprod(eigAr$vectors, Delta_tB * mu)
        ans_s <-
            stats::integrate(Vectorize(function(s) s_fun_nc(s, LAr, mu_til_tB)),
                             0, Inf, stop.on.error = stop_on_error)
        t_ ^ (q - 1) * prod(Delta_tB) * ans_s$value
    }
    bao_fun_nc_v <- function(t_, LA, LB, mu) {
        Delta2_tB <- 1 / (1 + 2 * t_ * LB)
        Delta_tB <- sqrt(Delta2_tB)
        LAr <- Delta2_tB * LA
        mu_til_tB <- Delta_tB * mu
        ans_s <-
            stats::integrate(Vectorize(function(s) s_fun_nc(s, LAr, mu_til_tB)),
                             0, Inf, stop.on.error = stop_on_error)
        t_ ^ (q - 1) * prod(Delta_tB) * ans_s$value
    }
    ## If A or B is missing, let it be an identity matrix
    if (missing(A)) {
        if (missing(B)) stop("Provide at least one of A and B")
        n <- dim(B)[1L]
        In <- diag(n)
        A <- In
    } else {
        n <- dim(A)[1L]
        In <- diag(n)
        A <- (A + t(A)) / 2
    }
    if (missing(B)) {
        B <- In
    } else {
        B <- (B + t(B)) / 2
    }
    ## Check basic requirements for arguments
    stopifnot(
        "A and B must be square matrices" = all(c(dim(A), dim(B)) == n),
        "p and q must be nonnegative real numbers" = {
            length(p) == 1 &&
            length(q) == 1 &&
            p >= 0 &&
            q >= 0
        },
        "mu must be an n-vector" = length(mu) == n
    )
    if ((p %% 1) == 0) {
        stop("For integral p, qfrm_integ_npi() fails;\n  use qfrm_integ_int()")
    }
    eigB <- eigen(B, symmetric = TRUE)
    LB <- eigB$values
    ## Rotate A and mu with eigenvectors of B
    A <- with(eigB, crossprod(crossprod(A, vectors), vectors))
    mu <- c(crossprod(eigB$vectors, c(mu)))
    ## Check condition for existence of moment (Bao & Kan, 2013, prop. 1)
    rB <- sum(LB > tol_sing)
    if (rB == n) {
        cond_exist <- n / 2 + p > q ## condition(1)
    } else {
        A12z <- all(abs(A[seq_len(rB), (rB + 1):n]) < tol_zero)
        A22z <- all(abs(A[(rB + 1):n, (rB + 1):n]) < tol_zero)
        cond_exist <-
        if (!A22z) {
                    rB / 2 > q              ## condition(2)(iii)
                } else {
                    if (!A12z) {
                        (rB + p) / 2 > q    ## condition(2)(ii)
                    } else {
                        rB / 2 + p > q      ## condiiton(2)(i)
                    }
                }
    }
    stopifnot(
        "B must be nonnegative definite" = all(LB >= -tol_sing),
        "Moment does not exist in this combination of p, q, rank(B)" =
            cond_exist)
    use_vec <- is_diagonal(A, tol_zero, TRUE)
    LA <- if (use_vec) diag(A) else eigen(A, symmetric = TRUE, only.values = TRUE)$values
    if (any(LA < -tol_sing) && (p %% 1) != 0) {
        stop("Detected negative eigenvalue(s) of A (< -tol_sing), ",
             "with which\n  non-integer power of quadratic form is not ",
             "well defined.\n  If you know them to be 0, use larger tol_sing ",
             "to suppress this")
    }
    if (use_cpp) {
        if (integ_method == "cubature") {
            cppres <- integ_r_npi_Nc(A, LB, mu, p, q, stop_on_error,
                                     tol_zero, epsabs, epsrel, limit)
        } else {
            cppres <- integ_r_npi_Ed(A, LB, mu, p, q, stop_on_error, tol_zero,
                                     epsabs, epsrel, limit)
        }
        value <- cppres$value
        abserr <- cppres$abs.error
    } else {
        central <- iseq(mu, rep.int(0, n), tol_zero)
        p_c <- ceiling(p)
        p_r <- p_c - p
        const <- exp(-c(crossprod(mu)) / 2 + p_c * log(2) + lfactorial(p_c) -
                     lgamma(p_r) - lgamma(q))
        integrand <-
            if (use_vec) {
                if (central) {
                    Vectorize(function(t) bao_fun_c_v(t, LA, LB))
                } else {
                    Vectorize(function(t) bao_fun_nc_v(t, LA, LB, mu))
                }
            } else {
                if (central) {
                    Vectorize(function(t) bao_fun_c_m(t, A, LB))
                } else {
                    Vectorize(function(t) bao_fun_nc_m(t, A, LB, mu))
                }
            }
        ans <- stats::integrate(integrand, 0, Inf,
                                rel.tol = epsrel, abs.tol = epsabs / const,
                                stop.on.error = stop_on_error)
        value <- ans$value * const
        abserr <- ans$abs.error * const
    }
    if (!error_bound) {
        abserr <- if (integ_method == "cubature") NULL else NA_real_
    }
    new_qfrm(statistic = value, error_bound = abserr, twosided = TRUE,
             outer_only = integ_method != "cubature")
}



###############################
## Functions for multiple ratio
###############################

##### qfmrm_ApBIqr_int #####
#' Positive integer moment of multiple ratio when D is identity
#'
#' \code{qfmrm_ApBIqr_int()}: Series method for
#' \eqn{\mathbf{D} = \mathbf{I}_n}{D = I_n} and positive-integral \eqn{p}
#'
#' @rdname qfmrm
#'
#' @export
#'
qfmrm_ApBIqr_int <- function(A, B, p = 1, q = 1, r = 1, m = 100L,
                             mu = rep.int(0, n),
                             error_bound = TRUE,
                             check_convergence = c("relative",
                                                   "strict_relative",
                                                   "absolute", "none"),
                             use_cpp = TRUE,
                             cpp_method = c("double", "long_double",
                                            "coef_wise"),
                             nthreads = 0, alphaB = 1,
                             tol_conv = .Machine$double.eps ^ 0.25,
                             tol_zero = .Machine$double.eps * 100,
                             tol_sing = tol_zero, thr_margin = 100) {
    if (isTRUE(check_convergence)) check_convergence <- "strict_relative"
    if (isFALSE(check_convergence)) check_convergence <- "none"
    check_convergence <- match.arg(check_convergence)
    if (!missing(cpp_method)) use_cpp <- TRUE
    cpp_method <- match.arg(cpp_method)
    ## If A or B is missing, let it be an identity matrix
    if (missing(A)) {
        if (missing(B)) stop("Provide at least one of A and B")
        n <- dim(B)[1L]
        In <- diag(n)
        A <- In
    } else {
        n <- dim(A)[1L]
        In <- diag(n)
        A <- (A + t(A)) / 2
    }
    if (missing(B)) {
        B <- In
    } else {
        B <- (B + t(B)) / 2
    }
    ## Check basic requirements for arguments
    stopifnot(
        "A and B must be square matrices" = all(c(dim(A), dim(B)) == n),
        "p must be a nonnegative integer" = {
            length(p) == 1 &&
            (p %% 1) == 0 &&
            p >= 0
        },
        "q must be a nonnegative real number" = {
            length(q) == 1 &&
            q >= 0
        },
        "r must be a nonnegative real number" = {
            length(r) == 1 &&
            r >= 0
        },
        "alphaB must be a scalar with 0 < alphaB < 2" = {
            is.numeric(alphaB) &&
            length(alphaB) == 1 &&
            alphaB > 0 &&
            alphaB < 2
        },
        "mu must be an n-vector" = length(mu) == n
    )
    eigB <- eigen(B, symmetric = TRUE)
    LB <- eigB$values
    bB <- alphaB / max(LB)
    ## Rotate A and mu with eigenvectors of B
    A <- with(eigB, crossprod(crossprod(A, vectors), vectors))
    mu <- c(crossprod(eigB$vectors, c(mu)))
    ## Check condition for existence of moment (Bao & Kan, 2013, prop. 1)
    rB <- sum(LB > tol_sing)
    if (rB == n) {
        cond_exist <- n / 2 + p > q + r ## condition(1)
    } else {
        A12z <- all(abs(A[seq_len(rB), (rB + 1):n]) < tol_zero)
        A22z <- all(abs(A[(rB + 1):n, (rB + 1):n]) < tol_zero)
        cond_exist <- if (!A22z) {
                    rB / 2 > q + r              ## condition(2)(iii)
                } else {
                    if (!A12z) {
                        (rB + p) / 2 > q + r    ## condition(2)(ii)
                    } else {
                        rB / 2 + p > q + r      ## condiiton(2)(i)
                    }
                }
    }
    stopifnot(
        "B must be nonnegative definite" = all(LB >= -tol_sing),
        "Moment does not exist in this combination of p, q, r, rank(B)"
        = cond_exist)
    use_vec <- is_diagonal(A, tol_zero, TRUE)
    central <- iseq(mu, rep.int(0, n), tol_zero)
    if (use_vec) {
        LA <- diag(A)
        LBh <- rep.int(1, n) - bB * LB
        if (missing(nthreads)) nthreads <- 1
    } else {
        eigA <- eigen(A, symmetric = TRUE)
        UA <- eigA$vectors
        LA <- eigA$values
        Bh <- In - bB * diag(LB, nrow = n)
    }
    if (use_cpp) {
        if (central) {
            cppres <- ApBIqr_int_cEd(A, LB, bB, p, q, r, m,
                                     error_bound, thr_margin, tol_zero)
        } else {
            if (cpp_method == "coef_wise") {
                cppres <- ApBIqr_int_nEc(A, LB, bB, mu, p, q, r, m, error_bound,
                                         thr_margin, nthreads, tol_zero)
            } else if (cpp_method == "long_double") {
                cppres <- ApBIqr_int_nEl(A, LB, bB, mu, p, q, r, m, error_bound,
                                         thr_margin, nthreads, tol_zero)
            } else {
                cppres <- ApBIqr_int_nEd(A, LB, bB, mu, p, q, r, m, error_bound,
                                         thr_margin, nthreads, tol_zero)
            }
        }
        ansseq <- cppres$ansseq
    } else {
        if (central) {
            if (use_vec) {
                dksm <- d2_pj_v(LA, LBh, m, p = p, thr_margin = thr_margin)
            } else {
                dksm <- d2_pj_m(A, Bh, m, p = p, thr_margin = thr_margin)
            }
            dks <- dksm[p + 1, seq_len(m + 1)]
            lscf <- attr(dksm, "logscale")[p + 1, seq_len(m + 1)]
            ansseq <- hgs_1d(dks, q, n / 2 + p,
                             ((p - q - r) * log(2) + q * log(bB) + lgamma(p + 1)
                              + lgamma(n/2 + p - q - r) - lgamma(n/2 + p)
                              - lscf))
        } else {
            if (use_vec) {
                dksm <- htil3_pjk_v(LA, LBh, rep.int(0, n), mu, m, p = p, 
                                    thr_margin = thr_margin)
            } else {
                dksm <- htil3_pjk_m(A, Bh, matrix(0, n, n), mu, m, p = p,
                                    thr_margin = thr_margin)
            }
            dks <- dksm[p + 1, , ]
            lscf <- attr(dksm, "logscale")[p + 1, , ]
            ansmat <- hgs_2d(dks, q, r, n / 2 + p,
                             ((p - q - r) * log(2) + q * log(bB) + lgamma(p + 1)
                              + lgamma(n/2 + p - q - r) - lgamma(n/2 + p)
                              - lscf))
            ansseq <- sum_counterdiag(ansmat)
        }
    }
    ## If there's any NaN, truncate series before summing up
    nans_ansseq <- is.nan(ansseq) | is.infinite(ansseq)
    if (any(nans_ansseq)) {
        warning("NaNs detected at k = ", which(nans_ansseq)[1L],
                if (sum(nans_ansseq) > 1) " ..." else NULL,
                "\n  Result truncated before first NaN")
        ansseq <- ansseq[-(which(nans_ansseq)[1L]:length(ansseq))]
        m <- length(ansseq) - 1L
        attr(ansseq, "truncated") <- TRUE
    }
    .run_check_conv(ansseq, check_convergence, tol_conv)
    singularB <- any(LB < tol_sing)
    alphaout <- alphaB > 1
    if (error_bound) {
        if (singularB) {
            warning("Argument matrix B is numerically close to singular.\n  ",
                    "When it is singular, this error bound is invalid.\n  ",
                    "If you know it to be, set \"error_bound = FALSE\"")
        }
        if (alphaout) {
            warning("Error bound is unreliable ",
                    "when alphaB > 1\n  ",
                    "It is returned purely for heuristic purpose")
        }
        if (use_cpp) {
            errseq <- cppres$errseq
            twosided <- cppres$twosided
        } else {
            LAp <- abs(LA)
            if (central) {
                twosided <- any(LA < 0) && (p %% 2) == 1
                deldif2 <- 0
                s <- q
                if (twosided) {
                    if (use_vec) {
                        dkstm <- d2_pj_v(LAp, LBh, m, p = p,
                                         thr_margin = thr_margin)
                    } else {
                        Ap <- S_fromUL(UA, LAp)
                        dkstm <- d2_pj_m(Ap, Bh, m, p = p,
                                         thr_margin = thr_margin)
                    }
                } else {
                    Ap <- A
                    dkstm <- dksm
                }
                dkst <- dkstm[p + 1, seq_len(m + 1)]
                if (use_vec) {
                    dp <- d1_i(LAp / LB / bB, p, thr_margin = thr_margin)[p + 1]
                } else {
                    Bisqr <- 1 / sqrt(LB)
                    dp <- d1_i(eigen(t(t(Ap * Bisqr) * Bisqr), symmetric = TRUE,
                                     only.values = TRUE)$values / bB, p,
                               thr_margin = thr_margin)[p + 1]
                }
                lscft <- attr(dkstm, "logscale")[p + 1, ]
            } else {
                twosided <- TRUE
                mub <- sqrt(3 / bB) * mu / sqrt(LB)
                deldif2 <- (sum(mub ^ 2) - sum(mu ^ 2)) / 2
                s <- max(q, r)
                if (use_vec) {
                    dkstm <- hhat3_pjk_v(LAp, LBh, rep.int(0, n), mu, m, p = p,
                                         thr_margin = thr_margin)
                    dp <- dtil1_i_v(LAp / LB / bB, mub, p,
                                    thr_margin = thr_margin)[p + 1]
                } else {
                    Ap <- S_fromUL(UA, LAp)
                    dkstm <- hhat3_pjk_m(Ap, Bh, matrix(0, n, n), mu, m, p = p,
                                         thr_margin = thr_margin)
                    Bisqr <- 1 / sqrt(LB)
                    dp <- dtil1_i_m(t(t(Ap * Bisqr) * Bisqr) / bB,
                                    mub, p, thr_margin = thr_margin)[p + 1]
                }
                dkst <- sum_counterdiag(dkstm[p + 1, , ])
                lscft <- attr(dkstm, "logscale")[p + 1, , 1]
            }
            lBdet <- sum(log(LB * bB))
            lcoefe <- (lgamma(seq.int(s + 1, s + 1 + m)) - lgamma(s)
                       - lgamma(seq.int(n/2 + p + 1, n/2 + p + 1 + m))
                       + lgamma(n/2 + p - q - r)
                       + (p - q - r) * log(2) + q * log(bB) + lgamma(p + 1))
            errseq <- exp(lcoefe + (deldif2 + log(dp) - lBdet / 2)) -
                      exp(lcoefe + log(cumsum(dkst / exp(lscft - lscft[m + 1])))
                          - lscft[m + 1])
        }
    } else {
        errseq <- NULL
        twosided <- NULL
    }
    new_qfrm(terms = ansseq, seq_error = errseq,
             twosided = twosided, alphaout = alphaout, singular_arg = singularB)
}

##### qfmrm_ApBIqr_npi #####
#' Non-positive-integer moment of multiple ratio when D is identity
#'
#' \code{qfmrm_ApBIqr_npi()}: Series method for
#' \eqn{\mathbf{D} = \mathbf{I}_n}{D = I_n} and non-integral \eqn{p}
#'
#'
#' @rdname qfmrm
#'
#' @export
#'
qfmrm_ApBIqr_npi <- function(A, B, p = 1, q = 1, r = 1, m = 100L,
                             mu = rep.int(0, n),
                             check_convergence = c("relative",
                                                   "strict_relative",
                                                   "absolute", "none"),
                             use_cpp = TRUE,
                             cpp_method = c("double", "long_double",
                                            "coef_wise"),
                             nthreads = 0, alphaA = 1, alphaB = 1,
                             tol_conv = .Machine$double.eps ^ 0.25,
                             tol_zero = .Machine$double.eps * 100,
                             tol_sing = tol_zero, thr_margin = 100) {
    if (isTRUE(check_convergence)) check_convergence <- "strict_relative"
    if (isFALSE(check_convergence)) check_convergence <- "none"
    check_convergence <- match.arg(check_convergence)
    if (!missing(cpp_method)) use_cpp <- TRUE
    cpp_method <- match.arg(cpp_method)
    ## If A or B is missing, let it be an identity matrix
    if (missing(A)) {
        if (missing(B)) stop("Provide at least one of A and B")
        n <- dim(B)[1L]
        In <- diag(n)
        A <- In
    } else {
        n <- dim(A)[1L]
        In <- diag(n)
        A <- (A + t(A)) / 2
    }
    if (missing(B)) {
        B <- In
    } else {
        B <- (B + t(B)) / 2
    }
    ## Check basic requirements for arguments
    stopifnot(
        "A and B must be square matrices" = all(c(dim(A), dim(B)) == n),
        "p must be a nonnegative real number" = {
            length(p) == 1 &&
            p >= 0
        },
        "q must be a nonnegative real number" = {
            length(q) == 1 &&
            q >= 0
        },
        "r must be a nonnegative real number" = {
            length(r) == 1 &&
            r >= 0
        },
        "alphaA must be a scalar with 0 < alphaA < 2" = {
            is.numeric(alphaA) &&
            length(alphaA) == 1 &&
            alphaA > 0 &&
            alphaA < 2
        },
        "alphaB must be a scalar with 0 < alphaB < 2" = {
            is.numeric(alphaB) &&
            length(alphaB) == 1 &&
            alphaB > 0 &&
            alphaB < 2
        },
        "mu must be an n-vector" = length(mu) == n
    )
    if ((p %% 1) == 0) {
        warning("For integral p, qfmrm_ApBIqr_int() works better")
    }
    eigB <- eigen(B, symmetric = TRUE)
    LB <- eigB$values
    bB <- alphaB / max(LB)
    ## Rotate A and mu with eigenvectors of B
    A <- with(eigB, crossprod(crossprod(A, vectors), vectors))
    mu <- c(crossprod(eigB$vectors, c(mu)))
    ## Check condition for existence of moment (Bao & Kan, 2013, prop. 1)
    rB <- sum(LB > tol_sing)
    if (rB == n) {
        cond_exist <- n / 2 + p > q + r ## condition(1)
    } else {
        A12z <- all(abs(A[seq_len(rB), (rB + 1):n]) < tol_zero)
        A22z <- all(abs(A[(rB + 1):n, (rB + 1):n]) < tol_zero)
        cond_exist <- if (!A22z) {
                    rB / 2 > q + r              ## condition(2)(iii)
                } else {
                    if (!A12z) {
                        (rB + p) / 2 > q + r    ## condition(2)(ii)
                    } else {
                        rB / 2 + p > q + r      ## condiiton(2)(i)
                    }
                }
    }
    stopifnot(
        "B must be nonnegative definite" = all(LB >= -tol_sing),
        "Moment does not exist in this combination of p, q, r, rank(B)"
            = cond_exist)
    use_vec <- is_diagonal(A, tol_zero, TRUE)
    diminished <- FALSE
    if (use_vec) {
        LA <- diag(A)
        if (missing(nthreads)) nthreads <- 1
    } else {
        LA <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
    }
    bA <- alphaA / max(abs(LA))
    if (any(LA < -tol_sing) && (p %% 1) != 0) {
        stop("Detected negative eigenvalue(s) of A (< -tol_sing), ",
             "with which\n  non-integer power of quadratic form is not ",
             "well defined.\n  If you know them to be 0, use larger tol_sing ",
             "to suppress this")
    }
    if (use_cpp) {
        if (cpp_method == "coef_wise") {
            cppres <- ApBIqr_npi_Ec(A, LB, bA, bB, mu, p, q, r, m,
                                    thr_margin, nthreads, tol_zero)
        } else if (cpp_method == "long_double") {
            cppres <- ApBIqr_npi_El(A, LB, bA, bB, mu, p, q, r, m,
                                    thr_margin, nthreads, tol_zero)
        } else {
            cppres <- ApBIqr_npi_Ed(A, LB, bA, bB, mu, p, q, r, m,
                                    thr_margin, nthreads, tol_zero)
        }
        ansseq <- cppres$ansseq
        diminished <- cppres$diminished
    } else {
       central <- iseq(mu, rep.int(0, n), tol_zero)
        if (use_vec) {
            LAh <- rep.int(1, n) - bA * LA
            LBh <- rep.int(1, n) - bB * LB
        } else {
            bA <- alphaA / max(abs(LA))
            Ah <- In - bA * A
            Bh <- In - bB * diag(LB, nrow = n)
        }
        if (central) {
            if (use_vec) {
                dksm <- d2_ij_v(LAh, LBh, m, thr_margin = thr_margin)
            } else {
                dksm <- d2_ij_m(Ah, Bh, m, thr_margin = thr_margin)
            }
            lscf <- attr(dksm, "logscale")
            ansmat <- hgs_2d(dksm, -p, q, n / 2, ((p - q - r) * log(2)
                        - p * log(bA) + q * log(bB) + lgamma(n/2 + p - q - r)
                        - lgamma(n/2) - lscf))
            ansseq <- sum_counterdiag(ansmat)
            diminished <- any(lscf < 0) && any(diag(dksm[(m + 1):1, ]) == 0)
        } else {
            if (use_vec) {
                dksm <- h3_ijk_v(LAh, LBh, rep.int(0, n), mu, m,
                                 thr_margin = thr_margin)
            } else {
                dksm <- h3_ijk_m(Ah, Bh, matrix(0, n, n), mu, m,
                                 thr_margin = thr_margin)
            }
            lscf <- attr(dksm, "logscale")
            ansarr <- hgs_3d(dksm, -p, q, r, n / 2, ((p - q - r) * log(2)
                        - p * log(bA) + q * log(bB) + lgamma(n/2 + p - q - r)
                        - lgamma(n/2) - lscf))
            ansseq <- sum_counterdiag3D(ansarr)
            if (any(lscf < 0 )) {
                for (k in seq_len(m + 1)) {
                    diminished <-
                        any(diag(dksm[(m + 2 - k):1, seq_len(m + 2 - k), k]) == 0)
                    if (diminished) break
                }
            }
        }
    }
    ## If there's any NaN, truncate series before summing up
    nans_ansseq <- is.nan(ansseq) | is.infinite(ansseq)
    if (any(nans_ansseq)) {
        warning("NaNs detected at k = ", which(nans_ansseq)[1L],
                if (sum(nans_ansseq) > 1) " ..." else NULL,
                "\n  Result truncated before first NaN")
        ansseq <- ansseq[-(which(nans_ansseq)[1L]:length(ansseq))]
        # m <- length(ansseq) - 1L
        attr(ansseq, "truncated") <- TRUE
    }
    if (diminished) {
        warning("Some terms in multiple series numerically diminished to 0 ",
                "as\n  scaled to avoid numerical overflow. ",
                "Result will be inaccurate",
                if (cpp_method != "coef_wise")
                    paste0(".\n  Consider using cpp_method = ",
                           if (cpp_method != "long_double") "\"long_double\" or ",
                           "\"coef_wise\"."))
    }
    .run_check_conv(ansseq, check_convergence, tol_conv)
    new_qfrm(terms = ansseq, seq_error = NA_real_, diminished = diminished)
}

##### qfmrm_IpBDqr_gen #####
#' Moment of multiple ratio when A is identity
#'
#' \code{qfmrm_IpBDqr_gen()}: Series method for
#' \eqn{\mathbf{A} = \mathbf{I}_n}{A = I_n}
#'
#' @rdname qfmrm
#'
#' @export
#'
qfmrm_IpBDqr_gen <- function(B, D, p = 1, q = 1, r = 1, mu = rep.int(0, n),
                             m = 100L,
                             check_convergence = c("relative",
                                                   "strict_relative",
                                                   "absolute", "none"),
                             use_cpp = TRUE,
                             cpp_method = c("double", "long_double",
                                            "coef_wise"),
                             nthreads = 0, alphaB = 1, alphaD = 1,
                             tol_conv = .Machine$double.eps ^ 0.25,
                             tol_zero = .Machine$double.eps * 100,
                             tol_sing = tol_zero, thr_margin = 100) {
    if (isTRUE(check_convergence)) check_convergence <- "strict_relative"
    if (isFALSE(check_convergence)) check_convergence <- "none"
    check_convergence <- match.arg(check_convergence)
    if (!missing(cpp_method)) use_cpp <- TRUE
    cpp_method <- match.arg(cpp_method)
    ## If A or B is missing, let it be an identity matrix
    if (missing(B)) {
        if (missing(D)) stop("Provide at least one of B and D")
        n <- dim(D)[1L]
        In <- diag(n)
        B <- In
    } else {
        n <- dim(B)[1L]
        In <- diag(n)
        B <- (B + t(B)) / 2
    }
    if (missing(D)) {
        D <- In
    } else {
        D <- (D + t(D)) / 2
    }
    ## Check basic requirements for arguments
    stopifnot(
        "B and D must be square matrices" = all(c(dim(B), dim(D)) == n),
        "p must be a nonnegative real number" = {
            length(p) == 1 &&
            p >= 0
        },
        "q must be a nonnegative real number" = {
            length(q) == 1 &&
            q >= 0
        },
        "r must be a nonnegative real number" = {
            length(r) == 1 &&
            r >= 0
        },
        "alphaB must be a scalar with 0 < alphaB < 2" = {
            is.numeric(alphaB) &&
            length(alphaB) == 1 &&
            alphaB > 0 &&
            alphaB < 2
        },
        "alphaD must be a scalar with 0 < alphaD < 2" = {
            is.numeric(alphaD) &&
            length(alphaD) == 1 &&
            alphaD > 0 &&
            alphaD < 2
        },
        "mu must be an n-vector" = length(mu) == n
    )
    eigB <- eigen(B, symmetric = TRUE)
    LB <- eigB$values
    bB <- alphaB / max(LB)
    ## Rotate D and mu with eigenvectors of B
    D <- with(eigB, crossprod(crossprod(D, vectors), vectors))
    mu <- c(crossprod(eigB$vectors, c(mu)))
    use_vec <- is_diagonal(D, tol_zero, TRUE)
    central <- iseq(mu, rep.int(0, n), tol_zero)
    diminished <- FALSE
    if (use_vec) {
        LD <- diag(D)
        bD <- alphaD / max(LD)
        if (missing(nthreads)) nthreads <- 1
    } else {
        eigD <- eigen(D, symmetric = TRUE)
        LD <- eigD$values
        bD <- alphaD / max(LD)
    }
    stopifnot("B must be nonnegative definite" = all(LB >= -tol_sing),
              "D must be nonnegative definite" = all(LD >= -tol_sing))
    ## Check condition for existence of moment
    nzB <- (LB > tol_sing)
    nzD <- (LD > tol_sing)
    if (use_vec) {
        ## Common range of B and D
        nzBD <- nzB * nzD
    } else {
        if (all(nzB) && all(nzD)) {
            nzBD <- rep.int(TRUE, n)
        } else {
            zerocols <- cbind(In[, !nzB], eigD$vectors[, !nzD])
            projmat <- zerocols %*% MASS::ginv(crossprod(zerocols)) %*%
                       t(zerocols)
            eigBD <- eigen(In - projmat, symmetric = TRUE, only.values = TRUE)
            nzBD <- eigBD$values > tol_sing
        }
    }
    rBD <- sum(nzBD)
    ## When A == I, the condition simplifies as A12 == 0 and A22 != 0
    if (rBD == n) {
        cond_exist <- n / 2 + p > q + r ## condition(1)
        necess_cond <- TRUE
    } else {
        cond_exist <- rBD / 2 > q + r              ## condition(2)(iii)
        necess_cond <- (rBD == sum(nzB)) || (rBD == sum(nzD))
    }
    if (!cond_exist) {
        if (necess_cond) {
            stop("Moment does not exist in this combination of p, q, r, and",
                 "\n  eigenstructures of A, B, and D")
        } else {
            warning("Moment may not exist in this combination of p, q, r, and",
                    "\n  eigenstructures of A, B, and D")
        }
    }
    if (use_cpp) {
        if (cpp_method == "coef_wise") {
            cppres <- IpBDqr_gen_Ec(LB, D, bB, bD, mu,
                                    p, q, r, m, thr_margin, nthreads, tol_zero)
        } else if (cpp_method == "long_double") {
            cppres <- IpBDqr_gen_El(LB, D, bB, bD, mu,
                                    p, q, r, m, thr_margin, nthreads, tol_zero)
        } else {
            cppres <- IpBDqr_gen_Ed(LB, D, bB, bD, mu,
                                    p, q, r, m, thr_margin, nthreads, tol_zero)
        }
        ansseq <- cppres$ansseq
        diminished <- cppres$diminished
    } else {
        if (use_vec) {
            LBh <- rep.int(1, n) - bB * LB
            LDh <- rep.int(1, n) - bD * LD
        } else {
            Bh <- In - bB * diag(LB, nrow = n)
            Dh <- In - bD * D
        }
        if (central) {
            if (use_vec) {
                dksm <- d2_ij_v(LBh, LDh, m, thr_margin = thr_margin)
            } else {
                dksm <- d2_ij_m(Bh, Dh, m, thr_margin = thr_margin)
            }
            lscf <- attr(dksm, "logscale")
            ansmat <- hgs_2d(dksm, q, r, n / 2,
                             ((p - q - r) * log(2) + q * log(bB) + r * log(bD)
                              + lgamma(n/2 + p - q - r) - lgamma(n/2)
                              - lscf))
            ansseq <- sum_counterdiag(ansmat)
            diminished <- any(lscf < 0) && any(diag(dksm[(m + 1):1, ]) == 0)
        } else {
            if (use_vec) {
                dksm <- h3_ijk_v(rep.int(0, n), LBh, LDh, mu, m,
                                 thr_margin = thr_margin)
            } else {
                dksm <- h3_ijk_m(matrix(0, n, n), Bh, Dh, mu, m,
                                 thr_margin = thr_margin)
            }
            lscf <- attr(dksm, "logscale")
            ansarr <- hgs_3d(dksm, -p, q, r, n / 2,
                             ((p - q - r) * log(2) + q * log(bB) + r * log(bD)
                              + lgamma(n/2 + p - q - r) - lgamma(n/2)
                              - lscf))
            ansseq <- sum_counterdiag3D(ansarr)
            if (any(lscf < 0)) {
                for (k in seq_len(m + 1)) {
                    diminished <-
                        any(diag(dksm[(m + 2 - k):1, seq_len(m + 2 - k), k]) == 0)
                    if (diminished) break
                }
            }
        }
    }
    ## If there's any NaN, truncate series before summing up
    nans_ansseq <- is.nan(ansseq) | is.infinite(ansseq)
    if (any(nans_ansseq)) {
        warning("NaNs detected at k = ", which(nans_ansseq)[1L],
                if (sum(nans_ansseq) > 1) " ..." else NULL,
                "\n  Result truncated before first NaN")
        ansseq <- ansseq[-(which(nans_ansseq)[1L]:length(ansseq))]
        # m <- length(ansseq) - 1L
        attr(ansseq, "truncated") <- TRUE
    }
    if (diminished) {
        warning("Some terms in multiple series numerically diminished to 0 ",
                "as\n  scaled to avoid numerical overflow. ",
                "Result will be inaccurate",
                if (cpp_method != "coef_wise")
                    paste0(".\n  Consider using cpp_method = ",
                           if (cpp_method != "long_double") "\"long_double\" or ",
                           "\"coef_wise\"."))
    }
    .run_check_conv(ansseq, check_convergence, tol_conv)
    new_qfrm(terms = ansseq, seq_error = NA_real_, diminished = diminished)
}

##### qfmrm_ApBDqr_int #####
#' Positive integer moment of multiple ratio
#'
#' \code{qfmrm_ApBDqr_int()}: Series method for general \eqn{\mathbf{A}}{A},
#' \eqn{\mathbf{B}}{B}, and \eqn{\mathbf{D}}{D}, and positive-integral \eqn{p}
#'
#' @rdname qfmrm
#'
#' @export
#'
qfmrm_ApBDqr_int <- function(A, B, D, p = 1, q = 1, r = 1, m = 100L,
                             mu = rep.int(0, n),
                             check_convergence = c("relative",
                                                   "strict_relative",
                                                   "absolute", "none"),
                             use_cpp = TRUE,
                             cpp_method = c("double", "long_double",
                                            "coef_wise"),
                             nthreads = 0, alphaB = 1, alphaD = 1,
                             tol_conv = .Machine$double.eps ^ 0.25,
                             tol_zero = .Machine$double.eps * 100,
                             tol_sing = tol_zero, thr_margin = 100) {
    if (isTRUE(check_convergence)) check_convergence <- "strict_relative"
    if (isFALSE(check_convergence)) check_convergence <- "none"
    check_convergence <- match.arg(check_convergence)
    if (!missing(cpp_method)) use_cpp <- TRUE
    cpp_method <- match.arg(cpp_method)
    ## If A or B is missing, let it be an identity matrix
    if (missing(A)) {
        if (missing(B)) {
            if (missing(D)) {
                stop("Provide at least one of A, B and D")
            } else {
                n <- dim(D)[1L]
            }
        } else {
            n <- dim(B)[1L]
        }
        In <- diag(n)
        A <- In
    } else {
        n <- dim(A)[1L]
        In <- diag(n)
        A <- (A + t(A)) / 2
    }
    if (missing(B)) {
        B <- In
    } else {
        B <- (B + t(B)) / 2
    }
    if (missing(D)) {
        D <- In
    } else {
        D <- (D + t(D)) / 2
    }
    ## Check basic requirements for arguments
    stopifnot(
        "A, B and D must be square matrices" =
            all(c(dim(A), dim(B), dim(D)) == n),
        "p must be a nonnegative integer" = {
            length(p) == 1 &&
            (p %% 1) == 0 &&
            p >= 0
        },
        "q must be a nonnegative real number" = {
            length(q) == 1 &&
            q >= 0
        },
        "r must be a nonnegative real number" = {
            length(r) == 1 &&
            r >= 0
        },
        "alphaB must be a scalar with 0 < alphaB < 2" = {
            is.numeric(alphaB) &&
            length(alphaB) == 1 &&
            alphaB > 0 &&
            alphaB < 2
        },
        "alphaD must be a scalar with 0 < alphaD < 2" = {
            is.numeric(alphaD) &&
            length(alphaD) == 1 &&
            alphaD > 0 &&
            alphaD < 2
        },
        "mu must be an n-vector" = length(mu) == n
    )
    eigB <- eigen(B, symmetric = TRUE)
    LB <- eigB$values
    bB <- alphaB / max(LB)
    ## Rotate A, D, and mu with eigenvectors of B
    A <- with(eigB, crossprod(crossprod(A, vectors), vectors))
    D <- with(eigB, crossprod(crossprod(D, vectors), vectors))
    mu <- c(crossprod(eigB$vectors, c(mu)))
    use_vec <- is_diagonal(A, tol_zero, TRUE) && is_diagonal(D, tol_zero, TRUE)
    central <- iseq(mu, rep.int(0, n), tol_zero)
    if (use_vec) {
        LA <- diag(A)
        LD <- diag(D)
        if (missing(nthreads)) nthreads <- 1
    } else {
        eigD <- eigen(D, symmetric = TRUE)
        LA <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
        LD <- eigD$values
    }
    stopifnot("B must be nonnegative definite" = all(LB >= -tol_sing),
              "D must be nonnegative definite" = all(LD >= -tol_sing))
    ## Check condition for existence of moment
    nzB <- (LB > tol_sing)
    nzD <- (LD > tol_sing)
    if (use_vec) {
        ## common nonzero space of B and D, and A "rotated" with its basis
        nzBD <- nzB * nzD
        Ar <- A
    } else {
        if (all(nzB) && all(nzD)) {
            nzBD <- rep.int(TRUE, n)
            Ar <- A
        } else {
            zerocols <- cbind(In[, !nzB], eigD$vectors[, !nzD])
            projmat <- zerocols %*% MASS::ginv(crossprod(zerocols)) %*%
                       t(zerocols)
            eigBD <- eigen(In - projmat, symmetric = TRUE)
            nzBD <- eigBD$values > tol_sing
            Ar <- with(eigBD, crossprod(crossprod(A, vectors), vectors))
        }
    }
    rBD <- sum(nzBD)
    if (rBD == n) {
        cond_exist <- n / 2 + p > q + r ## condition(1)
        necess_cond <- TRUE
    } else {
        A12z <- all(abs(Ar[nzBD, !nzBD]) < tol_zero)
        A22z <- all(abs(Ar[!nzBD, !nzBD]) < tol_zero)
        cond_exist <- if (!A22z) {
                    rBD / 2 > q + r              ## condition(2)(iii)
                } else {
                    if (!A12z) {
                        (rBD + p) / 2 > q + r    ## condition(2)(ii)
                    } else {
                        rBD / 2 + p > q + r      ## condiiton(2)(i)
                    }
                }
        necess_cond <- (rBD == sum(nzB)) || (rBD == sum(nzD))
    }
    if (!cond_exist) {
        if (necess_cond) {
            stop("Moment does not exist in this combination of p, q, r, and",
                 "\n  eigenstructures of A, B, and D")
        } else {
            warning("Moment may not exist in this combination of p, q, r, and",
                    "\n  eigenstructures of A, B, and D")
        }
    }
    bD <- alphaD / max(LD)
    if (use_cpp) {
        if (cpp_method == "coef_wise") {
            cppres <- ApBDqr_int_Ec(A, LB, D, bB, bD, mu,
                                    p, q, r, m, thr_margin, nthreads, tol_zero)
        } else if (cpp_method == "long_double") {
            cppres <- ApBDqr_int_El(A, LB, D, bB, bD, mu,
                                    p, q, r, m, thr_margin, nthreads, tol_zero)
        } else {
            cppres <- ApBDqr_int_Ed(A, LB, D, bB, bD, mu,
                                    p, q, r, m, thr_margin, nthreads, tol_zero)
        }
        ansseq <- cppres$ansseq
        diminished <- cppres$diminished
    } else {
        if (use_vec) {
            LBh <- rep.int(1, n) - bB * LB
            LDh <- rep.int(1, n) - bD * LD
            if (central) {
                dksm <- d3_pjk_v(LA, LBh, LDh, m, p = p,
                                 thr_margin = thr_margin)
            } else {
                dksm <- htil3_pjk_v(LA, LBh, LDh, mu, m, p = p,
                                    thr_margin = thr_margin)
            }
        } else {
            Bh <- In - bB * diag(LB, nrow = n)
            Dh <- In - bD * D
            if (central) {
                dksm <- d3_pjk_m(A, Bh, Dh, m, p = p,
                                 thr_margin = thr_margin)
            } else {
                dksm <- htil3_pjk_m(A, Bh, Dh, mu, m, p = p,
                                    thr_margin = thr_margin)
            }
        }
        dks <- dksm[p + 1, , ]
        lscf <- attr(dksm, "logscale")[p + 1, , ]
        ansmat <- hgs_2d(dks, q, r, n / 2 + p,
                         ((p - q - r) * log(2) + q * log(bB) + r * log(bD)
                          + lgamma(p + 1) + lgamma(n/2 + p - q - r)
                          - lgamma(n/2 + p) - lscf))
        ansseq <- sum_counterdiag(ansmat)
        diminished <- any(lscf < 0) && any(diag(dks[(m + 1):1, ]) == 0)
    }
    ## If there's any NaN, truncate series before summing up
    nans_ansseq <- is.nan(ansseq) | is.infinite(ansseq)
    if (any(nans_ansseq)) {
        warning("NaNs detected at k = ", which(nans_ansseq)[1L],
                if (sum(nans_ansseq) > 1) " ..." else NULL,
                "\n  Result truncated before first NaN")
        ansseq <- ansseq[-(which(nans_ansseq)[1L]:length(ansseq))]
        # m <- length(ansseq) - 1L
        attr(ansseq, "truncated") <- TRUE
    }
    if (diminished) {
        warning("Some terms in multiple series numerically diminished to 0 ",
                "as\n  scaled to avoid numerical overflow. ",
                "Result will be inaccurate",
                if (cpp_method != "coef_wise")
                    paste0(".\n  Consider using cpp_method = ",
                           if (cpp_method != "long_double") "\"long_double\" or ",
                           "\"coef_wise\"."))
    }
    .run_check_conv(ansseq, check_convergence, tol_conv)
    new_qfrm(terms = ansseq, seq_error = NA_real_, diminished = diminished)
}

##### qfmrm_ApBDqr_npi #####
#' Positive integer moment of multiple ratio
#'
#' \code{qfmrm_ApBDqr_npi()}: Series method for general \eqn{\mathbf{A}}{A},
#' \eqn{\mathbf{B}}{B}, and \eqn{\mathbf{D}}{D}, and non-integral \eqn{p}
#'
#' @rdname qfmrm
#'
#' @export
#'
qfmrm_ApBDqr_npi <- function(A, B, D, p = 1, q = 1, r = 1,
                             m = 100L, mu = rep.int(0, n),
                             check_convergence = c("relative",
                                                   "strict_relative",
                                                   "absolute", "none"),
                             use_cpp = TRUE,
                             cpp_method = c("double", "long_double",
                                            "coef_wise"),
                             nthreads = 0, alphaA = 1, alphaB = 1, alphaD = 1,
                             tol_conv = .Machine$double.eps ^ 0.25,
                             tol_zero = .Machine$double.eps * 100,
                             tol_sing = tol_zero, thr_margin = 100) {
    if (isTRUE(check_convergence)) check_convergence <- "strict_relative"
    if (isFALSE(check_convergence)) check_convergence <- "none"
    check_convergence <- match.arg(check_convergence)
    if (!missing(cpp_method)) use_cpp <- TRUE
    cpp_method <- match.arg(cpp_method)
    ## If A or B is missing, let it be an identity matrix
    if (missing(A)) {
        if (missing(B)) {
            if (missing(D)) {
                stop("Provide at least one of A, B and D")
            } else {
                n <- dim(D)[1L]
            }
        } else {
            n <- dim(B)[1L]
        }
        In <- diag(n)
        A <- In
    } else {
        n <- dim(A)[1L]
        In <- diag(n)
        A <- (A + t(A)) / 2
    }
    if (missing(B)) {
        B <- In
    } else {
        B <- (B + t(B)) / 2
    }
    if (missing(D)) {
        D <- In
    } else {
        D <- (D + t(D)) / 2
    }
    ## Check basic requirements for arguments
    stopifnot(
        "A, B and D must be square matrices" =
            all(c(dim(A), dim(B), dim(D)) == n),
        "p must be a nonnegative real number" = {
            length(p) == 1 &&
            p >= 0
        },
        "q must be a nonnegative real number" = {
            length(q) == 1 &&
            q >= 0
        },
        "r must be a nonnegative real number" = {
            length(r) == 1 &&
            r >= 0
        },
        "alphaA must be a scalar with 0 < alphaA < 2" = {
            is.numeric(alphaA) &&
            length(alphaA) == 1 &&
            alphaA > 0 &&
            alphaA < 2
        },
        "alphaB must be a scalar with 0 < alphaB < 2" = {
            is.numeric(alphaB) &&
            length(alphaB) == 1 &&
            alphaB > 0 &&
            alphaB < 2
        },
        "alphaD must be a scalar with 0 < alphaD < 2" = {
            is.numeric(alphaD) &&
            length(alphaD) == 1 &&
            alphaD > 0 &&
            alphaD < 2
        },
        "mu must be an n-vector" = length(mu) == n
    )
    if ((p %% 1) == 0) {
        warning("For integral p, qfmrm_ApBDqr_int() works better")
    }
    eigB <- eigen(B, symmetric = TRUE)
    LB <- eigB$values
    bB <- alphaB / max(LB)
    ## Rotate A, D, and mu with eigenvectors of B
    A <- with(eigB, crossprod(crossprod(A, vectors), vectors))
    D <- with(eigB, crossprod(crossprod(D, vectors), vectors))
    mu <- c(crossprod(eigB$vectors, c(mu)))
    use_vec <- is_diagonal(A, tol_zero, TRUE) && is_diagonal(D, tol_zero, TRUE)
    central <- iseq(mu, rep.int(0, n), tol_zero)
    diminished <- FALSE
    if (use_vec) {
        LA <- diag(A)
        LD <- diag(D)
        if (missing(nthreads)) nthreads <- 1
    } else {
        eigD <- eigen(D, symmetric = TRUE)
        LA <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
        LD <- eigD$values
    }
    stopifnot("B must be nonnegative definite" = all(LB >= -tol_sing),
              "D must be nonnegative definite" = all(LD >= -tol_sing))
    ## Check condition for existence of moment
    nzB <- (LB > tol_sing)
    nzD <- (LD > tol_sing)
    if (use_vec) {
        ## common nonzero space of B and D, and A "rotated" with its basis
        nzBD <- nzB * nzD
        Ar <- A
    } else {
        if (all(nzB) && all(nzD)) {
            nzBD <- rep.int(TRUE, n)
            Ar <- A
        } else {
            zerocols <- cbind(In[, !nzB], eigD$vectors[, !nzD])
            projmat <- zerocols %*% MASS::ginv(crossprod(zerocols)) %*%
                       t(zerocols)
            eigBD <- eigen(In - projmat, symmetric = TRUE)
            nzBD <- eigBD$values > tol_sing
            Ar <- with(eigBD, crossprod(crossprod(A, vectors), vectors))
        }
    }
    rBD <- sum(nzBD)
    if (rBD == n) {
        cond_exist <- n / 2 + p > q + r ## condition(1)
        necess_cond <- TRUE
    } else {
        A12z <- all(abs(Ar[nzBD, !nzBD]) < tol_zero)
        A22z <- all(abs(Ar[!nzBD, !nzBD]) < tol_zero)
        cond_exist <- if (!A22z) {
                    rBD / 2 > q + r              ## condition(2)(iii)
                } else {
                    if (!A12z) {
                        (rBD + p) / 2 > q + r    ## condition(2)(ii)
                    } else {
                        rBD / 2 + p > q + r      ## condiiton(2)(i)
                    }
                }
        necess_cond <- (rBD == sum(nzB)) || (rBD == sum(nzD))
    }
    if (!cond_exist) {
        if (necess_cond) {
            stop("Moment does not exist in this combination of p, q, r, and",
                 "\n  eigenstructures of A, B, and D")
        } else {
            warning("Moment may not exist in this combination of p, q, r, and",
                    "\n  eigenstructures of A, B, and D")
        }
    }
    if (any(LA < -tol_sing) && (p %% 1) != 0) {
        stop("Detected negative eigenvalue(s) of A (< -tol_sing), ",
             "with which\n  non-integer power of quadratic form is not ",
             "well defined.\n  If you know them to be 0, use larger tol_sing ",
             "to suppress this")
    }
    bA <- alphaA / max(abs(LA))
    bD <- alphaD / max(LD)
    if (use_cpp) {
        if (cpp_method == "coef_wise") {
            cppres <- ApBDqr_npi_Ec(A, LB, D, bA, bB, bD, mu,
                                    p, q, r, m, thr_margin, nthreads, tol_zero)
        } else if (cpp_method == "long_double") {
            cppres <- ApBDqr_npi_El(A, LB, D, bA, bB, bD, mu,
                                    p, q, r, m, thr_margin, nthreads, tol_zero)
        } else {
            cppres <- ApBDqr_npi_Ed(A, LB, D, bA, bB, bD, mu,
                                    p, q, r, m, thr_margin, nthreads, tol_zero)
        }
        ansseq <- cppres$ansseq
        diminished <- cppres$diminished
    } else {
        if (use_vec) {
            LAh <- rep.int(1, n) - bA * LA
            LBh <- rep.int(1, n) - bB * LB
            LDh <- rep.int(1, n) - bD * LD
            if (central) {
                dksm <- d3_ijk_v(LAh, LBh, LDh, m, thr_margin = thr_margin)
            } else {
                dksm <- h3_ijk_v(LAh, LBh, LDh, mu, m, thr_margin = thr_margin)
            }
        } else {
            Ah <- In - bA * A
            Bh <- In - bB * diag(LB, nrow = n)
            Dh <- In - bD * D
            if (central) {
                dksm <- d3_ijk_m(Ah, Bh, Dh, m, thr_margin = thr_margin)
            } else {
                dksm <- h3_ijk_m(Ah, Bh, Dh, mu, m, thr_margin = thr_margin)
            }
        }
        lscf <- attr(dksm, "logscale")
        ansarr <- hgs_3d(dksm, -p, q, r, n / 2,
                         ((p - q - r) * log(2) - p * log(bA) + q * log(bB) +
                          r * log(bD) + lgamma(n/2 + p - q - r) - lgamma(n/2) -
                          lscf))
        ansseq <- sum_counterdiag3D(ansarr)
        if (any(lscf < 0)) {
            for (k in seq_len(m + 1)) {
                diminished <-
                    any(diag(dksm[(m + 2 - k):1, seq_len(m + 2 - k), k]) == 0)
                if (diminished) break
            }
        }
    }
    ## If there's any NaN, truncate series before summing up
    nans_ansseq <- is.nan(ansseq) | is.infinite(ansseq)
    if (any(nans_ansseq)) {
        warning("NaNs detected at k = ", which(nans_ansseq)[1L],
                if (sum(nans_ansseq) > 1) " ..." else NULL,
                "\n  Result truncated before first NaN")
        ansseq <- ansseq[-(which(nans_ansseq)[1L]:length(ansseq))]
        # m <- length(ansseq) - 1L
        attr(ansseq, "truncated") <- TRUE
    }
    if (diminished) {
        warning("Some terms in multiple series numerically diminished to 0 ",
                "as\n  scaled to avoid numerical overflow. ",
                "Result will be inaccurate",
                if (cpp_method != "coef_wise")
                    paste0(".\n  Consider using cpp_method = ",
                           if (cpp_method != "long_double") {
                               "\"long_double\" or "
                           },
                           "\"coef_wise\"."))
    }
    .run_check_conv(ansseq, check_convergence, tol_conv)
    new_qfrm(terms = ansseq, seq_error = NA_real_, diminished = diminished)
}


##### qfmrm_integ_int #####
#' Integer moment of multiple ratio
#'
#' \code{qfmrm_integ_int()}: Integration method for general \eqn{\mathbf{A}}{A},
#' \eqn{\mathbf{B}}{B}, and \eqn{\mathbf{D}}{D}, and positive-integral \eqn{p}.
#'
#' @rdname qfmrm
#'
#' @export
#'
qfmrm_integ_int <- function(A, B, D, p = 1, q = 1, r = 1, mu = rep.int(0, n),
                            integ_method = c("univariate", "cubature"),
                            error_bound = integ_method == "cubature",
                            use_cpp = TRUE, stop_on_error = TRUE,
                            tol_zero = .Machine$double.eps * 100,
                            tol_sing = tol_zero,
                            epsabs = epsrel, epsrel = 1e-6, limit = 1e4) {
    integ_method <- match.arg(integ_method)
    bao_fun_c_m <- function(t_, A, LB, D) {
        u_fun <- function(u, A, LDr) {
            Delta_uD <- 1 / sqrt(1 + 2 * u * LDr)
            Ar_uD <- Delta_uD * t(Delta_uD * A)
            LAr_uD <- eigen(Ar_uD, symmetric = TRUE, only.values = TRUE)$values
            d_til <- d1_i(LAr_uD, m = p_c)[p_c + 1]
            u ^ (r - 1) * prod(Delta_uD) * d_til
        }
        Delta_tB <- 1 / sqrt(1 + 2 * t_ * LB)
        Dr <- Delta_tB * t(Delta_tB * D)
        Ar <- Delta_tB * t(Delta_tB * A)
        eigDr <- eigen(Dr, symmetric = TRUE)
        LDr <- eigDr$values
        HDr <- eigDr$vectors
        Ar_HDr <- crossprod(crossprod(Ar, HDr), HDr)
        ans_u <-
            stats::integrate(Vectorize(function(u) u_fun(u, Ar_HDr, LDr)),
                             0, Inf, stop.on.error = stop_on_error)
        t_ ^ (q - 1) * prod(Delta_tB) * ans_u$value
    }
    bao_fun_c_v <- function(t_, LA, LB, LD) {
        u_fun <- function(u, LA, LDr) {
            Delta2_uD <- 1 / (1 + 2 * u * LDr)
            Delta_uD <- sqrt(Delta2_uD)
            LAr_uD <- Delta2_uD * LA
            d_til <- d1_i(LAr_uD, m = p_c)[p_c + 1]
            u ^ (r - 1) * prod(Delta_uD) * d_til
        }
        Delta2_tB <- 1 / (1 + 2 * t_ * LB)
        Delta_tB <- sqrt(Delta2_tB)
        LDr <- Delta2_tB * LD
        LAr <- Delta2_tB * LA
        ans_u <-
            stats::integrate(Vectorize(function(u) u_fun(u, LAr, LDr)),
                             0, Inf, stop.on.error = stop_on_error)
        t_ ^ (q - 1) * prod(Delta_tB) * ans_u$value
    }
    bao_fun_nc_m <- function(t_, A, LB, D, mu) {
        u_fun <- function(u, A, LDr, mu) {
            Delta_uD <- 1 / sqrt(1 + 2 * u * LDr)
            Ar_uD <- Delta_uD * t(Delta_uD * A)
            mu_til_uD <- Delta_uD * mu
            d_til <- dtil1_i_m(Ar_uD, mu_til_uD, m = p_c)[p_c + 1]
            (u ^ (r - 1) * prod(Delta_uD) * exp(c(crossprod(mu_til_uD)) / 2) *
             d_til)
        }
        Delta_tB <- 1 / sqrt(1 + 2 * t_ * LB)
        Dr <- Delta_tB * t(Delta_tB * D)
        Ar <- Delta_tB * t(Delta_tB * A)
        eigDr <- eigen(Dr, symmetric = TRUE)
        LDr <- eigDr$values
        HDr <- eigDr$vectors
        Ar_HDr <- crossprod(crossprod(Ar, HDr), HDr)
        mu_til_tB <- crossprod(HDr, Delta_tB * mu)
        ans_u <-
            stats::integrate(Vectorize(function(u) u_fun(u, Ar_HDr, LDr,
                                                         mu_til_tB)),
                             0, Inf, stop.on.error = stop_on_error)
        t_ ^ (q - 1) * prod(Delta_tB) * ans_u$value
    }
    bao_fun_nc_v <- function(t_, LA, LB, LD, mu) {
        u_fun <- function(u, LA, LDr, mu) {
            Delta2_uD <- 1 / (1 + 2 * u * LDr)
            Delta_uD <- sqrt(Delta2_uD)
            LAr_uD <- Delta2_uD * LA
            mu_til_uD <- Delta_uD * mu
            d_til <- dtil1_i_v(LAr_uD, mu_til_uD, m = p_c)[p_c + 1]
            (u ^ (r - 1) * prod(Delta_uD) * exp(c(crossprod(mu_til_uD)) / 2) *
             d_til)
        }
        Delta2_tB <- 1 / (1 + 2 * t_ * LB)
        Delta_tB <- sqrt(Delta2_tB)
        LDr <- Delta2_tB * LD
        LAr <- Delta2_tB * LA
        mu_til_tB <- Delta_tB * mu
        ans_u <-
            stats::integrate(Vectorize(function(u) u_fun(u, LAr, LDr,
                                                         mu_til_tB)),
                             0, Inf, stop.on.error = stop_on_error)
        t_ ^ (q - 1) * prod(Delta_tB) * ans_u$value
    }
    ## If A or B is missing, let it be an identity matrix
    if (missing(A)) {
        if (missing(B)) {
            if (missing(D)) {
                stop("Provide at least one of A, B and D")
            } else {
                n <- dim(D)[1L]
            }
        } else {
            n <- dim(B)[1L]
        }
        In <- diag(n)
        A <- In
    } else {
        n <- dim(A)[1L]
        In <- diag(n)
        A <- (A + t(A)) / 2
    }
    if (missing(B)) {
        B <- In
    } else {
        B <- (B + t(B)) / 2
    }
    if (missing(D)) {
        D <- In
    } else {
        D <- (D + t(D)) / 2
    }
    ## Check basic requirements for arguments
    stopifnot(
        "A, B and D must be square matrices" =
            all(c(dim(A), dim(B), dim(D)) == n),
        "p must be a nonnegative real number" = {
            length(p) == 1 &&
            p >= 0
        },
        "q must be a nonnegative real number" = {
            length(q) == 1 &&
            q >= 0
        },
        "r must be a nonnegative real number" = {
            length(r) == 1 &&
            r >= 0
        },
        "mu must be an n-vector" = length(mu) == n
    )
    if ((p %% 1) != 0) {
        stop("For integral p, qfmrm_integ_int() fails",
             ";\n  use qfmrm_integ_npi()")
    }
    eigB <- eigen(B, symmetric = TRUE)
    LB <- eigB$values
    ## Rotate A, D, and mu with eigenvectors of B
    A <- with(eigB, crossprod(crossprod(A, vectors), vectors))
    D <- with(eigB, crossprod(crossprod(D, vectors), vectors))
    mu <- c(crossprod(eigB$vectors, c(mu)))
    use_vec <- is_diagonal(A, tol_zero, TRUE) && is_diagonal(D, tol_zero, TRUE)
    central <- iseq(mu, rep.int(0, n), tol_zero)
    if (use_vec) {
        LA <- diag(A)
        LD <- diag(D)
        # if (missing(nthreads)) nthreads <- 1
    } else {
        eigD <- eigen(D, symmetric = TRUE)
        LA <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
        LD <- eigD$values
    }
    stopifnot("B must be nonnegative definite" = all(LB >= -tol_sing),
              "D must be nonnegative definite" = all(LD >= -tol_sing))
    ## Check condition for existence of moment
    nzB <- (LB > tol_sing)
    nzD <- (LD > tol_sing)
    if (use_vec) {
        ## common nonzero space of B and D, and A "rotated" with its basis
        nzBD <- nzB * nzD
        Ar <- A
    } else {
        if (all(nzB) && all(nzD)) {
            nzBD <- rep.int(TRUE, n)
            Ar <- A
        } else {
            zerocols <- cbind(In[, !nzB], eigD$vectors[, !nzD])
            projmat <- zerocols %*% MASS::ginv(crossprod(zerocols)) %*%
                       t(zerocols)
            eigBD <- eigen(In - projmat, symmetric = TRUE)
            nzBD <- eigBD$values > tol_sing
            Ar <- with(eigBD, crossprod(crossprod(A, vectors), vectors))
        }
    }
    rBD <- sum(nzBD)
    if (rBD == n) {
        cond_exist <- n / 2 + p > q + r ## condition(1)
        necess_cond <- TRUE
    } else {
        A12z <- all(abs(Ar[nzBD, !nzBD]) < tol_zero)
        A22z <- all(abs(Ar[!nzBD, !nzBD]) < tol_zero)
        cond_exist <- if (!A22z) {
                    rBD / 2 > q + r              ## condition(2)(iii)
                } else {
                    if (!A12z) {
                        (rBD + p) / 2 > q + r    ## condition(2)(ii)
                    } else {
                        rBD / 2 + p > q + r      ## condiiton(2)(i)
                    }
                }
        necess_cond <- (rBD == sum(nzB)) || (rBD == sum(nzD))
    }
    if (!cond_exist) {
        if (necess_cond) {
            stop("Moment does not exist in this combination of p, q, r, and",
                 "\n  eigenstructures of A, B, and D")
        } else {
            warning("Moment may not exist in this combination of p, q, r, and",
                    "\n  eigenstructures of A, B, and D")
        }
    }
    if (use_cpp) {
        if (integ_method == "cubature") {
            cppres <- integ_mr_int_Nc(A, LB, D, mu, p, q, r, stop_on_error,
                                      tol_zero, epsabs, epsrel, limit)
        } else {
            cppres <- integ_mr_int_Ed(A, LB, D, mu, p, q, r, stop_on_error,
                                      tol_zero, epsabs, epsrel, limit)
        }
        value <- cppres$value
        abserr <- cppres$abs.error
    } else {
        p_c <- p
        const <- exp(-c(crossprod(mu)) / 2 + p_c * log(2) + lfactorial(p_c) -
                     lgamma(q) - lgamma(r))
        integrand <-
            if (use_vec) {
                if (central) {
                    Vectorize(function(t) bao_fun_c_v(t, LA, LB, LD))
                } else {
                    Vectorize(function(t) bao_fun_nc_v(t, LA, LB, LD, mu))
                }
            } else {
                if (central) {
                    Vectorize(function(t) bao_fun_c_m(t, A, LB, D))
                } else {
                    Vectorize(function(t) bao_fun_nc_m(t, A, LB, D, mu))
                }
            }
        ans <- stats::integrate(integrand, 0, Inf,
                                rel.tol = epsrel, abs.tol = epsabs / const,
                                stop.on.error = stop_on_error)
        value <- ans$value * const
        abserr <- ans$abs.error * const
    }
    if (!error_bound) {
        abserr <- if (integ_method == "cubature") NULL else NA_real_
    }
    new_qfrm(statistic = value, error_bound = abserr, twosided = TRUE,
             outer_only = integ_method != "cubature")
}

##### qfmrm_integ_npi #####
#' Non-positive-integer moment of multiple ratio
#'
#' \code{qfmrm_integ_npi()}: Integration method for general \eqn{\mathbf{A}}{A},
#' \eqn{\mathbf{B}}{B}, and \eqn{\mathbf{D}}{D}, and non-integral \eqn{p}.
#'
#' @rdname qfmrm
#'
#' @export
#'
qfmrm_integ_npi <- function(A, B, D, p = 0.5, q = 0.5, r = 0.5,
                            mu = rep.int(0, n),
                            integ_method = c("univariate", "cubature"),
                            error_bound = integ_method == "cubature",
                            use_cpp = TRUE, stop_on_error = TRUE,
                            tol_zero = .Machine$double.eps * 100,
                            tol_sing = tol_zero,
                            epsabs = epsrel, epsrel = 1e-6, limit = 1e4) {
    integ_method <- match.arg(integ_method)
    s_fun_c <- function(s, LA) {
        Delta2_sA <- 1 / (1 + 2 * s * LA)
        Delta_sA <- sqrt(Delta2_sA)
        R <- LA * Delta2_sA
        d_til <- d1_i(R, m = p_c)[p_c + 1]
        s ^ (p_r - 1) * prod(Delta_sA) * d_til
    }
    s_fun_nc <- function(s, LA, mu) {
        Delta2_sA <- 1 / (1 + 2 * s * LA)
        Delta_sA <- sqrt(Delta2_sA)
        mu_til_sA <- mu * Delta_sA
        R <- LA * Delta2_sA
        d_til <- dtil1_i_v(R, mu_til_sA, m = p_c)[p_c + 1]
        (s ^ (p_r - 1) * prod(Delta_sA) * exp(c(crossprod(mu_til_sA)) / 2) *
         d_til)
    }
    bao_fun_c_m <- function(t_, A, LB, D) {
        u_fun <- function(u, A, LDr) {
            Delta_uD <- 1 / sqrt(1 + 2 * u * LDr)
            Ar_uD <- Delta_uD * t(Delta_uD * A)
            eigAr <- eigen(Ar_uD, symmetric = TRUE, only.values = TRUE)
            LAr <- eigAr$values
            ans_s <- stats::integrate(Vectorize(function(s) s_fun_c(s, LAr)),
                                      0, Inf, stop.on.error = stop_on_error)
            u ^ (r - 1) * prod(Delta_uD) * ans_s$value
        }
        Delta_tB <- 1 / sqrt(1 + 2 * t_ * LB)
        Dr <- Delta_tB * t(Delta_tB * D)
        Ar <- Delta_tB * t(Delta_tB * A)
        eigDr <- eigen(Dr, symmetric = TRUE)
        LDr <- eigDr$values
        HDr <- eigDr$vectors
        Ar_HDr <- crossprod(crossprod(Ar, HDr), HDr)
        ans_u <- stats::integrate(Vectorize(function(u) u_fun(u, Ar_HDr, LDr)),
                                  0, Inf, stop.on.error = stop_on_error)
        t_ ^ (q - 1) * prod(Delta_tB) * ans_u$value
    }
    bao_fun_c_v <- function(t_, LA, LB, LD) {
        u_fun <- function(u, LA, LDr) {
            Delta2_uD <- 1 / (1 + 2 * u * LDr)
            Delta_uD <- sqrt(Delta2_uD)
            LAr_uD <- Delta2_uD * LA
            ans_s <-
                stats::integrate(Vectorize(function(s) s_fun_c(s, LAr_uD)),
                                 0, Inf, stop.on.error = stop_on_error)
            u ^ (r - 1) * prod(Delta_uD) * ans_s$value
        }
        Delta2_tB <- 1 / (1 + 2 * t_ * LB)
        Delta_tB <- sqrt(Delta2_tB)
        LDr <- Delta2_tB * LD
        LAr <- Delta2_tB * LA
        ans_u <- stats::integrate(Vectorize(function(u) u_fun(u, LAr, LDr)),
                                  0, Inf, stop.on.error = stop_on_error)
        t_ ^ (q - 1) * prod(Delta_tB) * ans_u$value
    }
    bao_fun_nc_m <- function(t_, A, LB, D, mu) {
        u_fun <- function(u, A, LDr, mu) {
            Delta_uD <- 1 / sqrt(1 + 2 * u * LDr)
            Ar_uD <- Delta_uD * t(Delta_uD * A)
            eigAr <- eigen(Ar_uD, symmetric = TRUE)
            LAr <- eigAr$values
            HAr <- eigAr$vectors
            mu_til_uD <- crossprod(HAr, Delta_uD * mu)
            ans_s <-
                stats::integrate(Vectorize(function(s) s_fun_nc(s, LAr,
                                                                mu_til_uD)),
                                 0, Inf, stop.on.error = stop_on_error)
            u ^ (r - 1) * prod(Delta_uD) * ans_s$value
        }
        Delta_tB <- 1 / sqrt(1 + 2 * t_ * LB)
        Dr <- Delta_tB * t(Delta_tB * D)
        Ar <- Delta_tB * t(Delta_tB * A)
        eigDr <- eigen(Dr, symmetric = TRUE)
        LDr <- eigDr$values
        HDr <- eigDr$vectors
        Ar_HDr <- crossprod(crossprod(Ar, HDr), HDr)
        mu_til_tB <- crossprod(HDr, Delta_tB * mu)
        ans_u <-
            stats::integrate(Vectorize(function(u) u_fun(u, Ar_HDr, LDr,
                                                         mu_til_tB)),
                             0, Inf, stop.on.error = stop_on_error)
        t_ ^ (q - 1) * prod(Delta_tB) * ans_u$value
    }
    bao_fun_nc_v <- function(t_, LA, LB, LD, mu) {
        u_fun <- function(u, LA, LDr, mu) {
            Delta2_uD <- 1 / (1 + 2 * u * LDr)
            Delta_uD <- sqrt(Delta2_uD)
            LAr_uD <- Delta2_uD * LA
            mu_til_uD <- Delta_uD * mu
            ans_s <- stats::integrate(
                Vectorize(function(s) s_fun_nc(s, LAr_uD, mu_til_uD)),
                0, Inf, stop.on.error = stop_on_error)
            u ^ (r - 1) * prod(Delta_uD) * ans_s$value
        }
        Delta2_tB <- 1 / (1 + 2 * t_ * LB)
        Delta_tB <- sqrt(Delta2_tB)
        LDr <- Delta2_tB * LD
        LAr <- Delta2_tB * LA
        mu_til_tB <- Delta_tB * mu
        ans_u <- stats::integrate(
            Vectorize(function(u) u_fun(u, LAr, LDr, mu_til_tB)),
            0, Inf, stop.on.error = stop_on_error)
        t_ ^ (q - 1) * prod(Delta_tB) * ans_u$value
    }
    ## If A or B is missing, let it be an identity matrix
    if (missing(A)) {
        if (missing(B)) {
            if (missing(D)) {
                stop("Provide at least one of A, B and D")
            } else {
                n <- dim(D)[1L]
            }
        } else {
            n <- dim(B)[1L]
        }
        In <- diag(n)
        A <- In
    } else {
        n <- dim(A)[1L]
        In <- diag(n)
        A <- (A + t(A)) / 2
    }
    if (missing(B)) {
        B <- In
    } else {
        B <- (B + t(B)) / 2
    }
    if (missing(D)) {
        D <- In
    } else {
        D <- (D + t(D)) / 2
    }
    ## Check basic requirements for arguments
    stopifnot(
        "A, B and D must be square matrices" =
            all(c(dim(A), dim(B), dim(D)) == n),
        "p must be a nonnegative real number" = {
            length(p) == 1 &&
            p >= 0
        },
        "q must be a nonnegative real number" = {
            length(q) == 1 &&
            q >= 0
        },
        "r must be a nonnegative real number" = {
            length(r) == 1 &&
            r >= 0
        },
        "mu must be an n-vector" = length(mu) == n
    )
    if ((p %% 1) == 0) {
        stop("For integral p, qfmrm_integ_npi() fails;",
             "\n  use qfmrm_integ_int()")
    }
    eigB <- eigen(B, symmetric = TRUE)
    LB <- eigB$values
    ## Rotate A, D, and mu with eigenvectors of B
    A <- with(eigB, crossprod(crossprod(A, vectors), vectors))
    D <- with(eigB, crossprod(crossprod(D, vectors), vectors))
    mu <- c(crossprod(eigB$vectors, c(mu)))
    use_vec <- is_diagonal(A, tol_zero, TRUE) && is_diagonal(D, tol_zero, TRUE)
    central <- iseq(mu, rep.int(0, n), tol_zero)
    if (use_vec) {
        LA <- diag(A)
        LD <- diag(D)
        # if (missing(nthreads)) nthreads <- 1
    } else {
        eigD <- eigen(D, symmetric = TRUE)
        LA <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
        LD <- eigD$values
    }
    stopifnot("B must be nonnegative definite" = all(LB >= -tol_sing),
              "D must be nonnegative definite" = all(LD >= -tol_sing))
    ## Check condition for existence of moment
    nzB <- (LB > tol_sing)
    nzD <- (LD > tol_sing)
    if (use_vec) {
        ## common nonzero space of B and D, and A "rotated" with its basis
        nzBD <- nzB * nzD
        Ar <- A
    } else {
        if (all(nzB) && all(nzD)) {
            nzBD <- rep.int(TRUE, n)
            Ar <- A
        } else {
            zerocols <- cbind(In[, !nzB], eigD$vectors[, !nzD])
            projmat <- zerocols %*% MASS::ginv(crossprod(zerocols)) %*%
                       t(zerocols)
            eigBD <- eigen(In - projmat, symmetric = TRUE)
            nzBD <- eigBD$values > tol_sing
            Ar <- with(eigBD, crossprod(crossprod(A, vectors), vectors))
        }
    }
    rBD <- sum(nzBD)
    if (rBD == n) {
        cond_exist <- n / 2 + p > q + r ## condition(1)
        necess_cond <- TRUE
    } else {
        A12z <- all(abs(Ar[nzBD, !nzBD]) < tol_zero)
        A22z <- all(abs(Ar[!nzBD, !nzBD]) < tol_zero)
        cond_exist <- if (!A22z) {
                    rBD / 2 > q + r              ## condition(2)(iii)
                } else {
                    if (!A12z) {
                        (rBD + p) / 2 > q + r    ## condition(2)(ii)
                    } else {
                        rBD / 2 + p > q + r      ## condiiton(2)(i)
                    }
                }
        necess_cond <- (rBD == sum(nzB)) || (rBD == sum(nzD))
    }
    if (!cond_exist) {
        if (necess_cond) {
            stop("Moment does not exist in this combination of p, q, r, and",
                 "\n  eigenstructures of A, B, and D")
        } else {
            warning("Moment may not exist in this combination of p, q, r, and",
                    "\n  eigenstructures of A, B, and D")
        }
    }
    if (any(LA < -tol_sing) && (p %% 1) != 0) {
        stop("Detected negative eigenvalue(s) of A (< -tol_sing), ",
             "with which\n  non-integer power of quadratic form is not ",
             "well defined.\n  If you know them to be 0, use larger tol_sing ",
             "to suppress this")
    }
    if (use_cpp) {
        if (integ_method == "cubature") {
            cppres <- integ_mr_npi_Nc(A, LB, D, mu, p, q, r, stop_on_error,
                                      tol_zero, epsabs, epsrel, limit)
        } else {
            cppres <- integ_mr_npi_Ed(A, LB, D, mu, p, q, r, stop_on_error,
                                      tol_zero, epsabs, epsrel, limit)
        }
        value <- cppres$value
        abserr <- cppres$abs.error
    } else {
        p_c <- ceiling(p)
        p_r <- p_c - p
        const <- exp(-c(crossprod(mu)) / 2 + p_c * log(2) + lfactorial(p_c) -
                     lgamma(p_r) - lgamma(q) - lgamma(r))
        integrand <-
            if (use_vec) {
                if (central) {
                    Vectorize(function(t) bao_fun_c_v(t, LA, LB, LD))
                } else {
                    Vectorize(function(t) bao_fun_nc_v(t, LA, LB, LD, mu))
                }
            } else {
                if (central) {
                    Vectorize(function(t) bao_fun_c_m(t, A, LB, D))
                } else {
                    Vectorize(function(t) bao_fun_nc_m(t, A, LB, D, mu))
                }
            }
        ans <- stats::integrate(integrand, 0, Inf,
                                rel.tol = epsrel, abs.tol = epsabs / const,
                                stop.on.error = stop_on_error)
        value <- ans$value * const
        abserr <- ans$abs.error * const
    }
    if (!error_bound) {
        abserr <- if (integ_method == "cubature") NULL else NA_real_
    }
    new_qfrm(statistic = value, error_bound = abserr, twosided = TRUE,
             outer_only = integ_method != "cubature")
}
