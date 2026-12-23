##### rqfr #####
#' Monte Carlo sampling of ratio/product of quadratic forms
#'
#' \code{rqfr()}, \code{rqfmr()}, and \code{rqfp()} generate a random sample
#' of a simple ratio
#' \eqn{ \frac{(\mathbf{x^\mathit{T} A x})^p}{(\mathbf{x^\mathit{T} B x})^q}
#'      }{(x^T A x)^p / (x^T B x)^q}, multiple ratio
#' \eqn{ \frac{(\mathbf{x^\mathit{T} A x})^p}
#'            {(\mathbf{x^\mathit{T} B x})^q (\mathbf{x^\mathit{T} Dx})^r}
#'      }{(x^T A x)^p / ( (x^T B x)^q (x^T D x)^r )}, and product
#' \eqn{ (\mathbf{x^\mathit{T} A x})^p (\mathbf{x^\mathit{T} B x})^q
#'       (\mathbf{x^\mathit{T} D x})^r }{(x^T A x)^p (x^T B x)^q (x^T D x)^r},
#' respectively, of quadratic forms in normal variables
#' \eqn{\mathbf{x} \sim N_n(\bm{\mu}, \mathbf{\Sigma})
#'      }{x ~ N_n(\mu, \Sigma)}.
#'
#' Internally, \code{rqfr()} and \code{rqfmr()} just call \code{rqfp()} with
#' negative exponents.
#'
#' In \code{rqfr()}, when both \code{p} and \code{q} are missing, these are
#' set to \code{power}; otherwise, \code{power} is ignored (if its
#' user-specified value does not match that of \code{p} or \code{q}, a warning
#' is thrown).  When only one of \code{p} and \code{q} is provided, the other
#' (missing) one is set to the same value.
#'
#' In \code{rqfmr()}, \code{q} and \code{r} are set to \code{p/2}
#' when both missing, and set to the same value when only one is missing.  When
#' \code{p} is missing, this is set to be \code{q + r}.  If unsure,
#' specify all these explicitly.
#'
#' In \code{rqfp()}, \code{p}, \code{q} and \code{r} are \code{1} by default,
#' provided that the corresponding argument matrices are given.  If both
#' an argument matrix and its exponent (e.g., \code{D} and \code{r})
#' are missing, the exponent is set to \code{0} so that the factor be unity.
#'
#' In these functions, \code{Sigma} is directly used in random number
#' generation rather than in transforming arguments, unlike
#' \code{\link{pqfr}()}.
#'
#' @inheritParams pqfr
#' @inheritParams qfrm_internal
#'
#' @param nit
#'   Number of observation (iteration).  If \code{length(nit) > 1}, the length
#'   is taken to be the number required.  (Throughout the package
#'   \pkg{qfratio}, \code{n} is used internally for the size of argument
#'   matrices; hence this terminology.)
#' @param A,B,D
#'   Argument matrices.  Assumed to be square matrices of the same order.  When
#'   missing, set to the identity matrix.  At least one of these must be
#'   specified.
#' @param power
#'   *Only in \code{rqfr()}.*  Positive exponent \eqn{p} of the ratio, default
#'   \code{1}.  When both \code{p} and \code{q} are missing, they are set to
#'   this value; otherwise ignored.  This is mainly for compatibility with
#'   \code{\link{pqfr}()} and others.
#' @param p,q,r
#'   Exponents for quadratic forms of A, B, D, respectively.  Assumed to be
#'   numeric of length 1 each.  See \dQuote{Details} for default values.
#'
#' @return Numeric vector of random sample, of length \code{nit}.
#'
#' @seealso
#' \code{\link{pqfr}} for analytic distribution-related functions for
#' simple ratio
#'
#' \code{\link{qfrm}} and \code{\link{qfpm}} for analytic moments
#'
#' @name rqfr
#'
#' @examples
#' nv <- 4
#' A <- diag(1:nv)
#' B <- diag(nv:1)
#' D <- diag(sqrt(1:nv))
#'
#' ## By default B = I, p = q = 1;
#' ## i.e., (x^T A x) / (x^T x), x ~ N(0, I)
#' rqfr(5, A)
#'
#' ## ((x^T A x) / (x^T B x))^2, x ~ N(0, I)
#' rqfr(5, A, B, power = 2) # same result with p = 2 or q = 2
#'
#' ## (x^T A x) / (x^T B x)^2, x ~ N(0, I)
#' ## Specify both p and q when the exponents do not match
#' rqfr(5, A, B, p = 1, q = 2)
#'
#' ## (x^T A x) / ((x^T B x)(x^T D x))^(1/2), x ~ N(0, I)
#' rqfmr(5, A, B, D, 1, 1/2, 1/2)
#'
#' ## (x^T A x), x ~ N(0, I)
#' rqfp(5, A)
#'
#' ## (x^T A x) (x^T B x), x ~ N(0, I)
#' rqfp(5, A, B)
#'
#' ## (x^T A x) (x^T B x) (x^T D x), x ~ N(0, I)
#' rqfp(5, A, B, D)
#'
#' ## Example with non-standard normal
#' mu <- 1:nv / nv
#' Sigma <- matrix(0.5, nv, nv)
#' diag(Sigma) <- 1
#' rqfr(5, A, mu = 1:nv / nv, Sigma = Sigma)
#'
#' ## Compare Monte Carlo sample and analytic expression
#' set.seed(3)
#' mcres <- rqfr(1000, A, p = 2)
#' mean(mcres)
#' (anres <- qfrm(A, p = 2))
#' stats::t.test(mcres, mu = anres$statistic)
#'
#' @export
#'
rqfr <- function(nit, A, B, power = 1, p = power, q = p,
                 mu = rep.int(0, n), Sigma = diag(n), use_cpp = TRUE) {
    if (missing(A)) {
        if (missing(B)) stop("Provide at least one of A and B")
        n <- dim(B)[1L]
        In <- diag(n)
        A <- In
    } else {
        n <- dim(A)[1L]
        In <- diag(n)
    }
    if (missing(B)) {
        B <- In
    }
    if (missing(p) && !missing(q)) p <- q
    if (!missing(power)) {
        if (power != p || power != q) {
            warning("power is ignored when p or q is given")
        }
    }
    rqfp(nit, A, B, p = p, q = -q, r = 0,
         mu = mu, Sigma = Sigma, use_cpp = use_cpp)
}

##### rqfmr #####
#' @rdname rqfr
#' @export
#'
rqfmr <- function(nit, A, B, D, p = 1, q = p / 2, r = q,
                  mu = rep.int(0, n), Sigma = diag(n), use_cpp = TRUE) {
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
    }
    if (missing(B)) {
        B <- In
    }
    if (missing(D)) {
        D <- In
    }
    if (missing(q) && !missing(r)) q <- r
    if (missing(p) && !missing(q)) p <- q + r
    rqfp(nit, A, B, D, p = p, q = -q, r = -r,
         mu = mu, Sigma = Sigma, use_cpp = use_cpp)
}

##### rqfp #####
#' @rdname rqfr
#' @export
#'
rqfp <- function(nit, A, B, D, p = 1, q = 1, r = 1,
                 mu = rep.int(0, n), Sigma = diag(n), use_cpp = TRUE) {
    if (!requireNamespace("mvtnorm", quietly = TRUE) && !use_cpp) {
        stop("Package 'mvtnorm' required to use this function")
    }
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
        if (missing(p)) p <- 0
    } else {
        n <- dim(A)[1L]
        In <- diag(n)
        A <- (A + t(A)) / 2
    }
    if (missing(B)) {
        B <- In
        if (missing(q)) q <- 0
    } else {
        B <- (B + t(B)) / 2
    }
    if (missing(D)) {
        D <- In
        if (missing(r)) r <- 0
    } else {
        D <- (D + t(D)) / 2
    }
    if (length(nit) > 1) nit <- length(nit)
    if (use_cpp) {
        return(rqfpE(nit, A, B, D, p, q, r, mu, Sigma))
    }
    X <- mvtnorm::rmvnorm(nit, mean = mu, sigma = Sigma)
    if (p == 0) {
        qfAp <- rep.int(1, nit)
    } else {
        qfAp <- diag(tcrossprod(tcrossprod(X, A), X)) ^ p
    }
    if (q == 0) {
        qfBq <- rep.int(1, nit)
    } else {
        qfBq <- diag(tcrossprod(tcrossprod(X, B), X)) ^ q
    }
    if (r == 0) {
        qfDr <- rep.int(1, nit)
    } else {
        qfDr <- diag(tcrossprod(tcrossprod(X, D), X)) ^ r
    }
    qfAp * qfBq * qfDr
}
