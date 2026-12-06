library(npiv)

# Recreate the two designs which exposed separate dgesdd failures. The
# actual LAPACK failure is platform dependent. Both must produce usable
# estimates with the same candidate sets and choices as the reference.
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(20261129)
stream <- .Random.seed
draw <- function(s, k, f) {
    for (j in seq_len(k)) s <- parallel::nextRNGSubStream(s)
    assign(".Random.seed", s, envir = .GlobalEnv)
    f()
}
for (id in 1:82) {
    if (id %in% c(55, 82)) {
        x <- draw(stream, 6, function() rbeta(400, 3, 3))
        e <- draw(stream, 4, function() rnorm(400))
        z <- draw(stream, 7, function() rnorm(400))
        t <- qnorm(pbeta(x, 3, 3))
        q <- sqrt(1 - .7^2)
        w <- pnorm(.7 * t + q * z)
        u <- .6 * (q * t - .7 * z) + .8 * e
        for (j in c(28, 32, 36)) {
            h <- switch(as.character(j), "28" = identity,
                        "32" = function(x) sin(2*pi*x),
                        "36" = function(x) x + exp(-200*(x-.5)^2))
            E <- function(f) integrate(function(x) f(x)*dbeta(x,3,3),
                                        0, 1, rel.tol=1e-11)$value
            y <- h(x) + .5 * sqrt(E(function(x) h(x)^2) - E(h)^2) * u
            set.seed(500000 + 100*id + j)
            before <- .Random.seed
            s <- npiv_choose_J(y, x, w, progress = FALSE)
            f <- npiv(y, x, w, X.eval = seq(min(x), max(x), length.out = 50),
                      progress = FALSE)
            stopifnot(identical(before, .Random.seed),
                      length(s$J.x.segments.set) == if (id == 55) 5 else 6,
                      length(f$beta) == if (j != 36) 4 else if (id == 55) 7 else 11,
                      all(is.finite(c(f$h.lower, f$h.upper,
                                      f$h.lower.deriv, f$h.upper.deriv))))
        }
    }
    stream <- parallel::nextRNGStream(stream)
}

# Exercise both independent fallback algorithms even on platforms whose
# primary LAPACK routines converge for the original problem matrices.
internal <- function(name) getFromNamespace(name, "npiv")
A <- matrix(rnorm(63), 7)
G <- crossprod(A)
stopifnot(isTRUE(all.equal(internal(".symmetric_inverse")(G), MASS::ginv(G))),
          isTRUE(all.equal(internal(".smallest_qr")(A), min(svd(A)$d))),
          isTRUE(all.equal(internal(".smallest_qr")(t(A)), min(svd(A)$d))))
z <- matrix(rnorm(77), 7)
se <- runif(7)
stopifnot(identical(internal(".sup")(z, se), apply(abs(z/se), 2, max)))

# Cross the block boundary and check the fixed-dimension RNG contract.
set.seed(42)
f <- npiv(y, x, w, X.eval = x[1:20], J.x.segments = 2,
          K.w.segments = 5, boot.num = 131, progress = FALSE)
after <- .Random.seed
set.seed(42)
invisible(rnorm(131 * length(y)))
stopifnot(identical(after, .Random.seed))
set.seed(42)
g <- npiv(y, x, w, X.eval = x[1:20], J.x.segments = 2,
          K.w.segments = 5, boot.num = 131, ucb.h = FALSE, progress = FALSE)
stopifnot(is.null(g$h.lower), identical(f$h.upper.deriv, g$h.upper.deriv))

# The cached coefficient blocks must agree across band requests even
# when the evaluation and selection grids have different dimensions.
set.seed(77)
a <- npiv(y, x, w, X.eval = x[1:32], boot.num = 137, progress = FALSE)
set.seed(77)
s <- npiv_choose_J(y, x, w, boot.num = 137, progress = FALSE)
stopifnot(a$J.x.segments == s$J.x.seg, is.null(s$saved))
set.seed(77)
b <- npiv(y, x, w, X.eval = x[1:32], boot.num = 137, progress = FALSE,
          ucb.deriv = FALSE)
stopifnot(identical(a$h.upper, b$h.upper), is.null(b$h.upper.deriv))

# A compact independent reference for the fixed-dimension multiplier law.
set.seed(42)
P <- internal(".spline_matrix")(x, 3, 2, "uniform", "tensor", NULL, NULL)
B <- internal(".spline_matrix")(w, 4, 5, "uniform", "tensor", NULL, NULL)
H <- t(P) %*% B %*% MASS::ginv(t(B) %*% B) %*% t(B)
M <- MASS::ginv(H %*% P) %*% H
U <- c(y - P %*% M %*% y)
Z <- replicate(131, max(abs(P[1:20, ] %*% M %*% (U * rnorm(400)) / f$asy.se)))
stopifnot(isTRUE(all.equal(f$cv, quantile(Z, .95, type = 5, names = FALSE),
                           tolerance = 1e-10)))
