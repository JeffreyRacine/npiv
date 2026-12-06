# All caches belong to one call. Only the segment counts vary within it.
.spline_matrix <- function(x, degree, segments, knots, basis, lo, hi,
                           at = NULL, index = 1, order = 0) {
    n <- if (is.null(at)) NROW(x) else NROW(at)
    if (degree == 0) return(matrix(as.numeric(order == 0), n, 1L))
    K <- cbind(rep(degree, NCOL(x)), rep(segments, NCOL(x)))
    P <- prodspline(x, xeval = at, K = K, knots = knots, basis = basis,
                    x.min = lo, x.max = hi, deriv.index = index, deriv = order)
    if (basis != "tensor") P <- cbind(as.numeric(order == 0), P)
    P
}

# Retain MASS's relative singular-value cutoff. Gram matrices are symmetric
# positive semidefinite, including the projected normal matrix up to roundoff.
.gram_spectrum <- function(G) {
    if (any(!is.finite(G))) stop("Non-finite spline cross-product")
    e <- eigen((G + t(G)) / 2, symmetric = TRUE)
    tol <- sqrt(.Machine$double.eps) * max(abs(e$values))
    if (any(e$values < -tol)) stop("Indefinite spline cross-product")
    keep <- e$values > tol
    list(v = e$vectors[, keep, drop = FALSE], d = e$values[keep])
}

.gram_inverse <- function(G) {
    # Preserve the historical fitted arithmetic on the usual path. If the
    # divide-and-conquer SVD fails, use the symmetric decomposition directly.
    tryCatch(ginv(G), error = function(err) .symmetric_inverse(G))
}

.symmetric_inverse <- function(G) {
    e <- .gram_spectrum(G)
    if (!length(e$d)) return(matrix(0, nrow(G), ncol(G)))
    tcrossprod(sweep(e$v, 2L, sqrt(e$d), "/"))
}

# Nonzero singular values are unchanged by dropping the outer orthonormal
# eigenvectors of the two inverse square roots. Account for omitted zeros.
.strength <- function(P, B) {
    x <- .gram_spectrum(crossprod(P))
    k <- min(ncol(P), ncol(B))
    if (length(x$d) < k) return(0)
    w <- .gram_spectrum(crossprod(B))
    if (length(w$d) < k) return(0)
    A <- crossprod(x$v, crossprod(P, B)) %*% w$v
    A <- sweep(sweep(A, 1L, sqrt(x$d), "/"), 2L, sqrt(w$d), "/")
    tryCatch(min(svd(A, nu = 0L, nv = 0L)$d),
             error = function(err) .smallest_qr(A))
}

.smallest_qr <- function(A) {
    # Independent fallback. QR reduces a rectangular matrix to a small
    # square factor. The symmetric block has eigenvalues +/- singular
    # values, without squaring the condition number.
    R <- qr.R(qr(if (nrow(A) < ncol(A)) t(A) else A, LAPACK = TRUE))
    zero <- matrix(0, nrow(R), nrow(R))
    H <- rbind(cbind(zero, R), cbind(t(R), zero))
    min(abs(eigen(H, symmetric = TRUE, only.values = TRUE)$values))
}

.sieve <- function(Y, X, W, jd, kd, knots, basis, xmin, xmax, wmin, wmax) {
    cache <- new.env(parent = emptyenv())
    # Force these before the calling function can update its selected model.
    force(jd)
    force(kd)
    structural <- function(j, at = NULL, index = 1, order = 0)
        .spline_matrix(X, jd, j, knots, basis, xmin, xmax, at, index, order)
    design <- function(j, k) {
        key <- paste(j, k)
        if (is.null(cache[[key]])) {
            P <- structural(j)
            B <- if (identical(X, W) && jd == kd && j == k &&
                     identical(xmin, wmin) && identical(xmax, wmax)) P else
                .spline_matrix(W, kd, k, knots, basis, wmin, wmax)
            cache[[key]] <- list(P = P, B = B)
        }
        cache[[key]]
    }
    fit <- function(j, k, selection = FALSE) {
        a <- design(j, k)
        if (is.null(a$beta)) {
            P <- a$P
            B <- a$B
            H <- t(P) %*% B %*% .gram_inverse(t(B) %*% B) %*% t(B)
            a$map <- .gram_inverse(H %*% P) %*% H
            a$beta <- a$map %*% Y
            a$res <- Y - P %*% a$beta
            score <- t(a$map) * c(a$res)
            a$vc <- t(score) %*% score
            a$B <- NULL
            cache[[paste(j, k)]] <- a
            if (selection) a$score <- score
        } else if (selection) {
            a$score <- t(a$map) * c(a$res)
        }
        a
    }
    keep <- function(j, k) {
        unused <- setdiff(ls(cache), paste(j, k))
        if (length(unused)) rm(list = unused, envir = cache)
    }
    list(design = design, fit = fit, structural = structural, keep = keep)
}

.variance <- function(P, fit) rowSums((P %*% fit$vc) * P)

# Draw in column order, once per block. Every candidate sees exactly the
# same multipliers. Adaptive inference restores the caller's RNG state.
.blocks <- function(n, draws, footprint, fun, preserve, progress, generate = TRUE) {
    size <- max(1L, min(128L, floor(5e5 / max(n, footprint))))
    if (progress) bar <- progress_bar$new(total = draws, width = 60,
        format = "  multiplier bootstrap [:bar] :percent eta: :eta")
    run <- function() {
        ans <- matrix(0, draws, 2L)
        for (start in seq.int(1L, draws, by = size)) {
            ids <- start:min(draws, start + size - 1L)
            z <- if (generate) matrix(rnorm(n * length(ids)), n)
            ans[ids, ] <- fun(z, ids)
            if (progress) bar$tick(length(ids))
        }
        ans
    }
    if (preserve) with_preserve_seed(run()) else run()
}

.sup <- function(z, se) .Call("npiv_column_sup", z, se, PACKAGE = "npiv")

.selection_stats <- function(models, pairs, n, draws, progress, reuse) {
    # Save only coefficient perturbations, never all n by draws multipliers.
    # Above 8 MB, regenerate the shared stream in bounded blocks instead.
    sizes <- vapply(models, function(a) nrow(a$map), 1L)
    save <- reuse && sum(sizes) * as.double(draws) <= 1e6
    blocks <- list()
    denom <- vector("list", nrow(pairs))
    observed <- numeric(nrow(pairs))
    for (i in seq_len(nrow(pairs))) {
        a <- models[[pairs[i, 1L]]]
        b <- models[[pairs[i, 2L]]]
        cov <- rowSums((a$grid %*% crossprod(a$score, b$score)) * b$grid)
        v <- a$var + b$var - 2 * cov
        # Re-evaluate cancellation-prone differences as squared norms.
        bad <- v <= sqrt(.Machine$double.eps) * (abs(a$var) + abs(b$var))
        if (any(bad)) {
            rows <- which(bad)
            size <- max(1L, floor(5e5 / n))
            for (start in seq.int(1L, length(rows), by = size)) {
                ids <- rows[start:min(length(rows), start + size - 1L)]
                delta <- tcrossprod(a$grid[ids, , drop = FALSE], a$score) -
                         tcrossprod(b$grid[ids, , drop = FALSE], b$score)
                v[ids] <- rowSums(delta^2)
            }
        }
        denom[[i]] <- NZD(sqrt(v))
        observed[i] <- max(abs((a$h - b$h) / denom[[i]]))
    }
    simulate <- function(z, ids) {
        coef <- lapply(models, function(a) a$map %*% (c(a$res) * z))
        if (save) blocks[[length(blocks) + 1L]] <<- coef
        values <- lapply(seq_along(models), function(i) models[[i]]$grid %*% coef[[i]])
        high <- numeric(ncol(z))
        for (i in seq_len(nrow(pairs))) {
            diff <- values[[pairs[i, 1L]]] - values[[pairs[i, 2L]]]
            high <- pmax(high, .sup(diff, denom[[i]]))
        }
        cbind(high, 0)
    }
    boot <- .blocks(n, draws, length(models) * nrow(models[[1L]]$grid),
                    simulate, TRUE, progress)
    saved <- if (save) lapply(seq_along(models), function(i)
        do.call(cbind, lapply(blocks, `[[`, i)))
    list(observed = observed, boot = boot[, 1L], saved = saved)
}

.band_stats <- function(models, n, draws, adaptive, progress) {
    reuse <- !is.null(models[[1L]]$saved)
    simulate <- function(z, ids) {
        level <- slope <- numeric(length(ids))
        for (a in models) {
            coef <- if (reuse) a$saved[, ids, drop = FALSE] else
                a$map %*% (c(a$res) * z)
            if (!is.null(a$level))
                level <- pmax(level, .sup(a$level %*% coef, a$se))
            if (!is.null(a$slope))
                slope <- pmax(slope, .sup(a$slope %*% coef, a$dse))
        }
        cbind(level, slope)
    }
    g <- max(NROW(models[[1L]]$level), NROW(models[[1L]]$slope))
    .blocks(n, draws, g, simulate, adaptive, progress, generate = !reuse)
}
