## This function provides for an S3 implementation of npiv.

npiv <- function(...) UseMethod("npiv")

## Default method - this function takes the minimum arguments

npiv.default <- function(Y,
                         X,
                         W,
                         X.eval=NULL,
                         X.grid=NULL,
                         alpha=0.05,
                         basis=c("tensor","additive","glp"),
                         boot.num=99,
                         check.is.fullrank=FALSE,
                         deriv.index=1,
                         deriv.order=1,
                         grid.num=50,
                         J.x.degree=3,
                         J.x.segments=NULL,
                         K.w.degree=4,
                         K.w.segments=NULL,
                         K.w.smooth=2,
                         knots=c("uniform","quantiles"),
                         progress=TRUE,
                         ucb.h=TRUE,
                         ucb.deriv=TRUE,
                         W.max=NULL,
                         W.min=NULL,
                         X.min=NULL,
                         X.max=NULL,
                         ...) {

  t0 <- Sys.time()

  est <- npivEst(Y=Y,
                 X=X,
                 W=W,
                 X.eval=X.eval,
                 X.grid=X.grid,
                 alpha=alpha,
                 basis=basis,
                 boot.num=boot.num,
                 check.is.fullrank=check.is.fullrank,
                 deriv.index=deriv.index,
                 deriv.order=deriv.order,
                 grid.num=grid.num,
                 J.x.degree=J.x.degree,
                 J.x.segments=J.x.segments,
                 K.w.degree=K.w.degree,
                 K.w.segments=K.w.segments,
                 K.w.smooth=K.w.smooth,
                 knots=knots,
                 progress=progress,
                 ucb.h=ucb.h,
                 ucb.deriv=ucb.deriv,
                 W.max=W.max,
                 W.min=W.min,
                 X.min=X.min,
                 X.max=X.max,
                 ...)

  t1 <- Sys.time()

  ## Add results to estimated object.

  est$call <- match.call()
  est$call[[1L]] <- quote(npiv)
  est$ptm <- as.numeric(difftime(t1,t0,units="secs"))
  est$alpha=alpha
  est$basis=basis
  est$boot.num=boot.num
  est$check.is.fullrank=check.is.fullrank
  est$grid.num=grid.num
  est$knots=knots
  est$progress=progress
  est$W.max=W.max
  est$W.min=W.min
  est$X.min=X.min
  est$X.max=X.max

  ## Return object of type npiv

  class(est) <- "npiv"
  return(est)

}

# Use one model frame so missing values and subsets affect all three parts
# alike. Keep only structural terms for prediction, including fitted transforms.
.npiv_frame <- function(formula, data, subset, na.action) {
    f <- as.Formula(formula)
    if (!identical(as.integer(length(f)), c(1L, 2L)))
        stop("Use a formula of the form y ~ x | w")
    mf <- eval(substitute(model.frame(f, data = data, subset = S,
                                      na.action = na.action), list(S = subset)))
    tx <- terms(f, lhs = 0, rhs = 1, data = data)
    full <- attr(mf, "terms")
    idx <- match(as.list(attr(tx, "variables")), as.list(attr(full, "variables")))
    if (anyNA(idx)) stop("Cannot identify the structural terms")
    attr(tx, "predvars") <- as.call(as.list(attr(full, "predvars"))[idx])
    xm <- model.matrix(f, mf, rhs = 1)
    wm <- model.matrix(f, mf, rhs = 2)
    info <- list(terms = tx, levels = .getXlevels(tx, mf),
                 contrasts = attr(xm, "contrasts"))
    list(Y = model.response(mf), X = .npiv_columns(xm),
         W = .npiv_columns(wm), info = info)
}

.npiv_columns <- function(m) {
    m[, attr(m, "assign") != 0L, drop = FALSE]
}

.npiv_newdata <- function(info, newdata, na.action) {
    absent <- setdiff(all.vars(info$terms), names(newdata))
    if (length(absent))
        stop("Missing structural variable(s) in newdata: ", paste(absent, collapse = ", "))
    mf <- model.frame(info$terms, newdata, na.action = na.action,
                      xlev = info$levels)
    .npiv_columns(model.matrix(info$terms, mf, contrasts.arg = info$contrasts))
}

npiv.formula <- function(formula, data=NULL, newdata=NULL, subset=NULL,
                         na.action="na.omit", call, ...) {
    m <- .npiv_frame(formula, data, substitute(subset), na.action)
    xe <- if (!is.null(newdata)) .npiv_newdata(m$info, newdata, na.action)
    est <- npiv.default(Y = m$Y, X = m$X, W = m$W, X.eval = xe, ...)
    est$call <- match.call()
    est$call[[1L]] <- quote(npiv)
    est$formula <- formula
    est$prediction <- m$info
    est
}

fitted.npiv <- function(object, ...){
   return(object$h)
}

residuals.npiv <- function(object, ...) {
   return(object$residuals)
}

predict.npiv <- function(object, newdata, ...) {
    if (missing(newdata) || is.null(newdata)) return(fitted(object))
    if (is.data.frame(newdata) && !is.null(object$formula)) {
        info <- object$prediction
        if (is.null(info)) {
            # Older objects have no saved prediction terms.
            info <- list(terms = terms(as.Formula(object$formula), lhs = 0, rhs = 1))
            if (any(!vapply(as.list(attr(info$terms, "variables"))[-1], is.name, TRUE)))
                stop("Refit this model to predict with transformed variables")
        }
        newdata <- .npiv_newdata(info, newdata, na.pass)
        if (!identical(colnames(newdata), colnames(object$X)))
            stop("Structural model columns differ from the fitted model")
    }
    x <- as.matrix(newdata)
    if (!is.numeric(x) || ncol(x) != NCOL(object$X))
        stop("Supply one numeric column per fitted structural predictor")
    ok <- complete.cases(x)
    ans <- matrix(NA_real_, nrow(x), 1L)
    if (!any(ok)) return(ans)
    P <- .spline_matrix(object$X, object$J.x.degree, object$J.x.segments,
                        object$knots[1L], object$basis[1L], object$X.min,
                        object$X.max, x[ok, , drop = FALSE])
    ans[ok, ] <- P %*% object$beta
    ans
}

print.npiv <- function(x, ...) {
    cat("Nonparametric IV model\n",
        "Training observations: ", x$nobs, "\n",
        "Structural predictors: ", x$ndim, "\n", sep = "")
    if (!x$trainiseval) cat(sprintf("Evaluation points: %d\n", x$nevalobs))
    invisible(x)
}

.npiv_call <- function(call) {
    width <- max(20L, getOption("width") - 2L)
    cat("Call\n", paste(strwrap(paste(deparse(call), collapse = " "),
                              width = width, exdent = 2L), collapse = "\n"),
        "\n\n", sep = "")
}

summary.npiv <- function(object, ...) {
    .npiv_call(object$call)
    print(object)
    cat("\nB-spline basis\n")
    print(rbind(Structural = c(Degree = object$J.x.degree,
                                Segments = object$J.x.segments),
                Instrument = c(object$K.w.degree, object$K.w.segments)))
    cat(sprintf("\nEstimation time: %.1f seconds\n", object$ptm[1]))
    invisible(NULL)
}

## End of S3 definitions, "workhorse" functions follow

## Nonparametric IV estimation and UCB construction.  If sieve
## dimension is not provided by the user, it is determined using the
## method of Chen, Christensen and Kankanala (2024, CCK) and UCBs are
## constructed as in CCK. If sieve dimension is provided, then UCBs
## are constructed using the method of Chen and Christensen (2018).
## We follow the notation of CCK and append .x and .w where needed for
## clarity (described further below).

npivEst <- function(Y,
                    X,
                    W,
                    X.eval=NULL,
                    X.grid=NULL,
                    alpha=0.05,
                    basis=c("tensor","additive","glp"),
                    boot.num=99,
                    check.is.fullrank=FALSE,
                    deriv.index=1,
                    deriv.order=1,
                    grid.num=50,
                    J.x.degree=3,
                    J.x.segments=NULL,
                    K.w.degree=4,
                    K.w.segments=NULL,
                    K.w.smooth=2,
                    knots=c("uniform","quantiles"),
                    progress=TRUE,
                    ucb.h=TRUE,
                    ucb.deriv=TRUE,
                    W.max=NULL,
                    W.min=NULL,
                    X.min=NULL,
                    X.max=NULL) {

    ## Match variable arguments to ensure they are valid

    basis <- match.arg(basis)
    knots <- match.arg(knots)

    ## Conduct some basic error checking to test for valid input

    if(missing(Y)) stop(" must provide Y")
    if(missing(X)) stop(" must provide X")
    if(missing(W)) stop(" must provide W")
    if(K.w.degree < 0) stop("K.w.degree must be a non-negative integer")
    if(J.x.degree < 0) stop("J.x.degree must be a non-negative integer")
    if(!is.null(K.w.segments) && K.w.segments <= 0) stop("K.w.segments must be a positive integer")
    if(!is.null(J.x.segments) && J.x.segments <= 0) stop("J.x.segments must be a positive integer")

    ## If specified, check that passed objects are of full rank

    if(check.is.fullrank) {
        if(!is.fullrank(Y)) stop("Y is not of full column rank")
        if(!is.fullrank(X)) stop("X is not of full column rank")
        if(!is.fullrank(W)) stop("W is not of full column rank")
    }

    regression <- identical(X, W)
    data.driven <- is.null(J.x.segments) || (!regression && is.null(K.w.segments))
    if (regression) {
        K.w.degree <- J.x.degree
        K.w.smooth <- 0
        K.w.segments <- J.x.segments
    }
    engine <- .sieve(Y, X, W, J.x.degree, K.w.degree, knots, basis,
                     X.min, X.max, W.min, W.max)
    if (data.driven) {
        sel <- .choose(Y, X, W, X.grid, J.x.degree, K.w.degree, K.w.smooth,
                       knots, basis, X.min, X.max, W.min, W.max, grid.num,
                       boot.num, check.is.fullrank, progress, engine, reuse = ucb.h || ucb.deriv)
        J.x.segments <- sel$J.x.seg
        K.w.segments <- sel$K.w.seg
    }
    if (K.w.degree + K.w.segments < J.x.degree + J.x.segments)
        stop("K.w.degree+K.w.segments must be >= J.x.degree+J.x.segments")

    js <- J.x.segments
    ks <- K.w.segments
    adjustment <- 0
    if (data.driven && (ucb.h || ucb.deriv)) {
        js <- sel$J.x.segments.set
        if (length(js) > 2L)
            js <- js[js <= max(J.x.segments, js[length(js) - 2L])]
        ks <- sel$K.w.segments.set[seq_along(js)]
        adjustment <- max(0, log(log(sel$J.tilde))) * sel$theta.star
    }
    engine$keep(js, ks)
    fit <- engine$fit(J.x.segments, K.w.segments)
    beta <- fit$beta
    level <- function(j, a) {
        if (is.null(X.eval)) a$P else engine$structural(j, X.eval)
    }
    slope <- function(j) engine$structural(j, X.eval, deriv.index, deriv.order)
    P <- level(J.x.segments, fit)
    D <- slope(J.x.segments)
    h <- P %*% beta
    h.deriv <- D %*% beta
    asy.se <- sqrt(abs(.variance(P, fit)))
    asy.se.deriv <- sqrt(abs(.variance(D, fit)))

    if (ucb.h || ucb.deriv) {
      models <- lapply(seq_along(js), function(i) {
          j <- js[i]
          a <- engine$fit(j, ks[i])
          out <- list(map = a$map, res = a$res)
          if (data.driven) out$saved <- sel$saved[[i]]
          if (ucb.h) {
              out$level <- if (j == J.x.segments) P else level(j, a)
              out$se <- NZD(if (j == J.x.segments) asy.se else
                            sqrt(abs(.variance(out$level, a))))
          }
          if (ucb.deriv) {
              out$slope <- if (j == J.x.segments) D else slope(j)
              out$dse <- NZD(if (j == J.x.segments) asy.se.deriv else
                             sqrt(abs(.variance(out$slope, a))))
          }
          out
      })
      z <- .band_stats(models, length(Y), boot.num, data.driven, progress)
      critical <- function(x) quantile(x, 1 - alpha, type = 5, names = FALSE) + adjustment
      if (ucb.h) cv <- critical(z[, 1L])
      if (ucb.deriv) cv.deriv <- critical(z[, 2L])

      ## Compute UCBs

      if(ucb.h) {
        h.lower <- h - cv * asy.se
        h.upper <- h + cv * asy.se
      } else {
        h.lower <- h.upper <- cv <- NULL
      }
      if(ucb.deriv) {
        h.lower.deriv <- h.deriv - cv.deriv * asy.se.deriv
        h.upper.deriv <- h.deriv + cv.deriv * asy.se.deriv
      } else {
        h.lower.deriv <- h.upper.deriv <- cv.deriv <- NULL
      }

    } else {
      h.lower <- h.upper <- cv <- NULL
      h.lower.deriv <- h.upper.deriv <- cv.deriv <- NULL
    }

    ## Return a list with various objects that might be of interest to
    ## the user

    return(list(J.x.degree=J.x.degree,
                J.x.segments=J.x.segments,
                K.w.degree=K.w.degree,
                K.w.segments=K.w.segments,
                asy.se=asy.se,
                beta=beta,
                cv.deriv=cv.deriv,
                cv=cv,
                deriv.asy.se=asy.se.deriv,
                deriv.index=deriv.index,
                deriv.order=deriv.order,
                deriv=h.deriv,
                h.lower.deriv=h.lower.deriv,
                h.lower=h.lower,
                h.upper.deriv=h.upper.deriv,
                h.upper=h.upper,
                h=h,
                nevalobs=if(!is.null(X.eval)){NROW(X.eval)}else{NULL},
                nobs=NROW(X),
                ndim=NCOL(X),
                residuals=fit$res,
                trainiseval=if(!is.null(X.eval)){FALSE}else{TRUE},
                Y=Y,
                X=X,
                X.eval=if(!is.null(X.eval)){X.eval}else{X},
                W=W))

}

## Function for determining optimal spline complexity for the
## nonparametric IV estimation of Chen, Christensen and Kankanala
## (2024). Notation-wise, I try to follow their notation closely, and
## append .x and .w where needed for clarity (described further
## below).

npivJ <- function(Y,
                  X,
                  W,
                  X.grid=NULL,
                  J.x.degree=3,
                  K.w.degree=4,
                  J.x.segments.set=c(2,4,8,16,32,64)-1,
                  K.w.segments.set=c(2,4,8,16,32,64)-1,
                  knots=c("uniform","quantiles"),
                  basis=c("tensor","additive","glp"),
                  X.min=NULL,
                  X.max=NULL,
                  W.min=NULL,
                  W.max=NULL,
                  grid.num=50,
                  boot.num=99,
                  alpha=0.5,
                  check.is.fullrank=FALSE,
                  progress=TRUE, engine, reuse) {

    ## Match variable arguments to ensure they are valid

    basis <- match.arg(basis)
    knots <- match.arg(knots)

    ## Conduct some basic error checking to test for valid input

    if(missing(Y)) stop(" must provide Y")
    if(missing(X)) stop(" must provide X")
    if(missing(W)) stop(" must provide W")
    if(K.w.degree < 0) stop("K.w.degree must be a non-negative integer")
    if(J.x.degree < 0) stop("J.x.degree must be a non-negative integer")
    if(alpha <=0 || alpha >=1) stop("alpha must lie in (0,1)")

    ## If specified, check that passed objects are of full rank

    if(check.is.fullrank) {
        if(!is.fullrank(Y)) stop("Y is not of full column rank")
        if(!is.fullrank(X)) stop("X is not of full column rank")
        if(!is.fullrank(W)) stop("W is not of full column rank")
    }

    ## Generate X.grid if not provided - pretty naive if multivariate
    ## X exists but easy on memory - user can pass a better object in
    ## such instances, so this is mainly for the univariate case (need
    ## to cast X as a matrix in case a vector is passed).

    if(is.null(X.grid)) {
        X.grid <- matrix(NA,grid.num,NCOL(X))
        for(nc in 1:NCOL(X)) X.grid[,nc] <- seq(min(as.matrix(X)[,nc]),max(as.matrix(X)[,nc]),length=grid.num)
    }

    ## See function npiv() in R code npiv.R for descriptions...

    count <- length(J.x.segments.set)
    if (count < 2L) stop("At least two feasible sieve dimensions are needed")
    pairs <- t(utils::combn(seq_len(count), 2L))
    engine$keep(J.x.segments.set, K.w.segments.set)
    models <- lapply(seq_len(count), function(i) {
        j <- J.x.segments.set[i]
        a <- engine$fit(j, K.w.segments.set[i], selection = TRUE)
        a$grid <- engine$structural(j, X.grid)
        a$h <- a$grid %*% a$beta
        a$var <- .variance(a$grid, a)
        a
    })
    stat <- .selection_stats(models, pairs, length(Y), boot.num, progress, reuse)
    theta.star <- quantile(stat$boot, 1 - alpha, type = 5, names = FALSE)
    rejected <- pairs[stat$observed > 1.1 * theta.star, 1L]
    J.seg <- J.x.segments.set[min(setdiff(seq_len(count), rejected))]

    J.hat <- dimbs(basis = basis, degree = rep(J.x.degree,NCOL(X)), segments = rep(J.seg,NCOL(X)))

    ## Compute truncated value (second-largest element of
    ## J.x.segments.set)

    J.seg.n <- max(J.x.segments.set[-which.max(J.x.segments.set)])
    J.hat.n <- (J.seg.n + J.x.degree)^NCOL(X)

    ## Take the minimum

    J.x.seg <- min(J.seg, J.seg.n)
    J.tilde <- min(J.hat, J.hat.n)
    K.w.seg <- K.w.segments.set[which(J.x.segments.set == J.x.seg)]

    ## Return a list with various objects that might be of interest to
    ## the user

    return(list(J.tilde=J.tilde,
                J.hat=J.hat,
                J.hat.n=J.hat.n,
                J.x.seg=J.x.seg,
                K.w.seg=K.w.seg,
                theta.star=theta.star, saved=stat$saved))

}

## Function for determining upper limit of grid of J values for the
## nonparametric IV estimation of Chen, Christensen and Kankanala
## (2024). Notation-wise, I try to follow their notation closely, and
## append .x and .w where needed for clarity (described further
## below).

npiv_Jhat_max <- function(X,
                          W,
                          J.x.degree=3,
                          K.w.degree=4,
                          K.w.smooth=2,
                          knots=c("uniform","quantiles"),
                          basis=c("tensor","additive","glp"),
                          X.min=NULL,
                          X.max=NULL,
                          W.min=NULL,
                          W.max=NULL,
                          check.is.fullrank=FALSE,
                          progress=TRUE, engine) {

  ## Match variable arguments to ensure they are valid

  basis <- match.arg(basis)
  knots <- match.arg(knots)

  ## Conduct some basic error checking to test for valid input

  if(missing(X)) stop(" must provide X")
  if(missing(W)) stop(" must provide W")
  if(K.w.degree < 0) stop("K.w.degree must be a non-negative integer")
  if(J.x.degree < 0) stop("J.x.degree must be a non-negative integer")

  ## If specified, check that passed objects are of full rank

  if(check.is.fullrank) {
    if(!is.fullrank(X)) stop("X is not of full column rank")
    if(!is.fullrank(W)) stop("W is not of full column rank")
  }

  ## Generate set of J K combinations given input J.x.degree and
  ## K.w.degree to search over up to a maximum resolution level of
  ## log(n, base = (2 * dim(X))), which will have a singular
  ## denominator matrix

  L.max <- max(floor(log(NROW(X), base = 2 * NCOL(X))), 3)
  J.x.segments.set <- (2^(0:L.max))
  K.w.segments.set <- (2^(0:L.max+K.w.smooth))

  if (K.w.degree < J.x.degree) stop("K.w.degree must be >= J.x.degree")
  # Only the first upward crossing determines the candidate set. Once
  # found, larger trial bases cannot affect the result. Two consecutive
  # exceedances also freeze the original search when it starts above cutoff.
  limit <- 10 * sqrt(NROW(X))
  floor.term <- (0.1 * log(NROW(X)))^4
  L.hat.max <- L.max
  above <- logical(L.max)
  for (ii in seq_len(L.max)) {
      # Preserve the original two-step guard if the first trial already
      # exceeds the cutoff but the second does not.
      if (ii > 2L && above[ii - 2L]) {
          above[ii] <- above[ii - 1L]
          next
      }
      j <- J.x.segments.set[ii]
      dim <- dimbs(basis, rep(J.x.degree, NCOL(X)), rep(j, NCOL(X)))
      scale <- dim * sqrt(log(dim))
      if (identical(X, W)) {
          exceeds <- scale * max(floor.term, 1 / max(1, floor.term)) > limit
      } else if (scale * floor.term > limit) {
          exceeds <- TRUE
      } else {
          a <- engine$design(j, K.w.segments.set[ii])
          exceeds <- scale * max(floor.term, 1 / .strength(a$P, a$B)) > limit
      }
      if (ii > 1L && exceeds) {
          if (!above[ii - 1L]) L.hat.max <- ii - 1L
          break
      }
      above[ii] <- exceeds
  }

  J.x.segments.set <- J.x.segments.set[1:L.hat.max]
  K.w.segments.set <- K.w.segments.set[1:L.hat.max]

  J.hat.max <- dimbs(basis = basis, degree = rep(J.x.degree,NCOL(X)), segments = rep(max(J.x.segments.set),NCOL(X)))

  alpha.hat <- min(0.5, sqrt(log(J.hat.max)/J.hat.max))

  ## Return a list with various objects that might be of interest to
  ## the user

  return(list(J.x.segments.set=J.x.segments.set,
              K.w.segments.set=K.w.segments.set,
              J.hat.max=J.hat.max,
              alpha.hat=alpha.hat))

}

## Function for determining optimal spline complexity for the
## nonparametric IV estimation of Chen, Christensen and Kankanala
## (2024). Notation-wise, I try to follow their notation closely, and
## append .x and .w where needed for clarity (described further
## below).

npiv_choose_J <- function(...) UseMethod("npiv_choose_J")

npiv_choose_J.formula <- function(formula, data = NULL, subset = NULL,
                                  na.action = "na.omit", ...) {
    m <- .npiv_frame(formula, data, substitute(subset), na.action)
    npiv_choose_J.default(m$Y, m$X, m$W, ...)
}

print.npiv_selection <- function(x, ...) {
    cat(sprintf("Selected sieve dimension (J): %d\n", x$J.tilde))
    cat(sprintf("Structural segments: %d\n", x$J.x.seg))
    cat(sprintf("Instrument segments: %d\n", x$K.w.seg))
    invisible(x)
}

summary.npiv_selection <- function(object, ...) {
    structure(object, class = "summary.npiv_selection")
}

print.summary.npiv_selection <- function(x, ...) {
    print.npiv_selection(x)
    cat("Lepski choice:", x$J.hat,
        "\nTruncation limit:", x$J.hat.n,
        "\nLargest candidate:", x$J.hat.max,
        "\nCritical value:", format(x$theta.star), "\n")
    invisible(x)
}

npiv_choose_J.default <- function(Y,
                          X,
                          W,
                          X.grid=NULL,
                          J.x.degree=3,
                          K.w.degree=4,
                          K.w.smooth=2,
                          knots=c("uniform","quantiles"),
                          basis=c("tensor","additive","glp"),
                          X.min=NULL,
                          X.max=NULL,
                          W.min=NULL,
                          W.max=NULL,
                          grid.num=50,
                          boot.num=99,
                          check.is.fullrank=FALSE,
                          progress=TRUE, ...) {
  if (...length()) stop("Unused arguments in npiv_choose_J()")

  basis <- match.arg(basis)
  knots <- match.arg(knots)
  engine <- .sieve(Y, X, W, J.x.degree, K.w.degree, knots, basis,
                   X.min, X.max, W.min, W.max)
  .choose(Y, X, W, X.grid, J.x.degree, K.w.degree, K.w.smooth, knots,
          basis, X.min, X.max, W.min, W.max, grid.num, boot.num,
          check.is.fullrank, progress, engine)
}

.choose <- function(Y, X, W, X.grid, J.x.degree, K.w.degree, K.w.smooth,
                    knots, basis, X.min, X.max, W.min, W.max, grid.num,
                    boot.num, check.is.fullrank, progress, engine, reuse = FALSE) {

  tmp1 <- npiv_Jhat_max(X,
                        W,
                        J.x.degree=J.x.degree,
                        K.w.degree=K.w.degree,
                        K.w.smooth=K.w.smooth,
                        knots=knots,
                        basis=basis,
                        X.min=X.min,
                        X.max=X.max,
                        W.min=W.min,
                        W.max=W.max,
                        check.is.fullrank=check.is.fullrank,
                        progress=progress, engine=engine)

  ## Compute data-driven choice via bootstrap

  tmp2 <- npivJ(Y,
                X,
                W,
                X.grid,
                J.x.degree=J.x.degree,
                K.w.degree=K.w.degree,
                J.x.segments.set=tmp1$J.x.segments.set,
                K.w.segments.set=tmp1$K.w.segments.set,
                knots=knots,
                basis=basis,
                X.min=X.min,
                X.max=X.max,
                W.min=W.min,
                W.max=W.max,
                grid.num=grid.num,
                boot.num=boot.num,
                alpha=tmp1$alpha.hat,
                check.is.fullrank=check.is.fullrank,
                progress=progress, engine=engine, reuse=reuse)

  ## Return a list with various objects that might be of interest to
  ## the user

  ans <- structure(list(J.hat.max=tmp1$J.hat.max,
              J.hat.n=tmp2$J.hat.n,
              J.hat=tmp2$J.hat,
              J.tilde=tmp2$J.tilde,
              J.x.seg=tmp2$J.x.seg,
              K.w.seg=tmp2$K.w.seg,
              J.x.segments.set=tmp1$J.x.segments.set,
              K.w.segments.set=tmp1$K.w.segments.set,
              theta.star=tmp2$theta.star), class = "npiv_selection")
  if (reuse) ans$saved <- tmp2$saved
  ans

}

## Add a simple plot method for npiv objects to plot estimates and uniform
## confidence bands obtained via bootstrapping

plot.npiv <- function(x, type = c("func", "deriv"), showdata = FALSE, ...) {
  
  type <- match.arg(type)
  if(is.vector(x$X.eval) == FALSE && ncol(x$X.eval) > 1) stop("simple npiv plot method only works for univariate X")
  ## If data is unordered then order it so that lines appear correctly
  if(type == "func") {
    
    ylim <- range(c(x$h, x$h.lower, x$h.upper))
    plot(x$X.eval[order(x$X.eval)], x$h[order(x$X.eval)], ylim = ylim, type = "l", col = "blue", xlab = "X", ylab = "Function", ...)
    if(showdata == TRUE){
      points(x$X, x$Y, cex=0.25, col = "lightgrey")
      lines(x$X.eval[order(x$X.eval)], x$h[order(x$X.eval)], type = "l", col = "blue", ...)
    }
    lines(x$X.eval[order(x$X.eval)], x$h.lower[order(x$X.eval)], col = "red", lty = 2)
    lines(x$X.eval[order(x$X.eval)], x$h.upper[order(x$X.eval)], col = "red", lty = 2)
    legend("topright", legend = c("Estimate", "Confidence Band"), col = c("blue", "red"), lty = c(1, 2),bty="n")
    
  } else {
    
    ylim <- range(c(x$deriv, x$h.lower.deriv, x$h.upper.deriv))
    plot(x$X.eval[order(x$X.eval)], x$deriv[order(x$X.eval)], ylim = ylim, type = "l", col = "blue", xlab = "X", ylab = "Derivative", ...)
    lines(x$X.eval[order(x$X.eval)], x$h.lower.deriv[order(x$X.eval)], col = "red", lty = 2)
    lines(x$X.eval[order(x$X.eval)], x$h.upper.deriv[order(x$X.eval)], col = "red", lty = 2)
    legend("topright", legend = c("Estimate", "Confidence Band"), col = c("blue", "red"), lty = c(1, 2),bty="n")
    
  }
  
}

