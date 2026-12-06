library(npiv)
data("Engel95", package = "npiv")
set.seed(5656)
fm1 <- npiv(food ~ logexp | logwages, data = Engel95)
p <- predict(fm1, newdata = Engel95)
same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b),
                                       tolerance = 1e-10))
stopifnot(same(p, fitted(fm1)), same(predict(fm1), p),
          same(predict(fm1, Engel95["logexp"]), p),
          same(predict(fm1, Engel95$logexp), p),
          same(predict(fm1, Engel95[1, ]), p[1]),
          inherits(try(predict(fm1, Engel95["food"]), silent = TRUE), "try-error"))
d <- Engel95[9:1, ]
d$logexp[2] <- NA_real_
d$logwages[] <- NA_real_
stopifnot(same(predict(fm1, d), replace(p[9:1], 2, NA_real_)))
old <- fm1
old$prediction <- NULL
stopifnot(same(predict(old, Engel95), p))

f <- food ~ logexp | logwages
kids <- subset(Engel95, nkids == 1)
set.seed(123)
a <- npiv_choose_J(f, data = Engel95, subset = nkids == 1, progress = FALSE)
set.seed(123)
b <- npiv_choose_J(Y = kids$food, X = kids$logexp, W = kids$logwages,
                   progress = FALSE)
set.seed(123)
g <- npiv(f, data = kids, newdata = kids[1:3, ], progress = FALSE)
stopifnot(inherits(a, "npiv_selection"), isTRUE(all.equal(a, b)),
          a$J.x.seg == g$J.x.segments, a$K.w.seg == g$K.w.segments,
          same(predict(g, kids[1:3, ]), fitted(g)))
options(width = 48)
stopifnot(max(nchar(capture.output(summary(g)))) <= 48,
          max(nchar(capture.output(print(summary(a))))) <= 48)

# A transformation fitted on the full sample must also work on a single row.
g <- npiv(food ~ scale(logexp) - 1 | logwages, data = kids,
          J.x.segments = 2, K.w.segments = 5, knots = "quantiles",
          ucb.h = FALSE, ucb.deriv = FALSE)
stopifnot(same(predict(g, kids[10, ]), fitted(g)[10]))
for (basis in c("tensor", "additive", "glp")) {
    g <- npiv(food ~ logexp + logwages | logexp + logwages, data = kids,
              basis = basis, J.x.segments = 1, K.w.segments = 1,
              ucb.h = FALSE, ucb.deriv = FALSE)
    stopifnot(same(predict(g, kids[5:1, c("logwages", "logexp")]),
                   fitted(g)[5:1]))
}
m <- npiv(kids$food, kids$logexp, kids$logwages, J.x.segments = 2,
          K.w.segments = 5, ucb.h = FALSE, ucb.deriv = FALSE)
stopifnot(same(predict(m, as.matrix(kids["logexp"])), fitted(m)))
