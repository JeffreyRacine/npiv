\name{npiv_choose_J}
\alias{npiv_choose_J}
\alias{npiv_choose_J.default}
\alias{npiv_choose_J.formula}
\alias{print.npiv_selection}
\alias{summary.npiv_selection}
\alias{print.summary.npiv_selection}
\title{
Data-driven Choice of Sieve Dimension for Nonparametric Instrumental Variables Estimation and Inference
}
\description{
\code{npiv_choose_J} implements the data-driven choice of sieve dimension developed in Chen, Christensen, and Kankanala (2025) for nonparametric instrumental variables estimation using a B-spline sieve. It applies to nonparametric regression as a special case.
}
\usage{
npiv_choose_J(...)
\method{npiv_choose_J}{formula}(formula, data = NULL, subset = NULL,
              na.action = "na.omit", ...)
\method{npiv_choose_J}{default}(Y,
              X,
              W,
              X.grid = NULL,
              J.x.degree = 3,
              K.w.degree = 4,
              K.w.smooth = 2,
              knots = c("uniform", "quantiles"),
              basis = c("tensor", "additive", "glp"),
              X.min = NULL,
              X.max = NULL,
              W.min = NULL,
              W.max = NULL,
              grid.num = 50,
              boot.num = 99,
              check.is.fullrank = FALSE,
              progress = TRUE, ...)
}
\arguments{
  \item{formula}{A two-part formula such as \code{y ~ x | w}.}
  \item{data}{Optional data frame containing the model variables.}
  \item{subset}{Optional observation indices or logical expression evaluated in \code{data}.}
  \item{na.action}{Missing-value handling for the joint model frame.}
  \item{...}{Arguments passed to the selected method. The formula method
  accepts the same tuning arguments as the default method.}
  \item{Y}{
  dependent variable vector.
}
  \item{X}{
  matrix of endogenous regressors.
}
  \item{W}{
  matrix of instrumental variables. Set \code{W=X} for nonparametric regression.
}
  \item{X.grid}{
  vector of grid point(s). Default uses 50 equally spaced points over the support of each \code{X} variable.
}
  \item{J.x.degree}{
  B-spline degree (integer or vector of integers of length \code{ncol(X)}) for approximating the structural function. Default is \code{degree=3} (cubic B-spline).
}
  \item{K.w.degree}{
  B-spline degree (integer or vector of integers of length \code{ncol(W)}) for estimating the nonparametric first-stage. Default is \code{degree=4} (quartic B-spline).
}
  \item{K.w.smooth}{
  non-negative integer. Basis for the nonparametric first-stage uses \eqn{2^{K.w.smooth}} more B-spline segments for each instrument than the basis approximating the structural function. Default is \code{2}. Setting \code{K.w.smooth=0} uses the same number of segments for \code{X} and \code{W}.
}
  \item{knots}{
  knots type, a character string. Options are:

  \code{quantiles} interior knots are placed at equally spaced quantiles (equal number of observations lie in each segment). 

  \code{uniform} interior knots are placed at equally spaced intervals over the support of the variable. Default option.
}
  \item{basis}{
  basis type (if \code{X} or \code{W} are multivariate), a character string. Options are:
  
  \code{tensor} tensor product basis. Default option.
  
  \code{additive} additive basis for additively separable models.
  
  \code{glp} generalized B-spline polynomial basis.
}
  \item{X.min}{
  lower bound on the support of each \code{X} variable. Default is \code{min(X)}.
}
  \item{X.max}{
  upper bound on the support of each \code{X} variable. Default is \code{max(X)}.
}
  \item{W.min}{
  lower bound on the support of each \code{W} variable. Default is \code{min(W)}.
}
  \item{W.max}{
  upper bound on the support of each \code{W} variable. Default is \code{max(W)}.
}
  \item{grid.num}{
  number of grid points for each \code{X} variable if \code{X.grid} is not provided.
}
  \item{boot.num}{
  number of bootstrap replications.
}
  \item{check.is.fullrank}{
  check that \code{X} and \code{W} have full rank. Default is \code{FALSE}.
}
  \item{progress}{
  whether to display progress bar or not. Default is \code{TRUE}.
}  
}
\details{
To reproduce the regression special case of \code{npiv} with identical
regressors and instruments, pass \code{K.w.degree = J.x.degree} and
\code{K.w.smooth = 0} to the standalone selector. Set a seed
before selection to reproduce the bootstrap draws. To obtain adaptive
bands, let \code{npiv} select the dimensions internally. Supplying both
segment counts explicitly requests fixed-dimension inference.
}
\value{
A list of class \code{npiv_selection}. Printing shows the selected dimension
and segment counts. Its summary also displays the untruncated choice,
truncation limit, largest candidate and critical value.
\item{J.x.segments.set, K.w.segments.set}{Candidate segment counts.}
\item{J.hat.max}{largest element of candidate set of sieve dimensions searched over.}
\item{J.hat.n}{second largest element of candidate set of sieve dimensions searched over.}
\item{J.hat}{bootstrap-based Lepski choice of sieve dimension.}
\item{J.tilde}{data-driven choice of sieve dimension using the method of Chen, Christensen, and Kankanala (2025). Minimum of \code{J.hat} and \code{J.hat.n}.}
\item{J.x.seg}{data-driven number of segments for \code{X} using the method of Chen, Christensen, and Kankanala (2025).}
\item{K.w.seg}{data-driven number of segments for \code{W} using the method of Chen, Christensen, and Kankanala (2025).}
\item{theta.star}{Lepski critical value used in determination of \code{J.hat}.}
}
\references{
Chen, X., T. Christensen and S. Kankanala (2025). \dQuote{Adaptive Estimation and Uniform Confidence Bands for Nonparametric Structural Functions and Elasticities.} \emph{Review of Economic Studies}, \strong{92}(1), 162--196. \doi{10.1093/restud/rdae025}
}
\author{
Jeffrey S. Racine <racinej@mcmaster.ca>, Timothy Christensen <timothy.christensen@yale.edu>
}
\seealso{
\code{\link{npiv}}
}
\examples{
data("Engel95", package = "npiv")
set.seed(5656)
choice <- npiv_choose_J(food ~ logexp | logwages, data = Engel95)
summary(choice)
choice$J.tilde

library(MASS)

## Simulate the data
n <- 10000
cov.ux <- 0.5
var.u <- 0.1
mu <- c(1,1,0)
Sigma <- matrix(c(1.0,0.85,cov.ux,
                  0.85,1.0,0.0,
                  cov.ux,0.0,1.0),
                3,3,
                byrow=TRUE)
foo <- mvrnorm(n = n,
               mu,
               Sigma)
X <- 2*pnorm(foo[,1],mean=mu[1],sd=sqrt(Sigma[1,1])) -1
W <- 2*pnorm(foo[,2],mean=mu[2],sd=sqrt(Sigma[2,2])) -1
U <- foo[,3]
## Sine structural function
h0 <- sin(pi*X)
Y <- h0 + sqrt(var.u)*U

npiv_choose_J(Y,X,W)
}
