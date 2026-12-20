## Refinement of the maximum likelihood estimators of the type "fj" with censoring at the end,
## where the transition matrix and the parameters of the sojourn time distributions are
## estimated jointly: the Nelder-Mead algorithm of constrOptim() may stop far from the maximum
## in dimension s (s - 2) + (number of parameters) (36 for s = 6 and 2-parameter laws), so its
## solution is refined by BFGS on an unconstrained parametrization:
## - each row of the transition matrix: its s - 2 free probabilities (the last off-diagonal one
##   is 1 minus their sum) are the softmax of s - 2 real numbers, the last logit being 0;
## - nbinom (size, prob), dweibull (q, beta), geom (prob), pois (lambda): log for the positive
##   parameters, logit for the probabilities.
## The parameter vector 'par' is laid out as in .fit.param.fj.endcensoring(): s (s - 2)
## transition probabilities (row by row), then the parameters of the distributions of the
## states j with distr[j] != "unif", in order.

.fj.par.types <- function(s, distr) {
  types <- character(0)
  for (j in seq_len(s)) {
    types <- c(types, switch(distr[j],
                             dweibull = c("logit", "log"),
                             nbinom = c("log", "logit"),
                             geom = "logit",
                             pois = "log",
                             character(0)))
  }
  types
}

.fj.to.unconstrained <- function(par, s, distr, eps = 1e-8) {
  npt <- s * (s - 2)
  z <- numeric(0)
  if (npt > 0) {
    P <- matrix(par[1:npt], nrow = s, byrow = TRUE)
    last <- pmax(1 - rowSums(P), eps)
    P <- pmax(P, eps)
    z <- as.vector(t(log(P / last)))
  }
  types <- .fj.par.types(s, distr)
  th <- par[npt + seq_along(types)]
  zt <- ifelse(types == "log", log(pmax(th, eps)), stats::qlogis(pmin(pmax(th, eps), 1 - eps)))
  c(z, zt)
}

.fj.to.constrained <- function(z, s, distr) {
  npt <- s * (s - 2)
  par <- numeric(0)
  if (npt > 0) {
    Z <- matrix(z[1:npt], nrow = s, byrow = TRUE)
    E <- exp(Z - pmax(apply(Z, 1, max), 0))
    den <- rowSums(E) + exp(-pmax(apply(Z, 1, max), 0))
    par <- as.vector(t(E / den))
  }
  types <- .fj.par.types(s, distr)
  zt <- z[npt + seq_along(types)]
  c(par, ifelse(types == "log", exp(zt), stats::plogis(zt)))
}

.fj.refine <- function(mle, logLik, s, distr) {
  f <- function(z) {
    v <- logLik(.fj.to.constrained(z, s, distr))
    if (!is.finite(v)) 1e300 else v
  }
  z0 <- .fj.to.unconstrained(mle$par, s, distr)
  opt <- tryCatch(stats::optim(z0, f, method = "BFGS", control = list(maxit = 1000)),
                  error = function(e) NULL)
  if (!is.null(opt) && is.finite(opt$value) && opt$value < mle$value) {
    mle$par <- .fj.to.constrained(opt$par, s, distr)
    mle$value <- opt$value
  }
  mle
}
