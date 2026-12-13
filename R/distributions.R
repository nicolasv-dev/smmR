## __________________________________________________________
##
## Registry of the sojourn time distributions of the parametric models
##
## Each distribution of the support {1, 2, ...} is described once, by a list:
##   name, description, npar (1 or 2), parnames, lower, upper (bounds of the
##   parameters), d(k, par) (probability mass function at k = 1, 2, ...),
##   q(p, par) (quantile, optional), continuous (TRUE if the parameters can
##   vary continuously, so that their standard errors can be computed),
##   builtin, code (code of the distribution in the C++ simulation, built-in
##   distributions only), start(k, n) (starting value of the numerical
##   estimation, from the lengths k of the complete sojourns and their
##   numbers n, distributions declared by the user only).
## The rest of the package only uses these descriptions, so that a new
## distribution only requires a new entry (function smmDistribution()).
## __________________________________________________________

.distributions <- new.env(parent = emptyenv())

.registerDistribution <- function(entry) {
  assign(entry$name, entry, envir = .distributions)
  invisible(entry)
}

## Built-in distributions (the parameters are those of the help page of
## smmparametric(); the values of d() are those of the versions <= 1.0.7)
.registerDistribution(list(
  name = "unif", description = "Uniform", npar = 1, parnames = "n",
  lower = 1, upper = Inf,
  d = function(k, par) ifelse(k <= par[1], 1 / par[1], 0),
  q = function(p, par) ceiling((par[1] - 1) * p + 1),
  continuous = FALSE, builtin = TRUE, code = 0L))

.registerDistribution(list(
  name = "geom", description = "Geometric", npar = 1, parnames = "theta",
  lower = 0, upper = 1,
  d = function(k, par) stats::dgeom(x = k - 1, prob = par[1]),
  q = function(p, par) stats::qgeom(p = p, prob = par[1]) + 1,
  continuous = TRUE, builtin = TRUE, code = 1L))

.registerDistribution(list(
  name = "pois", description = "Poisson", npar = 1, parnames = "lambda",
  lower = 0, upper = Inf,
  d = function(k, par) stats::dpois(x = k - 1, lambda = par[1]),
  q = function(p, par) stats::qpois(p = p, lambda = par[1]) + 1,
  continuous = TRUE, builtin = TRUE, code = 2L))

.registerDistribution(list(
  name = "dweibull", description = "Discrete Weibull", npar = 2,
  parnames = c("q", "beta"), lower = c(0, 0), upper = c(1, Inf),
  d = function(k, par) DiscreteWeibull::ddweibull(x = k, q = par[1], beta = par[2], zero = FALSE),
  q = function(p, par) DiscreteWeibull::qdweibull(p = p, q = par[1], beta = par[2], zero = FALSE),
  continuous = TRUE, builtin = TRUE, code = 3L))

.registerDistribution(list(
  name = "nbinom", description = "Negative Binomial", npar = 2,
  parnames = c("alpha", "prob"), lower = c(0, 0), upper = c(Inf, 1),
  d = function(k, par) stats::dnbinom(x = k - 1, size = par[1], prob = par[2]),
  q = function(p, par) stats::qnbinom(p = p, size = par[1], prob = par[2]) + 1,
  continuous = TRUE, builtin = TRUE, code = 4L))


## Description of a distribution of the registry
.getDistribution <- function(name) {
  if (!is.character(name) || length(name) != 1 || is.na(name) ||
      !exists(name, envir = .distributions, inherits = FALSE)) {
    stop("Unknown sojourn time distribution '", name, "'. The distributions are: ",
         paste(.distributionNames(), collapse = ", "),
         " (see smmDistribution() to declare a new one)", call. = FALSE)
  }
  get(name, envir = .distributions, inherits = FALSE)
}

## Names of the distributions of the registry (built-in ones first)
.distributionNames <- function() {
  nms <- ls(.distributions)
  builtin <- vapply(nms, function(n) get(n, envir = .distributions)$builtin, logical(1))
  c(intersect(c("unif", "geom", "pois", "dweibull", "nbinom"), nms[builtin]),
    sort(nms[!builtin]))
}

## TRUE if all the distributions of the vector/matrix distr are built-in
.allBuiltin <- function(distr) {
  d <- unique(as.vector(distr[!is.na(distr)]))
  all(vapply(d, function(n) .getDistribution(n)$builtin, logical(1)))
}

## Probability mass function of the distribution 'name' at k, k >= 1
.dDistr <- function(name, k, par) {
  .getDistribution(name)$d(k, par)
}

## Quantile of order p (built-in function, or from the cumulative sum)
.qDistr <- function(name, p, par, kmax = 1e5) {
  e <- .getDistribution(name)
  if (!is.null(e$q)) {
    return(e$q(p, par))
  }
  cdf <- cumsum(e$d(seq_len(kmax), par))
  k <- which(cdf >= p)
  if (length(k)) k[1] else kmax
}

## Length K such that P(X > K) < eps (for the discretization of a distribution)
.kmaxDistr <- function(name, par, eps = 1e-12, kmax = 1e5) {
  e <- .getDistribution(name)
  if (!is.null(e$q)) {
    return(max(1, min(kmax, e$q(1 - eps, par))))
  }
  .qDistr(name, 1 - eps, par, kmax = kmax)
}


#' Sojourn time distributions of the parametric semi-Markov models
#'
#' @description Lists the sojourn time distributions available for the
#'   parametric semi-Markov models ([smmparametric], [fitsmm]), or declares a
#'   new one, which can then be used exactly as the built-in distributions to
#'   specify, simulate and estimate models.
#'
#' @details The built-in distributions, with support
#'   \eqn{\{1, 2, \dots\}}{{1, 2, ...}}, are `"unif"` (uniform on
#'   \eqn{\{1, \dots, n\}}{{1, ..., n}}), `"geom"` (geometric, parameter
#'   \eqn{\theta}{theta}), `"pois"` (Poisson shifted by 1, parameter
#'   \eqn{\lambda}{lambda}), `"dweibull"` (discrete Weibull, parameters
#'   \eqn{q} and \eqn{\beta}{beta}) and `"nbinom"` (negative binomial shifted
#'   by 1, parameters \eqn{\alpha}{alpha} and `prob`); see [smmparametric].
#'
#'   A new distribution is described by its probability mass function
#'   \eqn{f(k)}, \eqn{k = 1, 2, \dots}{k = 1, 2, ...}, depending on one or two
#'   parameters, and by the bounds of these parameters. It is then used by
#'   name in the argument `distr` of [smmparametric] and [fitsmm]:
#'   * the specification checks that the parameters are within the bounds;
#'   * the simulation discretizes the distribution on \eqn{\{1, \dots, K\}}{{1, ..., K}},
#'     with \eqn{K} such that \eqn{P(X > K) < 10^{-12}}{P(X > K) < 1e-12};
#'   * the estimation maximizes the likelihood numerically (with the censored
#'     sojourn times, if any), the parameters being transformed according to
#'     their bounds; the starting value is given by `start`;
#'   * the standard errors of [vcov()], [summary()] and [confint()] are
#'     computed from the observed Fisher information, as for the built-in
#'     distributions.
#'
#'   The new distribution is available until the end of the R session. A
#'   model refers to its distributions by their names: before using, in a new
#'   session, a model saved with a declared distribution, declare this
#'   distribution again with the same definition. Declaring again a name
#'   changes the distribution of all the models using this name. The parameters
#'   must lie in the open intervals \eqn{]lower, upper[}{]lower, upper[}.
#'
#' @param name Name of the distribution (a character string). If it is the only
#'   argument, the description of the distribution is returned.
#' @param d Probability mass function: a function `d(k, par)` of a vector `k`
#'   of integers \eqn{\geq 1}{>= 1} and of the vector `par` of the parameters,
#'   returning the probabilities \eqn{f(k)}. The probabilities must sum to 1
#'   over \eqn{\{1, 2, \dots\}}{{1, 2, ...}}.
#' @param npar Number of parameters (1 or 2).
#' @param parnames Names of the parameters, used by [coef()] and [print()].
#' @param lower,upper Bounds of the parameters (vectors of length `npar`;
#'   `-Inf` or `Inf` for no bound).
#' @param start Starting value of the parameters for the estimation: a numeric
#'   vector of length `npar`, or a function `start(k, n)` of the lengths `k`
#'   of the observed complete sojourn times and of their numbers `n`.
#' @param description Name of the distribution in the printed outputs.
#'
#' @return Called without argument, a data frame describing the available
#'   distributions. Called with `name` only, the description of this
#'   distribution (a list). Otherwise, the description of the new distribution,
#'   invisibly.
#'
#' @seealso [smmparametric], [fitsmm], [get.f]
#'
#' @examples
#' smmDistribution()
#'
#' # A binomial distribution shifted by 1 on {1, ..., 6}
#' smmDistribution("binom5", npar = 1, parnames = "prob",
#'                  d = function(k, par) dbinom(k - 1, size = 5, prob = par[1]),
#'                  lower = 0, upper = 1, start = 0.5,
#'                  description = "Binomial(5)")
#'
#' states <- c("a", "b", "c")
#' ptrans <- matrix(c(0, 0.6, 0.4,
#'                    0.5, 0, 0.5,
#'                    0.7, 0.3, 0), nrow = 3, byrow = TRUE)
#' x <- smmparametric(states = states, init = c(1/3, 1/3, 1/3),
#'                    ptrans = ptrans, type.sojourn = "fi",
#'                    distr = c("binom5", "pois", "geom"),
#'                    param = matrix(c(0.3, 2, 0.4, NA, NA, NA), nrow = 3))
#' seqs <- simulate(x, nsim = c(2000, 3000), seed = 1)
#' est <- fitsmm(seqs, states, type.sojourn = "fi",
#'               distr = c("binom5", "pois", "geom"))
#' coef(est)
#'
#' @export
smmDistribution <- function(name, d, npar = 1, parnames = NULL,
                            lower = rep(-Inf, npar), upper = rep(Inf, npar),
                            start = NULL, description = name) {

  # Without argument: the list of the distributions
  if (missing(name)) {
    nms <- .distributionNames()
    return(data.frame(
      name = nms,
      description = vapply(nms, function(n) .getDistribution(n)$description, character(1)),
      parameters = vapply(nms, function(n) paste(.getDistribution(n)$parnames, collapse = ", "),
                          character(1)),
      builtin = vapply(nms, function(n) .getDistribution(n)$builtin, logical(1)),
      row.names = NULL, stringsAsFactors = FALSE))
  }

  # With the name only: the description of the distribution
  if (missing(d)) {
    return(.getDistribution(name))
  }

  #############################
  # Checking the arguments
  #############################

  if (!(is.character(name) && length(name) == 1 && !is.na(name) && nzchar(name))) {
    stop("'name' must be a character string")
  }
  if (exists(name, envir = .distributions, inherits = FALSE) &&
      .getDistribution(name)$builtin) {
    stop("'", name, "' is a built-in distribution, which cannot be redefined")
  }
  if (!is.function(d)) {
    stop("'d' must be a function d(k, par)")
  }
  if (!(npar %in% c(1, 2))) {
    stop("'npar' must be equal to 1 or 2")
  }
  if (is.null(parnames)) {
    parnames <- paste0("par", seq_len(npar))
  }
  if (!(is.character(parnames) && length(parnames) == npar)) {
    stop("'parnames' must be a character vector of length 'npar'")
  }
  if (!(is.numeric(lower) && is.numeric(upper) && length(lower) == npar &&
        length(upper) == npar && all(lower < upper))) {
    stop("'lower' and 'upper' must be numeric vectors of length 'npar', with lower < upper")
  }
  if (is.null(start)) {
    start <- ifelse(is.finite(lower) & is.finite(upper), (lower + upper) / 2,
                    ifelse(is.finite(lower), lower + 1,
                           ifelse(is.finite(upper), upper - 1, 0)))
  }
  if (!(is.function(start) || (is.numeric(start) && length(start) == npar &&
                               all(start > lower & start < upper)))) {
    stop("'start' must be a function start(k, n) or a numeric vector of length ",
         "'npar' within the bounds")
  }

  # The probability mass function at the starting value
  p0 <- if (is.function(start)) NULL else start
  if (!is.null(p0)) {
    f <- tryCatch(d(1:1000, p0), error = function(e) e)
    if (inherits(f, "error") || !is.numeric(f) || length(f) != 1000 ||
        anyNA(f) || any(f < 0) || sum(f) > 1 + 1e-8) {
      stop("'d(k, par)' must return probabilities for k = 1, 2, ... (checked at the ",
           "starting value of the parameters)")
    }
  }

  entry <- list(name = name, description = as.character(description), npar = npar,
                parnames = parnames, lower = lower, upper = upper, d = d, q = NULL,
                continuous = TRUE, builtin = FALSE, code = NA_integer_, start = start)
  class(entry) <- "smmDistribution"
  .registerDistribution(entry)

}


#' @export
print.smmDistribution <- function(x, ...) {
  cat("Sojourn time distribution \"", x$name, "\" (", x$description, ")\n", sep = "")
  cat("Parameters: ", paste0(x$parnames, " in ]", x$lower, ", ", x$upper, "[",
                             collapse = "; "), "\n", sep = "")
  invisible(x)
}


## __________________________________________________________
## Numerical estimation of the parameters of a distribution from the numbers
## of complete sojourn times (n[k], k = 1, ..., kmax) and of censored ones
## (nc[k]: sojourn times censored after k units of time, contribution
## P(X > k)), for a distribution of the registry
## __________________________________________________________

## Transformation of the parameters according to their bounds
.toFree <- function(par, lower, upper) {
  ifelse(is.finite(lower) & is.finite(upper), stats::qlogis((par - lower) / (upper - lower)),
         ifelse(is.finite(lower), log(par - lower),
                ifelse(is.finite(upper), log(upper - par), par)))
}

.fromFree <- function(eta, lower, upper) {
  ifelse(is.finite(lower) & is.finite(upper), lower + (upper - lower) * stats::plogis(eta),
         ifelse(is.finite(lower), lower + exp(eta),
                ifelse(is.finite(upper), upper - exp(eta), eta)))
}

## Starting value of the parameters of a distribution of the registry
.startDistr <- function(e, n) {
  if (is.function(e$start)) {
    k <- which(n > 0)
    return(e$start(k, n[k]))
  }
  if (!is.null(e$start)) {
    return(e$start)
  }
  # default: middle of the bounds, or near the finite bound
  lo <- e$lower; up <- e$upper
  ifelse(is.finite(lo) & is.finite(up), (lo + up) / 2,
         ifelse(is.finite(lo), lo + 1, ifelse(is.finite(up), up - 1, 0)))
}

## Log-likelihood of the sojourn times for a distribution of the registry
.logLikDistr <- function(e, par, n, nc = NULL) {
  kmax <- length(n)
  f <- e$d(seq_len(kmax), par)
  ll <- sum(n[n > 0] * log(f[n > 0]))
  if (!is.null(nc) && any(nc > 0)) {
    surv <- pmax(1 - cumsum(f), 0) # P(X > k)
    ll <- ll + sum(nc[nc > 0] * log(surv[nc > 0]))
  }
  ll
}

.fitDistr <- function(name, n, nc = NULL) {
  e <- .getDistribution(name)
  par0 <- .startDistr(e, n)
  obj <- function(eta) {
    v <- -.logLikDistr(e, .fromFree(eta, e$lower, e$upper), n, nc)
    if (!is.finite(v)) 1e100 else v
  }
  eta0 <- .toFree(par0, e$lower, e$upper)
  opt <- stats::optim(eta0, obj, method = "BFGS", control = list(maxit = 500))
  par <- .fromFree(opt$par, e$lower, e$upper)
  c(par, rep(NA, 2 - e$npar))
}
