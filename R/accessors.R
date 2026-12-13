#' Accessors to the components of a Markov or semi-Markov model
#'
#' @description Functions to extract the components of a model specified by
#'   the user ([smmparametric], [smmnonparametric], [mm]) or of a fitted model
#'   ([fitsmm], [fitmm]), without accessing the internal structure of the
#'   objects:
#'   * `get.states()`: the state space \eqn{E};
#'   * `get.init()`: the initial distribution (of the first state for a
#'     semi-Markov model, of the first \eqn{k} states for a Markov chain of
#'     order \eqn{k});
#'   * `get.ptrans()`: the transition matrix \eqn{p} of the embedded Markov
#'     chain (semi-Markov model) or the transition matrix of the Markov chain;
#'   * `get.type.sojourn()`: the type of sojourn times (`"fij"`, `"fi"`,
#'     `"fj"` or `"f"`) of a semi-Markov model;
#'   * `get.distr()`: the sojourn time distributions of a semi-Markov model:
#'     the names of the distributions for a parametric model, their values
#'     \eqn{f(1), \dots, f(k_{max})}{f(1), ..., f(kmax)} for a non-parametric
#'     model;
#'   * `get.param()`: the parameters of the sojourn time distributions of a
#'     parametric semi-Markov model.
#'
#' @details Notation (see [smmR-package] for the complete description of the
#'   models): \eqn{s = \textrm{card}(E)}{s = card(E)}. The format of the
#'   values of `get.distr()` and `get.param()` depends on the type of sojourn
#'   times: a matrix of dimension \eqn{(s, s)} (`"fij"`), a vector of length
#'   \eqn{s} (`"fi"`, `"fj"`) or a single value (`"f"`) for the names of the
#'   distributions; an array of dimension \eqn{(s, s, 2)}, a matrix of
#'   dimension \eqn{(s, 2)} or a vector of length 2 for their parameters (see
#'   [smmparametric] and [smmnonparametric]).
#'
#'   The estimated parameters with their standard errors are also given by
#'   [coef()], [vcov()], [confint()] and [summary()] for a fitted model, and
#'   the sojourn time distributions by [get.f()].
#'
#' @param x An object of S3 class `smm` ([smmparametric] or
#'   [smmnonparametric]), `smmfit`, `mm` or `mmfit`.
#'
#' @return The component of the model described above.
#'
#' @seealso [smmparametric], [smmnonparametric], [mm], [fitsmm], [fitmm],
#'   [get.f], [coef.smm]
#'
#' @examples
#' states <- c("a", "b", "c")
#' ptrans <- matrix(c(0, 0.6, 0.4,
#'                    0.5, 0, 0.5,
#'                    0.7, 0.3, 0), nrow = 3, byrow = TRUE)
#' param <- matrix(c(0.3, 2, 0.6,
#'                   NA, NA, 0.8), nrow = 3)
#' x <- smmparametric(states = states, init = c(1/3, 1/3, 1/3),
#'                    ptrans = ptrans, type.sojourn = "fi",
#'                    distr = c("geom", "pois", "dweibull"), param = param)
#' seqs <- simulate(x, nsim = c(2000, 3000), seed = 1)
#' est <- fitsmm(sequences = seqs, states = states, type.sojourn = "fi",
#'               distr = c("geom", "pois", "dweibull"))
#'
#' get.states(est)
#' get.type.sojourn(est)
#' get.distr(est)
#' round(get.ptrans(est), 3)
#' round(get.param(est), 3)
#'
#' # Markov chain of order 1
#' m <- mm(states = c("a", "b"), init = c(0.5, 0.5), k = 1,
#'         ptrans = matrix(c(0.9, 0.1, 0.4, 0.6), nrow = 2, byrow = TRUE))
#' get.ptrans(m)
#'
#' @name accessors
NULL


.notAModel <- function(x, what) {
  stop("'x' must be an object of class 'smm', 'smmfit', 'mm' or 'mmfit' (",
       what, ")", call. = FALSE)
}


#' @rdname accessors
#' @export
get.states <- function(x) {
  UseMethod("get.states", x)
}

#' @export
get.states.smm <- function(x) x$states

#' @export
get.states.mm <- function(x) x$states

#' @export
get.states.default <- function(x) .notAModel(x, "get.states")


#' @rdname accessors
#' @export
get.init <- function(x) {
  UseMethod("get.init", x)
}

#' @export
get.init.smm <- function(x) x$init

#' @export
get.init.mm <- function(x) x$init

#' @export
get.init.default <- function(x) .notAModel(x, "get.init")


#' @rdname accessors
#' @export
get.ptrans <- function(x) {
  UseMethod("get.ptrans", x)
}

#' @export
get.ptrans.smm <- function(x) x$ptrans

#' @export
get.ptrans.mm <- function(x) x$ptrans

#' @export
get.ptrans.default <- function(x) .notAModel(x, "get.ptrans")


#' @rdname accessors
#' @export
get.type.sojourn <- function(x) {
  UseMethod("get.type.sojourn", x)
}

#' @export
get.type.sojourn.smm <- function(x) x$type.sojourn

#' @export
get.type.sojourn.default <- function(x) {
  stop("'x' must be a semi-Markov model (class 'smm' or 'smmfit')", call. = FALSE)
}


#' @rdname accessors
#' @export
get.distr <- function(x) {
  UseMethod("get.distr", x)
}

#' @export
get.distr.smm <- function(x) x$distr

#' @export
get.distr.default <- function(x) {
  stop("'x' must be a semi-Markov model (class 'smm' or 'smmfit')", call. = FALSE)
}


#' @rdname accessors
#' @export
get.param <- function(x) {
  UseMethod("get.param", x)
}

#' @export
get.param.smmparametric <- function(x) x$param

#' @export
get.param.smmnonparametric <- function(x) {
  stop("A non-parametric model has no parameters of sojourn time ",
       "distributions: use get.distr() or get.f() to get these distributions",
       call. = FALSE)
}

#' @export
get.param.default <- function(x) {
  stop("'x' must be a parametric semi-Markov model (class 'smmparametric')",
       call. = FALSE)
}
