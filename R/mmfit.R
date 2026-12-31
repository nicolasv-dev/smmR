mmfit <- function(mm, M, logLik, sequences) {
  
  ans <- mm
  ans$M <- M
  ans$logLik <- logLik
  ans$sequences <- sequences
  
  class(ans) <- c("mmfit", class(ans))
  
  return(ans)
  
}


#' Function to check if an object is of class `mmfit`
#' 
#' @description `is.mmfit` returns `TRUE` if `x` is an object of 
#'   class `mmfit`.
#' 
#' @param x An arbitrary R object.
#' @return `is.mmfit` returns `TRUE` or `FALSE` depending on whether `x` is an 
#'   object of class `mmfit` or not.
#' 
#' @examples
#' x <- mm(states = c("a", "b"), init = c(0.5, 0.5), k = 1,
#'         ptrans = matrix(c(0.9, 0.1, 0.3, 0.7), nrow = 2, byrow = TRUE))
#'
#' seqs <- simulate(x, nsim = 2000, seed = 1)
#' est <- fitmm(sequences = seqs, states = c("a", "b"), k = 1)
#' is.mmfit(est)
#' is.mmfit(x)
#'
#' @export
#' 
is.mmfit <- function(x) {
  inherits(x, "mmfit")
}


# Method to get the number of parameters
# (useful for the computation of criteria such as AIC and BIC)
.get.Kpar.mmfit <- function(x) {
  NextMethod(x)
}




#' Log-likelihood Function
#' 
#' @description Computation of the log-likelihood for a Markov model.
#' 
#' @param x An object of class `mmfit`.
#' @param sequences A list of vectors representing the sequences for which the 
#'   log-likelihood will be computed based on `x`.
#' @return Value of the log-likelihood.
#' 
#' @noRd
#' 
#' @export
#' 
logLik.mmfit <- function(object, ...) {
  
  # Computing a new value of log-likelihood based on the parameter sequences
  sequences <- .getSequences(...)
  if (!is.null(sequences)) {
    
    .checkSequences(sequences = sequences, states = object$states)
    
    NextMethod(object)
    
  } else {# Return the value of the log-likelihood
    
    return(.asLogLik(object$logLik, object, nobs = object$M))
    
  }
  
}


#' Simulates Markov chains
#' 
#' @description Simulates sequences from a fitted Markov model.
#' 
#' @details Notation (see [smmR-package] for the complete description of the models):
#'   \eqn{(Z_n)_{n \in \mathbb{N}}}{(Z_n), n in N} is a Markov chain of order
#'   \eqn{k} on \eqn{E}, with \eqn{s = \textrm{card}(E)}{s = card(E)}, initial
#'   distribution `init` and transition matrix `ptrans` of dimension \eqn{(s^k,
#'   s)}.
#'
#'   If `nsim` is a single integer then a chain of that length is 
#'   produced. If `nsim` is a vector of integers, then `length(nsim)` 
#'   sequences are generated with respective lengths.
#' 
#' @param object An object of class `mmfit`.
#' @param nsim An integer or vector of integers (for multiple sequences) 
#'   specifying the length of the sequence(s), unless
#'   `sequence_size` is given.
#' @param seed Optional. Seed of the random number generator (an integer
#'   between 0 and `.Machine$integer.max`): the simulation is reproducible,
#'   and the state of the random number generator of the session is restored
#'   after the simulation. If no `seed` is given, the seed is drawn from the
#'   random number generator of the session, so that `set.seed()` makes the
#'   simulation reproducible.
#' @param sequence_size Optional. If it is given, `nsim` is the number of
#'   sequences and `sequence_size` their length: a positive integer, or a vector
#'   of `nsim` positive integers (one length per sequence).
#' @param ... Not used: an unknown argument is an error.
#' @return A list of vectors representing the sequences.
#' 
#' @seealso [mm], [fitmm]
#' 
#' @examples
#' x <- mm(states = c("a", "b"), init = c(0.5, 0.5), k = 1,
#'         ptrans = matrix(c(0.9, 0.1, 0.3, 0.7), nrow = 2, byrow = TRUE))
#'
#' seqs <- simulate(x, nsim = 2000, seed = 1)
#' est <- fitmm(sequences = seqs, states = c("a", "b"), k = 1)
#'
#' # Sequence simulated from the estimated model
#' head(simulate(est, nsim = 50, seed = 2)[[1]], 20)
#'
#' @export
#' 
simulate.mmfit <- function(object, nsim = 1, seed = NULL, sequence_size = NULL, ...) {
  NextMethod(object)
}
