## Log-likelihood of a semi-Markov chain, censored or not, shared by the
## parametric and the non-parametric models
##
## For each sequence:
##   log init(J_0)
## + sum over the complete sojourns:        log p_ij + log f_ij(k)
## + first sojourn if cens.beg = TRUE:      log p_ij + log P(X_ij >= L_0)
##   (its transition is observed, its length is only bounded below)
## + last sojourn if cens.end = TRUE:       log sum_j p_ij P(X_ij >= L)
##   (neither its length nor the next state are observed)
## Without censoring at the end, the last sojourn is not used.
##
## This is the likelihood of Barbu and Limnios (2008, Section 4.1), which is
## also the one of the Markov chain (state, backward recurrence time) for the
## censoring at the end (Proposition 6.1).


#' Sojourn time distributions of a model as an array (s, s, kmax)
#'
#' @param f The sojourn time distributions, as given by `get.f()` (parametric)
#'   or `x$distr` (non-parametric), on {1, ..., kmax}.
#' @param type.sojourn Type of sojourn time.
#' @param s Number of states.
#' @return An array of dimension (s, s, kmax): `f[i, j, k]` = f_ij(k).
#'
#' @noRd
#'
.fijk <- function(f, type.sojourn, s) {

  if (type.sojourn == "fij") {
    kmax <- dim(f)[3]
    return(array(f, c(s, s, kmax)))
  }

  if (type.sojourn == "f") {
    kmax <- length(f)
    return(aperm(array(f, c(kmax, s, s)), c(2, 3, 1)))
  }

  f <- matrix(f, nrow = s)
  kmax <- ncol(f)
  if (type.sojourn == "fi") {
    aperm(array(f, c(s, kmax, s)), c(1, 3, 2)) # f[i, j, k] = f_i(k)
  } else {
    aperm(array(f, c(s, kmax, s)), c(3, 1, 2)) # f[i, j, k] = f_j(k)
  }

}


#' Log-likelihood of a semi-Markov chain
#'
#' @param init Initial distribution.
#' @param ptrans Transition matrix of the embedded Markov chain.
#' @param fijk Array (s, s, kmax) of the sojourn time distributions, with
#'   kmax at least the kmax of the sequences (see `.fijk()`).
#' @param counting Counts given by `getCountingProcesses()` (not modified by
#'   `.censoringCounts()`), with the same kmax as `fijk`.
#' @param cens.beg,cens.end Censoring at the beginning and at the end.
#' @param strict If `TRUE`, the log-likelihood is `-Inf` as soon as an
#'   observed event has the probability 0. If `FALSE`, these events are
#'   ignored (numerical optimization).
#' @return The value of the log-likelihood.
#'
#' @noRd
#'
.logLikSemiMarkov <- function(init, ptrans, fijk, counting, cens.beg, cens.end, strict = FALSE) {

  s <- length(init)
  kmax <- dim(fijk)[3]
  counting <- .censoringCounts(counting, cens.beg)

  # Survival functions S[i, j, m] = P(X_ij > m), m = 1, ..., kmax
  S <- array(0, c(s, s, kmax))
  acc <- matrix(1, s, s)
  for (m in 1:kmax) {
    acc <- acc - fijk[, , m]
    S[, , m] <- acc
  }
  S[S < 0] <- 0

  # Observed events (counts) and their probabilities
  events <- list(
    list(counting$Nstarti, init),
    list(counting$Nij, ptrans),
    list(counting$Nijk, fijk)
  )
  if (cens.beg) {
    events <- c(events, list(list(counting$Nbijk, S)))
  }
  if (cens.end) {
    # P(X_i > m) for the sojourn in i, whatever the next state
    Hbar <- matrix(0, s, kmax)
    for (m in 1:kmax) {
      Hbar[, m] <- rowSums(ptrans * S[, , m])
    }
    events <- c(events, list(list(counting$Neik, Hbar)))
  }

  if (strict && .impossibleEvent(events)) {
    return(-Inf)
  }

  ll <- 0
  for (e in events) {
    mask <- e[[1]] != 0 & e[[2]] > 0
    ll <- ll + sum(e[[1]][mask] * log(e[[2]][mask]))
  }

  return(ll)
}
