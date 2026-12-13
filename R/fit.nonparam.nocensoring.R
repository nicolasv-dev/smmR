## Kaplan-Meier estimator of a discrete distribution on {1, ..., kmax}, with
## Efron's convention: `nk[k]` complete sojourn times equal to k, `nc[m]`
## censored sojourn times known to be > m (see .censoringCounts()). When the
## longest sojourn time is censored (> m*), the mass left beyond the last
## complete sojourn time is put at m* + 1, the observed length of this
## censored sojourn: this is a maximum likelihood estimator. Without censored
## sojourn times, this is the empirical distribution nk / sum(nk).
.kaplanMeier <- function(nk, nc = NULL) {
  
  kmax <- length(nk)
  if (is.null(nc)) {
    nc <- rep(0, kmax)
  }
  
  f <- rep(0, kmax)
  if (sum(nk) == 0) {
    return(f) # no complete sojourn time: no estimation
  }
  
  atrisk <- rev(cumsum(rev(nk + nc))) # number of sojourn times >= k (complete) or > k - 1 (censored)
  S <- 1
  for (k in 1:kmax) {
    if (atrisk[k] > 0) {
      h <- nk[k] / atrisk[k]
      f[k] <- S * h
      S <- S * (1 - h)
    }
  }
  
  # Mass left beyond the last complete sojourn time (Efron's convention)
  if (S > sqrt(.Machine$double.eps)) {
    mstar <- max(which(nc > 0))
    f[min(mstar + 1, kmax)] <- f[min(mstar + 1, kmax)] + S
  }
  
  return(f)
}


## Non-parametric estimation without censoring (direct estimation), or with
## censoring at the beginning (types "fij", "fi", "fj", "f"), or with
## censoring at the end for the types "fi" and "f": the log-likelihood is then
## a product of a term for the transition matrix (estimator N_ij / N_i) and of
## terms for each sojourn time distribution (Kaplan-Meier estimators, which
## reduce to the empirical distributions without censoring)
.fit.nonparam.nocensoring <- function(processes, type.sojourn = c("fij", "fi", "fj", "f"), init.estim = init.estim, cens.beg = FALSE, cens.end = FALSE) {
  
  s <- processes$s
  states <- processes$states
  kmax <- processes$kmax
  counting <- .censoringCounts(processes$counting, cens.beg)
  
  Nij <- counting$Nij
  Ni <- counting$Ni
  Nstart <- counting$Nstarti
  
  # Estimation of the transition matrix
  p <- Nij / matrix(data = Ni, nrow = s, ncol = s)
  p[is.na(p) | (p < 0)] <- 0
  
  # Renormalize p for potential numerical issues
  p <- .normalizePtrans(p)
  
  # Estimation of the sojourn time distributions and of the kernel
  if (type.sojourn == "fij") {
    
    f <- array(0, c(s, s, kmax))
    for (i in 1:s) for (j in 1:s) {
      f[i, j, ] <- .kaplanMeier(counting$Nijk[i, j, ], if (cens.beg) counting$Nbijk[i, j, ])
    }
    q <- array(p, c(s, s, kmax)) * f
    
  } else if (type.sojourn == "fi") {
    
    nc <- if (cens.beg && cens.end) counting$Nebik else if (cens.end) counting$Neik else if (cens.beg) counting$Nbik
    f <- t(vapply(1:s, function(i) .kaplanMeier(counting$Nik[i, ], if (!is.null(nc)) nc[i, ]), numeric(kmax)))
    f <- matrix(f, nrow = s)
    q <- array(p, c(s, s, kmax)) * aperm(array(f, c(s, kmax, s)), c(1, 3, 2))
    
  } else if (type.sojourn == "fj") {
    
    f <- t(vapply(1:s, function(j) .kaplanMeier(counting$Njk[j, ], if (cens.beg) counting$Nbjk[j, ]), numeric(kmax)))
    f <- matrix(f, nrow = s)
    q <- array(p, c(s, s, kmax)) * aperm(array(f, c(s, kmax, s)), c(3, 1, 2))
    
  } else if (type.sojourn == "f") {
    
    nc <- if (cens.beg && cens.end) counting$Nebk else if (cens.end) counting$Nek else if (cens.beg) counting$Nbk
    f <- .kaplanMeier(as.vector(counting$Nk), if (!is.null(nc)) as.vector(nc))
    q <- array(p, c(s, s, kmax)) * aperm(array(f, c(kmax, s, s)), c(2, 3, 1))
    
  }
  
  # Initial distribution
  if (is.vector(init.estim) && length(init.estim) == 1) {
    if (init.estim == "mle") {
      init <- Nstart / sum(Nstart)
    } else if (init.estim == "limit") {
      init <- .limitDistribution(q = q, ptrans = p)
    } else if (init.estim == "freq") {
      init <- counting$Ni / counting$N
    } else if (init.estim == "unif") {
      init <- rep.int(x = 1 / s, times = s)
    } else {
      stop("'init.estim' must be equal to \"mle\", \"limit\", \"freq\" or \"unif\".
           'init.estim' can also be a vector of length s for custom initial distribution")
    }
  } else {
    if (!(is.numeric(init.estim) && !anyNA(init.estim) && is.vector(init.estim) && length(init.estim) == s)) {
      stop("'init.estim' is not a numeric vector of length s")
    }
    
    if (!(all(init.estim >= 0) && all(init.estim <= 1))) {
      stop("Probabilities in 'init.estim' must be between [0, 1]")
    }
    
    if (!((sum(init.estim) >= 1 - sqrt(.Machine$double.eps)) && (sum(init.estim) <= 1 + sqrt(.Machine$double.eps)))) {
      stop("The sum of 'init.estim' is not equal to one")
    }
    
    init <- init.estim
  }
  
  init <- as.vector(init / sum(init))
  
  estimate <-
    smmnonparametric(
      states = states,
      init = init,
      ptrans = p,
      type.sojourn = type.sojourn,
      distr = f,
      cens.beg = cens.beg,
      cens.end = cens.end
    )
  
  return(estimate)
}
