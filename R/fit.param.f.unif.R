## Maximum likelihood estimator of the parameter n of the uniform distribution
## on {1, ..., n}, from the counts `nk` of the complete sojourn times and the
## counts `nc` of the censored ones (nc[m]: number of sojourn times known to be
## > m, see .censoringCounts()). Log-likelihood:
##   -(sum(nk) + sum(nc)) log(n) + sum(nc[m] log(n - m)),   n >= n0,
## where n0 is the longest complete sojourn time and the longest censored
## sojourn time.
.fitUnif <- function(nk, nc = NULL) {
  
  kc <- which(nk > 0)
  if (is.null(nc) || !any(nc > 0)) {
    return(c(max(c(1, kc)), NA))
  }
  
  m <- which(nc > 0)
  n0 <- max(c(1, kc, max(m) + 1))
  N <- sum(nk) + sum(nc)
  cand <- n0:(n0 + 10 * length(nk) + 100)
  ll <- vapply(cand, function(b) -N * log(b) + sum(nc[m] * log(b - m)), numeric(1))
  
  return(c(cand[which.max(ll)], NA))
  
}

.fit.param.f.unif <- function(counting, kmax, nc = NULL) {
  
  return(.fitUnif(counting$Nk, nc))
  
}
