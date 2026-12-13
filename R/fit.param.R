.fit.param <- function(processes, states, type.sojourn, distr, init.estim = init.estim, cens.end, cens.beg) {
  
  states <- processes$states
  s <- processes$s
  kmax <- processes$kmax
  # Counts of the complete and censored sojourn times (see .censoringCounts())
  counting <- .censoringCounts(processes$counting, cens.beg)
  
  
  if (cens.end && type.sojourn %in% c("fij", "fj") && !.allBuiltin(distr)) {
    
    # Distributions declared by the user, with censoring at the end: the
    # log-likelihood cannot be decomposed, numerical maximization over all the
    # parameters
    estparam <- .fit.param.joint(processes, type.sojourn, distr, cens.beg, cens.end)
    ptrans <- estparam$ptrans
    param <- estparam$param
    
  } else if (type.sojourn == "fij") {
    
    if (cens.end) {# We can't decompose the log-likelihood as a sum of optimization problems
      
      ptrans <- matrix(0, nrow = s, ncol = s)
      param <- array(data = NA, dim = c(s, s, 2))
      
      for (i in 1:s) {
        estparam <- .fit.param.fij.endcensoring(counting, i, s, kmax, distr, cens.beg)
        ptrans[i, ] <- estparam$ptrans
        param[i, , ] <- estparam$param
      }
      
    } else {
      
      # Estimation of the transition matrix - component #1
      ptrans <- counting$Nij / matrix(data = counting$Ni, nrow = nrow(counting$Nij), ncol = ncol(counting$Nij))
      ptrans[which(is.na(ptrans))] <- 0
      
      # Estimation of the parameters of each distribution
      param <- array(data = NA, dim = c(s, s, 2))
      
      for (i in 1:s) {
        for (j in 1:s) {
          if (i != j && !is.na(distr[i, j])) {
            if (!.getDistribution(distr[i, j])$builtin) {
              param[i, j, ] <- .fitDistr(distr[i, j], counting$Nijk[i, j, ],
                                         if (cens.beg) counting$Nbijk[i, j, ])
            } else if (distr[i, j] == "dweibull") {
              param[i, j, ] <- .fit.param.fij.dweibull(counting, i, j, kmax, cens.beg)
            } else if (distr[i, j] == "geom") {
              param[i, j, ] <- .fit.param.fij.geom(counting, i, j, kmax, cens.beg)
            } else if (distr[i, j] == "nbinom") {
              param[i, j, ] <- .fit.param.fij.nbinom(counting, i, j, kmax, cens.beg)
            } else if (distr[i, j] == "pois") {
              param[i, j, ] <- .fit.param.fij.pois(counting, i, j, kmax, cens.beg)
            } else if (distr[i, j] == "unif") {
              param[i, j, ] <- .fit.param.fij.unif(counting, i, j, kmax, if (cens.beg) counting$Nbijk[i, j, ])
            }
          }
        }
      }
      
    }
    
  } else if (type.sojourn == "fi") {
    
    # Estimation of the transition matrix - component #1
    ptrans <- counting$Nij / matrix(data = counting$Ni, nrow = nrow(counting$Nij), ncol = ncol(counting$Nij))
    ptrans[which(is.na(ptrans))] <- 0
    
    # Estimation of the parameters of each distribution
    param <- matrix(data = NA, nrow = s, ncol = 2)
    
    for (i in 1:s) {
      if (!is.na(distr[i])) {
        if (!.getDistribution(distr[i])$builtin) {
          nc <- if (cens.beg && cens.end) counting$Nebik[i, ] else if (cens.end)
            counting$Neik[i, ] else if (cens.beg) counting$Nbik[i, ]
          param[i, ] <- .fitDistr(distr[i], counting$Nik[i, ], nc)
        } else if (distr[i] == "dweibull") {
          param[i, ] <- .fit.param.fi.dweibull(counting, i, kmax, cens.beg, cens.end)
        } else if (distr[i] == "geom") {
          param[i, ] <- .fit.param.fi.geom(counting, i, kmax, cens.beg, cens.end)
        } else if (distr[i] == "nbinom") {
          param[i, ] <- .fit.param.fi.nbinom(counting, i, kmax, cens.beg, cens.end)
        } else if (distr[i] == "pois") {
          param[i, ] <- .fit.param.fi.pois(counting, i, kmax, cens.beg, cens.end)
        } else if (distr[i] == "unif") {
          param[i, ] <- .fit.param.fi.unif(counting, i, kmax,
            if (cens.beg && cens.end) counting$Nebik[i, ] else if (cens.end)
              counting$Neik[i, ] else if (cens.beg) counting$Nbik[i, ])
        }
      }
    }
    
  } else if (type.sojourn == "fj") {
    
    if (cens.end) {# We can't decompose the log-likelihood as a sum of optimization problems
      
      estparam <- .fit.param.fj.endcensoring(counting, s, kmax, distr, cens.beg)
      ptrans <- estparam$ptrans
      param <- estparam$param
      
    } else {
      
      # Estimation of the transition matrix - component #1
      ptrans <- counting$Nij / matrix(data = counting$Ni, nrow = nrow(counting$Nij), ncol = ncol(counting$Nij))
      ptrans[which(is.na(ptrans))] <- 0
      
      # Estimation of the parameters of each distribution
      param <- matrix(data = NA, nrow = s, ncol = 2)
      
      for (j in 1:s) {
        if (!is.na(distr[j])) {
          if (!.getDistribution(distr[j])$builtin) {
            param[j, ] <- .fitDistr(distr[j], counting$Njk[j, ],
                                    if (cens.beg) counting$Nbjk[j, ])
          } else if (distr[j] == "dweibull") {
            param[j, ] <- .fit.param.fj.dweibull(counting, j, kmax, cens.beg)
          } else if (distr[j] == "geom") {
            param[j, ] <- .fit.param.fj.geom(counting, j, kmax, cens.beg)
          } else if (distr[j] == "nbinom") {
            param[j, ] <- .fit.param.fj.nbinom(counting, j, kmax, cens.beg)
          } else if (distr[j] == "pois") {
            param[j, ] <- .fit.param.fj.pois(counting, j, kmax, cens.beg)
          } else if (distr[j] == "unif") {
            param[j, ] <- .fit.param.fj.unif(counting, j, kmax, if (cens.beg) counting$Nbjk[j, ])
          }
        }
      }
      
    }
    
  } else if (type.sojourn == "f") {
    
    # Estimation of the transition matrix
    ptrans <- counting$Nij / matrix(data = counting$Ni, nrow = nrow(counting$Nij), ncol = ncol(counting$Nij))
    ptrans[which(is.na(ptrans))] <- 0
    
    # Estimation of the parameters of each distribution
    param <- rep.int(x = NA, times = 2)
    
    if (!.getDistribution(distr)$builtin) {
      nc <- if (cens.beg && cens.end) counting$Nebk else if (cens.end)
        counting$Nek else if (cens.beg) counting$Nbk
      param <- .fitDistr(distr, counting$Nk, nc)
    } else if (distr == "dweibull") {
      param <- .fit.param.f.dweibull(counting, kmax, cens.beg, cens.end)
    } else if (distr == "geom") {
      param <- .fit.param.f.geom(counting, kmax, cens.beg, cens.end)
    } else if (distr == "nbinom") {
      param <- .fit.param.f.nbinom(counting, kmax, cens.beg, cens.end)
    } else if (distr == "pois") {
      param <- .fit.param.f.pois(counting, kmax, cens.beg, cens.end)
    } else if (distr == "unif") {
      param <- .fit.param.f.unif(counting, kmax,
        if (cens.beg && cens.end) counting$Nebk else if (cens.end)
          counting$Nek else if (cens.beg) counting$Nbk)
    }
    
  }
  
  # Renormalize ptrans for potential numerical issues
  ptrans <- .normalizePtrans(ptrans)
  
  estimate <-
    smmparametric(
      states = states,
      init = rep.int(x = 1 / s, times = s),
      ptrans = ptrans,
      type.sojourn = type.sojourn,
      distr = distr,
      param = param,
      cens.beg = cens.beg,
      cens.end = cens.end
    )
  
  # Initial distribution
  if (is.vector(init.estim) && length(init.estim) == 1) {
    if (init.estim == "mle") {
      estimate$init <- counting$Nstarti / sum(counting$Nstarti)
    } else if (init.estim == "limit") {
      # kernel not truncated at the longest observed sojourn time
      estimate$init <- get.limitDistribution(estimate)
    } else if (init.estim == "freq") {
      estimate$init <- counting$Ni / counting$N
    } else if (init.estim == "unif") {
      estimate$init <- rep.int(x = 1 / s, times = s)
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
    
    estimate$init <- init.estim
  }
  
  estimate$init <- estimate$init / sum(estimate$init)
  names(estimate$init) <- colnames(estimate$ptrans)
  
  return(estimate)
  
}



## Joint numerical maximization of the log-likelihood over the transition
## probabilities and the parameters of the sojourn time distributions (types
## "fij" and "fj" censored at the end, with distributions declared by the user)
.fit.param.joint <- function(processes, type.sojourn, distr, cens.beg, cens.end) {
  
  s <- processes$s
  kmax <- processes$kmax
  counting <- processes$counting
  
  # Starting values: empirical transition matrix and parameters estimated
  # from the complete sojourn times
  ptrans0 <- counting$Nij / matrix(counting$Ni, s, s)
  ptrans0[is.na(ptrans0)] <- 0
  fitOne <- function(d, n) {
    e <- .getDistribution(d)
    if (e$builtin) {
      if (d == "unif") return(c(max(c(1, which(n > 0))), NA))
      return(.fitDistrBuiltinStart(d, n))
    }
    .fitDistr(d, n)
  }
  if (type.sojourn == "fij") {
    param0 <- array(NA, c(s, s, 2))
    for (i in 1:s) for (j in 1:s) {
      if (i != j && !is.na(distr[i, j])) param0[i, j, ] <- fitOne(distr[i, j], counting$Nijk[i, j, ])
    }
  } else {
    param0 <- matrix(NA, s, 2)
    for (j in 1:s) param0[j, ] <- fitOne(distr[j], counting$Njk[j, ])
  }
  
  x0 <- list(states = processes$states, s = s, type.sojourn = type.sojourn,
             init = counting$Nstarti / sum(counting$Nstarti), ptrans = ptrans0, distr = distr, param = param0,
             cens.beg = cens.beg, cens.end = cens.end)
  
  # Free parameters: in each row of ptrans, the observed transitions
  # (log-ratios to the last one); the continuous parameters of the
  # distributions, transformed according to their bounds
  rows <- lapply(1:s, function(i) which(ptrans0[i, ] > 0))
  pos <- which(!is.na(distr))
  slot <- function(p, l) if (type.sojourn == "fij") {
    c(((p - 1) %% s) + 1, ((p - 1) %/% s) + 1, l)
  } else c(p, l)
  getPar <- function(x, p, l) if (type.sojourn == "fij") {
    x$param[((p - 1) %% s) + 1, ((p - 1) %/% s) + 1, l]
  } else x$param[p, l]
  setPar <- function(x, p, l, v) {
    if (type.sojourn == "fij") {
      x$param[((p - 1) %% s) + 1, ((p - 1) %/% s) + 1, l] <- v
    } else {
      x$param[p, l] <- v
    }
    x
  }
  free <- do.call(rbind, lapply(pos, function(p) {
    e <- .getDistribution(distr[p])
    if (!e$continuous) return(NULL)
    cbind(p = p, l = seq_len(e$npar))
  }))
  
  toModel <- function(theta) {
    x <- x0
    a <- 0
    for (i in 1:s) {
      r <- rows[[i]]
      if (length(r) >= 2) {
        eta <- c(theta[a + seq_len(length(r) - 1)], 0)
        a <- a + length(r) - 1
        x$ptrans[i, ] <- 0
        x$ptrans[i, r] <- exp(eta - max(eta)) / sum(exp(eta - max(eta)))
      }
    }
    if (!is.null(free)) {
      for (b in seq_len(nrow(free))) {
        e <- .getDistribution(distr[free[b, "p"]])
        l <- free[b, "l"]
        x <- setPar(x, free[b, "p"], l, .fromFree(theta[a + b], e$lower[l], e$upper[l]))
      }
    }
    x
  }
  
  theta0 <- c(unlist(lapply(1:s, function(i) {
    r <- rows[[i]]
    if (length(r) >= 2) log(ptrans0[i, r[-length(r)]] / ptrans0[i, r[length(r)]]) else NULL
  })), if (!is.null(free)) vapply(seq_len(nrow(free)), function(b) {
    e <- .getDistribution(distr[free[b, "p"]])
    l <- free[b, "l"]
    .toFree(getPar(x0, free[b, "p"], l), e$lower[l], e$upper[l])
  }, numeric(1)))
  
  obj <- function(theta) {
    v <- -.logLik.smmparametric(x = toModel(theta), processes = processes)
    if (!is.finite(v)) 1e100 else v
  }
  opt <- stats::optim(theta0, obj, method = "BFGS", control = list(maxit = 1000))
  x <- toModel(opt$par)
  
  list(ptrans = x$ptrans, param = x$param)
  
}


## Starting value for a built-in distribution: estimation without censoring
.fitDistrBuiltinStart <- function(d, n) {
  k <- seq_along(n)
  m <- sum(k * n) / sum(n)
  switch(d,
         geom = c(min(max(1 / m, 1e-6), 1 - 1e-6), NA),
         pois = c(max(m - 1, 1e-6), NA),
         .fitDistr(d, n))
}
