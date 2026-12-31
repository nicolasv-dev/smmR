## __________________________________________________________
## Function checking if q is a kernel
## __________________________________________________________

.is.kernel <- function(q) {
  
  if (anyNA(q)) {
    stop("NA values in 'q'")
  }
  
  if (!(is.numeric(q) && is.array(q) && !is.matrix(q) && dim(q)[1] == dim(q)[2])) {
    stop("'q' must be a numeric array of dimension (s, s, kmax)")
  }
  
  if (!all(apply(q, 1, sum) <= 1 + .Machine$double.eps)) {
    stop("'q' is not a stochastic matrix")
  }
  
  if (!all(apply(q, 3, diag) == 0)) {
    stop("'q' is not a stochastic matrix")
  }
  
  if (!all(q >= -.Machine$double.eps, q <= 1 + .Machine$double.eps)) {
    stop("Probabilities in 'q' must be between [0, 1]")
  }
  
}

## __________________________________________________________
## Function checking the parameters of the specified distributions
## __________________________________________________________

.checkParameters <- function(distr, param) {
  
  out <- NULL
  
  e <- .getDistribution(distr)
  if (!e$builtin) {
    # distribution declared by the user (smmDistribution()): number of
    # parameters and bounds
    np <- e$npar
    if (anyNA(param[seq_len(np)]) || (np < 2 && !is.na(param[2]))) {
      out <- paste0("For the distribution \"", distr, "\", ", np,
                    " parameter(s) must be specified")
    } else if (any(param[seq_len(np)] <= e$lower | param[seq_len(np)] >= e$upper)) {
      out <- paste0("For the distribution \"", distr, "\", the parameters must be in ",
                    paste0("]", e$lower, ", ", e$upper, "[", collapse = " and "))
    }
    return(out)
  }
  
  if (distr == "unif") {
    
    if (is.na(param[1]) || !(is.na(param[2]))) {
      return("For Uniform distributions, only the first parameter must be specified")
    }
    
    if (!((param[1] > 0) && ((param[1] %% 1) == 0))) {
      out <- "For Uniform distributions, the value of the parameter must be a positive integer"
    }
    
  } else if (distr == "geom") {
    
    if (is.na(param[1]) || !(is.na(param[2]))) {
      return("For Geometric distributions, only the first parameter must be specified")
    }
    
    if (param[1] <= 0 || param[1] >= 1) {
      out <- "For Geometric distributions, the value of the parameter must be between ]0, 1[ (the parameter is the probability of success)"
    }
    
  } else if (distr == "pois") {
    
    if (is.na(param[1]) || !(is.na(param[2]))) {
      return("For Poisson distributions, only the first parameter must be specified")
    }
    
    if (param[1] <= 0) {
      out <- "For Poisson distributions, the parameter must be a positive number"
    }
    
  } else if (distr == "dweibull") {
    
    if (anyNA(param)) {
      return("For Discrete Weibull distributions, two parameters must be specified")
    }
    
    if (param[1] <= 0 || param[1] >= 1) {
      out <- "For Discrete Weibull distributions, the value of the first parameter must be between ]0, 1["
    }
    
    if (param[2] <= 0) {
      out <- "For Discrete Weibull distributions, the second parameter must be a positive number"
    }
    
  } else if (distr == "nbinom") {
    
    if (anyNA(param)) {
      return("For Negative Binomial distributions, two parameters must be specified")
    }
    
    if (param[1] <= 0) {
      out <- "For Negative Binomial distributions, the first parameter must be a positive number (parameter of overdispersion)"
    }
    
    if (param[2] <= 0 || param[2] >= 1) {
      out <- "For Negative Binomial distributions, the value of the second parameter must be between ]0, 1[ (the parameter is the probability of success)"
    }
    
  }
  
  return(out)
}

## __________________________________________________________
## Functions giving the value of the densities
## __________________________________________________________

.dunif <- function(x, b, void) {
  return(sapply(x, function(k) ifelse(k <= b, 1 / b, 0)))
}

.dgeom <- function(x, prob, void) {
  return(dgeom(x = x - 1, prob = prob))
}

.dpois <- function(x, lambda, void) {
  return(dpois(x = x - 1, lambda = lambda))
}

.dnbinom <- function(x, size, prob) {
  return(dnbinom(x = x - 1, size = size, prob = prob))
}

## __________________________________________________________
## Functions giving the quantiles of the densities
## __________________________________________________________

.qunif <- function(p, b, void) {
  return(ceiling((b - 1) * p + 1))
}

.qgeom <- function(p, prob, void) {
  return(qgeom(p = p, prob = prob) + 1)
}

.qpois <- function(p, lambda, void) {
  return(qpois(p = p, lambda = lambda) + 1)
}

.qnbinom <- function(p, size, prob) {
  return(qnbinom(p = p, size = size, prob = prob) + 1)
}

.qdweibull <- function(p, q, beta) {
  return(qdweibull(p = p, q = q, beta = beta, zero = FALSE))
}

## __________________________________________________________
## .stationaryDistribution
## __________________________________________________________
.stationaryDistribution <- function(ptrans) {
  
  m <- dim(ptrans)[1] # Number of states
  
  A <- t(ptrans) - diag(1, m, m)
  A[m, ] <- 1
  b <- c(rep(0, (m - 1)), 1)
  statdistr <- solve(A, b)
  
  return(statdistr)
}

## __________________________________________________________
## .limitDistribution
## __________________________________________________________
.limitDistribution <- function(q = q, ptrans = ptrans) {
  
  kmax <- dim(q)[3] - 1 # the kernel is given at times 0, 1, ..., kmax
  
  fik <- apply(q, c(1, 3), sum)
  mi <- apply(fik, 1, function(x) sum((0:kmax) * x)) # mean sojourn times
  
  statdistr <- .stationaryDistribution(ptrans)
  
  out <- statdistr * mi / sum(statdistr * mi)
  
  return(out)
}

## __________________________________________________________
## .productProb: Useful to compute the initial distribution when init.estim == "prod"
## __________________________________________________________
.productProb <- function(length = 2, prob) {
  if (length == 1) {
    return(prob)
  } else {
    return(kronecker(prob, .productProb(length - 1, prob)))
  }
}

## __________________________________________________________
## Normalize transition matrix
## __________________________________________________________
.normalizePtrans <- function(p) {
  
  p <- p / apply(p, 1, sum)
  
  # s <- nrow(p)
  # ind <- 1:s
  # for (i in 1:s) {
  #   col <- sample(x = ind[-i], size = 1)
  #   p[i, col] <- 1 - sum(p[i, -col])
  # }
  
  return(p)
  
}

## __________________________________________________________
## Functions used to estimate the stationary distribution of 
## a Markov chain higher than 1
## __________________________________________________________
.addZeros <- function(vector, alphaSize, n, index) {
  modulo <- index %% n # Get line modulo
  
  if (modulo == 0) {
    modulo <- n # Set modulo to |A|^order-1 if equal to 0
  }
  
  return(c(rep(0, alphaSize * (modulo - 1)), vector, rep(0, alphaSize * (n - modulo)))) # Add zeros to vector
}

.blockMatrix <- function(ptrans) {
  
  rwnms <- rownames(ptrans) # Get rownames
  alphaSize <- ncol(ptrans) # Get states size |ptrans|
  n <- nrow(ptrans) / alphaSize # Get |ptrans|^order-1
  
  # Overlap states in matrix
  block <- sapply(1:nrow(ptrans), function(i, n, alphaSize, ptrans){
    .addZeros(vector = ptrans[i,], n = n, alphaSize = alphaSize, index = i)
  }, n = n, alphaSize = alphaSize, ptrans = ptrans)
  
  # Set dim names
  rownames(block) <- rwnms
  colnames(block) <- rwnms
  
  return(t(block))
}

## __________________________________________________________
## .getSequences: extracts the argument 'sequences' given in the '...' of the
## methods logLik, AIC and BIC (named 'sequences = ' or first unnamed
## argument); returns NULL if it is not given
## __________________________________________________________
.getSequences <- function(...) {
  
  args <- list(...)
  
  if (length(args) == 0) {
    return(NULL)
  }
  
  if (!is.null(names(args)) && "sequences" %in% names(args)) {
    return(.asSequences(args[["sequences"]]))
  }
  
  if (is.null(names(args))) {
    return(.asSequences(args[[1]]))
  }
  
  unnamed <- which(names(args) == "")
  if (length(unnamed)) {
    return(.asSequences(args[[unnamed[1]]]))
  }
  
  return(NULL)
}

## __________________________________________________________
## .asSequences: a single sequence given as a vector is put in a list; the
## sequences given as factors are converted to character vectors, and the
## attributes of vectors with a class (SeqFastadna of seqinr) are removed
## __________________________________________________________
.asSequences <- function(sequences) {
  if (is.atomic(sequences) && !is.null(sequences) && is.null(dim(sequences))) {
    sequences <- list(sequences)
  }
  if (is.list(sequences)) {
    sequences <- lapply(sequences, function(x) {
      if (is.factor(x)) return(as.character(x))
      if (is.atomic(x) && !is.null(x) && is.null(dim(x)) && !is.vector(x)) return(as.vector(x))
      x
    })
  }
  sequences
}

## __________________________________________________________
## .noDots: error for the unknown arguments given to a method
## __________________________________________________________
.noDots <- function(...) {
  if (...length() > 0) {
    nms <- names(list(...))
    if (is.null(nms)) nms <- rep("", ...length())
    stop("unused argument(s): ", paste(ifelse(nzchar(nms), nms, "(without name)"), collapse = ", "),
         call. = FALSE)
  }
}

## __________________________________________________________
## .simulationLengths: lengths of the sequences to simulate. With
## 'sequence_size', 'nsim' is the number of sequences; without it, 'nsim'
## gives the lengths
## __________________________________________________________
.simulationLengths <- function(nsim, sequence_size = NULL) {
  
  positive <- function(x) {
    is.numeric(x) && is.vector(x) && length(x) > 0 && !anyNA(x) && all(x > 0) && all(x %% 1 == 0)
  }
  
  if (!positive(nsim)) {
    stop("'nsim' must be a strictly positive integer or a vector of strictly positive integers")
  }
  if (is.null(sequence_size)) return(nsim)
  
  if (length(nsim) != 1) {
    stop("'nsim' must be a single integer, the number of sequences, when 'sequence_size' is given")
  }
  if (!positive(sequence_size) || !(length(sequence_size) %in% c(1, nsim))) {
    stop("'sequence_size' must be a strictly positive integer or a vector of 'nsim' strictly positive integers")
  }
  rep_len(sequence_size, nsim)
}

## __________________________________________________________
## .checkSequences: checks that 'sequences' is a list of vectors of states
## belonging to the state space 'states'
## __________________________________________________________
.checkSequences <- function(sequences, states) {
  
  if (is.null(sequences)) {
    stop("The sequences must be given for a model specified by the user, ",
         "e.g. logLik(x, sequences = seqs); the AIC and the BIC on these sequences ",
         "are then AIC(logLik(x, sequences = seqs)) and BIC(logLik(x, sequences = seqs))")
  }
  
  if (!(is.list(sequences) && length(sequences) > 0 &&
        all(sapply(sequences, function(x) is.vector(x) && (is.character(x) || is.numeric(x)))))) {
    stop("The parameter 'sequences' should be a list of vectors")
  }
  
  if (!all(unique(unlist(sequences)) %in% states)) {
    stop("Some states in the list of observed sequences 'sequences' are not in the state space given by the model 'object'")
  }
  
  invisible(TRUE)
}


## Seed of the simulation functions (as stats::simulate.lm): if `seed` is
## NULL, it is drawn from the current random number generator, so that
## set.seed() makes the simulation reproducible; if `seed` is given, the
## state of the random number generator of the session is restored when the
## simulation function exits (see .restoreRNG()).
.drawSeed <- function(seed) {
  if (is.null(seed)) {
    return(sample.int(.Machine$integer.max, 1))
  }
  if (!(is.numeric(seed) && length(seed) == 1 && !is.na(seed) && seed >= 0 &&
        (seed %% 1) == 0 && seed <= .Machine$integer.max)) {
    stop("'seed' must be a positive integer, at most .Machine$integer.max")
  }
  return(seed)
}

## State of the random number generator of the session, and function that
## restores it (to be called by on.exit())
.saveRNG <- function() {
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  } else {
    NULL
  }
}

.restoreRNG <- function(state) {
  if (is.null(state)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  } else {
    assign(".Random.seed", state, envir = globalenv())
  }
}


## DiscreteWeibull::ddweibull() and pdweibull() are vectorized with mapply() and return list()
## (not numeric(0)) for an empty 'x', which broke the computations, e.g. the censored terms of a
## state without censored sojourns ("argument non numerique pour un operateur binaire"):
## these wrappers return numeric(0) for an empty 'x'
.ddweibull <- function(x, q, beta, zero = FALSE) {
  if (length(x) == 0L) return(numeric(0))
  DiscreteWeibull::ddweibull(x = x, q = q, beta = beta, zero = zero)
}

.pdweibull <- function(x, q, beta, zero = FALSE) {
  if (length(x) == 0L) return(numeric(0))
  DiscreteWeibull::pdweibull(x = x, q = q, beta = beta, zero = zero)
}
