#' Compute processes and counting processes for semi-Markov models
#' 
#' @description Compute processes such as Y, T, U... and counting processes.
#' 
#' @param sequences A list of vectors representing the sequences.
#' @param states Vector of state space (of length s).
#' @param verbose Boolean. If TRUE, messages are generated.
#' @return An object of class S3 `processesSemiMarkov`.
#' 
#' @noRd
#' 
processesSemiMarkov <- function(sequences, states, verbose = TRUE) {
  
  s <- length(states) # State space size
  L <- length(sequences) # Number of sequences
  
  #############################
  # Get the processes
  #############################
  
  numericSequences <- lapply(sequences, function(x) sapply(x, function(y) which(states == y) - 1, USE.NAMES = FALSE))
  processes <- C_getProcesses(numericSequences) # Compute the processes
  
  Ym <- lapply(processes$Ym, function(x) x + 1) # Semi-Markov chain
  Jm <- lapply(processes$Jm, function(x) x + 1) # Successively visited states (coded with numbers)
  Tm <- processes$Tm # Successive time points when state changes
  Xm <- processes$Xm # Sojourn time
  Um <- processes$Um # Backward recurrence time
  M <- sum(sapply(processes$Ym, length))
  kmax <- max(unlist(Xm))
  
  #############################
  # Get the counting processes
  #############################
  
  counting <- getCountingProcesses(lapply(Jm, function(x) x - 1), Xm, s, kmax)
  
  if (verbose) {
    indexdiag <- seq(1, s * s, by = s + 1)
    Nij <- as.vector(counting$Nij)[-indexdiag]
    statesi <- .row(c(s, s))[-indexdiag][which(Nij == 0)]
    statesj <- .col(c(s, s))[-indexdiag][which(Nij == 0)]
    
    if ((length(statesi) != 0) || (length(statesj) != 0)) {
      message(
        "Some transitions from state i to state j are not observed: ",
        paste0(sapply(1:length(statesi), function(x)
          paste0("(i = \"", states[statesi[x]], "\" to j = \"", states[statesj[x]], "\")")), collapse = ", ")
      )
    }
  }
  
  #############################
  # Create the object sequences
  #############################
  
  ans <-
    list(
      s = s,
      states = states,
      M = M,
      L = L,
      kmax = kmax,
      Ym = Ym,
      Jm = Jm,
      Tm = Tm,
      Xm = Xm,
      Um = Um,
      counting = counting
    )
  
  class(ans) <- "processesSemiMarkov"
  
  return(ans)
}


#' Number of occurrences of the words of length k in a sequence
#' 
#' @param ind The sequence, given by the indices (1, ..., s) of its states.
#' @return A vector of length s ^ k, in the order of the rows of the transition 
#'   matrix of a Markov model of order k (the first state of the word is the 
#'   most significant).
#' 
#' @noRd
#' 
.countWords <- function(ind, s, k) {
  
  n <- length(ind)
  code <- ind - 1
  for (j in seq_len(k - 1)) {
    code <- code * s + ind[seq_len(n) + j] - 1 # NA for the last positions
  }
  
  return(tabulate(code + 1, nbins = s ^ k))
  
}


#' Compute processes and counting processes for Markov models
#' 
#' @description Compute counting processes.
#' 
#' @param sequences A list of vectors representing the sequences.
#' @param states Vector of state space (of length s).
#' @param verbose Boolean. If TRUE, messages are generated.
#' @return An object of class S3 `processesMarkov`.
#' 
#' @noRd
#' 
processesMarkov <- function(sequences, states, k, verbose = TRUE) {
  
  s <- length(states) # State space size
  L <- length(sequences) # Number of sequences
  M <- sum(sapply(sequences, length))
  
  # Count the number of transitions from i to j in k steps
  Nijl <- array(0, c(s ^ k, s, L))
  Nstarti <- rep.int(x = 0, times = s ^ k)
  
  for (i in 1:L) {
    
    # The words are counted with their indices, and not as character strings:
    # the order of the states is the one given by the user
    ind <- match(sequences[[i]], states)
    Nijl[, , i] <- matrix(.countWords(ind, s = s, k = k + 1), byrow = TRUE, ncol = s)
    
    Nstarti <- Nstarti + .countWords(ind[1:k], s = s, k = k)
    
  }
  
  Nij <- apply(Nijl, c(1, 2), sum)
  Ni <- apply(Nijl, 1, sum)
  
  if (verbose) {
    
    # Verify the existence of all states
    if (length(which(Ni == 0)) > 0) {
      w <- if (k == 1) states else words(length = k, alphabet = states)
      warning("Missing observed ", if (k == 1) "states" else "words", ": \"",
              paste0(w[which(Ni == 0)], collapse = "\", \""), "\"")
    }
    
  }
  
  
  #############################
  # Create the object sequences
  #############################
  
  ans <-
    list(
      s = s,
      states = states,
      L = L,
      M = M, 
      Nij = Nij, 
      Ni = Ni, 
      Nstarti = Nstarti
    )
  
  class(ans) <- "processesMarkov"
  
  return(ans)
}


#' Counts used by the likelihood of the censored semi-Markov models
#' 
#' @description Prepares the counts of the sojourn times for the
#'   log-likelihood of a censored model, written with the survival functions
#'   \eqn{P(X > k)}:
#'   - a censored sojourn time observed on \eqn{L} time points satisfies
#'     \eqn{X \geq L}, i.e. \eqn{X > L - 1}: the counts of the censored
#'     sojourn times are shifted by one (the censored sojourn times of length
#'     1, which contribute \eqn{P(X \geq 1) = 1}, are dropped);
#'   - with censoring at the beginning (`cens.beg = TRUE`), the first sojourn
#'     time of each sequence is censored: it is removed from the counts of the
#'     complete sojourn times (its transition, observed, is kept in `Nij`).
#' 
#' @param counting The counts given by `getCountingProcesses()`.
#' @param cens.beg Logical: censoring at the beginning.
#' @return The counts `counting`, modified.
#' 
#' @noRd
#' 
.censoringCounts <- function(counting, cens.beg) {
  
  if (isTRUE(attr(counting, "censoring"))) {
    return(counting)
  }
  
  shift <- function(a) {
    d <- dim(a)
    if (is.null(d)) {
      return(c(a[-1], 0))
    }
    k <- d[length(d)]
    b <- array(0, d)
    if (k > 1) {
      if (length(d) == 2) {
        b[, 1:(k - 1)] <- a[, 2:k]
      } else {
        b[, , 1:(k - 1)] <- a[, , 2:k]
      }
    }
    b
  }
  
  if (cens.beg) {
    counting$Nijk <- counting$Nijk - counting$Nbijk
    counting$Nik <- counting$Nik - counting$Nbik
    counting$Njk <- counting$Njk - counting$Nbjk
    counting$Nk <- counting$Nk - counting$Nbk
  }
  
  for (nm in c("Nbijk", "Nbik", "Nbjk", "Nbk", "Neik", "Nek", "Nebik", "Nebk")) {
    counting[[nm]] <- shift(counting[[nm]])
  }
  
  attr(counting, "censoring") <- TRUE
  
  return(counting)
}
