## Discrete Weibull with a state without censored sojourn, and type "fj" with both censorings

simulate_states <- function(seed, n = 8, len = 150) {
  set.seed(seed)
  st <- c("a", "b", "c", "d")
  p <- matrix(c(0, .5, .3, .2, .4, 0, .3, .3, .3, .3, 0, .4, .2, .5, .3, 0), 4, byrow = TRUE)
  m <- smmparametric(states = st, init = rep(.25, 4), ptrans = p, type.sojourn = "fj",
                     distr = c("nbinom", "nbinom", "nbinom", "nbinom"),
                     param = matrix(c(2, .3, 1, .2, 3, .5, 1.5, .25), 4, byrow = TRUE))
  simulate(m, nsim = rep(len, n), seed = seed)
}

test_that("dweibull fits when a state has no censored sojourn (empty pdweibull/ddweibull)", {
  expect_equal(.pdweibull(integer(0), .5, 1), numeric(0))
  expect_equal(.ddweibull(integer(0), .5, 1), numeric(0))
  seqs <- simulate_states(1)
  # make sure some state never ends a sequence: cut every sequence after a visit of "a"
  seqs <- lapply(seqs, function(x) { r <- rle(x); k <- max(which(r$values == "a"))
                                     rep(r$values[1:k], r$lengths[1:k]) })
  for (ty in c("fi", "fj", "f")) {
    d <- if (ty == "f") "dweibull" else rep("dweibull", 4)
    expect_no_error(fitsmm(seqs, c("a", "b", "c", "d"), type.sojourn = ty, distr = d,
                           cens.beg = TRUE, cens.end = TRUE))
  }
})

test_that("type fj with both censorings: the fit is at least as good as type f", {
  seqs <- simulate_states(2)
  st <- c("a", "b", "c", "d")
  mf <- fitsmm(seqs, st, type.sojourn = "f", distr = "nbinom", cens.beg = TRUE, cens.end = TRUE)
  mj <- fitsmm(seqs, st, type.sojourn = "fj", distr = rep("nbinom", 4),
               cens.beg = TRUE, cens.end = TRUE)
  # f is the special case of fj with equal laws: the maximum of fj is at least the one of f
  expect_gte(as.numeric(logLik(mj)), as.numeric(logLik(mf)) - 1e-6)
  # the stored log-likelihood is the one of the returned parameters
  expect_equal(as.numeric(logLik(mj)), as.numeric(logLik(mj, seqs)))
})

test_that("unconstrained parametrization of fj is a bijection", {
  par <- c(.2, .3, .1, .5, .3, .2, .25, .25, 2, .3, .7, 1.4, .4, 3)
  distr <- c("nbinom", "dweibull", "geom", "pois")
  z <- .fj.to.unconstrained(par, 4, distr)
  expect_equal(.fj.to.constrained(z, 4, distr), par)
})
