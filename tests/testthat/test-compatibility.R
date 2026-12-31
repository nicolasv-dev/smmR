## Use with the other packages: simulate(sequence_size = ), a single sequence
## given as a vector, generic functions shared with drimmR

states <- c("a", "b", "c")
ptrans <- matrix(c(0, .6, .4, .5, 0, .5, .7, .3, 0), 3, byrow = TRUE)
spec <- smmparametric(states, rep(1 / 3, 3), ptrans, "fi", distr = rep("geom", 3),
                      param = cbind(c(.3, .4, .5), NA), cens.end = TRUE)

test_that("simulate(): sequence_size gives the lengths and nsim the number of sequences", {
  chain <- mm(states, rep(1 / 3, 3), matrix(1 / 3, 3, 3), k = 1)
  np <- fitsmm(simulate(spec, nsim = 500, seed = 1), states)
  for (x in list(spec, chain, np)) {
    expect_identical(simulate(x, nsim = 3, sequence_size = 50, seed = 1),
                     simulate(x, nsim = rep(50, 3), seed = 1))
    expect_identical(simulate(x, nsim = 2, sequence_size = c(20, 30), seed = 1),
                     simulate(x, nsim = c(20, 30), seed = 1))
    expect_identical(simulate(x, sequence_size = 40, seed = 1), simulate(x, nsim = 40, seed = 1))
    expect_error(simulate(x, nsim = c(2, 3), sequence_size = 10), "single integer")
    expect_error(simulate(x, nsim = 3, sequence_size = c(10, 20)), "sequence_size")
    expect_error(simulate(x, nsim = 3, size = 10), "unused argument")
  }
  expect_identical(lengths(simulate(spec, nsim = 3, sequence_size = 50, seed = 1)), rep(50L, 3))
})

test_that("a single sequence can be given as a vector", {
  x <- simulate(spec, nsim = 500, seed = 2)
  same <- function(f, ...) expect_equal(coef(f(x[[1]], states, ...)), coef(f(x, states, ...)))
  same(fitmm)
  same(fitsmm, type.sojourn = "fi", distr = rep("geom", 3))
  expect_equal(coef(fitmm(factor(x[[1]]), states)), coef(fitmm(x, states)))
  expect_equal(logLik(spec, sequences = x[[1]]), logLik(spec, sequences = x))
  expect_equal(get.Niuj(x[[1]]), get.Niuj(x))
  dna <- structure(x[[1]], class = "SeqFastadna", name = "s")
  expect_equal(coef(fitmm(dna, states)), coef(fitmm(x, states)))
  expect_equal(coef(fitmm(list(dna), states)), coef(fitmm(x, states)))
  expect_error(fitmm(matrix(x[[1]], 2), states), "list of vectors")
})

test_that("unknown arguments are errors in the reliability functions", {
  fit <- fitsmm(simulate(spec, nsim = 500, seed = 2), states, "fi", rep("geom", 3), cens.end = TRUE)
  for (f in list(reliability, availability, maintainability, failureRate)) {
    expect_error(f(spec, k = 5, upstates = "a", other = 1), "unused argument")
    expect_error(f(fit, k = 5, upstates = "a", other = 1), "unused argument")
  }
})

test_that("smmR and drimmR share their generic functions", {
  skip_if_not_installed("drimmR", minimum_version = "1.2.1")
  fit <- fitsmm(simulate(spec, nsim = 500, seed = 2), states, "fi", rep("geom", 3), cens.end = TRUE)
  M <- matrix(c(.8, .1, .1, .2, .7, .1, .2, .2, .6), 3, byrow = TRUE)
  d <- drimmR::dmm(states, "unif", list(M, M), order = 1, length = 30)
  for (f in c("reliability", "availability", "maintainability", "failureRate")) {
    other <- getExportedValue("drimmR", f)
    own <- getExportedValue("smmR", f)
    skip_if(!any(grepl("UseMethod", deparse(other))), "drimmR without the generic functions")
    expect_identical(other(spec, k = 5, upstates = c("a", "b")), own(spec, k = 5, upstates = c("a", "b")))
    expect_identical(other(fit, 5, c("a", "b")), own(fit, 5, c("a", "b")))
    expect_identical(own(d, k1 = 0, k2 = 5, upstates = "a"), other(d, k1 = 0, k2 = 5, upstates = "a"))
  }
})
