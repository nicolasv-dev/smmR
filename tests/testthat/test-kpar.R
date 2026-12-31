## Number of parameters: sojourn time distributions + free transition probabilities

kfit <- function(...) suppressMessages(fitsmm(...))

test_that("get.Kpar counts the distributions and the transitions, three states", {
  st <- c("a", "b", "c")
  pt <- matrix(c(0, 0.6, 0.4, 0.5, 0, 0.5, 0.7, 0.3, 0), nrow = 3, byrow = TRUE)
  par <- function(d) if (d == "geom") c(0.4, NA) else c(0.7, 0.9)
  model <- function(ty, d) {
    n <- c(fi = 3, fj = 3, f = 1)[[ty]]
    p <- if (ty == "f") par(d) else matrix(par(d), n, 2, byrow = TRUE)
    smmparametric(st, rep(1/3, 3), pt, ty, rep(d, n), p)
  }
  expect_equal(get.Kpar(model("fi", "geom")), 3 + 3)
  expect_equal(get.Kpar(model("fj", "dweibull")), 6 + 3)
  expect_equal(get.Kpar(model("f", "geom")), 1 + 3)
  kmax <- 5
  f <- rep(1 / kmax, kmax)
  np <- function(ty, d) smmnonparametric(st, rep(1/3, 3), pt, ty, d)
  a <- array(rep(f, each = 9), c(3, 3, kmax)); for (i in 1:3) a[i, i, ] <- 0
  # type fij: total of the free values of the kernel, s (s - 1) kmax - s
  expect_equal(get.Kpar(np("fij", a)), 3 * 2 * kmax - 3)
  expect_equal(get.Kpar(np("fi", matrix(f, 3, kmax, byrow = TRUE))), 3 * (kmax - 1) + 3)
  expect_equal(get.Kpar(np("f", f)), kmax - 1 + 3)
})

test_that("get.Kpar: impossible transitions declared by NA (type fij)", {
  distr <- matrix(c(NA, "geom", NA, "dweibull", NA, "dweibull", "dweibull", NA, NA),
                  3, byrow = TRUE)
  param <- array(NA, c(3, 3, 2))
  param[1, 2, 1] <- 0.8
  param[2, 1, ] <- param[2, 3, ] <- param[3, 1, ] <- c(0.5, 0.7)
  x <- smmparametric(c("1", "2", "3"), c(1, 0, 0),
                     matrix(c(0, 1, 0, 0.95, 0, 0.05, 1, 0, 0), 3, byrow = TRUE),
                     "fij", distr, param)
  expect_equal(get.Kpar(x), 7 + 1)
})

test_that("a Markov chain and the same model written as a semi-Markov model have the same AIC", {
  state <- cut(rouenRain$rr, c(-Inf, 1, 10, Inf), right = FALSE, labels = c("D", "W", "H"))
  summer <- format(rouenRain$date, "%m") %in% c("06", "07", "08")
  seqs <- split(as.character(state[summer]), format(rouenRain$date[summer], "%Y"))
  st <- c("D", "W", "H")
  mk <- suppressMessages(fitmm(seqs, st))
  sm <- kfit(seqs, st, "fi", distr = rep("geom", 3), cens.end = TRUE)
  expect_equal(AIC(sm), AIC(mk), tolerance = 1e-8)
  expect_equal(BIC(sm), BIC(mk), tolerance = 1e-8)
})

test_that("two states: the types fi, fj and fij are the same model, all distributions", {
  st <- c("a", "b")
  x <- smmparametric(st, c(0.5, 0.5), matrix(c(0, 1, 1, 0), 2), "fi", c("geom", "geom"),
                     matrix(c(0.4, 0.6, NA, NA), 2), cens.end = TRUE)
  seqs <- simulate(x, nsim = 5, sequence_size = 200, seed = 1)
  for (d in c("geom", "pois")) for (cb in c(FALSE, TRUE)) {
    fij <- kfit(seqs, st, "fij", distr = matrix(c(NA, d, d, NA), 2), cens.beg = cb, cens.end = TRUE)
    fi <- kfit(seqs, st, "fi", distr = c(d, d), cens.beg = cb, cens.end = TRUE)
    expect_equal(as.numeric(logLik(fij)), as.numeric(logLik(fi)), tolerance = 1e-6)
    expect_equal(get.Kpar(fij), 2)
    expect_equal(AIC(fij), AIC(fi), tolerance = 1e-6)
    expect_true(is.finite(logLik(kfit(seqs, st, "fj", distr = c("unif", d),
                                      cens.beg = cb, cens.end = TRUE))))
  }
  nfij <- kfit(seqs, st, "fij")
  nfi <- kfit(seqs, st, "fi")
  expect_equal(get.Kpar(nfij), get.Kpar(nfi))
  expect_equal(AIC(nfij), AIC(nfi), tolerance = 1e-8)
})
