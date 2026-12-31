# Non-regression tests for the bugs fixed in smmR 1.0.6

states <- c("a", "c", "g", "t")
pij <- matrix(c(0, 0.2, 0.5, 0.3,
                0.2, 0, 0.3, 0.5,
                0.3, 0.5, 0, 0.2,
                0.4, 0.2, 0.4, 0), ncol = 4, byrow = TRUE)
smmspec <- smmparametric(states = states, init = rep(1/4, 4), ptrans = pij,
                         type.sojourn = "f", distr = "pois", param = c(2, NA))
seq5000 <- simulate(smmspec, nsim = 5000, seed = 150)
est <- suppressMessages(fitsmm(sequences = seq5000, states = states,
                               type.sojourn = "f", distr = "pois"))


test_that("logLik, AIC and BIC work for fitted semi-Markov models", {
  expect_equal(as.numeric(logLik(est)), -4593.57, tolerance = 1e-6)
  # 9 parameters: lambda and 4 * (4 - 2) free transition probabilities
  expect_equal(as.numeric(AIC(est)), 2 * 4593.57 + 2 * 9, tolerance = 1e-6)
  expect_equal(as.numeric(BIC(est)), 2 * 4593.57 + 9 * log(nobs(est)), tolerance = 1e-6)
  # the argument 'sequences' can be named or not
  expect_equal(logLik(est, sequences = seq5000), logLik(est))
  expect_equal(logLik(est, seq5000), logLik(est))
  expect_equal(AIC(logLik(est, sequences = seq5000)), AIC(est))
  expect_equal(BIC(logLik(est, sequences = seq5000)), BIC(est))
})


test_that("logLik, AIC and BIC work for specified models", {
  ll <- logLik(smmspec, sequences = seq5000)
  expect_true(is.finite(ll))
  expect_equal(AIC(ll), -2 * as.numeric(ll) + 2 * get.Kpar(smmspec))
  expect_error(logLik(smmspec), "must be given")
  # stats::AIC() cannot pass the sequences: explicit error message
  expect_error(AIC(smmspec), "AIC\\(logLik\\(x, sequences = seqs\\)\\)")
})


test_that("logLik, AIC and BIC work for Markov models", {
  mk <- mm(states = states, init = rep(1/4, 4), k = 1,
           ptrans = matrix(rep(1/4, 16), 4))
  sq <- simulate(mk, nsim = c(1000, 2000), seed = 1)
  em <- suppressMessages(fitmm(sequences = sq, states = states, k = 1))
  expect_equal(logLik(em, sequences = sq), logLik(em))
  expect_equal(AIC(em), -2 * as.numeric(logLik(em)) + 2 * get.Kpar(em))
  expect_true(is.finite(BIC(logLik(mk, sequences = sq))))
})


test_that("the limit distribution is the limit of the transition function", {
  distr <- matrix(c(NA, "pois", "geom", "nbinom",
                    "geom", NA, "pois", "dweibull",
                    "pois", "pois", NA, "geom",
                    "pois", "geom", "geom", NA), 4, 4, byrow = TRUE)
  p1 <- matrix(c(NA, 2, 0.4, 4, 0.7, NA, 5, 0.6, 2, 3, NA, 0.6, 4, 0.3, 0.4, NA),
               4, 4, byrow = TRUE)
  p2 <- matrix(c(NA, NA, NA, 0.6, NA, NA, NA, 0.8, NA, NA, NA, NA, NA, NA, NA, NA),
               4, 4, byrow = TRUE)
  x <- smmparametric(states = states, init = rep(1/4, 4), ptrans = pij,
                     type.sojourn = "fij", distr = distr,
                     param = array(c(p1, p2), c(4, 4, 2)))
  pi <- get.limitDistribution(x)
  P <- get.P(x, k = 300)[1, , 301]
  expect_equal(unname(pi), P, tolerance = 1e-6)
  # pi_j = nu_j m_j / sum_l nu_l m_l
  nu <- get.stationaryDistribution(mm(states = states, init = rep(1/4, 4),
                                      ptrans = pij, k = 1))
  m <- meanSojournTimes(x)
  expect_equal(unname(pi), unname(nu * m / sum(nu * m)), tolerance = 1e-6)
})


test_that("sequences with one state only or of class integer are accepted", {
  p <- get.processes(list(c("a", "a", "a"), c("a", "b")))
  expect_equal(p$Xm[[1]], 3)
  expect_equal(p$Jm[[1]], "a")
  expect_silent(get.Niuj(list(c(1L, 1L, 2L), c(2L, 1L))))
  N <- get.Niuj(list(c("c", "c", "a", "a", "a", "g"), c("a", "g", "g")))
  expect_equal(dimnames(N)[[1]], c("c", "a", "g"))
  expect_equal(N["a", "0", "g"], 1)
})


test_that("output formats", {
  expect_null(dim(convolution(c(0.5, 0.5, 0), c(0.5, 0.5, 0))))
  expect_equal(convolution(c(0.5, 0.5, 0), c(0.5, 0.5, 0)), c(0.25, 0.5, 0.25))
  expect_null(dim(get.f(smmspec, k = 5)))
  expect_equal(names(meanSojournTimes(est)), states)
})


test_that("getKernel() and getProcesses() are deprecated", {
  expect_warning(k1 <- getKernel(est, k = 3), "deprecated")
  expect_equal(k1, get.kernel(est, k = 3))
  expect_warning(getProcesses(list(c("a", "b"))), "deprecated")
})


test_that("the variance of the RG-failure rate is given by the delta method", {
  bmp <- failureRate(est, k = 10, upstates = c("a", "c"), failure.rate = "BMP")
  rg <- failureRate(est, k = 10, upstates = c("a", "c"), failure.rate = "RG")
  expect_equal(unname(rg[, "RG"]), unname(-log(1 - bmp[, "BMP"])))
  expect_equal(unname(rg[, "sigma2"]), unname(bmp[, "sigma2"] / (1 - bmp[, "BMP"])^2))
})


test_that("lengths of the simulated sequences (issue #17)", {
  pij3 <- matrix(c(0, 0.6, 0.4, 0.5, 0, 0.5, 0.7, 0.3, 0), 3, byrow = TRUE)
  for (cb in c(FALSE, TRUE)) for (ce in c(FALSE, TRUE)) {
    x <- smmparametric(c("a", "b", "c"), rep(1/3, 3), pij3, "fi",
                       c("geom", "pois", "dweibull"),
                       matrix(c(0.3, 2, 0.6, NA, NA, 0.8), 3),
                       cens.beg = cb, cens.end = ce)
    l <- sapply(1:30, function(s) lengths(simulate(x, nsim = c(100, 50), seed = s)))
    if (!cb && !ce) {
      expect_true(all(l >= c(100, 50)))
    } else {
      expect_true(all(l == c(100, 50)))
    }
  }
})


test_that("the counts are vectors, also when the package is loaded with load_all (issue #18)", {
  p <- get.processes(list(c("a", "b", "b", "a", "a")))
  expect_null(dim(p$counting$Ni))
  expect_null(dim(p$counting$Nk))
})


test_that("log-likelihood of a non-parametric model censored at the end", {
  state <- cut(rouenRain$rr, breaks = c(-Inf, 1, 10, Inf), right = FALSE,
               labels = c("D", "W", "H"))
  summer <- format(rouenRain$date, "%m") %in% c("06", "07", "08")
  seqs <- split(as.character(state[summer]), format(rouenRain$date[summer], "%Y"))
  st <- c("D", "W", "H")
  np <- suppressMessages(fitsmm(seqs, st, "fij", cens.end = TRUE))
  ll <- logLik(np)
  expect_true(is.finite(ll))
  # equal to the maximum log-likelihood of the couple Markov chain (Z, U)
  N <- get.Niuj(seqs)[st, , st]
  Niu <- apply(N, c(1, 2), sum)
  m <- N > 0
  ll0 <- sum(N[m] * log((N / array(Niu, dim(N)))[m]))
  ns <- table(factor(sapply(seqs, `[`, 1), levels = st))
  mi <- ns > 0 & np$init > 0
  expect_equal(as.numeric(ll), ll0 + sum(ns[mi] * log(np$init[mi])),
               tolerance = 1e-8)
  # constrained model: smaller log-likelihood, no NaN
  np2 <- suppressMessages(fitsmm(seqs, st, "fi", cens.end = TRUE))
  expect_false(is.nan(logLik(np2)))
  expect_lt(logLik(np2), ll)
})


test_that("data set rouenRain", {
  expect_equal(dim(rouenRain), c(10958L, 2L))
  expect_false(anyNA(rouenRain$rr))
})


# New in smmR 1.0.7 -----------------------------------------------------------

test_that("logLik returns an object of class logLik (df, nobs), used by AIC and BIC", {
  ll <- logLik(est)
  expect_s3_class(ll, "logLik")
  expect_equal(attr(ll, "df"), get.Kpar(est))
  expect_equal(attr(ll, "nobs"), sum(lengths(seq5000)))
  expect_equal(nobs(est), sum(lengths(seq5000)))
  expect_equal(stats::AIC(ll), AIC(est))
  expect_equal(stats::BIC(ll), BIC(est))
  expect_s3_class(logLik(smmspec, sequences = seq5000), "logLik")
})


test_that("vcov: closed forms for the transition probabilities and the Poisson parameter", {
  V <- vcov(est)
  co <- coef(est)
  expect_equal(rownames(V), names(co))
  N <- get.processes(seq5000)$counting
  Ni <- N$Ni
  names(Ni) <- states
  # multinomial rows
  expect_equal(V["p(a,c)", "p(a,c)"], unname(co["p(a,c)"] * (1 - co["p(a,c)"]) / Ni["a"]),
               tolerance = 1e-4)
  expect_equal(V["p(a,c)", "p(a,g)"], unname(-co["p(a,c)"] * co["p(a,g)"] / Ni["a"]),
               tolerance = 1e-4)
  expect_equal(V["p(a,c)", "p(c,a)"], 0, tolerance = 1e-8)
  # shifted Poisson: var(lambda) = lambda / (number of sojourn times)
  expect_equal(V["lambda", "lambda"], unname(co["lambda"] / sum(Ni)), tolerance = 1e-4)
})


test_that("vcov of a Markov chain and of a censored parametric model", {
  mk <- mm(states = c("a", "b"), init = c(0.5, 0.5), k = 1,
           ptrans = matrix(c(0.9, 0.1, 0.3, 0.7), 2, byrow = TRUE))
  sq <- simulate(mk, nsim = 2000, seed = 1)
  em <- suppressMessages(fitmm(sq, c("a", "b"), k = 1))
  V <- vcov(em)
  Ni <- table(factor(head(sq[[1]], -1), levels = c("a", "b")))
  expect_equal(V["p(a,b)", "p(a,b)"], unname(em$ptrans[1, 2] * em$ptrans[1, 1] / Ni["a"]))
  pij3 <- matrix(c(0, 0.6, 0.4, 0.5, 0, 0.5, 0.7, 0.3, 0), 3, byrow = TRUE)
  x <- smmparametric(c("a", "b", "c"), rep(1/3, 3), pij3, "fi",
                     c("geom", "pois", "dweibull"), matrix(c(0.3, 2, 0.6, NA, NA, 0.8), 3),
                     cens.beg = TRUE, cens.end = TRUE)
  sx <- simulate(x, nsim = rep(200, 20), seed = 2)
  ex <- suppressMessages(fitsmm(sx, c("a", "b", "c"), "fi", c("geom", "pois", "dweibull"),
                                cens.beg = TRUE, cens.end = TRUE))
  se <- sqrt(diag(vcov(ex)))
  expect_true(all(is.finite(se)))
  expect_true(all(se < 0.2))
  expect_error(vcov(suppressMessages(fitsmm(seq5000, states, "f"))), "parametric models only")
})


test_that("print and summary", {
  expect_output(print(smmspec), "Specified parametric semi-Markov model")
  expect_output(print(est), "log-likelihood")
  s <- summary(est)
  expect_s3_class(s, "summary.smmfit")
  expect_equal(colnames(s$coefficients), c("Estimate", "Std. Error"))
  expect_output(print(s), "Std. Error")
})


test_that("sequences given as factors", {
  f <- lapply(seq5000, factor)
  ef <- suppressMessages(fitsmm(f, states, type.sojourn = "f", distr = "pois"))
  expect_equal(coef(ef), coef(est))
  expect_equal(logLik(est, sequences = f), logLik(est))
})


test_that("the initial distribution must sum to one", {
  expect_error(smmparametric(states = states, init = rep(1/2, 4), ptrans = pij,
                             type.sojourn = "f", distr = "pois", param = c(2, NA)),
               "sum")
  expect_error(mm(states = c("a", "b"), init = c(0.7, 0.7), k = 1,
                  ptrans = matrix(c(0.9, 0.1, 0.3, 0.7), 2, byrow = TRUE)), "sum")
})


test_that("the S3 classes go from the most specific to the most general", {
  expect_equal(class(smmspec), c("smmparametric", "smm"))
  expect_equal(class(est), c("smmfit", "smmparametric", "smm"))
  estnp <- suppressMessages(fitsmm(sequences = seq5000, states = states,
                                   type.sojourn = "f"))
  expect_equal(class(estnp), c("smmfit", "smmnonparametric", "smm"))
  mk <- mm(states = states, init = rep(1/4, 4), k = 1,
           ptrans = matrix(rep(1/4, 16), 4))
  expect_equal(class(mk), "mm")
  em <- suppressMessages(fitmm(sequences = simulate(mk, nsim = 500, seed = 1),
                               states = states, k = 1))
  expect_equal(class(em), c("mmfit", "mm"))
})


test_that("the accessors return the components of the models", {
  expect_equal(get.states(smmspec), states)
  expect_equal(get.type.sojourn(est), "f")
  expect_equal(get.distr(smmspec), smmspec$distr)
  expect_equal(get.param(est), est$param)
  expect_equal(get.ptrans(est), est$ptrans)
  expect_equal(get.init(est), est$init)
  expect_equal(unname(rowSums(get.ptrans(est))), rep(1, 4))
  estnp <- suppressMessages(fitsmm(sequences = seq5000, states = states,
                                   type.sojourn = "f"))
  expect_error(get.param(estnp), "non-parametric")
  expect_equal(get.distr(estnp), estnp$distr)
  mk <- mm(states = states, init = rep(1/4, 4), k = 1,
           ptrans = matrix(rep(1/4, 16), 4))
  expect_equal(get.ptrans(mk), mk$ptrans)
  expect_equal(get.states(mk), states)
  expect_error(get.type.sojourn(mk), "semi-Markov")
  expect_error(get.ptrans(1:3), "must be an object")
})


test_that("non-parametric estimation censored at the end: no mass lost (Efron)", {
  st <- c("a", "b", "c")
  # in state a, the longest sojourn (7) is censored and longer than all the
  # complete ones (2, 1, 3, 1, 2): Kaplan-Meier leaves a mass 1/6 beyond 3
  s1 <- c(rep("a", 2), "b", "b", rep("c", 3), "a", rep("b", 2), rep("a", 7))
  s2 <- c(rep("a", 3), rep("c", 2), "b", "a", rep("c", 2), "a", "a", "b", "c")
  for (ty in c("fij", "fi", "fj", "f")) {
    fit <- suppressMessages(fitsmm(list(s1, s2), st, type.sojourn = ty,
                                   distr = "nonparametric", cens.end = TRUE))
    expect_true(is.finite(as.numeric(logLik(fit))), info = ty)
    expect_equal(unname(rowSums(get.ptrans(fit))), rep(1, 3), info = ty)
  }
  fit <- suppressMessages(fitsmm(list(s1, s2), st, type.sojourn = "fi",
                                 distr = "nonparametric", cens.end = TRUE))
  expect_equal(unname(get.distr(fit)["a", ]),
               c(1/3, 1/3, 1/6, 0, 0, 0, 1/6), tolerance = 1e-12)
  expect_equal(as.numeric(logLik(fit)), -20.70729, tolerance = 1e-6)
})


test_that("anova() gives the likelihood ratio test of nested models", {
  state <- cut(rouenRain$rr, breaks = c(-Inf, 1, 10, Inf), right = FALSE,
               labels = c("D", "W", "H"))
  summer <- format(rouenRain$date, "%m") %in% c("06", "07", "08")
  seqrain <- split(as.character(state[summer]),
                   format(rouenRain$date[summer], "%Y"))
  st <- c("D", "W", "H")
  g <- suppressMessages(fitsmm(seqrain, st, "fi", distr = c("geom", "geom", "geom"),
                               cens.beg = TRUE, cens.end = TRUE))
  w <- suppressMessages(fitsmm(seqrain, st, "fi", distr = c("dweibull", "geom", "geom"),
                               cens.beg = TRUE, cens.end = TRUE))
  a <- anova(w, g)
  expect_s3_class(a, "anova")
  expect_equal(rownames(a), c("g", "w"))
  expect_equal(a$Chisq[2], 2 * (as.numeric(logLik(w)) - as.numeric(logLik(g))))
  expect_equal(a$Chisq[2], 31.836, tolerance = 1e-4)
  expect_equal(a[["Pr(>Chisq)"]][2],
               pchisq(a$Chisq[2], df = 1, lower.tail = FALSE))
  expect_equal(a$AIC, c(AIC(g), AIC(w)))
  expect_error(anova(g), "At least two")
  g5 <- suppressMessages(fitsmm(seqrain[1:5], st, "fi", distr = c("geom", "geom", "geom"),
                                cens.beg = TRUE, cens.end = TRUE))
  expect_error(anova(g, g5), "same sequences")
  m1 <- suppressMessages(fitmm(seqrain, st, k = 1))
  m2 <- suppressMessages(fitmm(seqrain, st, k = 2))
  expect_equal(anova(m1, m2)[["Df diff"]][2], 12)
})


test_that("the registry of the distributions: built-in and user-defined distributions", {
  tab <- smmDistribution()
  expect_equal(tab$name[tab$builtin], c("unif", "geom", "pois", "dweibull", "nbinom"))
  expect_error(smmDistribution("pois", d = function(k, par) dpois(k - 1, par)), "built-in")
  expect_error(smmparametric(states = c("a", "b", "c"), init = rep(1/3, 3),
                             ptrans = matrix(c(0, .5, .5, .5, 0, .5, .5, .5, 0), 3),
                             type.sojourn = "f", distr = "unknown", param = c(1, NA)),
               "unknown")

  smmDistribution("binom5test", npar = 1, parnames = "prob",
                  d = function(k, par) dbinom(k - 1, size = 5, prob = par[1]),
                  lower = 0, upper = 1, start = 0.5)
  st <- c("a", "b", "c")
  pt <- matrix(c(0, 0.6, 0.4, 0.5, 0, 0.5, 0.7, 0.3, 0), nrow = 3, byrow = TRUE)
  x <- smmparametric(st, rep(1/3, 3), pt, "fi", c("binom5test", "pois", "geom"),
                     matrix(c(0.3, 2, 0.4, NA, NA, NA), nrow = 3))
  # the distribution is the one given by the user
  expect_equal(get.f(x, k = 6)[1, ], dbinom(0:5, 5, 0.3))
  expect_error(smmparametric(st, rep(1/3, 3), pt, "fi", c("binom5test", "pois", "geom"),
                             matrix(c(1.3, 2, 0.4, NA, NA, NA), nrow = 3)), "binom5test")
  seqs <- simulate(x, nsim = c(2000, 3000), seed = 1)
  expect_true(all(rle(seqs[[1]])$lengths[rle(seqs[[1]])$values == "a"] <= 6))
  est <- suppressMessages(fitsmm(seqs, st, "fi", distr = c("binom5test", "pois", "geom")))
  expect_equal(unname(coef(est)["prob(a)"]), 0.3, tolerance = 0.03)
  expect_equal(get.Kpar(est), 6) # 3 parameters of the laws, 3 transitions
  expect_true(all(is.finite(diag(vcov(est)))))

  # coupled case: type "fij" censored at the end (joint maximization)
  dm <- matrix(c(NA, "binom5test", "geom", "pois", NA, "binom5test", "geom", "pois", NA),
               3, byrow = TRUE)
  pm <- array(NA, c(3, 3, 2))
  pm[, , 1] <- matrix(c(NA, 0.3, 0.4, 2, NA, 0.6, 0.4, 3, NA), 3, byrow = TRUE)
  y <- smmparametric(st, rep(1/3, 3), pt, "fij", dm, pm, cens.end = TRUE)
  sy <- simulate(y, nsim = rep(300, 20), seed = 2)
  ey <- suppressMessages(fitsmm(sy, st, "fij", distr = dm, cens.end = TRUE))
  expect_true(is.finite(as.numeric(logLik(ey))))
  expect_equal(unname(ey$param[, , 1]), pm[, , 1], tolerance = 0.15)
})


test_that("the built-in distributions give the same values as smmR 1.0.7", {
  st <- c("a", "b", "c")
  pt <- matrix(c(0, 0.6, 0.4, 0.5, 0, 0.5, 0.7, 0.3, 0), nrow = 3, byrow = TRUE)
  x <- smmparametric(st, rep(1/3, 3), pt, "fi", c("geom", "pois", "dweibull"),
                     matrix(c(0.3, 2, 0.6, NA, NA, 0.8), nrow = 3))
  f <- get.f(x, k = 5)
  expect_equal(f[1, ], dgeom(0:4, 0.3))
  expect_equal(f[2, ], dpois(0:4, 2))
  expect_equal(f[3, ], DiscreteWeibull::ddweibull(1:5, q = 0.6, beta = 0.8, zero = FALSE))
  # the simulation of the built-in distributions is unchanged (C++)
  expect_equal(head(simulate(x, nsim = 50, seed = 1)[[1]], 10),
               c("a", "a", "b", "b", "b", "b", "b", "a", "a", "c"))
})


test_that("logLik of a non-parametric model: sequences whose kmax differs from the kmax of the model", {
  st <- c("a", "b")
  pt <- matrix(c(0, 1, 1, 0), nrow = 2, byrow = TRUE)
  for (ce in c(FALSE, TRUE)) {
    x <- smmnonparametric(st, c(0.5, 0.5), pt, "f", c(0.5, 0.3, 0.2), cens.end = ce)
    # the same model with zeros after kmax = 3
    x6 <- smmnonparametric(st, c(0.5, 0.5), pt, "f", c(0.5, 0.3, 0.2, 0, 0, 0), cens.end = ce)
    # kmax of the sequence (3) equal to the kmax of the model
    s1 <- list(c("a", "a", "b", "b", "b", "a"))
    expect_equal(as.numeric(logLik(x, sequences = s1)), log(0.5) + log(0.3) + log(0.2), info = ce)
    # kmax of the sequence (2) smaller than the kmax of the model: accepted
    s2 <- list(c("a", "b", "b", "a"))
    expect_equal(as.numeric(logLik(x, sequences = s2)), log(0.5) + log(0.5) + log(0.3), info = ce)
    expect_equal(logLik(x6, sequences = s2), logLik(x, sequences = s2), ignore_attr = TRUE)
    # a sojourn time (4) longer than the kmax of the model: probability 0
    s3 <- list(c("a", "a", "a", "a", "b", "a"))
    expect_warning(ll <- logLik(x, sequences = s3), "longer than kmax = 3")
    expect_equal(as.numeric(ll), -Inf)
    expect_equal(as.numeric(logLik(x6, sequences = s3)), -Inf)
    # an event of probability 0 for the model gives -Inf
    xa <- smmnonparametric(st, c(1, 0), pt, "f", c(0.5, 0.3, 0.2), cens.end = ce)
    expect_equal(as.numeric(logLik(xa, sequences = list(c("b", "a", "a")))), -Inf, info = ce)
  }
  # fitted model evaluated on new, shorter sequences
  y <- smmnonparametric(st, c(0.5, 0.5), pt, "f", c(0.2, 0.3, 0.3, 0.2))
  sq <- simulate(y, nsim = rep(500, 4), seed = 3)
  fit <- suppressMessages(fitsmm(sq, st, "f", distr = "nonparametric"))
  expect_true(is.finite(as.numeric(logLik(fit, sequences = list(c("a", "b", "a"))))))
})


test_that("logLik is -Inf when an observed event has probability 0 (parametric and Markov models)", {
  st <- c("a", "b", "c")
  pt <- matrix(c(0, 1, 0, 0.5, 0, 0.5, 0.5, 0.5, 0), nrow = 3, byrow = TRUE)
  x <- smmparametric(st, c(1, 0, 0), pt, "f", "pois", c(2, NA))
  ok <- list(c("a", "a", "b", "b", "c", "a"))
  expect_true(is.finite(as.numeric(logLik(x, sequences = ok))))
  # transition a -> c of probability 0
  expect_equal(as.numeric(logLik(x, sequences = list(c("a", "c", "c", "b")))), -Inf)
  # initial state b of probability 0
  expect_equal(as.numeric(logLik(x, sequences = list(c("b", "a", "a")))), -Inf)
  # the fit is unchanged: the value at the estimation is finite
  sq <- simulate(x, nsim = rep(300, 5), seed = 4)
  fit <- suppressMessages(fitsmm(sq, st, "f", distr = "pois"))
  expect_true(is.finite(as.numeric(logLik(fit))))
  expect_equal(as.numeric(logLik(fit, sequences = list(c("b", "a", "a")))), -Inf)
  # Markov chain
  m <- mm(st, c(1, 0, 0), pt)
  expect_true(is.finite(as.numeric(logLik(m, sequences = list(c("a", "b", "a"))))))
  expect_equal(as.numeric(logLik(m, sequences = list(c("a", "c", "a")))), -Inf)
})


test_that("log-likelihood of the censored models: independent computation, all types, parametric and non-parametric", {
  st <- c("a", "b", "c")
  pt <- matrix(c(0, 0.6, 0.4, 0.5, 0, 0.5, 0.7, 0.3, 0), nrow = 3, byrow = TRUE)
  init <- c(0.2, 0.3, 0.5)
  # first sojourn (cens.beg): p_ij P(X_ij >= L); last sojourn (cens.end):
  # sum_j p_ij P(X_ij >= L); without censoring at the end, the last sojourn is not used
  brute <- function(sq, fij, cb, ce) {
    Sge <- function(i, j, L) 1 - sum(vapply(seq_len(L - 1), function(k) fij(i, j, k), 0))
    ll <- 0
    for (y in sq) {
      r <- rle(y); J <- match(r$values, st); L <- r$lengths; n <- length(J)
      ll <- ll + log(init[J[1]])
      if (n > 1) for (m in 1:(n - 1)) {
        ll <- ll + log(pt[J[m], J[m + 1]]) +
          if (m == 1 && cb) log(Sge(J[1], J[2], L[1])) else log(fij(J[m], J[m + 1], L[m]))
      }
      if (ce) {
        i <- J[n]
        ll <- ll + log(sum(vapply(setdiff(1:3, i), function(j) pt[i, j] * Sge(i, j, L[n]), 0)))
      }
    }
    ll
  }
  sq <- c(simulate(smmparametric(st, init, pt, "f", "geom", c(0.4, NA)), nsim = c(30, 25, 12), seed = 5),
          list(c("a", "a", "a")))
  K <- 300
  P <- matrix(c(NA, 0.3, 0.5, 0.2, NA, 0.6, 0.4, 0.7, NA), 3, byrow = TRUE)
  dm <- matrix("geom", 3, 3); diag(dm) <- NA
  pa <- array(NA, c(3, 3, 2)); pa[, , 1] <- P
  fd <- array(0, c(3, 3, K))
  for (i in 1:3) for (j in 1:3) if (i != j) fd[i, j, ] <- dgeom(0:(K - 1), P[i, j])
  mods <- list(
    fij = list(d = dm, p = pa, fn = function(i, j, k) dgeom(k - 1, P[i, j]), np = fd),
    fi = list(d = rep("pois", 3), p = matrix(c(2, 3, 1.5, NA, NA, NA), 3),
              fn = function(i, j, k) dpois(k - 1, c(2, 3, 1.5)[i]),
              np = t(sapply(c(2, 3, 1.5), function(l) dpois(0:(K - 1), l)))),
    fj = list(d = rep("geom", 3), p = matrix(c(0.3, 0.5, 0.2, NA, NA, NA), 3),
              fn = function(i, j, k) dgeom(k - 1, c(0.3, 0.5, 0.2)[j]),
              np = t(sapply(c(0.3, 0.5, 0.2), function(p) dgeom(0:(K - 1), p)))),
    f = list(d = "nbinom", p = c(2, 0.4), fn = function(i, j, k) dnbinom(k - 1, 2, 0.4),
             np = dnbinom(0:(K - 1), 2, 0.4)))
  for (ty in names(mods)) for (cb in c(FALSE, TRUE)) for (ce in c(FALSE, TRUE)) {
    m <- mods[[ty]]
    b <- brute(sq, m$fn, cb, ce)
    xp <- smmparametric(st, init, pt, ty, m$d, m$p, cens.beg = cb, cens.end = ce)
    xn <- smmnonparametric(st, init, pt, ty, m$np, cens.beg = cb, cens.end = ce)
    info <- paste(ty, cb, ce)
    expect_equal(as.numeric(logLik(xp, sequences = sq)), b, info = info)
    expect_equal(as.numeric(logLik(xn, sequences = sq)), b, info = info)
  }
})


test_that("the parametric estimators maximize the log-likelihood (censoring at the beginning and at the end)", {
  st <- c("a", "b", "c")
  pt <- matrix(c(0, 0.6, 0.4, 0.5, 0, 0.5, 0.7, 0.3, 0), nrow = 3, byrow = TRUE)
  x0 <- smmparametric(st, rep(1/3, 3), pt, "fi", c("geom", "pois", "nbinom"), matrix(c(0.3, 2, 3, NA, NA, 0.5), 3))
  sq <- simulate(x0, nsim = rep(40, 30), seed = 7)
  dm <- matrix(c(NA, "geom", "pois", "nbinom", NA, "geom", "dweibull", "pois", NA), 3, byrow = TRUE)
  for (ty in c("fij", "fi", "fj", "f")) {
    distr <- switch(ty, fij = dm, fi = c("geom", "pois", "nbinom"), fj = c("dweibull", "geom", "pois"), f = "nbinom")
    fit <- suppressMessages(fitsmm(sq, st, ty, distr = distr, cens.beg = TRUE, cens.end = TRUE))
    ll0 <- as.numeric(logLik(fit))
    idx <- which(!is.na(fit$param))
    obj <- function(th) {
      y <- fit; y$param[idx] <- th
      v <- suppressWarnings(as.numeric(logLik(y, sequences = sq)))
      if (is.finite(v)) -v else 1e100
    }
    o <- optim(fit$param[idx], obj, control = list(maxit = 2000, reltol = 1e-12))
    expect_lt(-o$value - ll0, 1e-3, label = ty)
  }
})


test_that("non-parametric estimation: direct and Kaplan-Meier estimators, censoring at the beginning", {
  st <- c("a", "b", "c")
  pt <- matrix(c(0, 0.6, 0.4, 0.5, 0, 0.5, 0.7, 0.3, 0), nrow = 3, byrow = TRUE)
  x0 <- smmparametric(st, rep(1/3, 3), pt, "fi", c("geom", "pois", "nbinom"), matrix(c(0.3, 2, 3, NA, NA, 0.5), 3))
  sq <- simulate(x0, nsim = rep(40, 30), seed = 7)
  # several sequences without censoring: empirical estimators (direct estimation)
  fit <- suppressMessages(fitsmm(sq, st, "fij"))
  cnt <- smmR:::processesSemiMarkov(sq, st, verbose = FALSE)$counting
  expect_equal(unname(get.ptrans(fit)), unname(cnt$Nij / rowSums(cnt$Nij)))
  expect_equal(fit$distr[1, 2, ], cnt$Nijk[1, 2, ] / sum(cnt$Nijk[1, 2, ]))
  # the estimators maximize the log-likelihood (type "f": softmax parametrization)
  for (cb in c(FALSE, TRUE)) for (ce in c(FALSE, TRUE)) {
    fit <- suppressMessages(fitsmm(sq, st, "f", cens.beg = cb, cens.end = ce))
    obj <- function(eta) {
      y <- fit; y$distr <- exp(eta) / sum(exp(eta))
      -as.numeric(logLik(y, sequences = sq))
    }
    o <- optim(log(pmax(fit$distr, 1e-10)), obj, method = "BFGS", control = list(maxit = 2000))
    expect_lt(-o$value - as.numeric(logLik(fit)), 1e-4, label = paste(cb, ce))
  }
  # censoring at the beginning, all types: finite log-likelihood
  for (ty in c("fij", "fi", "fj", "f")) {
    fit <- suppressMessages(fitsmm(sq, st, ty, cens.beg = TRUE))
    expect_true(is.finite(as.numeric(logLik(fit))), label = ty)
  }
  expect_error(fitsmm(sq, st, "fij", cens.beg = TRUE, cens.end = TRUE), "not implemented")
  expect_error(fitsmm(sq, st, "fj", cens.beg = TRUE, cens.end = TRUE), "not implemented")
})


test_that("uniform distribution: the censored sojourn times are taken into account", {
  st <- c("a", "b")
  pt <- matrix(c(0, 1, 1, 0), 2, byrow = TRUE)
  x <- smmparametric(st, c(0.5, 0.5), pt, "f", "unif", c(6, NA), cens.end = TRUE)
  sq <- simulate(x, nsim = rep(10, 50), seed = 3)
  fit <- suppressMessages(fitsmm(sq, st, "f", distr = "unif", cens.end = TRUE))
  expect_true(is.finite(as.numeric(logLik(fit))))
  # complete 1 and 2, censored X > 4: log L(n) = -3 log(n) + log(n - 4), maximum at n = 6
  expect_equal(smmR:::.fitUnif(c(1, 1, 0, 0), c(0, 0, 0, 1))[1], 6)
  expect_equal(smmR:::.fitUnif(c(1, 1, 0, 0))[1], 2)
})


test_that("reliability indicators: exact values for geometric sojourn times (equivalent Markov chain)", {
  # With geometric sojourn times theta_i, the semi-Markov chain is a Markov
  # chain with transition matrix M[i, i] = 1 - theta_i, M[i, j] = theta_i p_ij
  st <- c("a", "b", "c")
  pt <- matrix(c(0, 0.6, 0.4, 0.5, 0, 0.5, 0.7, 0.3, 0), nrow = 3, byrow = TRUE)
  th <- c(0.3, 0.5, 0.6)
  init <- c(0.2, 0.3, 0.5)
  x <- smmparametric(st, init, pt, "fi", rep("geom", 3), matrix(c(th, NA, NA, NA), 3))
  M <- diag(1 - th) + diag(th) %*% pt
  U <- 1:2; D <- 3; K <- 8
  Mk <- function(A, k) Reduce(`%*%`, rep(list(A), k), diag(nrow(A)))
  A <- sapply(0:K, function(k) sum(init %*% Mk(M, k)[, U]))
  R <- sapply(0:K, function(k) sum(init[U] %*% Mk(M[U, U], k)))
  Mt <- sapply(0:K, function(k) 1 - sum(init[D] %*% Mk(M[D, D, drop = FALSE], k)))
  expect_equal(unname(availability(x, k = K, upstates = c("a", "b"))[, 1]), A)
  expect_equal(unname(reliability(x, k = K, upstates = c("a", "b"))[, 1]), R)
  expect_equal(unname(maintainability(x, k = K, upstates = c("a", "b"))[, 1]), Mt)
  bmp <- failureRate(x, k = K, upstates = c("a", "b"), epsilon = 0)[, 1]
  expect_equal(unname(bmp), c(1 - R[1], 1 - R[-1] / R[-(K + 1)]))
  # MTTF from each up state, whatever the order of 'upstates'
  mt <- solve(diag(2) - M[U, U], rep(1, 2))
  expect_equal(mttf(x, upstates = c("b", "a"))[, "mttf"], c(a = mt[1], b = mt[2]))
  expect_equal(unname(mttr(x, upstates = c("a", "b"))[, "mttr"]), 1 / th[3])
  # k = 0
  expect_equal(unname(availability(x, k = 0, upstates = c("a", "b"))[, 1]), A[1])
  expect_equal(unname(reliability(x, k = 0, upstates = c("a", "b"))[, 1]), R[1])
  expect_equal(nrow(failureRate(x, k = 0, upstates = c("a", "b"))), 1)
  # the threshold epsilon: lambda(k) = 0 only if R(k - 1) < epsilon
  y <- smmparametric(c("u", "d"), c(1, 0), matrix(c(0, 1, 1, 0), 2, byrow = TRUE), "fi",
                     c("geom", "geom"), matrix(c(0.9, 0.5, NA, NA), 2))
  expect_equal(unname(failureRate(y, k = 5, upstates = "u")[, 1]), c(0, 0.9, 0.9, 0.9, 0.9, 0))
  # the subset of down states must not be empty
  expect_error(mttf(x), "down states")
  expect_error(maintainability(x, k = 3), "down states")
})


test_that("simulation: Markov chains of order k >= 3, states names, seeds", {
  # order 3: each word of length 3 determines the next state
  st <- c("a", "b")
  w <- as.matrix(expand.grid(1:2, 1:2, 1:2)[, 3:1])  # lexicographic order
  nxt <- ifelse(w[, 1] == w[, 3], 2, 1)              # next = "b" iff first == last
  p3 <- t(sapply(nxt, function(j) replace(c(0.01, 0.01), j, 0.99)))
  m3 <- mm(st, rep(1/8, 8), p3, k = 3)
  y <- simulate(m3, nsim = 20000, seed = 1)[[1]]
  ctx <- paste0(head(y, -3), head(y[-1], -2), head(y[-(1:2)], -1))
  expect_gt(mean(y[-(1:3)][ctx == "aba"] == "b"), 0.95)
  expect_gt(mean(y[-(1:3)][ctx == "abb"] == "a"), 0.95)
  expect_equal(length(simulate(m3, nsim = 2, seed = 1)[[1]]), 2)
  # states with several characters
  m1 <- mm(c("s1", "s2"), c(0.5, 0.5), matrix(c(0.9, 0.1, 0.2, 0.8), 2, byrow = TRUE))
  expect_true(all(simulate(m1, nsim = 50, seed = 1)[[1]] %in% c("s1", "s2")))
  # without 'seed', set.seed() makes the simulation reproducible; with 'seed',
  # the state of the random number generator is restored
  x <- smmparametric(st, c(0.5, 0.5), matrix(c(0, 1, 1, 0), 2), "f", "geom", c(0.3, NA))
  set.seed(10); a <- simulate(x, nsim = 30)
  set.seed(10); b <- simulate(x, nsim = 30)
  expect_identical(a, b)
  set.seed(5); r0 <- runif(1)
  set.seed(5); invisible(simulate(x, nsim = 30, seed = 99)); expect_equal(runif(1), r0)
  set.seed(5); invisible(simulate(m1, nsim = 30, seed = 99)); expect_equal(runif(1), r0)
  expect_error(simulate(x, nsim = 10, seed = 3e9), "seed")
})


test_that("estimation: limit initial distribution, unobserved transitions, arguments", {
  st <- c("a", "b", "c")
  pt <- matrix(c(0, 0.6, 0.4, 0.5, 0, 0.5, 0.7, 0.3, 0), nrow = 3, byrow = TRUE)
  x <- smmparametric(st, c(0.2, 0.3, 0.5), pt, "fi", c("geom", "pois", "geom"), matrix(c(0.3, 2, 0.5, NA, NA, NA), 3))
  sq <- simulate(x, nsim = rep(500, 10), seed = 4)
  fl <- suppressMessages(fitsmm(sq, st, "fi", distr = c("geom", "pois", "geom"), init.estim = "limit"))
  expect_equal(get.init(fl), get.limitDistribution(fl), ignore_attr = TRUE)
  # a state never left: clear error
  expect_error(suppressMessages(fitsmm(list(c("a", "a", "b", "b", "a", "c")), st, "f")), "No transition is observed")
  expect_error(suppressWarnings(fitmm(list(c("a", "a", "b", "a")), st, k = 1)), "No transition is observed")
  expect_error(fitsmm(list(c("a", "b"), character(0)), st, "f"), "non-empty")
  expect_error(fitsmm(sq, c("a", "a", "b", "c"), "f"), "distinct")
  expect_error(fitsmm(sq, st, "f", cens.end = NA), "TRUE or FALSE")
  # parameters NA: clear message
  expect_error(smmparametric(st, c(0.2, 0.3, 0.5), pt, "f", "geom", c(NA, NA)), "only the first parameter")
})
