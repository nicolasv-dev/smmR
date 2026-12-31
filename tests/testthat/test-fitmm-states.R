# The estimates must not depend on the order in which the states are given, on
# their names, nor on the collation order of the system

P3 <- matrix(c(.8, .1, .1, .2, .7, .1, .3, .3, .4), 3, byrow = TRUE)

chain3 <- function(n, seed = 1) {
  set.seed(seed)
  x <- integer(n)
  x[1] <- 1L
  for (i in 2:n) x[i] <- sample.int(3L, 1L, prob = P3[x[i - 1L], ])
  x
}

test_that("fitmm() does not depend on the names and the order of the states", {
  old <- Sys.getlocale("LC_COLLATE")
  on.exit(Sys.setlocale("LC_COLLATE", old))
  y <- list(chain3(2000), chain3(700, 2), chain3(300, 3))
  for (loc in c("C", "fr_FR.UTF-8", "en_US.UTF-8", "C.UTF-8")) {
    if (!nzchar(suppressWarnings(Sys.setlocale("LC_COLLATE", loc)))) next
    for (k in 1:3) for (init in c("mle", "freq", "prod", "stationary", "unif")) {
      ref <- suppressMessages(fitmm(lapply(y, function(x) c("a", "b", "c")[x]), c("a", "b", "c"), k = k, init.estim = init))
      for (st in list(c("a", "A", "b"), c("up", "down", "repair"), c("z", "y", "x"), c(2, 10, 1))) {
        sq <- lapply(y, function(x) st[x])
        f <- suppressMessages(fitmm(sq, st, k = k, init.estim = init))
        expect_equal(unname(f$ptrans), unname(ref$ptrans))
        expect_equal(unname(f$init), unname(ref$init))
        expect_equal(as.numeric(logLik(f)), as.numeric(logLik(ref)))
        expect_equal(as.numeric(logLik(mm(st, f$init, f$ptrans, k), sequences = sq)), as.numeric(logLik(ref)))
      }
    }
  }
})

test_that("fitmm() agrees with a direct count of the words", {
  st <- c("up", "down", "repair")
  y <- lapply(1:3, function(i) st[chain3(500, i)])
  N <- Reduce(`+`, lapply(y, function(x) table(factor(x[-500], st), factor(x[-1], st))))
  f <- suppressMessages(fitmm(y, st, k = 1))
  expect_equal(unname(f$ptrans), unname(unclass(N / rowSums(N))), ignore_attr = TRUE)
  expect_equal(dimnames(f$ptrans), list(st, st))
  # initial law "freq": words of each sequence only
  w <- unlist(lapply(y, function(x) paste0(x[-500], x[-1])))
  g <- suppressMessages(fitmm(y, st, k = 2, init.estim = "freq"))
  expect_equal(unname(g$init), as.vector(table(factor(w, names(g$init)))) / length(w))
})
