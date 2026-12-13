.fit.param.fj.unif <- function(counting, j, kmax, nc = NULL) {
  
  return(.fitUnif(counting$Njk[j, ], nc))
  
}
