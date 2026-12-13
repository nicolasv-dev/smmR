.fit.param.fij.unif <- function(counting, i, j, kmax, nc = NULL) {
  
  return(.fitUnif(counting$Nijk[i, j, ], nc))
  
}
