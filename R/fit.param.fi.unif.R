.fit.param.fi.unif <- function(counting, i, kmax, nc = NULL) {
  
  return(.fitUnif(counting$Nik[i, ], nc))
  
}
