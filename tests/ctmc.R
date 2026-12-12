library(markovchain)
library(tiemposOcupacionCMTC)

s <- c("A","B","C")
Q <- matrix(c(-3,2,1,1,-1,0,1,2,-3),3,byrow=TRUE,dimnames=list(s,s))
a <- c(.6,.3,.1)
medidas <- function(x) {
  list(expectedTransitionCounts(x,2,a), expectedEntries(x,2,a,c("B","C")),
       expectedReward(x,2,a,c(2,-1,4)), discountedOccupationTime(x,2,a,.2),
       occupationVariance(x,2,a,"B"))
}
igual <- function(x,y) stopifnot(isTRUE(all.equal(x,y,tolerance=1e-11)))
for (fila in c(TRUE,FALSE)) {
  G <- if (fila) Q else t(Q)
  cadena <- new("ctmc",states=s,byrow=fila,generator=G)
  igual(medidas(cadena),medidas(Q))
  for (m in c("auto","embedded_original","embedded_corrected","uniformization","van_loan"))
    igual(matOcupacionCMTC(cadena,2,a,m),matOcupacionCMTC(Q,2,a,m))
  orden <- c(3,1,2)
  otra <- new("ctmc",states=s,byrow=fila,generator=G[orden,orden])
  igual(medidas(otra),medidas(Q))
}
igual(matOcupacionCMTC(Q,2,a,"embedded_corrected"),
      matOcupacionCMTC(Matrix::Matrix(Q,sparse=TRUE),2,a,"embedded_corrected"))
