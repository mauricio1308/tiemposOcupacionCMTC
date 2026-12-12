library(tiemposOcupacionCMTC)
igual <- function(x,y,tol=1e-10) {
  stopifnot(isTRUE(all.equal(as.numeric(x),as.numeric(y),tolerance=tol)))
}
Q <- matrix(c(-2,2,0,0),2,byrow=TRUE,dimnames=list(c("a","b"),c("a","b")))
a <- c(1,0)
for (G in list(Q,Matrix::Matrix(Q,sparse=TRUE))) {
  for(t in c(0,0.01,1,4,100)) {
    p <- -expm1(-2*t)
    igual(expectedTransitionCounts(G,t,a),c(0,0,p,0))
    igual(expectedEntries(G,t,a,"b"),p)
    igual(expectedEntries(G,t,a,1:2),0)
    igual(expectedEntries(G,t,rev(a),2),0)
    igual(expectedReward(G,t,a,c(4,0)),2*p)
    igual(expectedReward(G,t,a,c(-4,0),1),4*expm1(-3*t)/3)
    igual(discountedOccupationTime(G,t,a,0),matOcupacionCMTC(G,t,a))
    # Varianza de min(Exp(2),t).
    v <- (1-(1+2*t)*exp(-2*t))/2-(p/2)^2
    igual(occupationVariance(G,t,a,1),v)
    igual(occupationVariance(G,t,a,"b"),v)
    igual(occupationVariance(G,t,a,1:2),0)
  }
}
Z <- matrix(0,2,2)
igual(occupationVariance(Z,3,c(.2,.8),2),1.44)
igual(expectedReward(Z,3,a,c(2,0),.5),-4*expm1(-1.5))
igual(expectedTransitionCounts(Z,5,a),rep(0,4))
# Segunda integral ordenada por bloques de Van Loan.
set.seed(2026)
for(n in 3:7) {
  G <- matrix(runif(n*n),n)
  diag(G) <- 0
  diag(G) <- -rowSums(G)
  p <- runif(n)
  p <- p/sum(p)
  S <- Matrix::Matrix(G,sparse=TRUE)
  t <- 2.3
  r <- as.numeric(seq_len(n)<=2)
  B <- diag(r)
  O <- matrix(0,n,n)
  A <- rbind(cbind(G,B,O),cbind(O,G,B),cbind(O,O,G))
  E <- expm::expm(A*t)
  ix <- seq_len(n)
  media <- sum(p %*% E[ix,n+ix])
  varianza <- 2*sum(p %*% E[ix,2*n+ix])-media^2
  igual(occupationVariance(S,t,p,1:2),varianza)
  igual(occupationVariance(G,t,p,1:2),varianza)
  igual(expectedReward(S,t,p,r),media)
  igual(matOcupacionCMTC(S,t,p),matOcupacionCMTC(G,t,p,"van_loan"))
  igual(matOcupacionCMTC(S,t,p,"embedded_corrected"),
        matOcupacionCMTC(G,t,p,"embedded_corrected"))
  igual(expectedEntries(S,t,p,c(2,1,2)),sum(expectedTransitionCounts(G,t,p)[-(1:2),1:2]))
  D <- G-diag(.2,n)
  ref <- p %*% solve(D,expm::expm(D*t)-diag(n))
  igual(discountedOccupationTime(S,t,p,.2),ref)
}
for(expr in list(quote(expectedEntries(Q,1,a,0)),quote(expectedEntries(Q,1,a,"x")),
                 quote(occupationVariance(Q,1,a,NA)),quote(expectedReward(Q,1,a,1)),
                 quote(discountedOccupationTime(Q,1,a,-1)),
                 quote(expectedEntries(-Matrix::Matrix(Q,sparse=TRUE),1,a,1))))
  stopifnot(inherits(try(eval(expr),silent=TRUE),"try-error"))
# Cadena dispersa con diez mil estados, tasa 1 y absorción en el último.
n <- 10000L
i <- seq_len(n-1L)
S <- Matrix::sparseMatrix(i=c(i,i),j=c(i,i+1L),x=rep(c(-1,1),each=n-1L),dims=c(n,n))
p <- as.numeric(seq_len(n)==1)
C <- expectedTransitionCounts(S,1,p)
stopifnot(inherits(C,"sparseMatrix"))
igual(sum(C),1)
igual(expectedEntries(S,1,p,2:n),-expm1(-1))
igual(occupationVariance(S,1,p,1),1-2/exp(1)-exp(-2))
