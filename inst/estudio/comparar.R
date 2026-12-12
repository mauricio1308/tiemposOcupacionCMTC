library(tiemposOcupacionCMTC)
source("datos.R")
modelo <- function(N,tasa) {
  i <- 0:N
  j <- seq_len(N)
  u <- (N-i)*tasa
  d <- pmin(i,equipos)*mu
  Q <- Matrix::sparseMatrix(i=c(j,j+1,i+1),j=c(j+1,j,i+1),
                            x=c(u[j],d[-1],-u-d))
  a <- as.numeric(i==0)
  h <- which(i>N/4)
  tarifa <- 24*12500*pmin(i,equipos)
  M <- matOcupacionCMTC(Q,horizonte,a)
  Md <- discountedOccupationTime(Q,horizonte,a,descuento)
  stopifnot(abs(sum(M)-horizonte)<1e-10,
            abs(sum(Md)+expm1(-descuento*horizonte)/descuento)<1e-10)
  c(saltos=sum(expectedTransitionCounts(Q,horizonte,a)),
    entradas=expectedEntries(Q,horizonte,a,h),
    horas=24*sum(M[h]),
    costo=expectedReward(Q,horizonte,a,tarifa),
    presente=expectedReward(Q,horizonte,a,tarifa,descuento),
    varianza=24^2*occupationVariance(Q,horizonte,a,h))
}
mc <- read.csv("simulacion.csv")
res <- do.call(rbind,lapply(seq_len(nrow(municipios)),function(j){
  m <- municipios[j,]
  x <- modelo(m$N,m$tasa)
  data.frame(municipio=m$nombre,medida=names(x),analitico=as.numeric(x))
}))
stopifnot(identical(res$municipio,mc$municipio),identical(res$medida,mc$medida))
res <- cbind(res,mc[,c("n","media","ee")])
res$z <- (res$media-res$analitico)/res$ee
write.csv(res,"comparacion.csv",row.names=FALSE)
print(res,digits=5,row.names=FALSE)
