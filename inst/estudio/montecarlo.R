source("datos.R")
source("simular.R")
set.seed(1308)
n <- 100000L
resultados <- do.call(rbind,lapply(seq_len(nrow(municipios)),function(j){
  m <- municipios[j,]
  x <- simular(m$N,m$tasa,mu,equipos,horizonte,descuento,n)
  data.frame(municipio=m$nombre,medida=rownames(x),n=n,x,row.names=NULL)
}))
write.csv(resultados,"simulacion.csv",row.names=FALSE)
