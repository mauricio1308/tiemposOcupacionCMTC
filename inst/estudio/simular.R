# Trayectorias independientes por saltos reales. Tiempo en días.
simular <- function(N, tasa, mu, equipos, t, descuento, n) {
  h <- floor(N/4)+1L
  estado <- integer(n)
  reloj <- saltos <- entradas <- horas <- costo <- presente <- numeric(n)
  vivos <- seq_len(n)
  while(length(vivos)) {
    i <- estado[vivos]
    subida <- (N-i)*tasa
    salida <- subida + pmin(i,equipos)*mu
    inicio <- reloj[vivos]
    fin <- pmin(t,inicio+rexp(length(i),salida))
    dt <- fin-inicio
    tarifa <- 24*12500*pmin(i,equipos)
    horas[vivos] <- horas[vivos]+24*dt*(i>=h)
    costo[vivos] <- costo[vivos]+dt*tarifa
    presente[vivos] <- presente[vivos]+tarifa*exp(-descuento*inicio)*(-expm1(-descuento*dt))/descuento
    reloj[vivos] <- fin
    sigue <- fin<t
    vivos <- vivos[sigue]
    sube <- runif(length(vivos))<subida[sigue]/salida[sigue]
    saltos[vivos] <- saltos[vivos]+1
    entradas[vivos] <- entradas[vivos]+(sube & estado[vivos]==h-1L)
    estado[vivos] <- estado[vivos]+ifelse(sube,1L,-1L)
  }
  # Error estándar de la varianza mediante el cuarto momento central.
  resumen <- function(x) c(media=mean(x),ee=sd(x)/sqrt(n))
  rbind(saltos=resumen(saltos),entradas=resumen(entradas),horas=resumen(horas),
        costo=resumen(costo),presente=resumen(presente),
        varianza=c(media=var(horas),ee=sd((horas-mean(horas))^2)*sqrt(n)/(n-1)))
}
