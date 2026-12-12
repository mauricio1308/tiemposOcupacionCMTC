#' Conteos, recompensas y varianza en una CMTC finita
#'
#' @param matrizQ Generador por filas, matriz base o matriz dispersa numérica
#'   del paquete Matrix u objeto `ctmc` de markovchain. Para objetos se respeta
#'   `byrow` y se usa el orden de `states` para alpha, rewards y los resultados.
#'   Los conteos se devuelven con origen por fila y destino por columna.
#' @param t Horizonte finito no negativo.
#' @param alpha Distribución inicial en el orden de la matriz.
#' @param states Conjunto no vacío de posiciones de R (desde 1) o nombres de
#'   columnas. Los estados repetidos se cuentan una sola vez.
#' @param rewards Tasas de recompensa por unidad de tiempo, en orden de estados.
#' @param discount Tasa de descuento continuo no negativa por unidad de tiempo.
#' @details
#' Los conteos incluyen solo saltos reales. Las entradas cuentan los pasos
#' desde fuera hacia dentro del conjunto, sin contar la posición inicial.
#' La recompensa integra la tasa del estado ocupado, ponderada por
#' exp(-discount * s). La varianza corresponde al tiempo total dentro del
#' conjunto, incluidas las covarianzas entre estados, sin descuento.
#'
#' La uniformización vectorial admite hasta un millón como producto de tasa
#' por horizonte. Si el descuento acumulado supera 40 se usa el resolvente,
#' con masa relativa descartada inferior a exp(-40).
#' @return `expectedTransitionCounts` devuelve una matriz de conteos esperados
#' con diagonal cero, dispersa para entrada dispersa. `discountedOccupationTime`
#' devuelve una matriz fila. Las otras funciones devuelven un escalar.
#' @examples
#' Q <- matrix(c(-2, 2, 0, 0), 2, byrow = TRUE)
#' a <- c(1, 0)
#' expectedTransitionCounts(Q, 1, a)
#' expectedEntries(Q, 1, a, 2)
#' expectedReward(Q, 1, a, c(10, 0))
#' discountedOccupationTime(Q, 1, a, 0.1)
#' occupationVariance(Q, 1, a, 2)
#' @export
expectedTransitionCounts <- function(matrizQ,t,alpha) {
  Q <- .validar(matrizQ,t,alpha)
  tiempos <- .ocupacion(Q,t,alpha,0)
  Matrix::diag(Q) <- 0
  if (inherits(Q,"sparseMatrix")) {
    res <- Matrix::drop0(Matrix::Diagonal(x=tiempos) %*% Q)
    dimnames(res) <- dimnames(Q)
    return(res)
  }
  Q * tiempos
}

#' @rdname expectedTransitionCounts
#' @export
expectedEntries <- function(matrizQ,t,alpha,states) {
  C <- expectedTransitionCounts(matrizQ,t,alpha)
  dentro <- .indices(C,states)
  if (length(dentro)==nrow(C)) return(0)
  sum(C[-dentro,dentro,drop=FALSE])
}

#' @rdname expectedTransitionCounts
#' @export
discountedOccupationTime <- function(matrizQ,t,alpha,discount) {
  Q <- .validar(matrizQ,t,alpha)
  matrix(.ocupacion(Q,t,alpha,discount),1,dimnames=list(NULL,colnames(Q)))
}

#' @rdname expectedTransitionCounts
#' @export
expectedReward <- function(matrizQ,t,alpha,rewards,discount=0) {
  M <- discountedOccupationTime(matrizQ,t,alpha,discount)
  if (!is.numeric(rewards) || length(rewards)!=ncol(M) ||
      any(!is.finite(rewards))) stop("Se requiere una tasa finita por estado.")
  sum(as.numeric(M)*as.numeric(rewards))
}

#' @rdname expectedTransitionCounts
#' @export
occupationVariance <- function(matrizQ,t,alpha,states) {
  Q <- .validar(matrizQ,t,alpha)
  dentro <- .indices(Q,states)
  if (t==0 || length(dentro)==nrow(Q)) return(0)
  p <- as.numeric(alpha)
  q <- max(-Matrix::diag(Q))
  if (q*t==0) {
    a <- sum(p[dentro])
    return(t^2*a*sum(p[-dentro]))
  }
  # Condicional a k eventos, los k+1 intervalos normalizados son
  # Dirichlet(1,...,1). Centramos la tasa para evitar restar momentos grandes.
  k <- .pasos(q*t)
  P <- Matrix::Diagonal(nrow(Q))+Q/q
  r <- as.numeric(seq_along(p) %in% dentro) - sum(.ocupacion(Q,t,p,0)[dentro])/t
  peso <- stats::dpois(k,q*t)/((k+1)*(k+2))
  # v acumula la recompensa discreta conjunta con el estado actual.
  v <- r*p
  segundo <- 2*sum(v*r)
  resultado <- peso[1]*segundo
  for (j in k[-1]) {
    p <- as.numeric(p %*% P)
    v <- as.numeric(v %*% P)+r*p
    segundo <- segundo+2*sum(v*r)
    resultado <- resultado+peso[j+1]*segundo
  }
  max(0,resultado)*t^2
}
