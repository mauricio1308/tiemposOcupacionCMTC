#' Tiempos esperados de ocupación de una CMTC finita
#'
#' @param matrizQ Matriz generadora por filas.
#' @param t Horizonte finito no negativo, en las unidades de las tasas.
#' @param alpha Distribución inicial en el orden de los estados.
#' @param method Método de cálculo. Por defecto se selecciona automáticamente.
#' @details
#' `embedded_original` reproduce la versión histórica para horizontes positivos,
#' incluidos el mensaje de conteo y el error del ciclo para uno o dos saltos.
#' `embedded_corrected` prorratea la última permanencia media para sumar t.
#' Ambos son aproximaciones por número de saltos y requieren tasas de salida
#' positivas. El ajuste no elimina el sesgo del horizonte aleatorio.
#'
#' `uniformization` calcula la integral por una serie de Poisson escalada.
#' `van_loan` extrae la integral de una exponencial de orden 2n.
#' `auto` usa Van Loan hasta 8 estados si el producto de la tasa máxima por t
#' está entre 100 y 10000. En los otros casos usa uniformización.
#' Con horizonte cero siempre devuelve ceros. El método histórico admite
#' hasta un millón como producto de la tasa máxima por t.
#' @return Matriz fila de tiempos por estado, en el orden de matrizQ.
#' @examples
#' Q <- matrix(c(-1, 1, 1, -1), 2)
#' matOcupacionCMTC(Q, 3.2, c(1, 0))
#' matOcupacionCMTC(Q, 3.2, c(1, 0), method = "embedded_corrected")
#' @export
matOcupacionCMTC <- function(matrizQ, t, alpha, method = "auto") {
  metodos <- c("embedded_original", "embedded_corrected", "uniformization",
               "van_loan", "auto")
  if (!is.character(method) || length(method) != 1 || !method %in% metodos)
    stop("M\u00e9todo desconocido.")
  Q <- matrizQ
  if (!is.matrix(Q) || !is.numeric(Q) || !nrow(Q) || nrow(Q) != ncol(Q) ||
      any(!is.finite(Q))) stop("Se requiere una matriz cuadrada finita.")
  n <- nrow(Q)
  tasas <- -diag(Q)
  fuera <- Q
  diag(fuera) <- 0
  if (any(tasas < 0) || any(fuera < 0) ||
      any(abs(rowSums(Q)) > 1e-12 * tasas))
    stop("Generador inv\u00e1lido. Revise los signos y las sumas por fila.")
  if (!is.numeric(t) || length(t) != 1 || !is.finite(t) || t < 0)
    stop("El horizonte debe ser finito y no negativo.")
  if (!is.numeric(alpha) || length(alpha) != n || any(!is.finite(alpha)) ||
      any(alpha < 0) || abs(sum(alpha) - 1) > 1e-12)
    stop("Distribuci\u00f3n inicial inv\u00e1lida.")
  alpha <- as.numeric(alpha)
  q <- max(tasas)
  if (!is.finite(q*t)) stop("Producto tasa-tiempo fuera del rango num\u00e9rico.")
  if (t == 0) {
    resultado <- numeric(n)
  } else if (method %in% metodos[1:2]) {
    if (any(tasas == 0) || any(!is.finite(1/tasas)))
      stop("Use auto, uniformization o van_loan para tasas nulas o extremas.")
    if (method == "embedded_original" && q*t > 1e6) stop("Demasiados saltos potenciales. Use auto.")
    resultado <- if (method == "embedded_original") {
      .original(Q, t, alpha)
    } else {
      .corregida(fuera / tasas, 1/tasas, t, alpha)
    }
  } else if (q*t == 0) {
    resultado <- alpha*t
  } else {
    if (method == "auto") method <- .elegir(n, q*t)
    M <- if (method == "van_loan") .vanLoan(Q, t) else .uniforme(Q, t, q)
    resultado <- alpha %*% M
  }
  matrix(resultado, nrow = 1, dimnames = list(NULL, colnames(Q)))
}

.elegir <- function(n, mu) {
  if (n <= 8 && mu >= 100 && mu <= 1e4) "van_loan" else "uniformization"
}

.corregida <- function(P, L, t, alpha) {
  ocupacion <- numeric(length(L))
  restante <- t
  # Para horizontes largos se acumulan bloques de 2^k permanencias.
  # B = P^m, S = (I + ... + P^(m-1)) diag(L).
  # Al duplicar el bloque, B pasa a B^2 y S a S + B S.
  if (t / min(L) > 32 * length(L)) {
    bloques <- list()
    B <- P
    S <- diag(L)
    while (sum(alpha %*% S) < t) {
      bloques[[length(bloques) + 1L]] <- list(B = B, S = S)
      S <- S + B %*% S
      B <- B %*% B
      B <- B / rowSums(B)
    }
    for (bloque in rev(bloques)) {
      aporte <- as.numeric(alpha %*% bloque$S)
      duracion <- sum(aporte)
      if (duracion < restante) {
        restante <- restante - duracion
        ocupacion <- ocupacion + aporte
        alpha <- as.numeric(alpha %*% bloque$B)
      }
    }
  }
  # Para pocos saltos basta actualizar el vector de probabilidades.
  repeat {
    aporte <- alpha * L
    duracion <- sum(aporte)
    if (duracion >= restante)
      return(ocupacion + aporte * (restante / duracion))
    ocupacion <- ocupacion + aporte
    restante <- restante - duracion
    alpha <- as.numeric(alpha %*% P)
  }
}

.vanLoan <- function(Q, t) {
  n <- nrow(Q)
  cero <- matrix(0, n, n)
  bloque <- rbind(cbind(Q, diag(n)), cbind(cero, cero))
  expm::expm(t * bloque)[seq_len(n), n + seq_len(n), drop = FALSE]
}

.uniforme <- function(Q, t, q) {
  # Intervalos cortos para evitar el subdesbordamiento de exp(-qt).
  niveles <- max(0, ceiling(log2(q*t)) - 3)
  h <- t / 2^niveles
  x <- q*h
  potencia <- diag(nrow(Q))
  P <- potencia + Q/q
  peso <- exp(-x)
  transicion <- peso * potencia
  M <- (-expm1(-x)/q) * potencia
  k <- 0L
  cola <- -expm1(-x)
  while (cola > 1e-16 / 2^niveles) {
    k <- k + 1L
    potencia <- potencia %*% P
    peso <- peso * x/k
    transicion <- transicion + peso * potencia
    cola <- stats::ppois(k, x, lower.tail = FALSE)
    M <- M + (cola/q) * potencia
  }
  # M(2h) = M(h) + exp(Qh) M(h).
  for (i in seq_len(niveles)) {
    transicion <- transicion / rowSums(transicion)
    M <- M + transicion %*% M
    transicion <- transicion %*% transicion
  }
  M
}
