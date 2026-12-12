.validar <- function(Q,t,alpha) {
  if (methods::is(Q, "ctmc")) {
    estados <- Q@states
    G <- Q@generator
    if (length(estados) != nrow(G) || anyNA(estados) || anyDuplicated(estados) ||
        !setequal(estados, rownames(G)) || !setequal(estados, colnames(G)))
      stop("Los nombres del generador deben coincidir con los estados.")
    if (!Q@byrow) G <- t(G)
    Q <- G[estados, estados, drop = FALSE]
  }
  dispersa <- inherits(Q,"sparseMatrix")
  if (dispersa) {
    if (!inherits(Q,"dMatrix")) stop("Use una matriz dispersa numerica.")
    Q <- methods::as(methods::as(Q,"generalMatrix"),"CsparseMatrix")
    ok <- all(is.finite(Q@x))
  } else ok <- is.matrix(Q) && is.numeric(Q) && all(is.finite(Q))
  if (!ok || !nrow(Q) || nrow(Q)!=ncol(Q)) stop("Generador no valido.")
  tasas <- -Matrix::diag(Q)
  fuera <- Q
  Matrix::diag(fuera) <- 0
  if (any(tasas<0) || any((if (dispersa) fuera@x else fuera)<0) ||
      any(abs(Matrix::rowSums(Q))>1e-12*tasas)) stop("Revise signos y filas.")
  if (!is.numeric(t) || length(t)!=1L || !is.finite(t) || t<0 ||
      !is.finite(t*max(tasas))) stop("Horizonte no valido.")
  if (!is.numeric(alpha) || length(alpha)!=nrow(Q) || any(!is.finite(alpha)) ||
      any(alpha<0) || abs(sum(alpha)-1)>1e-12) stop("Distribucion inicial no valida.")
  Q
}

.indices <- function(Q,states) {
  if (is.character(states)) {
    if (is.null(colnames(Q)) || anyDuplicated(colnames(Q)))
      stop("Se requieren nombres unicos.")
    states <- match(states,colnames(Q))
  }
  if (!length(states) || !is.numeric(states) || any(!is.finite(states)) ||
      any(states!=floor(states) | states<1 | states>nrow(Q)))
    stop("Indique posiciones desde 1 o nombres de estados.")
  unique(states)
}

# P es la transicion uniformizada. Solo se propagan vectores fila.
.pasos <- function(x) {
  if (!is.finite(x) || x>1e6)
    stop("Demasiados pasos de uniformizacion vectorial (limite 1e6).")
  0:stats::qpois(1e-16,x,lower.tail=FALSE)
}

.ocupacion <- function(Q,t,alpha,discount) {
  if (!is.numeric(discount) || length(discount)!=1L ||
      !is.finite(discount) || discount<0) stop("Descuento no valido.")
  p <- as.numeric(alpha)
  q <- max(-Matrix::diag(Q))
  if (t==0) return(p*0)
  if (q==0) return(p*(if (discount==0) t else -expm1(-discount*t)/discount))
  I <- Matrix::Diagonal(nrow(Q))
  if (discount*t>40) {
    # La masa omitida relativa es menor que exp(-40).
    return(as.numeric(Matrix::solve(Matrix::t(discount*I-Q),p)))
  }
  if (!inherits(Q,"sparseMatrix") && discount==0)
    return(as.numeric(matOcupacionCMTC(Q,t,p)))
  rate <- q+discount
  x <- rate*t
  if (x==0) return(t*p)
  k <- .pasos(x)
  P <- I+Q/q
  pesos <- stats::ppois(k,x,lower.tail=FALSE)/rate * (q/rate)^k
  valor <- pesos[1]*p
  for (j in k[-1]) {
    p <- as.numeric(p %*% P)
    valor <- valor + pesos[j+1]*p
  }
  valor
}
