library(tiemposOcupacionCMTC)
igual <- function(x, y, tol = 1e-9) {
  stopifnot(length(x) == length(y), all(is.finite(x)),
            max(abs(as.numeric(x) - as.numeric(y))) < tol)
}
Q <- matrix(c(-1, 1, 1, -1), 2)
a <- c(1, 0)
f <- matOcupacionCMTC
for (m in c("uniformization", "van_loan", "auto")) {
  for (t in c(0, 1e-7, 0.5, 2, 3.2, 1000)) {
    d <- -expm1(-2*t)/4
    igual(f(Q, t, a, m), c(t/2 + d, t/2 - d))
  }
  B <- matrix(c(-2, 2, 0, 0), 2, byrow = TRUE)
  b <- -expm1(-6)/2
  igual(f(B, 3, a, m), c(b, 3-b))
  igual(f(B, 3, rev(a), m), c(0, 3))
  igual(f(matrix(0), 7, 1, m), 7)
}
igual(f(Q, 0.5, a, "embedded_original"), c(3, 2))
igual(f(Q, 2, a, "embedded_original"), c(2, 2))
igual(f(Q, 3.2, a, "embedded_original"), c(2, 2))
igual(f(Q, 0.5, a, "embedded_corrected"), c(0.5, 0))
igual(f(Q, 3.2, a, "embedded_corrected"), c(2, 1.2))
igual(f(Q, 2, a, "embedded_corrected"), c(1, 1))
set.seed(1308)
for (n in c(2, 5, 10)) for (i in 1:10) {
  G <- matrix(rexp(n*n), n)
  diag(G) <- 0
  diag(G) <- -rowSums(G)
  p <- runif(n)
  p <- p/sum(p)
  t <- runif(1, 0.01, 20)
  u <- f(G, t, p, "uniformization")
  igual(u, f(G, t, p, "van_loan"))
  igual(sum(f(G, t, p, "embedded_corrected")), t)
  igual(sum(u), t)
  stopifnot(all(u >= 0), identical(dim(u), c(1L, as.integer(n))))
}
for (expr in list(quote(f(Q,-1,a)),quote(f(Q,1,c(1,1))),
                  quote(f(-Q,1,a)),quote(f(Q,1,a,"otro")),
                  quote(f(B,1,a,"embedded_corrected"))))
  stopifnot(inherits(try(eval(expr), silent=TRUE), "try-error"))
igual(f(Q, 1e8+0.25, a, "embedded_corrected"), c(5e7+0.25, 5e7))
# Contraste independiente con la recurrencia salto a salto.
for (i in 1:10) {
  p <- c(0.3, 0.5, 0.2)
  G <- matrix(runif(9), 3)
  diag(G) <- 0
  tasas <- rowSums(G)
  P <- G/tasas
  diag(G) <- -tasas
  h <- 500.25
  referencia <- numeric(3)
  while (h > 0) {
    tramo <- p/tasas
    referencia <- referencia + tramo * min(1, h/sum(tramo))
    h <- h - sum(tramo)
    p <- as.numeric(p %*% P)
  }
  igual(f(G, 500.25, c(0.3, 0.5, 0.2), "embedded_corrected"), referencia)
}
