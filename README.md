<h1 align="center"> Repositorio - Tiempos de Ocupación Cadena de Markov de Tiempo Continuo (CMTC) </h1>
<h1 align="center"> Modelos Probabilísticos - Universidad de los Andes </h1>
<h1 align="center"> Mauricio Ricardo Delgado </h1>
<p align="left">
   <img src="https://img.shields.io/badge/STATUS-EN%20DESAROLLO-green">
</p>

## Descripción 🚀
Este repositorio contiene un paquete para calcular la aproximación de la matriz de ocupación de una cadena de Markov de tiempo continuo.

## Autor :raised_hands:
* [Mauricio Ricardo Delgado](https://industrial.uniandes.edu.co/es/nuestro-equipo/decano-y-profesores/mauricio-delgado) (<mr.delgado@uniandes.edu.co>)

## Métodos de cálculo

La función devuelve una matriz de una fila con el tiempo esperado en cada estado.
Las llamadas de tres argumentos usan ahora `auto`. Para reproducir el cálculo
histórico de horizonte positivo se debe solicitar `embedded_original`.

```r
library(tiemposOcupacionCMTC)
Q <- matrix(c(-1, 1, 1, -1), 2)
alpha <- c(1, 0)
metodos <- c("embedded_original", "embedded_corrected",
             "uniformization", "van_loan", "auto")
t(sapply(metodos, function(m) matOcupacionCMTC(Q, 3.2, alpha, method = m)))
```

| Método | Estado 1 | Estado 2 |
|---|---:|---:|
| embedded_original | 2 | 2 |
| embedded_corrected | 2 | 1.2 |
| uniformization | 1.849585 | 1.350415 |
| van_loan | 1.849585 | 1.350415 |
| auto | 1.849585 | 1.350415 |

La versión histórica conserva el error del ciclo cuando el contador es 1 o 2.
La versión corregida ajusta la última permanencia y sigue siendo una aproximación.
Para horizontes largos duplica bloques mediante B(2m) = B(m) B(m) y
S(2m) = S(m) + B(m) S(m), donde B(m) es la potencia m de la cadena embebida
y S(m) acumula los tiempos medios de las primeras m permanencias.
En cadenas con estados absorbentes se debe usar uno de los tres últimos métodos.

La selección automática es una heurística. Elige Van Loan si hay hasta ocho
estados y la tasa máxima de salida multiplicada por el horizonte está entre
100 y 10000. En los demás casos usa uniformización escalada.

Para instalar desde el archivo fuente, instala antes las dependencias
`markovchain` y `expm`, y ejecuta en R

```r
install.packages("tiemposOcupacionCMTC_1.0.0.9000.tar.gz",
                 repos = NULL, type = "source")
```
