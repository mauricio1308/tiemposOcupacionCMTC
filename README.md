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
`markovchain`, `Matrix` y `expm`, y ejecuta en R

```r
install.packages("tiemposOcupacionCMTC_1.0.0.9002.tar.gz",
                 repos = NULL, type = "source")
```

## Conteos, recompensas y variabilidad

Para una matriz generadora por filas, las cinco funciones comparten los
argumentos iniciales matrizQ, t y alpha. La unidad de t debe coincidir con las tasas.

```r
library(tiemposOcupacionCMTC)
Q <- Matrix::sparseMatrix(i=c(1,1,2,2),j=c(1,2,1,2),x=c(-2,2,1,-1))
a <- c(1,0)
expectedTransitionCounts(Q, 3, a)
expectedEntries(Q, 3, a, states=2)
expectedReward(Q, 3, a, rewards=c(0,100), discount=0.01)
discountedOccupationTime(Q, 3, a, discount=0.01)
occupationVariance(Q, 3, a, states=2)
```

Los índices de R comienzan en 1. Si los estados del modelo se llaman 0, 1, ...,
el estado 0 está en la posición 1. También se aceptan nombres de columna.
Una entrada es un cruce desde el exterior del conjunto. La varianza incluye
covarianzas entre los tiempos en sus estados. Las recompensas se expresan por
unidad de tiempo y pueden ser negativas.

Las matrices dispersas numéricas de Matrix se procesan mediante productos de
vectores por matrices, sin crear matrices densas de tamaño n por n. Los conteos
también son dispersos. Para el algoritmo histórico y Van Loan usa matrices densas.
La serie vectorial admite un producto tasa-horizonte de hasta un millón. En
la varianza se calcula un segundo momento centrado condicionado al número de
eventos de Poisson. La unidad resultante es tiempo al cuadrado.

El [estudio reproducible](inst/estudio/README.md) utiliza exclusivamente
parámetros de un ejercicio con datos simulados.

## Integración con markovchain

Las seis funciones aceptan directamente objetos `ctmc`. Los métodos
`embedded_original` y `embedded_corrected` usan
`markovchain::generatorToTransitionMatrix()` para generadores densos.
La ruta dispersa de `embedded_corrected` conserva el almacenamiento disperso.

```r
library(markovchain)
library(tiemposOcupacionCMTC)

estados <- c("operativo", "reparacion")
Q <- matrix(c(-2, 2, 1, -1), 2, byrow = TRUE,
            dimnames = list(estados, estados))
cadena <- new("ctmc", states = estados, byrow = TRUE, generator = Q)
a <- c(1, 0)

matOcupacionCMTC(cadena, 3, a, method = "embedded_corrected")
expectedTransitionCounts(cadena, 3, a)
expectedEntries(cadena, 3, a, states = "reparacion")
expectedReward(cadena, 3, a, rewards = c(100, -40))
discountedOccupationTime(cadena, 3, a, discount = 0.05)
occupationVariance(cadena, 3, a, states = "reparacion")
```

Si el objeto tiene `byrow = FALSE`, se transpone su generador internamente.
Las entradas y salidas siguen el orden de `cadena@states`. En la matriz de
conteos cada fila representa el origen y cada columna el destino.
