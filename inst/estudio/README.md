# Cuatro casos simulados de Modelos Probabilísticos

Los nombres de los municipios son etiquetas del ejercicio académico. Los datos
del curso fueron simulados. Los resultados no describen condiciones reales,
ni permiten evaluar o recomendar intervenciones sanitarias.

## Diseño

El archivo datos.R recoge los parámetros redondeados del proyecto. Se conserva
la interpretación histórica de la tasa individual. En el estado i, las tasas
de subida y bajada son (N − i) × tasa y min(i, 10) × 4,015391 por día. El
estado inicial es cero. Se cuentan entradas al superar estrictamente el 25 %
durante tres días, incluyendo reingresos. Se valoran 12.500 COP por hora de
equipo ocupado. El descuento continuo del 1 % diario es ilustrativo, elegido
para comprobar el código y configurable en datos.R.

Cada caso utiliza 100.000 trayectorias nuevas con semilla global 1308. El
simulador genera tiempos de espera exponenciales y destinos por las tasas
relativas, sin llamar a los métodos analíticos. El último tramo termina a las
72 horas. El descuento se integra en cada tramo. Los cálculos teóricos usan
matrices dispersas de 261 a 397 estados.

| Caso | Entradas teóricas | Media simulada | Horas teóricas sobre el umbral | Media simulada en horas |
|---|---:|---:|---:|---:|
| Barbosa | 0,000870 | 0,001070 | 0,001337 | 0,001287 |
| Lebrija | 1,826036 | 1,825910 | 34,211 | 34,225 |
| Rionegro | 0,027772 | 0,028410 | 0,05290 | 0,05185 |
| Socorro | 0,056435 | 0,056550 | 0,11489 | 0,10908 |

## Cómo leer comparacion.csv

Cada fila contrasta el resultado analítico con Monte Carlo. Las medidas son
saltos reales, entradas al conjunto, horas dentro, costo en COP, valor presente
en COP y varianza de la ocupación en horas cuadradas. La columna ee es el
error estándar estimado de la simulación. Para la varianza se usa la dispersión
de las desviaciones cuadráticas respecto de la media muestral. La columna z
es (media simulada − resultado analítico) / ee.

En 23 de 24 filas la diferencia absoluta fue menor que dos errores estándar.
La mayor fue 2,20 en los saltos de Socorro. No es una prueba de equivalencia.
Las medidas de un mismo municipio comparten trayectorias. Las entradas de
Barbosa son raras y, con solo 107 cruces en 100.000 trayectorias, la
incertidumbre relativa es alta. Esta comparación comprueba coherencia interna
entre cálculos y simulaciones bajo los mismos supuestos.

## Reproducción

Instala el paquete y abre una copia escribible de esta carpeta. Desde ella ejecuta

```sh
Rscript montecarlo.R
Rscript comparar.R
```

La primera orden reemplaza simulacion.csv y la segunda, comparacion.csv.
Si solo quieres verificar los resultados teóricos basta con la segunda.
Los ejemplos requieren descuento positivo para la fórmula del simulador.
Para repetir el estudio con otra tasa, actualiza datos.R y ejecuta ambas órdenes.
