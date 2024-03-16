#' Cargue la matriz generadora, el t a evaluar (debe coincidir con las tasas de la matriz Q) y el alpha o vector de probabilidad inicial.
#'
#'Esta función permite calcular la aproximación de la matriz de ocupación dada una matriz generadora (matrizQ), un tiempo a evaluar (t) y el vector de probabilidad inicial (alpha)
#'
#'@param matrizQ Matriz generadora de la CMTC
#'@param t tiempo a evaluar (debe estar en las mismas unidades que están las tasas de la matriz generadora)
#'@param alpha Vector de probabilidad inicial
#'
#'@return El número de transiciones aproximadas que transcurren en el intervalo de tiempo dado por parámetro y la aproximación de la matriz de ocupación (M^t)
#'
#'@export

matOcupacionCMTC <- function(matrizQ,t,alpha){
  library(markovchain)
  #Calcular el vector de tiempos promedio de permanencia
  L <- -1/diag(matrizQ)
  #Calcular la cadena embebida
  matrizP <- generatorToTransitionMatrix(matrizQ)
  matrizMultiplicar <- matrizP
  contador <- 1
  valorEsperadoTiempo <- alpha%*%L
  #De forma iterativa estimar la cantidad de transiciones que ocurren en un intervalo de tiempo t
  while(valorEsperadoTiempo < t){
    #Mientras el valor esperado del tiempo sea menor al tiempo de observación aumente una transición
    contador <- contador + 1
    #Actualizar el valor esperado del tiempo de forma recursiva
    valorEsperadoTiempo <- valorEsperadoTiempo +alpha%*%matrizMultiplicar%*%L
    matrizMultiplicar <- matrizMultiplicar%*%matrizP
  }
  #Devolver la cantidad de transiciones aproximadas que ocurren en ese intervalo de tiempo
  print(paste0(contador,"------",valorEsperadoTiempo))

  matrizOcupacion <- diag(nrow(matrizQ)) + matrizP
  resultado <- matrizP

  for(i in 2:(contador-1)){
    resultado <- resultado%*%matrizP
    matrizOcupacion <- matrizOcupacion + resultado
  }

  M_t <- alpha%*%matrizOcupacion*L
  return(M_t)
}
