.original <- function(matrizQ,t,alpha){
  #Calcular el vector de tiempos promedio de permanencia
  L <- -1/diag(matrizQ)
  #Calcular la cadena embebida
  matrizP <- markovchain::generatorToTransitionMatrix(matrizQ)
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
