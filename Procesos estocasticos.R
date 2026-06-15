###### funcion para cimular una cadena de marckov a tiempo continuo ############


simular_ctmc <- function(Q, estado_inicial, tiempo_total, semilla = NULL) {

  
  if (!is.null(semilla)) set.seed(semilla)
  
  n_estados <- nrow(Q)
  
  
  if (nrow(Q) != ncol(Q)) stop("Q debe ser cuadrada")
  if (!all(abs(rowSums(Q)) < 1e-10)) {
    warning("Las filas de Q no suman 0. Ajustando diagonal...")
    diag(Q) <- -rowSums(Q)  
  }
  
  
  estados <- estado_inicial
  tiempos <- 0
  tiempo_actual <- 0
  
  
  while (tiempo_actual < tiempo_total) {                        #Simular hasta el tiempo total
    estado_actual <- estados[length(estados)]
    
    
    tasa_salida <- -Q[estado_actual, estado_actual]             #Poner el estado actuañ
    
    if (tasa_salida == 0) {                                     # Si llegas a estado de muerte muerte
      
      tiempos <- c(tiempos, tiempo_total)
      estados <- c(estados, estado_actual)
      break
    }
    
    
    tiempo_permanencia <- rexp(1, rate = tasa_salida)         #Calcular el tiempo que permanese la cadena en el estado actual
    
    
    if (tiempo_actual + tiempo_permanencia > tiempo_total) {  #Verifica que no nos estamos pasondo del tiempo total de simulacion
      tiempos <- c(tiempos, tiempo_total)
      estados <- c(estados, estado_actual)
      break
    }
    
    tiempo_actual <- tiempo_actual + tiempo_permanencia       #Actualizacion de mi tiempo
    
    
    if (n_estados > 1) {                                     #Calcular mi nuevo estado
      prob_transicion <- Q[estado_actual, ]
      prob_transicion[estado_actual] <- 0  
      prob_transicion <- pmax(prob_transicion, 0)  
      
      if (sum(prob_transicion) > 0) {
        prob_transicion <- prob_transicion / sum(prob_transicion)
        nuevo_estado <- sample(1:n_estados, size = 1, prob = prob_transicion)
      } else {
        nuevo_estado <- estado_actual
      }
    } else {
      nuevo_estado <- estado_actual
    }
    
    tiempos <- c(tiempos, tiempo_actual)
    estados <- c(estados, nuevo_estado)
  }
  
  resultado <- data.frame(                                      #Armar el data framer que regresa la funcion
    tiempos = tiempos,
    estados = estados
  )
  
  class(resultado) <- "ctmc"
  return(resultado)
}

################################# Funcion que estima una cadena de markov #################################

Estimacion = function(R, n){
  
  estados = R$estados[-length(R$estados)]   # Extracción de datos
  tiempos = R$tiempos[-length(R$tiempos)]
  
  
  m = diff(tiempos)  #Tiempos entre transiciones
  
  from = estados[-length(estados)]  #Identificación de transiciones
  to   = estados[-1]
  
  
  M = table(                            # Matriz de conteo de transiciones
    factor(from, levels = 1:(n+1)),
    factor(to,   levels = 1:(n+1))
  )
  
  M = as.matrix(M)
  
  
  v = rowSums(M)        #Tasa total de salida por estado
  
  tiempo_estado = tapply(m, from, sum)                   #Tiempo total de permanencia por estado
  tiempo_estado = tiempo_estado[as.character(1:(n+1))]
  tiempo_estado[is.na(tiempo_estado)] = 0
  
  
  
  Q = matrix(0, n+1, n+1) #Definir la matriz Q
  
  diag(Q) = -v / tiempo_estado  #Llenar diagonales
  
  idx = v > 0              #Estimar las tasas de transición entre estados diferentes
  
  for (j in which(idx)) {
    Q[j, -j] = -(Q[j,j] * M[j, -j]) / v[j]
  }
  
  return(Q)
}



############################# Ejemplo sencillo de las funciones ###############################################################

R = simular_ctmc(Q,1,10000)



Estimacion(R,n)

Q


v[1]
