################ simulacion del movimiento browniano #########################

N= 1000000

simular_browniano = function(T) {
  
  dt = T / N
  tiempos = seq(0, T, length.out = N+1 )
  
  
  incrementos = matrix(rnorm(N, mean = 0, sd = sqrt(dt)), 
                        nrow = N, ncol = 1)
  
  
  browniano = apply(incrementos, 2, cumsum)
  
  browniano = rbind(0, browniano)
  
  return(list(tiempos = tiempos, trayectoria = browniano))
}


############################### funcion auxiliar ###############################

izquierda = function(a,c){
  
  elementos_menores <- a[a <= c]
  maximo_menor <- max(elementos_menores)
  x <- which(a == maximo_menor)[1]
  return(x)
}

################################################################################

set.seed(2)

##################### Eleccion de T aleatoria mente###########

U_lambda <- runif(n, min = 0, max = 0.9) #elegir un vector uniforma de tamaño n

lambda_0 <- 1 / U_lambda #sacar su inverza seran la diagonal de la matriz T


p <- runif(n, min = 0, max = 0.9) #Son los elementos a la derecha de la diagonal


T <- matrix(0, nrow = n, ncol = n)  #Se cointruye T
for(i in 1:n) {
  
  T[i, i] <- -lambda_0[i]
  
  
  if(i < n) {
    T[i, i+1] <- (1-p[i]) * lambda_0[i]
  }
}


d*(1000)-(2*1000)*sum(-alpha %*% solve(T))
