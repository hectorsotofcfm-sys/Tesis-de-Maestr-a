##################### Semilla #################################
set.seed(1234567)

##################### Eleccion de T aleatoria mente###########

U_lambda <- runif(n, min = 0, max = 1) #elegir un vector uniforma de tamaño n

lambda_0 <- 1 / U_lambda #sacar su inverza seran la diagonal de la matriz T


p <- runif(n, min = 0, max = 0.9) #Son los elementos a la derecha de la diagonal


T <- matrix(0, nrow = n, ncol = n)  #Se cointruye T
for(i in 1:n) {
  
  T[i, i] <- -lambda_0[i]
  
  
  if(i < n) {
    T[i, i+1] <- (1-p[i]) * lambda_0[i]
  }
}



t = -T %*% rep(1, n) #vector t miniscula


Q =  rbind(c(-(lambda+q), lambda*alpha), # Matriz A del la cadena J
           cbind(t, T)           )

########################## Calculo de a y b del metodo iterativo ##############

a0 = (2*d/(sigma**2)) + 0.1   # valor inicial del metodo iterativo

iter_scale = function(alpha, T, lambda, sigma, d, q, a0, tol=1e-8, max_iter=1000){ # metodo iterativo
  
  tvec = -T %*% rep(1, n) #vector t
  
  a = a0
  iter = 1  #iteracion
  diff = 1  #|a_n-a_n{n-1}| actual
  
  while(diff > tol && iter <= max_iter){
    
    M = (a - 2*d/sigma^2)*I - T #Termino de a
    Minv = solve(M)              # inverza de la exprecion de a 
    
    b = (2*lambda/sigma^2) * alpha %*% Minv  #Calculo de b_n
    
    bt = as.numeric(b %*% tvec)
    
    a_new = (d + sqrt(d^2 + sigma^2*(2*lambda + 2*q - sigma^2*bt))) / sigma^2 #calculo de a_n
    
    diff = abs(a_new - a)
    a = a_new
    iter = iter + 1
  }
  
  list(a=a, b=b, iterations=iter, error=diff)
}

res = iter_scale(alpha, T, lambda, sigma, d, q, a0)  #Lista de a

res$a  #a
res$b  #b


##################### Simulacion de los procesos ##############################

m = 200 # numero de iteraciones para promediar

lista_matrices <- list() #Guardar la lista me matrizes


for(l in 1:m){
  
  MB = simular_browniano(1000) # Simular el movimiento Brouniano
  
  R = simular_ctmc(Q,1,1000) #Simular la cadena J
  
############################ proceso Y #########################################
  
  B =  matrix(numeric(0), nrow = 0, ncol = 2) #Matriz auxiliar con los intervalos donde J es 1
  
  Y=c(numeric(0))
  Y[1]=0
  
  for (i in (1:(length(R$tiempos)))) {        # Llenar la matriz B con los intervalos dode J es 1
    
    if(R$estados[i] == 1){
      
      B = rbind(B,c(izquierda(MB$tiempos,R$tiempos[i]),izquierda(MB$tiempos,R$tiempos[i+1])))
      
    }
    
  }
  
  B[1,1] = 1                 # la primera entrada debe de ser 1
  B = B[1:(nrow(B)-1), ]     # eliminar la ultima fila de B
  
  
  t  <- MB$tiempos          #Tiempos de MB
  x  <- MB$trayectoria      #Trayectoria de MB  
  
  dt <- diff(t)             #Intervalos de los tiempos 
  dx <- diff(x)             #Intervalos de trayectorias
  
  cond1 <- logical(length(t))  #Preparacion para vereficar condicion
  cond2 <- logical(length(t))  #Preparacion para vereficar condicion
  
  for (j in 1:(nrow(B)-1)) {
    cond1 <- cond1 | (t >= t[B[j,1]] & t <= t[B[j,2]]) #Condidion si Y tiene comportamiento MB
    cond2 <- cond2 | (t >= t[B[j,2]] & t <= t[B[j+1,1]]) #Condicion si Y es lineal
  }
  
  for (i in 2:length(t)) {  # Calculo de Y
    
    if (cond1[i]) {
      Y[i] <- Y[i-1] + sigma*dx[i-1] - d*dt[i-1]
    }
    
    if (cond2[i]) {
      Y[i] <- Y[i-1] + dt[i-1]
    }
  }
  
########################### porceso J ##########################################
  
  idx <- findInterval(MB$tiempos, R$tiempos)  #Momer los tiempos de J para que conisidan con mo discritesacion
  
  J <- R$estados[idx] #Mi proceso J con la discretisacion
  
########################### proceso J_{xi} #####################################  
  
  X = max(Y)  # Maximo indice para mi cambio de tiempo
  
  LX = seq(0, X, length.out = N + 1)  # Nueva discretisacion de mi espacio
  
  U=c(numeric(0))  #Vector auxiliar U
  U[1]=1
  
  i_inicio <- 1
  
  for (j in 2:length(LX)) {                #Calcular el nuevo cambio de tiempo
    
    for (i in i_inicio:length(Y)) {
      
      if (LX[j] < Y[i]) {
        
        U[j] <- i
        
        i_inicio <- i 
        
        break
      }
      
    }
  }
  
  Jxi=c(numeric(0))   #Vector auxiliar
  Jxi[1]=1
  
  for (i in 2:length(LX)) {  #Cacular el proceso #J_{xi}
    
    Jxi[i] = J[U[i]]
    
  }
  
########################### tener los datos en un data framer ##################
  
  G1 =c(numeric(0))
  G2 =c(numeric(0))
  G1[1] = 0.0
  G2[1] = Jxi[1]
  
  for (i in 2 : (length(LX)-2)) {
    
    if(!(Jxi[i] == Jxi[i+1])){
      
      G1 = c(G1,LX[i+1])
      G2 = c(G2,Jxi[i+1])
      
    }
    
  }
  
  G = data.frame(
    tiempos = G1,
    estados = G2
  )
###################### estimar G  ##############################################

  G_estimada<- Estimacion(G,n)
  
  lista_matrices[[l]] <- G_estimada #Con los datos obtenidos estimo la matriz G
  print(l)
  print(G_estimada)
}


######################### Quitar Nan en las matrices ########################################

# Opción 1: Reemplazar NaN por 0 antes de sumar
lista_promedios <- vector("list", length(lista_matrices))

# Reemplazar NaN por 0 en todas las matrices primero (opcional pero recomendado)
lista_matrices_clean <- lapply(lista_matrices, function(mat) {
  mat[is.nan(mat)] <- 0
  return(mat)
})

# Calcular promedios acumulados
suma_acumulada <- lista_matrices_clean[[1]]
lista_promedios[[1]] <- suma_acumulada

for(k in 2:length(lista_matrices_clean)) {
  suma_acumulada <- suma_acumulada + lista_matrices_clean[[k]]
  lista_promedios[[k]] <- suma_acumulada / k
}

###################### promediar los resultados ################################

promedio <- apply(simplify2array(lista_matrices_clean), 1:2, mean, na.rm = TRUE) #Pormediar mis m estimaciones

media = d - lambda*(- alpha %*% solve(T) %*% rep(1, n))


a=res$a
b=res$b

fila1 <- c(-a, b)


T <- as.matrix(T)

n <- nrow(T)


T_ceros <- cbind(-T %*% rep(1, n), T)

# Unir por filas: primero fila1, luego T_ceros
resultado <- rbind(fila1, T_ceros)

# Ver resultado
print(resultado)
print(promedio)

###################### Graficacion de los promedios  ########################################

# Obtener dimensiones
num_k <- length(lista_promedios)
num_i <- 6

# Matriz para almacenar las diferencias
diferencias <- matrix(NA, nrow = num_k, ncol = num_i)

# Calcular diferencias para cada k y cada i
for (k in 1:num_k) {
  for (i in 1:num_i) {
    valor_final <- resultado[1, i]  # Actualizar valor_final para cada columna
    diferencias[k, i] <- abs(lista_promedios[[k]][1, i] - valor_final)
  }
}

# Graficar todas las líneas superpuestas
plot(1:num_k, diferencias[, 1], 
     type = "l", 
     col = 1, 
     lwd = 2,
     ylim = range(diferencias, na.rm = TRUE),
     xlab = "Iteraciones")

# Añadir las otras líneas
for (i in 2:num_i) {
  lines(1:num_k, diferencias[, i], col = i, lwd = 2)
}

legend("topright", 
       legend = c(expression("|"*a^(i)*"-"*a^0* "|"), 
                  expression("|"*b[1]^(i)*"-"*b[1]^0* "|"), 
                  expression("|"*b[2]^(i)*"-"*b[2]^0* "|"), 
                  expression("|"*b[3]^(i)*"-"*b[3]^0* "|"), 
                  expression("|"*b[4]^(i)*"-"*b[4]^0* "|"), 
                  expression("|"*b[5]^(i)*"-"*b[5]^0* "|")),
       col = 1:6,
       lwd = 2)

lista_matrices_clean[4]
a
