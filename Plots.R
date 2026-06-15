################ semilla ###########################################

set.seed(12345)                  

################################# Matriz T generada aleatoriamente #################

U_lambda <- runif(n, min = 0, max = 1)
lambda_0 <- 1 / U_lambda


p <- runif(n, min = 0, max = 0.9)


T <- matrix(0, nrow = n, ncol = n)
for(i in 2:n) {
  
  T[1,1] <- -0.1
  T[i, i] <- -lambda_0[i]
  
  
  if(i < n) {
    T[i, i+1] <- (1-p[i]) * lambda_0[i]
  }
}

t = -T %*% rep(1, n)                                # vector t


Q =  rbind(c(-(lambda+q), lambda*alpha),            # Matriz de tasas de trancicion de J 
           cbind(t, T)           )

##################### Simulacion de mis procesoso ##############################

R = simular_ctmc(Q,1,100)                         # Proceso J

MB = simular_browniano(100)                       # Movimiento Browniano

rango_x_MB <- range(MB$tiempos)
rango_y_MB <- range(MB$trayectoria[, 1])

################### Plot del Movimiento Browniano ##############################

# Crear secuencias para los ejes basadas en los datos
ejes_x <- pretty(rango_x_MB, n = 5)  # 5 marcas aproximadamente
ejes_y <- pretty(rango_y_MB, n = 5)  # 5 marcas aproximadamente

plot(MB$tiempos, MB$trayectoria[, 1], 
     type = "l",           # línea
     lwd = 1,              # ancho de línea
     col = "black",        # color de línea
     axes = FALSE,         # sin ejes automáticos
     ann = FALSE,          # sin títulos de ejes
     xlim = rango_x_MB,       # límites justos
     ylim = rango_y_MB        # límites justos
)

axis(side = 1,            # 1 = abajo
     at = ejes_x,         # posiciones automáticas
     labels = ejes_x,     # etiquetas automáticas
     col = "black",       
     col.axis = "black",  
     lwd = 1,             
     tck = -0.02)         

axis(side = 2,            # 2 = izquierda
     at = ejes_y,         # posiciones automáticas
     labels = ejes_y,     # etiquetas automáticas
     col = "black",
     col.axis = "black",
     lwd = 1,
     tck = -0.02)

segments(x0 = rango_x_MB[1], y0 = rango_y_MB[1],
         x1 = rango_x_MB[1], y1 = rango_y_MB[2],
         col = "black", lwd = 1)

lines(MB$tiempos, MB$trayectoria[, 1], lwd = 1, col = "black")

####################### Plot del proceso Y #####################

B =  matrix(numeric(0), nrow = 0, ncol = 2)

for (i in (1:(length(R$tiempos)))) {
  
  if(R$estados[i] == 1){
    
    B = rbind(B,c(izquierda(MB$tiempos,R$tiempos[i]),izquierda(MB$tiempos,R$tiempos[i+1])))
    
  }
  
}

B[1,1] = 1
B = B[-c(nrow(B)-1, nrow(B)), ]

################################################################################
# Versión optimizada
Yt <- c()
tiempos_MB <- MB$tiempos  # Extraer vector una sola vez
limites_B <- B  # Renombrar para claridad

for (i in 2:length(tiempos_MB)) {
  tiempo_i <- tiempos_MB[i]
  
  # Buscar el rango que contiene tiempo_i
  encontrado <- FALSE
  for (j in 1:(nrow(limites_B)-1)) {
    if (tiempos_MB[limites_B[j,1]] <= tiempo_i && 
        tiempo_i <= tiempos_MB[limites_B[j,2]]) {
      Yt <- c(Yt, Y[i])
      encontrado <- TRUE
      break
    }
  }
}



rango_x_Y <- range(MB$tiempos[1:B[nrow(B)-1,2]])
rango_y_Y <- range(Y)

# Crear secuencias para los ejes basadas en los datos
ejes_x <- pretty(rango_x_Y, n = 5)  # 5 marcas aproximadamente
ejes_y <- pretty(rango_y_Y, n = 5)  # 5 marcas aproximadamente

plot(MB$tiempos[1:B[nrow(B)-1,2]], Y[1:B[nrow(B)-1,2]], 
     type = "l",
     #lty=2,                # línea
     lwd = 2,              # ancho de línea
     col = "black",        # color de línea
     axes = FALSE,         # sin ejes automáticos
     ann = FALSE,          # sin títulos de ejes
     xlim = rango_x_Y,       # límites justos
     ylim = rango_y_Y        # límites justos
)

axis(side = 1,            # 1 = abajo
     at = ejes_x,         # posiciones automáticas
     labels = ejes_x,     # etiquetas automáticas
     col = "black",       
     col.axis = "black",  
     lwd = 1,             
     tck = -0.02)         

axis(side = 2,            # 2 = izquierda
     at = ejes_y,         # posiciones automáticas
     labels = ejes_y,     # etiquetas automáticas
     col = "black",
     col.axis = "black",
     lwd = 1,
     tck = -0.02)

segments(x0 = rango_x_Y[1], y0 = rango_y_Y[1],
         x1 = rango_x_Y[1], y1 = rango_y_Y[2],
         col = "black", lwd = 1)


for (j in 1:(nrow(B)-1)) {
  
  # Índices dentro del rango actual
  idx_inicio <- B[j, 1]
  idx_fin <- B[j, 2]
  
  tiempos_segmento <- MB$tiempos[idx_inicio:idx_fin]
  Y_segmento <- Y[idx_inicio:idx_fin]
  
  # Graficar el segmento
  
  lines(tiempos_segmento, Y_segmento, col="red", lwd=2)
}




########################## Proceso Y tilde  ####################################################



rango_x_Y <- range(MB$tiempos[1:length(Yt)])
rango_y_Y <- range(Yt)

# Crear secuencias para los ejes basadas en los datos
ejes_x <- pretty(rango_x_Y, n = 5)  # 5 marcas aproximadamente
ejes_y <- pretty(rango_y_Y, n = 5)  # 5 marcas aproximadamente

plot(MB$tiempos[1:length(Yt)], Yt, 
     type = "l",
     lty=2,                # línea
     lwd = 2,              # ancho de línea
     col = "black",        # color de línea
     axes = FALSE,         # sin ejes automáticos
     ann = FALSE,          # sin títulos de ejes
     xlim = rango_x_Y,       # límites justos
     ylim = rango_y_Y        # límites justos
)

axis(side = 1,            # 1 = abajo
     at = ejes_x,         # posiciones automáticas
     labels = ejes_x,     # etiquetas automáticas
     col = "black",       
     col.axis = "black",  
     lwd = 1,             
     tck = -0.02)         

axis(side = 2,            # 2 = izquierda
     at = ejes_y,         # posiciones automáticas
     labels = ejes_y,     # etiquetas automáticas
     col = "black",
     col.axis = "black",
     lwd = 1,
     tck = -0.02)

segments(x0 = rango_x_Y[1], y0 = rango_y_Y[1],
         x1 = rango_x_Y[1], y1 = rango_y_Y[2],
         col = "black", lwd = 1)


QA=0

for (j in 1:(nrow(B)-1)) {
  
  # Índices dentro del rango actual
  idx_inicio <- B[j, 1]
  idx_fin <- B[j, 2]
  
  QS = QA + length(idx_fin:idx_inicio)-1
  
  # Extraer tiempos y valores dentro del rango
  tiempos_segmento <- tiempos_MB[QA:QS]
  Y_segmento <- Yt[QA:QS]
  
  QA=QS+1
  
  # Graficar el segmento
  
  lines(tiempos_segmento, Y_segmento, col="red", lwd=2)
}

########################### Plot porceso J ###########################################

idx <- findInterval(MB$tiempos, R$tiempos)

J <- R$estados[idx]

rango_x_J <- range(MB$tiempos)
rango_y_J <- range(J)

# Crear secuencias para los ejes basadas en los datos
ejes_x <- pretty(rango_x_J, n = 5)  # 5 marcas aproximadamente
ejes_y <- pretty(rango_y_J, n = 5)  # 5 marcas aproximadamente

plot(MB$tiempos, J, 
     type = "l",           # línea
     lty=2,                
     lwd = 2,              # ancho de línea
     col = "black",        # color de línea
     axes = FALSE,         # sin ejes automáticos
     ann = FALSE,          # sin títulos de ejes
     xlim = rango_x_J,       # límites justos
     ylim = rango_y_J        # límites justos
)

axis(side = 1,            # 1 = abajo
     at = ejes_x,         # posiciones automáticas
     labels = ejes_x,     # etiquetas automáticas
     col = "black",       
     col.axis = "black",  
     lwd = 1,             
     tck = -0.02)         

axis(side = 2,            # 2 = izquierda
     at = ejes_y,         # posiciones automáticas
     labels = ejes_y,     # etiquetas automáticas
     col = "black",
     col.axis = "black",
     lwd = 1,
     tck = -0.02)

segments(x0 = rango_x_J[1], y0 = rango_y_J[1],
         x1 = rango_x_J[1], y1 = rango_y_J[2],
         col = "black", lwd = 1)


for (j in 1:(length(R$tiempos)-1)) {
  
  
  segments(x0 = R$tiempos[j], y0 = R$estados[j], x1 = R$tiempos[j+1], y1 = R$estados[j], col = "blue", lwd = 2)
}

########################### proceso J_[xi] #####################################
X = max(Y)

LX = seq(0, X, length.out = N + 1)

U=c(numeric(0))
U[1]=0

i_inicio <- 1

for (j in 2:length(LX)) {                             # Cambio de tiempo
  
  for (i in i_inicio:length(Y)) {
    
    if (LX[j] < Y[i]) {
      
      U[j] <- i
      
      i_inicio <- i 
      
      break
    }
    
  }
}

Jxi=c(numeric(0))
Jxi[1]=1

for (i in 2:length(LX)) {                               #Calculo del proceso J_xi
  
  Jxi[i] = J[U[i]]
  
}

UT=c(numeric(0))
UT[1]=0

UR=c(numeric(0))
UR[1]=1

for (i in 2:(length(MB$tiempos)-1)) {
  
  if ( !(Jxi[i] == Jxi[i-1]) ){
    
    UT=c(UT,MB$tiempos[i])  
    
    UR=c(UR,Jxi[i])
  }
  
}

rango_x_Jxi <- range(MB$tiempos)
rango_y_Jxi <- range(Jxi)

# Crear secuencias para los ejes basadas en los datos
ejes_x <- pretty(rango_x_Jxi, n = 5)  # 5 marcas aproximadamente
ejes_y <- pretty(rango_y_J, n = 5)  # 5 marcas aproximadamente

plot(MB$tiempos, Jxi, 
     type = "l",           # línea
     lty=2,                # línea
     lwd = 2,              # ancho de línea
     col = "black",        # color de línea
     axes = FALSE,         # sin ejes automáticos
     ann = FALSE,          # sin títulos de ejes
     xlim = rango_x_Jxi,       # límites justos
     ylim = rango_y_J        # límites justos
)

axis(side = 1,            # 1 = abajo
     at = ejes_x,         # posiciones automáticas
     labels = ejes_x,     # etiquetas automáticas
     col = "black",       
     col.axis = "black",  
     lwd = 1,             
     tck = -0.02)         

axis(side = 2,            # 2 = izquierda
     at = ejes_y,         # posiciones automáticas
     labels = ejes_y,     # etiquetas automáticas
     col = "black",
     col.axis = "black",
     lwd = 1,
     tck = -0.02)

segments(x0 = rango_x_Jxi[1], y0 = rango_y_J[1],
         x1 = rango_x_Jxi[1], y1 = rango_y_J[2],
         col = "black", lwd = 1)

for (j in 1:(length(UT)-1)) {
  
  
  segments(x0 = UT[j], y0 = UR[j], x1 = UT[j+1], y1 = UR[j], col = "blue", lwd = 2)
}

################################# Cambio de tiempo #########################################

LX <- LX[-length(LX)]

rango_x_LX <- range(LX)
rango_y_U <- range(U)

# Crear secuencias para los ejes basadas en los datos
ejes_x <- pretty(rango_x_LX, n = 5)  # 5 marcas aproximadamente
ejes_y <- pretty(rango_y_U, n = 5)  # 5 marcas aproximadamente

plot(LX, U, 
     type = "l",           # línea
     lwd = 2,              # ancho de línea
     col = "black",        # color de línea
     axes = FALSE,         # sin ejes automáticos
     ann = FALSE,          # sin títulos de ejes
     xlim = rango_x_LX,       # límites justos
     ylim = rango_y_U        # límites justos
)

axis(side = 1,            # 1 = abajo
     at = ejes_x,         # posiciones automáticas
     labels = ejes_x,     # etiquetas automáticas
     col = "black",       
     col.axis = "black",  
     lwd = 1,             
     tck = -0.02)         

axis(side = 2,            # 2 = izquierda
     at = ejes_y,         # posiciones automáticas
     labels = ejes_y,     # etiquetas automáticas
     col = "black",
     col.axis = "black",
     lwd = 1,
     tck = -0.02)

segments(x0 = rango_x_LX[1], y0 = rango_y_U[1],
         x1 = rango_x_LX[1], y1 = rango_y_U[2],
         col = "black", lwd = 1)

lines(LX, U, lwd = 2, col = "black")


