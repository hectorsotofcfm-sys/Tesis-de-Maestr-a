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

################################################################################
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

