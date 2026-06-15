set.seed(123)

### Variables ###

sigma = 1
 
lambda = 2

n = 7
 
d = 1

alpha = c(1,rep(0, n-1))

I = diag(n)

q = 0

############## matriz T aleatorizada ################

U_lambda <- runif(n, min = 0, max = 1)
lambda_0 <- 1 / U_lambda


p <- runif(n, min = 0, max = 0.9)


T <- matrix(0, nrow = n, ncol = n)
for(i in 1:n) {
  
  T[i, i] <- -lambda_0[i]
  
  
  if(i < n) {
    T[i, i+1] <- (1-p[i]) * lambda_0[i]
  }
}

t = -T %*% rep(1, n)

###### calculos de iterancion #######


a0 = (2*d/(sigma**2)) + 0.1  # valor inicial del metodo iterativo

iter_scale = function(alpha, T, lambda, sigma, d, q, a0, tol=1e-8, max_iter=1000){  # metodo iterativo

  tvec = -T %*% rep(1, n)  #vector t
  
  a = a0         
  AY=c(numeric(0))         #vector ausialiar para graficar los a_n
  AY[1]=a0
  iter = 1                 #iteracion
  diff = 1                 #|a_n-a_n{n-1}| actual
  
  while(diff > tol && iter <= max_iter){
    
    M = (a - 2*d/sigma^2)*I - T
    Minv = solve(M)
    
    b = (2*lambda/sigma^2) * alpha %*% Minv   #Calculo de b_n
    
    bt = as.numeric(b %*% tvec)
    
    a_new = (d + sqrt(d^2 + sigma^2*(2*lambda + 2*q - sigma^2*bt))) / sigma^2 #calculo de a_n
    AY=c(AY,a_new)
    diff = abs(a_new - a)
    a = a_new
    iter = iter + 1
  }
  
  list(a=a, b=b, iterations=iter, error=diff,AY=AY)
}

res = iter_scale(alpha, T, lambda, sigma, d, q, a0)




# Gráfico de los a_n


x=seq(1:length(res$AY))

y=res$AY

plot(x, y, col = "red", pch = 16)


#################### matriz de taza de trancicion del proceso J ###################################################


Q =  rbind(c(-(lambda+q), lambda*alpha),
           cbind(t, T)           )

