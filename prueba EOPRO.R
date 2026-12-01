
#Funciones del profe
source("eval_funcs.R")
#source("C:/Users/Usuario/Desktop/DataScience/B.Estadística y Optimización/Proyecto/funciones_dummy.R")

datos <- read.csv("stock_returns_train.csv")

#Creamos el vector de texto con los nombres de las 5 columnas de activos
activos <- paste0("X", 1:5)

#Para estimar los parámetros iniciales creamos el conjunto de entrenamiento inicial con las primeras 258 observaciones 
#seleccionando las columnas de activos "X1", "X2", "X3", "X4", "X5"
ajuste <- datos[1:258, activos, drop = FALSE]   #el drop desactivao pa el dataframe     

#Ahora el tramo de validación pa comprobar qué tal ha ido en el entrenamiento (usamos 120 día pa probar)
validacion <- datos[259:378, activos, drop = FALSE]  

#Función getPred pa actualizar la media y la covarianza, recibe los datos de entrenamiento X_train
#X_test_past=NULL necesario para el bucle
#Función getPred pa predecir la media (AR(1)) y la covarianza reciente (ventana móvil)
getPred <- function(X_train, X_test_past = NULL) {
  activos <- paste0("X", 1:5)
  
  #Cogemos las cinco columnas ("X1" a la "X5") de X_train y las pasamos a matriz
  datos_entrenamiento <- as.matrix(X_train[, activos, drop = FALSE])
  
  #Pa evitar usar datos futuros aprovechamos el X_test_past añadiéndolo al final, una vez que han pasado claro
  if (!is.null(X_test_past) && nrow(X_test_past) > 0) {
    datos_entrenamiento <- rbind(datos_entrenamiento, as.matrix(X_test_past[, activos, drop = FALSE]))
  }
  
  n <- nrow(datos_entrenamiento)
  mu_hat <- numeric(5)
  names(mu_hat) <- activos
  
  #Calculamos mu_hat ajustando un modelo autorregresivo AR(1) por cada activo
  for (i in 1:5) {
    serie <- datos_entrenamiento[, i]
    
    #Regresión lineal del rendimiento de hoy (2:n) frente al de ayer (1:(n-1))
    y <- serie[2:n]
    x <- serie[1:(n - 1)]
    modelo <- lm(y ~ x)
    
    #Predecimos el rendimiento de mañana usando el último dato observado (serie[n])
    mu_hat[i] <- coef(modelo)[[1]] + coef(modelo)[[2]] * serie[n]
  }
  
  #Y ahora calculamos Sigma_hat usando solo los últimos 60 días (ventana móvil reciente)
  ventana <- min(60, n)
  datos_recientes <- datos_entrenamiento[(n - ventana + 1):n, , drop = FALSE]
  Sigma_hat <- cov(datos_recientes)
  
  #Los metemos en una lista
  list(mu_hat = mu_hat, Sigma_hat = Sigma_hat)
}


#Okey, y ahora cómo repartimos el money enytre lso cinco activos conocidos el mu y la Sigma que nos ha calculado el getPred
#Con la función getAlphaMV, gamma 30 del enunciaod
getAlphaMV <- function(mu, Sigma) {
  gamma <- 30 #Parámetro de aversión al riesgo exigido en el enunciado
  
  #La función objetivo va a recibir solo los 4 primeros pesos w4 pues el w5 se deduce de ellos
  objetivo <- function(w4) {
    
    #Reconstruimos el vector completo de 5 pesos asegurando que siempre sumen 1
    w <- c(w4, 1 - sum(w4))
    
    #Calculamos la rentabilidad esperada de la cartera
    rentabilidad_cartera <- sum(w * mu)
    
    #Calculamos la varianza de la cartera y la pasamos a un número simple
    varianza_cartera <- as.numeric(t(w) %*% Sigma %*% w)
    
    #Aplicamos la fórmula de utilidad Media-Varianza
    utilidad <- rentabilidad_cartera - (gamma / 2) * varianza_cartera
    
    # Devolvemos la utilidad en negativo porque constrOptim minimiza y nosotro buscamos MAXIMIZAR
    return(-utilidad)
  }
  
  #Definimos las restricciones (ui %*% w4 >= ci) para las 4 variables
  #  diag(4) exige que w1, w2, w3 y w4 sean mayores o iguales que 0
  ui <- rbind(diag(4), rep(-1, 4))
  # rep(-1, 4) exige que -(w1 + w2 + w3 + w4) >= -1, es decir, que su suma no pase de 1 (para que w5 >= 0)
  ci <- c(rep(0, 4), -1)
  
  # Punto de partida 0.2 a cada uno de los 4 primeros activos (el  w5 valdrá 0.2 también)
  w_inicial <- rep(0.2, 4)
  
  #Ejecutamos constrOptim para encontrar los 4 primeros pesos óptimos
  res <- constrOptim(
    theta = w_inicial,
    f = objetivo,
    grad = NULL, # Dejamos que R aproxime el gradiente numéricamente
    ui = ui,
    ci = ci
  )
  
  #Recuperamos los 5 pesos completos añadiendo el quinto activo
  pesos <- c(res$par, 1 - sum(res$par))
  
  #Limpiamos posibles decimales negativos s por redondeo y normalizamos
  pesos <- pmax(pesos, 0)
  pesos <- pesos / sum(pesos)
  
  return(pesos)
}



# Final Goal
#juntamos getPred y getAlphaMV usando las funciones auxiliares del profe (getPred_ts, getAlpha_ts, resumenEstrategia, 
#getPredMetrics) así ojeamos su rendimiento en los 120 días de validación

#getPred_ts guarda en pred las estimaciones de cada día del mu y el Sigma
pred <- getPred_ts(ajuste, validacion, getPred)

#Le pasamos las predicciones de la función anterior a getAlphaMV
#que calcula los pesos óptimos para cada día de validación
#los guarda en pesos_mv ( matriz 120x5).
pesos_mv <- getAlpha_ts(pred$mu_hat, pred$Sigma_hat, getAlphaMV)

cat("\nResumen cartera MV:\n")
#Calcula el rendimiento diario de tu cartera Media-Varianza en cada uno de los 120 días 
#de validación, y multiplica cada peso diario (pesos_mv) por el rendimiento real del activo ese día 
#(as.matrix(validacion)) sumando las 5 columnas de cada fila con rowSums.
print(resumenEstrategia(rowSums(pesos_mv * as.matrix(validacion))))

cat("\nMétricas de predicción getPred:\n")
print(getPredMetrics(ajuste, validacion, pred))


#Gráficos
ret_mv <- rowSums(pesos_mv * as.matrix(validacion))

#multiplicamos cada activo por 0.2 y sumamos
ret_eq <- rowMeans(as.matrix(validacion)) 

riqueza_mv <- cumprod(1 + ret_mv)

##Lo mismo que antes pero con los rendimientos de la cartera equiponderada
riqueza_eq <- cumprod(1 + ret_eq)

# Gráfico de la evolución de la riqueza acumulada
plot(
  riqueza_mv, type = "l", lwd = 2, col = "blue",
  ylim = range(c(riqueza_mv, riqueza_eq)),
  xlab = "Días de validación",
  ylab = "Riqueza acumulada",
  main = "Cartera MV vs. Pesos iguales"
)
lines(riqueza_eq, lwd = 2, lty = 2, col = "red")
legend("bottomleft", legend = c("MV", "Pesos iguales"), col = c("blue", "red"), lty = c(1, 2), lwd = 2)

# Gráfico del peso medio de cada activo en la cartera MV
barplot(
  colMeans(pesos_mv),
  names.arg = activos,
  ylim = c(0, max(colMeans(pesos_mv)) * 1.2),
  col = "lightblue",
  xlab = "Activos",
  ylab = "Peso medio",
  main = "Peso medio por activo en MV"
)

