#############
### ARIMA ###
#############

arima_dengue <- function(data_train, data_test,
                         h          = nrow(data_test),
                         level      = 0.95,   # nivel do intervalo de predicao
                         cv_initial = 6 * 52, # semanas no treino do primeiro fold
                         cv_assess  = 52,     # semanas de validacao por fold
                         cv_passo   = 4){     # intervalo entre origens de previsao na CV
  
  # auto.arima sazonal (frequencia 52). Intervalo de predicao conformal, a
  # partir dos residuos de uma validacao cumulativa anual
  
  y <- data_train$casos
  n <- length(y)
  
  
  
  #########################
  ### ajuste e previsao ###
  #########################
  
  fit_arima <- auto.arima(ts(y, frequency = 52), seasonal = TRUE)
  previsto  <- as.numeric(forecast(fit_arima, h = h)$mean)
  
  
  
  ##################################
  ### residuos fora da amostra #####
  ##################################
  
  # a cada corte anual, o modelo e reestimado com a mesma ordem do modelo final
  # e os dados ate o corte; no ano seguinte, a cada `cv_passo` semanas, ele
  # preve ate h semanas a frente a partir da origem, sem reestimar parametros
  
  ordem <- arimaorder(fit_arima)
  coefs <- names(coef(fit_arima))
  
  cortes <- seq(cv_initial, n - h, by = cv_assess)
  
  residuos_cv <- map(cortes, function(corte) {
    
    fit_k <- Arima(ts(y[1:corte], frequency = 52),
                   order         = ordem[1:3],
                   seasonal      = if (length(ordem) > 3) list(order = ordem[4:6], period = 52) else c(0, 0, 0),
                   include.mean  = any(c("intercept", "mean") %in% coefs),
                   include.drift = "drift" %in% coefs)
    
    origens <- seq(corte, min(corte + cv_assess - 1, n - 1), by = cv_passo)
    
    map(origens, function(o) {
      hh   <- min(h, n - o)
      prev <- forecast(Arima(ts(y[1:o], frequency = 52), model = fit_k), h = hh)$mean
      tibble(horizonte = seq_len(hh),
             r         = log1p(y[o + seq_len(hh)]) - log1p(pmax(as.numeric(prev), 0)))
    }) |>
      list_rbind()
  }) |>
    list_rbind()
  
  
  
  ####################
  ### saida padrao ###
  ####################
  
  saida_dengue("arima", data_train, data_test,
               previsto    = previsto,
               ajustado    = tibble(data = data_train$data, ajustado = as.numeric(fitted(fit_arima))),
               residuos_cv = residuos_cv,
               fit         = fit_arima,
               level       = level)
}
