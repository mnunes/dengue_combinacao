###########
### ETS ###
###########

# seasonal = TRUE  -> STL + ETS (stlm): o ets() puro nao aceita sazonalidade
#                     com frequency > 24 e a descartaria em series semanais
# seasonal = FALSE -> ETS puro (ets), sem componente sazonal
#
# Intervalo de predicao conformal, a partir dos residuos da validacao
# cumulativa anual (residuos_cv_ts, em utils_dengue.R)

ets_dengue <- function(data_train, data_test, h = nrow(data_test), level = 0.95,
                       seasonal   = TRUE,
                       cv_initial = 6 * 52,  # semanas no treino do primeiro fold
                       cv_assess  = 52,      # semanas de validacao por fold
                       cv_passo   = 4) {     # intervalo entre origens de previsao na CV

  y <- data_train$casos

  reajustar <- function(y_k) {
    y_k <- ts(y_k, frequency = 52)
    if (seasonal) stlm(y_k, s.window = "periodic", method = "ets") else ets(y_k)
  }

  # mesmo modelo aplicado a uma nova serie, sem reestimar parametros

  prever <- function(fit_k, y_o, hh) {
    y_o <- ts(y_o, frequency = 52)
    modelo_o <-
      if (seasonal) stlm(y_o, s.window = "periodic", model = fit_k) else ets(y_o, model = fit_k)
    as.numeric(forecast(modelo_o, h = hh)$mean)
  }

  # ajuste e previsao

  fit_ets  <- reajustar(y)
  previsto <- as.numeric(forecast(fit_ets, h = h)$mean)

  # residuos fora da amostra

  residuos_cv <- residuos_cv_ts(y, reajustar, prever, h, cv_initial, cv_assess, cv_passo)

  # saida padrao

  saida_dengue("ets", data_train, data_test,
               previsto    = previsto,
               ajustado    = tibble(data = data_train$data, ajustado = as.numeric(fitted(fit_ets))),
               residuos_cv = residuos_cv,
               fit         = fit_ets,
               level       = level)
}
