##################
### gam_dengue ###
##################

# MODELO (Tweedie, link log; para cada horizonte i = 1, ..., h; estrategia direta)
#
#   y[t] ~ cb_clima(lags i, ..., lag_max)      DLNM: efeito nao linear e defasado do clima
#        + s(semana_epi[t], ciclica)           sazonalidade anual
#        + s(log1p(media de 4 sem. em t - i))  nivel recente da epidemia (autorregressivo)
#
# y e a incidencia (casos / 100 mil), continua e >= 0 (com zeros): a Tweedie
# acomoda esse tipo de dado, com variancia crescente com a media
#
# como todos os termos usam informacao de t - i ou antes, o modelo do horizonte
# i preve a semana t a partir da origem t - i, sem precisar de clima futuro

gam_dengue <- function(data_train, data_test, h = nrow(data_test),
                       clima,                 # ex.: c("temp_media", "precipitacao")
                       level      = 0.95,
                       lag_max    = 20,       # maior defasagem do clima (semanas)
                       df_var     = 3,        # df da spline na dimensao do clima
                       df_lag     = 3,        # df da spline na dimensao das defasagens
                       k_sazonal  = 8,        # base da spline ciclica da semana
                       cv_initial = 6 * 52,   # semanas no treino do primeiro fold
                       cv_assess  = 52) {     # semanas de validacao por fold

  # serie completa (treino + teste), com casos e clima do teste ocultos

  n     <- nrow(data_train)
  full  <- bind_rows(data_train, data_test)
  y     <- c(data_train$casos, rep(NA_real_, h))
  mm4   <- as.numeric(stats::filter(y, rep(1 / 4, 4), sides = 1))

  clima_full <- map(set_names(clima), \(v) replace(full[[v]], seq_len(nrow(full)) > n, NA))   # sem clima futuro

  termos_cb   <- paste0("cb_", clima)
  formula_gam <- as.formula(paste(
    "y ~", paste(termos_cb, collapse = " + "),
    "+ s(semana, bs = 'cc', k =", k_sazonal, ") + s(ar, k = 5)"
  ))

  nos_semana <- list(semana = c(0.5, 53.5))   # semanas 1 e 53 se encontram na spline ciclica

  cortes    <- seq(cv_initial, n - 1, by = cv_assess)
  pred_test <- numeric(h)
  modelos   <- vector("list", h)
  residuos  <- list()

  for (i in seq_len(h)) {

    message("Horizonte ", i, " de ", h)

    # dados do horizonte i (linha = semana-alvo t)

    d <- data.frame(y = y, semana = epiweek(full$data), ar = dplyr::lag(log1p(mm4), i))

    for (v in clima) {
      cb <- crossbasis(clima_full[[v]], lag = c(i, lag_max),
                       argvar = list(fun = "ns", df = df_var),
                       arglag = list(fun = "ns", df = df_lag))
      d[[paste0("cb_", v)]] <- matrix(as.numeric(cb), nrow = nrow(cb),
                                      dimnames = list(NULL, colnames(cb)))
    }

    # semanas do treino com todas as defasagens disponiveis (as primeiras
    # semanas da serie nao tem a media movel e o clima defasados)

    linhas_trn <- which(complete.cases(d[c("ar", termos_cb)]) & seq_len(nrow(d)) <= n)

    # modelo final do horizonte i: previsao da semana n + i a partir da origem n

    modelos[[i]] <- gam(formula_gam, data = d[linhas_trn, ], family = tw(),
                        method = "REML", knots = nos_semana)
    pred_test[i] <- predict(modelos[[i]], newdata = d[n + i, ], type = "response")

    # ajustado no treino: modelo de 1 passo a frente

    if (i == 1) {
      ajustado <- tibble(data     = data_train$data[linhas_trn],
                         ajustado = as.numeric(fitted(modelos[[1]])))
    }

    # validacao cruzada cumulativa: treina com alvos ate o corte e preve o
    # bloco seguinte (residuo fora da amostra na escala log)

    for (corte in cortes) {
      val <- linhas_trn[linhas_trn > corte & linhas_trn <= corte + cv_assess]
      if (length(val) == 0) next
      fit_cv   <- gam(formula_gam, data = d[linhas_trn[linhas_trn <= corte], ],
                      family = tw(), method = "REML", knots = nos_semana)
      pred_val <- as.numeric(predict(fit_cv, newdata = d[val, ], type = "response"))
      residuos[[length(residuos) + 1]] <-
        tibble(horizonte = i, r = log1p(y[val]) - log1p(pred_val))
    }
  }

  saida_dengue("gam", data_train, data_test,
               previsto    = pred_test,
               ajustado    = ajustado,
               residuos_cv = list_rbind(residuos),
               fit         = modelos[[1]],
               level       = level,
               modelos     = modelos)   # um GAM por horizonte
}
