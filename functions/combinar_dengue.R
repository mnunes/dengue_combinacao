##############################
### combinacao de modelos ####
##############################

# ENTRADA
# `modelos`: lista NOMEADA de saidas das funcoes *_dengue(), com qualquer
# numero de modelos, ex.: list(lightgbm = lightgbm_fit, arima = arima_fit)
# - $intervals (date, casos, previsao, lo_XX, hi_XX): obrigatorio
# - $ajustado (data, ajustado): opcional, usado na combinacao no treino
#
# REGRA DE COMBINACAO: media aritmetica simples (pesos iguais)
# - previsao pontual: media das previsoes dos modelos em cada semana do teste
# - intervalos de predicao: os limites de cada modelo sao tratados como
#   quantis e combinados pela media ("vincentizacao"; Lichtendahl,
#   Grushka-Cockayne & Winkler, 2013)
# - treino: media dos ajustados de 1 passo a frente, nas semanas em que TODOS
#   os modelos tem ajuste (LSTM e GAM, com defasagens longas, so comecam
#   depois de ~1 ano)
#
# SAIDA: mesmo formato das funcoes *_dengue() (metrics, fit, plot, intervals,
# cobertura, ajustado); nas metricas, o metodo se chama "combmedia"
#
# REFERENCIAS
# - Lichtendahl, K. C., Grushka-Cockayne, Y. & Winkler, R. L. (2013). Is it
#   better to average probabilities or quantiles? Management Science, 59(7),
#   1594-1611.
# - Claeskens, G., Magnus, J. R., Vasnev, A. L. & Wang, W. (2016). The
#   forecast combination puzzle: a simple theoretical explanation.
#   International Journal of Forecasting, 32(3), 754-762.
#   (por que a media simples costuma ser dificil de bater)

combinar_dengue <- function(modelos, dados, level = 0.95) {

  stopifnot(is.list(modelos),
            !is.null(names(modelos)),
            all(nzchar(names(modelos))),
            length(modelos) >= 2)

  lvl    <- round(level * 100)
  lo_col <- paste0("lo_", lvl)
  hi_col <- paste0("hi_", lvl)

  message("Combinando ", length(modelos), " modelos: ", paste(names(modelos), collapse = ", "))

  # teste: media das previsoes e dos limites dos intervalos

  previsao <-
    imap(modelos, function(m, nome) {
      if (!all(c(lo_col, hi_col) %in% names(m$intervals))) {
        stop("Modelo ", nome, " sem as colunas ", lo_col, " e ", hi_col, " em $intervals")
      }
      m$intervals |>
        transmute(data = date, casos, previsao,
                  lo = .data[[lo_col]], hi = .data[[hi_col]])
    }) |>
    list_rbind() |>
    summarise(across(c(previsao, lo, hi), mean), .by = c(data, casos)) |>
    arrange(data)

  # treino: media dos ajustados de 1 passo a frente

  sem_ajuste <- names(modelos)[map_lgl(modelos, \(m) is.null(m$ajustado))]

  if (length(sem_ajuste) > 0) {
    warning("Sem $ajustado em: ", paste(sem_ajuste, collapse = ", "),
            ". A combinacao no treino nao sera calculada.")
    ajustado <- NULL
    treino   <- tibble(casos = NA_real_, ajustado = NA_real_)
  } else {
    ajustado <-
      map(modelos, "ajustado") |>
      list_rbind(names_to = "modelo") |>
      filter(is.finite(ajustado)) |>
      filter(n_distinct(modelo) == length(modelos), .by = data) |>
      summarise(ajustado = mean(ajustado), .by = data) |>
      arrange(data)
    treino <- dados |> select(data, casos) |> inner_join(ajustado, by = "data")
  }

  list(
    metrics   = metricas_dengue("combmedia", treino$casos, treino$ajustado,
                                previsao$casos, previsao$previsao),
    fit       = list(metodo = "media", modelos = names(modelos)),
    plot      = grafico_dengue(dados |> select(data, casos), previsao,
                               ajustado = ajustado, level = level),
    intervals = previsao |> transmute(date = data, casos, previsao,
                                      !!lo_col := lo, !!hi_col := hi),
    cobertura = previsao |>
      filter(!is.na(casos)) |>
      summarise(nivel         = level,
                n             = n(),
                cobertura     = mean(casos >= lo & casos <= hi),
                largura_media = mean(hi - lo)),
    ajustado  = ajustado
  )
}
