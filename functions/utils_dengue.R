####################################################
### funcoes compartilhadas pelas funcoes *_dengue ###
####################################################

# cada funcao de modelo (*_dengue) so ajusta e preve os casos
# funcoes genericas comum aos modelos ficam aqui:
# - residuos_cv_ts()      residuos fora da amostra de modelos de series temporais
# - calibrar_intervalos() intervalo conformal na escala log
# - metricas_dengue()     rmse, rsq e maape de treino e teste
# - grafico_dengue()      grafico padrao (observado, treino, teste, IP)
# - saida_dengue()        monta a saida padrao de qualquer modelo
# - maape()               metrica MAAPE no formato do yardstick (definida abaixo)



#############
### maape ###
#############

# MAAPE (mean arctangent absolute percentage error):
#   mean(atan(|(observado - previsto) / observado|)), entre 0 e pi/2
# ao contrario do MAPE, continua finita com observado = 0 (atan(Inf) = pi/2)

maape_vec <- function(truth, estimate, na_rm = TRUE, case_weights = NULL, ...) {

  yardstick::check_numeric_metric(truth, estimate, case_weights)

  if (na_rm) {
    ok           <- yardstick::yardstick_remove_missing(truth, estimate, case_weights)
    truth        <- ok$truth
    estimate     <- ok$estimate
    case_weights <- ok$case_weights
  } else if (yardstick::yardstick_any_missing(truth, estimate, case_weights)) {
    return(NA_real_)
  }

  erro <- atan(abs((truth - estimate) / truth))
  erro[truth == 0 & estimate == 0] <- 0

  if (is.null(case_weights)) mean(erro) else weighted.mean(erro, as.double(case_weights))
}

maape <- yardstick::new_numeric_metric(
  function(data, truth, estimate, na_rm = TRUE, case_weights = NULL, ...) {
    yardstick::numeric_metric_summarizer(
      name         = "maape",
      fn           = maape_vec,
      data         = data,
      truth        = !!rlang::enquo(truth),
      estimate     = !!rlang::enquo(estimate),
      na_rm        = na_rm,
      case_weights = !!rlang::enquo(case_weights)
    )
  },
  direction = "minimize"
)



##########################################
### intervalos de predicao conformais ####
##########################################

# os erros de previsao fora da amostra (residuos da validacao cruzada) dizem
# quanto o modelo costuma errar em cada horizonte. os quantis desses erros
# viram as margens do intervalo.
#
# - residuos na escala log: r = log1p(observado) - log1p(previsto)
#   o intervalo e multiplicativo (cresce com o nivel da serie) e nunca fica
#   negativo
# - margens calculadas nos horizontes com residuos e interpoladas
#   linearmente para os demais
# - quantil com a correcao de amostra finita da predicao conformal:
#   ceiling((n + 1) * p) / n
#
# limitacao: residuos de um mesmo ano epidemico sao correlacionados. o tamanho 
# efetivo da amostra eh mais proximo do numero de anos validados do que do numero
# de residuos. A cobertura no teste mostra se a calibracao esta adequada

# quantil com correcao de amostra finita

quantil_conformal <- function(r, prob) {
  n <- length(r)
  p <- if (prob >= 0.5) min(1, ceiling((n + 1) * prob) / n) else max(0, floor((n + 1) * prob) / n)
  unname(quantile(r, probs = p, type = 1))
}

# interpolacao linear; com um unico horizonte, o valor e constante

interpolar <- function(x, y, xout) {
  if (length(unique(x)) == 1) return(rep(y[1], length(xout)))
  approx(x, y, xout = xout, rule = 2)$y
}

# residuos: tibble com horizonte e r (escala log)
# retorna as margens (escala log) para cada horizonte 1, ..., h e nivel

calibrar_intervalos <- function(residuos, h, niveis = 0.95) {
  
  residuos <- residuos |> filter(is.finite(r))
  
  if (nrow(residuos) == 0) {
    stop("checar se eh tudo NA")
  }
  
  horizontes_r <- sort(unique(residuos$horizonte))
  
  map(niveis, function(nv) {
    
    q_inf_h <- map_dbl(horizontes_r, \(k) quantil_conformal(residuos$r[residuos$horizonte == k], (1 - nv) / 2))
    q_sup_h <- map_dbl(horizontes_r, \(k) quantil_conformal(residuos$r[residuos$horizonte == k], 1 - (1 - nv) / 2))
    
    tibble(nivel     = nv,
           horizonte = 1:h,
           q_inf     = interpolar(horizontes_r, q_inf_h, 1:h),
           q_sup     = interpolar(horizontes_r, q_sup_h, 1:h))
  }) |>
    list_rbind()
}



###################################################
### residuos fora da amostra (series temporais) ###
###################################################

# validacao cumulativa anual, a mesma do LightGBM e do GAM: a cada corte, o
# modelo e reestimado com os dados ate o corte (`reajustar`); no ano seguinte,
# a cada `cv_passo` semanas, o modelo do corte preve h semanas a frente a
# partir da origem (`prever`), sem reestimar parametros
#
# reajustar(y_k)          -> modelo ajustado em y_k
# prever(fit_k, y_o, hh)  -> vetor com hh previsoes a partir de y_o

residuos_cv_ts <- function(y, reajustar, prever, h,
                           cv_initial = 6 * 52, cv_assess = 52, cv_passo = 4) {
  
  n      <- length(y)
  cortes <- seq(cv_initial, n - h, by = cv_assess)
  
  map(seq_along(cortes), function(k) {
    
    fit_k <- tryCatch(reajustar(y[1:cortes[k]]), error = \(e) NULL)
    if (is.null(fit_k)) return(NULL)
    
    origens <- seq(cortes[k], min(cortes[k] + cv_assess - 1, n - 1), by = cv_passo)
    
    map(origens, function(o) {
      hh   <- min(h, n - o)
      prev <- prever(fit_k, y[1:o], hh)
      tibble(horizonte = seq_len(hh),
             fold      = paste0("Fold", k),
             r         = log1p(y[o + seq_len(hh)]) - log1p(pmax(prev, 0)))
    }) |>
      list_rbind()
  }) |>
    list_rbind()
}



################
### metricas ###
################

# rmse, rsq e maape de treino e teste, com nomes <metrica>_<nome>_<conjunto>
# (pares com NA sao ignorados; sem pares validos, a metrica fica NA)

metricas_dengue <- function(nome, obs_treino, aj_treino, obs_teste, prev_teste) {
  
  calc <- function(metric, truth, estimate) {
    ok <- is.finite(truth) & is.finite(estimate)
    if (!any(ok)) return(NA_real_)
    metric(tibble(truth = truth[ok], estimate = estimate[ok]),
           truth = truth, estimate = estimate)$.estimate
  }
  
  tibble(
    !!paste0("rmse_",  nome, "_train") := calc(rmse,  obs_treino, aj_treino),
    !!paste0("rmse_",  nome, "_test")  := calc(rmse,  obs_teste,  prev_teste),
    !!paste0("rsq_",   nome, "_train") := calc(rsq,   obs_treino, aj_treino),
    !!paste0("rsq_",   nome, "_test")  := calc(rsq,   obs_teste,  prev_teste),
    !!paste0("maape_", nome, "_train") := calc(maape, obs_treino, aj_treino),
    !!paste0("maape_", nome, "_test")  := calc(maape, obs_teste,  prev_teste)
  )
}



###############
### grafico ###
###############

# observado: data, casos | previsao: data, previsao, lo, hi
# ajustado:  data, ajustado (opcional; sem ele, nao ha a linha de treino)

grafico_dengue <- function(observado, previsao, ajustado = NULL, level = 0.95) {
  
  rotulo_ip <- paste0("IP ", round(level * 100), "%")
  
  cores <- c("Observado" = "black", "Treino" = "blue", "Teste" = "red")
  if (is.null(ajustado)) cores <- cores[c("Observado", "Teste")]
  
  g <-
    ggplot() +
    geom_ribbon(data = previsao |> mutate(faixa = rotulo_ip),
                aes(x = data, ymin = lo, ymax = hi, fill = faixa),
                na.rm = TRUE) +
    geom_line(data = observado, aes(x = data, y = casos, colour = "Observado"), na.rm = TRUE)
  
  if (!is.null(ajustado)) {
    g <- g + geom_line(data = ajustado, aes(x = data, y = ajustado, colour = "Treino"), na.rm = TRUE)
  }
  
  g +
    geom_line(data = previsao, aes(x = data, y = previsao, colour = "Teste")) +
    scale_colour_manual(values = cores, breaks = names(cores)) +
    scale_fill_manual(values = setNames("grey80", rotulo_ip), breaks = rotulo_ip) +
    labs(
      x      = "Data",
      y      = "Casos Estimados por 100.000 Habitantes",
      title  = "Previsão com intervalos de predição",
      colour = NULL,
      fill   = NULL
    ) +
    theme(legend.position = "bottom")
}



####################
### saida padrao ###
####################

# monta a saida de qualquer modelo a partir de:
# - previsto:    vetor com as h previsoes do teste
# - ajustado:    tibble (data, ajustado) com o ajuste no treino (opcional)
# - residuos_cv: tibble (horizonte, r) para o intervalo conformal
# - fit:         objeto com o modelo ajustado
# - ...:         elementos extras, especificos para cada modelo
#
# saida: [[1]] metrics, [[2]] fit, [[3]] plot, [[4]] intervals,
#        [[5]] residuos_cv, [[6]] calibracao, [[7]] cobertura, [[8]] ajustado,
#        extras

saida_dengue <- function(nome, data_train, data_test, previsto,
                         ajustado = NULL, residuos_cv = NULL, fit = NULL,
                         level = 0.95, ...) {
  
  h   <- nrow(data_test)
  lvl <- round(level * 100)
  
  stopifnot(length(previsto) == h)
  
  # intervalo conformal (escala log)
  
  base <- pmax(previsto, 0)
  
  if (!is.null(residuos_cv) && any(is.finite(residuos_cv$r))) {
    calibracao <- calibrar_intervalos(residuos_cv, h = h, niveis = level) |> arrange(horizonte)
    lo <- pmax(expm1(log1p(base) + calibracao$q_inf), 0)
    hi <- expm1(log1p(base) + calibracao$q_sup)
  } else {
    warning(nome, ": sem residuos_cv validos, intervalos de predicao ficam NA")
    calibracao <- NULL
    lo <- hi <- rep(NA_real_, h)
  }
  
  previsao <- tibble(data      = data_test$data,
                     casos     = data_test$casos,
                     horizonte = seq_len(h),
                     previsao  = base,
                     lo        = lo,
                     hi        = hi)
  
  cobertura <-
    previsao |>
    filter(!is.na(casos), !is.na(lo)) |>
    summarise(nivel         = level,
              n             = n(),
              cobertura     = mean(casos >= lo & casos <= hi),
              largura_media = mean(hi - lo))
  
  # metricas (teste: previsao truncada em zero, a mesma do grafico, dos
  # intervalos e da combinacao; treino: juncao por data, tambem truncada)
  
  treino <-
    if (is.null(ajustado)) tibble(casos = numeric(), ajustado = numeric())
  else data_train |> select(data, casos) |> inner_join(ajustado, by = "data")
  
  metrics <- metricas_dengue(nome, treino$casos, pmax(treino$ajustado, 0), data_test$casos, base)
  
  # grafico
  
  observado <- bind_rows(data_train, data_test) |> select(data, casos) |> arrange(data)
  
  plot <- grafico_dengue(observado, previsao, ajustado, level)
  
  # intervalos no formato padrao: date, casos, previsao, lo_95, hi_95
  
  intervals <-
    previsao |>
    transmute(date = data, casos, previsao,
              !!paste0("lo_", lvl) := lo,
              !!paste0("hi_", lvl) := hi)
  
  c(list(metrics     = metrics,
         fit         = fit,
         plot        = plot,
         intervals   = intervals,
         residuos_cv = residuos_cv,
         calibracao  = calibracao,
         cobertura   = cobertura,
         ajustado    = ajustado),   # data, ajustado (usado na combinacao de modelos)
    list(...))
}

