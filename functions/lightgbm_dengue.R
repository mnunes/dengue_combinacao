################
### LightGBM ###
################

lightgbm_dengue <- function(dados_treino, dados_teste,
                            h = 12,
                            level = 0.95,           # nivel do intervalo de predicao
                            horizontes_tune = NULL, # NULL = escolha automatica a partir de h
                            grid_size = 50,
                            alvo = "relativo",      # "relativo" ou "nivel"
                            objetivo = NULL,        # NULL = escolha automatica
                            alpha = 0.9,            # delta da huber / quantil da quantile
                            hp = NULL,              # hiperparametros ja tunados: pula o tuning
                            residuos = NULL,        # residuos da CV ja calculados (usar junto com hp)
                            cv_initial = "6 years", # treino do primeiro fold
                            cv_assess = "1 year",   # validacao de cada fold
                            cv_skip = "1 year",     # skip = assess: cada semana validada uma vez
                            cv_cumulative = TRUE,   # folds com todos os dados ate a validacao
                            l1 = 0, l2 = 100){
  
  # para cada horizonte i = 1, ..., h, ajusta um modelo com alvo em t + i
  # e variaveis conhecidas em t. A previsao usa as variaveis da ultima semana
  # do treino

  # - alvo relativo: "regression" (L2 na escala log = erro relativo) ou
  #   "huber" (L2 perto de zero, L1 nos extremos; robusta a picos epidemicos)
  # - alvo nivel: "gamma" (casos > 0) ou "tweedie" (com zeros)
  # - "quantile" com alpha = 0.1 / 0.9 gera intervalos de previsao
  
  if (is.null(objetivo)) {
    objetivo <- case_when(
      alvo == "relativo" ~ "regression",
      min(dados_treino$casos, na.rm = TRUE) > 0 ~ "gamma",
      TRUE ~ "tweedie"
    )
  }
  
  if (alvo == "relativo" & objetivo %in% c("gamma", "tweedie", "poisson")) {
    stop("objetivo ", objetivo, " exige alvo positivo; use alvo = 'nivel'")
  }
  
  message("Alvo: ", alvo, " | Objetivo LightGBM: ", objetivo)
  
  # horizontes tunados: espacamento aproximadamente logaritmico, sempre incluindo h
  # (h = 12 -> 1, 2, 4, 8, 12)
  
  if (is.null(horizontes_tune)) {
    candidatos <- c(1, 2, 4, 8, 13, 26, 52)
    horizontes_tune <- sort(unique(c(candidatos[candidatos < h], h)))
  }
  
  message("Horizontes tunados: ", paste(horizontes_tune, collapse = ", "))
  
  previsao_futura <- is.null(dados_teste)
  
  if (previsao_futura) {
    dados_teste <- tibble(data = max(dados_treino$data) + 7 * (1:h),
                          casos = NA_real_)
  }
  
  
  
  ##############################
  ### funcoes auxiliares #######
  ##############################
  
  # climatologia de casos por semana do ano (somente dados_treino)
  
  clim_casos <-
    dados_treino |>
    mutate(semana = lubridate::week(data)) |>
    group_by(semana) |>
    summarise(clim_casos_alvo = mean(casos, na.rm = TRUE))
  
  # prepara os dados para o horizonte i
  # - casos_origem: casos em t (feature)
  # - clim_casos_alvo: casos esperados para a semana do ano de t + i
  # - clim_relativa: climatologia da semana-alvo em relacao ao nivel atual
  # - casos: alvo em t + i (NA nas ultimas i linhas)
  
  preparar_horizonte <- function(dados, i) {
    dados <-
      dados |>
      mutate(casos_origem = casos,
             casos_futuro = lead(casos, i),
             semana_alvo = lubridate::week(data + 7 * i)) |>
      left_join(clim_casos, by = c("semana_alvo" = "semana")) |>
      mutate(clim_relativa = log1p(clim_casos_alvo) - log1p(casos_mm_04)) |>
      select(-semana_alvo)
    
    if (alvo == "relativo") {
      dados <- dados |> mutate(casos = log1p(casos_futuro) - log1p(casos_mm_04))
    } else {
      dados <- dados |> mutate(casos = casos_futuro)
    }
    
    dados |> select(-casos_futuro)
  }
  
  # volta a previsao para casos por 100.000 habitantes
  # OBS: com alvo em log, expm1 da media ~ mediana, ou seja, tende a
  # subestimar levemente a media em semanas de pico
  
  reverter <- function(pred, base) {
    if (alvo == "relativo") {
      pmax(expm1(pred + log1p(base)), 0)
    } else {
      pmax(pred, 0)
    }
  }
  
  # residuo na escala log a partir do alvo e da previsao do modelo
  
  residuo_alvo <- function(alvo_obs, pred) {
    if (alvo == "relativo") {
      alvo_obs - pred
    } else {
      log1p(alvo_obs) - log1p(pmax(pred, 0))
    }
  }
  
  # remove as ultimas `gap` linhas de cada conjunto de analise,
  # para que os alvos do treino nao avancem sobre o periodo de validacao
  
  remover_gap <- function(cv, dados, gap) {
    splits <- map(cv$splits, function(s) {
      analise <- s$in_id
      analise <- head(analise, length(analise) - gap)
      make_splits(list(analysis = analise, assessment = complement(s)), data = dados)
    })
    manual_rset(splits, cv$id)
  }
  
  metricas_fn <- metric_set(rmse, rsq, maape)
  
  
  ##############
  ### recipe ###
  ##############
  
  # as colunas sao as mesmas para qualquer horizonte
  
  dados_molde <- preparar_horizonte(dados_treino, 1) |> drop_na(casos)
  
  lightgbm_rec <-
    recipe(casos ~ ., data = dados_molde) |>
    step_dummy(all_nominal_predictors()) |>
    step_rm(data) |>
    step_zv(all_predictors())
  
  n_preditores <- ncol(bake(prep(lightgbm_rec), new_data = NULL)) - 1
  
  
  
  ############
  ### spec ###
  ############
  
  lightgbm_spec <-
    boost_tree(
      mode = "regression",
      trees = tune(),
      tree_depth = tune(),
      learn_rate = tune(),
      mtry = tune(),
      min_n = tune(),
      loss_reduction = tune(),
      sample_size = tune()
    ) |>
    set_engine("lightgbm",
               objective = objetivo, # https://lightgbm.readthedocs.io/en/latest/Parameters.html
               alpha = alpha,        # usado apenas por huber e quantile
               lambda_l1 = l1,
               lambda_l2 = l2,
               bagging_freq = 1      # necessario para sample_size (bagging_fraction) ter efeito
    )
  
  lightgbm_wflow <-
    workflow() |>
    add_recipe(lightgbm_rec) |>
    add_model(lightgbm_spec)
  
  
  
  ##############################
  ### tuning por horizonte #####
  ##############################
  
  if (is.null(hp)) {
    
    # espaco de busca conservador
    
    lightgbm_params <-
      lightgbm_wflow |>
      extract_parameter_set_dials() |>
      update(
        trees = trees(range(100, 1000)),
        tree_depth = tree_depth(range(2, 6)),
        learn_rate = learn_rate(range(-2, -1)), # escala log10: 0,01 a 0,1
        mtry = mtry(range(max(1, floor(0.1 * n_preditores)), floor(0.7 * n_preditores))),
        min_n = min_n(range(15, 60)),
        sample_size = sample_prop(range(0.5, 0.9))
      )
    
    lightgbm_grid <- grid_space_filling(lightgbm_params,
                                        size = grid_size,
                                        type = "max_entropy")
    
    lightgbm_fit_tune <- map(horizontes_tune, function(i) {
      
      message("Tuning horizonte ", i)
      
      dados_i <- preparar_horizonte(dados_treino, i) |> drop_na(casos)
      
      cv_i <-
        time_series_cv(
          dados_i,
          date_var = data,
          initial = cv_initial,
          assess = cv_assess,
          skip = cv_skip,
          cumulative = cv_cumulative,
          slice_limit = 1000
        ) |>
        remover_gap(dados_i, gap = i)
      
      lightgbm_wflow |>
        tune_grid(
          resamples = cv_i,
          grid = lightgbm_grid,
          metrics = metricas_fn,
          control = control_grid(save_pred = TRUE) # guardar previsoes fora da amostra
        )
    })
    
    names(lightgbm_fit_tune) <- paste0("h", horizontes_tune)
    
    # melhores hiperparametros por horizonte tunado
    
    hp <- map(lightgbm_fit_tune, select_best, metric = "rmse")
    
    # metricas de validacao cruzada do melhor modelo de cada horizonte
    
    metricas_cv <-
      map2(lightgbm_fit_tune, horizontes_tune, function(tn, i) {
        collect_metrics(tn) |>
          inner_join(select_best(tn, metric = "rmse") |> select(.config), by = ".config") |>
          mutate(horizonte = i)
      }) |>
      list_rbind() |>
      select(horizonte, .metric, mean, std_err, n)
    
    # residuos fora da amostra do melhor modelo de cada horizonte tunado
    # (um residuo por semana validada, em todos os folds)
    
    residuos_cv <-
      map2(lightgbm_fit_tune, horizontes_tune, function(tn, i) {
        collect_predictions(tn, parameters = select_best(tn, metric = "rmse")) |>
          transmute(horizonte = i,
                    fold = id,
                    r = residuo_alvo(casos, .pred))
      }) |>
      list_rbind()
    
  } else {
    
    horizontes_tune <- as.integer(str_remove(names(hp), "h"))
    metricas_cv <- NULL
    residuos_cv <- residuos
    
  }
  
  # hiperparametros do horizonte tunado mais proximo
  
  hp_horizonte <- function(i) {
    hp[[which.min(abs(horizontes_tune - i))]]
  }
  
  
  
  #########################
  ### direct prediction ###
  #########################
  
  prediction_lightgbm <- numeric(h)
  
  for (i in 1:h) {
    
    set.seed(2019)
    
    dados_i <- preparar_horizonte(dados_treino, i)
    
    # origem da previsao: ultima semana do treino
    
    x_origem_i <- dados_i |> slice_tail(n = 1)
    
    # treino: linhas com alvo conhecido
    
    treino_i <- dados_i |> drop_na(casos)
    
    fit_lightgbm_i <-
      lightgbm_wflow |>
      finalize_workflow(hp_horizonte(i)) |>
      fit(treino_i)
    
    # predict a partir da origem, de volta para casos por 100.000
    
    pred_i <- predict(fit_lightgbm_i, x_origem_i)$.pred
    
    prediction_lightgbm[i] <- reverter(pred_i, x_origem_i$casos_mm_04)
    
    # guardar o modelo de 1 passo para o grafico de treino e o vip
    
    if (i == 1) {
      lightgbm_fit_h1 <- fit_lightgbm_i
      treino_h1 <- treino_i
    }
  }
  
  
  
  ##########################
  ### previsoes e ajuste ###
  ##########################
  
  # treino: ajuste dentro da amostra do modelo de 1 passo a frente
  
  results_past <-
    lightgbm_fit_h1 |>
    augment(treino_h1) |>
    transmute(data = data + 7,
              observado = reverter(casos, casos_mm_04),
              prediction_past = reverter(.pred, casos_mm_04))
  
  # teste: previsao direta de 1 a h passos
  
  results_future <-
    dados_teste |>
    slice_head(n = h) |>
    select(data, observado = casos) |>
    mutate(origem = max(dados_treino$data),
           horizonte = 1:h,
           prediction_future = prediction_lightgbm,
           erro_abs = abs(observado - prediction_future))
  
  # importancia das variaveis
  
  vip_plot <- vip(lightgbm_fit_h1, scale = TRUE, num_features = 20)
  
  
  
  ####################
  ### saida padrao ###
  ####################
  
  # [[1]] a [[7]] iguais aos demais modelos (saida_dengue, em utils_dengue.R);
  # depois, os elementos especificos do LightGBM
  
  saida_dengue("lightgbm", dados_treino, dados_teste |> slice_head(n = h),
               previsto    = prediction_lightgbm,
               ajustado    = results_past |> select(data, ajustado = prediction_past),
               residuos_cv = residuos_cv,
               fit         = lightgbm_fit_h1,
               level       = level,
               vip         = vip_plot,        # importancia das variaveis
               previsoes   = results_future,  # previsao e erro por horizonte
               metricas_cv = metricas_cv,     # metricas da CV por horizonte (NULL se hp fornecido)
               hp          = hp)              # hiperparametros por horizonte tunado
}




