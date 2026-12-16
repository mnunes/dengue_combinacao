############
### LSTM ###
############

# rede: camada LSTM -> dropout -> camada linear com as h saidas, a partir do
# estado oculto da ultima semana da janela

lstm_net <- nn_module(
  initialize = function(n_features, hidden, h, dropout) {
    self$lstm    <- nn_lstm(input_size = n_features, hidden_size = hidden,
                            batch_first = TRUE)
    self$dropout <- nn_dropout(dropout)
    self$fc      <- nn_linear(hidden, h)
  },
  forward = function(x) {
    out  <- self$lstm(x)[[1]]
    last <- out[, -1, ]
    self$fc(self$dropout(last))
  }
)

lstm_dengue <- function(data_train, data_test,
                        h          = nrow(data_test),
                        level      = 0.95,   # nivel do intervalo de predicao
                        features   = NULL,   # ex.: c("temp_media", "precipitacao")
                        lookback   = 52,     # semanas na janela de entrada
                        hidden     = 32,     # unidades ocultas da LSTM
                        dropout    = 0.2,
                        epochs     = 300,    # maximo de epocas
                        patience   = 20,     # epocas sem melhora antes do early stopping
                        batch_size = 16,
                        lr         = 1e-3,   # taxa de aprendizado do Adam
                        n_val      = 52,     # janelas de validacao (early stopping e residuos)
                        seed       = 123){
  
  # LSTM "direta": uma janela das ultimas `lookback` semanas -> as proximas h
  # semanas de uma vez (sem previsao recursiva, sem precisar de clima futuro)
  
  # - casos em log1p e padronizados
  # - `features` (ex.: clima) entram so com valores passados, dentro da janela
  
  set.seed(seed)
  torch_manual_seed(seed)
  
  ###############
  ### janelas ###
  ###############
  
  y_log <- log1p(data_train$casos)
  x_raw <- cbind(casos = y_log, as.matrix(data_train[, features, drop = FALSE]))
  n     <- nrow(x_raw)
  
  origins <- lookback:(n - h)
  n_win   <- length(origins)
  stopifnot(n_win > n_val + h + 50)
  
  idx_val <- (n_win - n_val + 1):n_win
  idx_fit <- 1:(n_win - n_val - (h - 1)) # folga de h - 1 janelas para nao vazar alvos
  
  # padronizacao com estatisticas apenas do trecho de ajuste
  
  end_fit <- origins[max(idx_fit)]
  mu      <- colMeans(x_raw[1:end_fit, , drop = FALSE])
  sdv     <- apply(x_raw[1:end_fit, , drop = FALSE], 2, sd)
  sdv[sdv == 0] <- 1
  
  x_sc <- sweep(sweep(x_raw, 2, mu), 2, sdv, "/")
  y_sc <- (y_log - mu[1]) / sdv[1]
  
  p <- ncol(x_sc)
  
  # janelas de entrada para as origens dadas
  
  janelas <- function(origens) {
    arr <- array(NA_real_, dim = c(length(origens), lookback, p))
    for (i in seq_along(origens)) {
      t <- origens[i]
      arr[i, , ] <- x_sc[(t - lookback + 1):t, , drop = FALSE]
    }
    arr
  }
  
  X      <- janelas(origins)
  Y      <- t(sapply(origins, \(t) y_sc[(t + 1):(t + h)]))
  Y_orig <- t(sapply(origins, \(t) data_train$casos[(t + 1):(t + h)]))
  
  x_t <- torch_tensor(X, dtype = torch_float())
  y_t <- torch_tensor(Y, dtype = torch_float())
  
  
  ##############
  ### ajuste ###
  ##############
  
  # perda de Huber (smooth L1) e early stopping na validacao
  
  model     <- lstm_net(n_features = p, hidden = hidden, h = h, dropout = dropout)
  optimizer <- optim_adam(model$parameters, lr = lr)
  
  best_loss  <- Inf
  best_state <- NULL
  wait       <- 0
  history    <- tibble(epoch = integer(), train_loss = numeric(), val_loss = numeric())
  
  for (epoch in seq_len(epochs)) {
    
    model$train()
    perm    <- sample(idx_fit)
    batches <- split(perm, ceiling(seq_along(perm) / batch_size))
    tr_loss <- 0
    
    for (b in batches) {
      optimizer$zero_grad()
      loss <- nnf_smooth_l1_loss(model(x_t[b, , , drop = FALSE]), y_t[b, , drop = FALSE])
      loss$backward()
      optimizer$step()
      tr_loss <- tr_loss + loss$item() * length(b)
    }
    
    model$eval()
    val_loss <- with_no_grad(
      nnf_smooth_l1_loss(model(x_t[idx_val, , , drop = FALSE]),
                         y_t[idx_val, , drop = FALSE])$item()
    )
    
    history <- add_row(history, epoch = epoch,
                       train_loss = tr_loss / length(perm), val_loss = val_loss)
    
    if (val_loss < best_loss) {
      best_loss  <- val_loss
      best_state <- lapply(model$state_dict(), function(w) w$clone())
      wait       <- 0
    } else {
      wait <- wait + 1
      if (wait >= patience) break
    }
  }
  
  # pesos da epoca com menor perda na validacao
  
  model$load_state_dict(best_state)
  model$eval()
  
  # previsao de um conjunto de janelas, de volta para casos por 100.000 habitantes
  
  predict_windows <- function(arr) {
    out <- with_no_grad(as.array(model(torch_tensor(arr, dtype = torch_float()))))
    expm1(out * sdv[1] + mu[1])
  }
  
  
  
  #################
  ### previsoes ###
  #################
  
  # teste: janela que termina na ultima semana do treino
  
  previsto <- as.numeric(predict_windows(janelas(n)))
  
  # residuos fora da amostra (janelas de validacao, todos os horizontes)
  
  pred_val <- predict_windows(X[idx_val, , , drop = FALSE])
  
  residuos_cv <- tibble(
    horizonte = rep(seq_len(h), each = length(idx_val)),
    fold      = "validacao",
    r         = as.numeric(log1p(Y_orig[idx_val, , drop = FALSE]) - log1p(pmax(pred_val, 0)))
  )
  
  # ajustado no treino: previsao 1 semana a frente de cada janela ate n - 1
  # (para prever, so a entrada importa: sem o gap de h - 1 semanas antes do teste)
  
  origins_all <- lookback:(n - 1)
  
  ajustado <- tibble(data     = data_train$data[origins_all + 1],
                     ajustado = predict_windows(janelas(origins_all))[, 1])
  
  
  
  ####################
  ### saida padrao ###
  ####################
  
  saida_dengue("lstm", data_train, data_test,
               previsto    = previsto,
               ajustado    = ajustado,
               residuos_cv = residuos_cv,
               fit         = list(model    = model,
                                  history  = history,
                                  scaling  = list(mu = mu, sd = sdv),
                                  lookback = lookback,
                                  features = features),
               level       = level)
}
