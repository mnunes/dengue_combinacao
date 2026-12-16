# https://www.statworx.com/en/content-hub/blog/time-series-forecasting-with-random-forest
# https://piotrpomorski.substack.com/p/tackling-overfitting-in-tree-based
# https://juliasilge.com/blog/sf-trees-random-tuning/
# https://towardsdatascience.com/time-series-regression-and-cross-validation-a-tidy-approach-8bc31d5a31f2/

rm(list = ls())

rlang::local_options(rlib_name_repair_verbosity = "quiet")


###############
### pacotes ###
###############

# todos os pacotes sao carregados aqui; as funcoes *_dengue.R nao carregam pacotes

library(tidyverse)
library(tidymodels)
library(bonsai)
library(lightgbm)
library(vip)
library(data.table)
library(forecast)
library(janitor)
library(patchwork)
library(zoo)
library(modeltime)
library(timetk)
library(viridis)
library(torch)
library(mgcv)
library(dlnm)

theme_set(theme_minimal())

week <- lubridate::week


#########################
### funcoes de ajuste ###
#########################

# utils_dengue.R: intervalos conformais, metricas, grafico e saida padrao,
# usados por todos os modelos e pela combinacao

source("functions/utils_dengue.R")
source("functions/lightgbm_dengue.R")
source("functions/arima_dengue.R")
source("functions/ets_dengue.R")
source("functions/lstm_dengue.R")
source("functions/gam_dengue.R")
source("functions/combinar_dengue.R")
source("functions/organizar_resultados.R")


#########################
### data preparation ####
#########################

# load data

# numero de passos a frente para predicao (o mesmo do 03_eda.R)

h <- 12

# inicio do periodo de teste (o mesmo do 03_eda.R): h semanas de abril a junho
# de 2026, trimestre de maior incidencia em Natal nos ultimos 10 anos (ver
# estudo_trimestres.R); semanas posteriores ao teste sao descartadas

inicio_teste <- as.Date("2026-04-05")

dengue <-
  read_csv(file = "data/dengue_preparado.csv") |>
  filter(data < inicio_teste + 7 * h)

dengue_original <- dengue

# horizontes tunados no LightGBM (os demais usam os hiperparametros do mais
# proximo, e as margens dos intervalos sao interpoladas entre eles)

horizontes_tune <- c(1, 2, 4, 8, 12)

# funcao perda do LightGBM (alvo relativo): L2 na escala log

objetivo_final <- "regression"

# nivel de confianca dos intervalos de predicao (todos os modelos)

nivel_ic <- 0.95

# grafico de linha

g_original <-
  ggplot(dengue_original, aes(x = data, y = casos)) +
  geom_line() +
  scale_x_date(minor_breaks = "1 year") +
  labs(x = "Data", y = "Casos Estimados por 100.000 Habitantes")

g_original

# random seed

set.seed(555)

# treino: tudo menos as ultimas h semanas; teste: ultimas h semanas

data_split <- initial_time_split(dengue, prop = (nrow(dengue) - h) / nrow(dengue))

dados_treino <- training(data_split)
dados_teste  <- testing(data_split)

# janela dos graficos (ultimos 3 anos)

data_final_plot   <- max(dados_teste$data)
data_inicial_plot <- data_final_plot - years(3)


##################
### ajustes ######
##################


ajustes <- list(

  lightgbm = \() lightgbm_dengue(dados_treino, dados_teste,
                                 h               = h,
                                 level           = nivel_ic,
                                 horizontes_tune = horizontes_tune,
                                 alvo            = "relativo",
                                 objetivo        = objetivo_final,
                                 cv_initial      = "6 years",
                                 cv_assess       = "1 year",
                                 cv_skip         = "1 year",
                                 cv_cumulative   = TRUE),

  arima    = \() arima_dengue(dados_treino, dados_teste, level = nivel_ic),

  ets      = \() ets_dengue(dados_treino, dados_teste, level = nivel_ic),

  lstm     = \() lstm_dengue(dados_treino, dados_teste, level = nivel_ic),

  gam      = \() gam_dengue(dados_treino, dados_teste, level = nivel_ic,
                            clima = c("tempmin_lag_00", "taxa_crescimento"))
)

titulos <- c(lightgbm = "LightGBM",
             arima    = "ARIMA",
             ets      = "Exponential Smoothing",
             lstm     = "LSTM",
             gam      = "GAM",
             media    = "Combinação - média")

# ajuste de todos os modelos

fits <- imap(ajustes, function(ajustar, nome) {
  message("\n=== ", titulos[nome], " ===")
  ajustar()
})

# metricas e cobertura dos intervalos

map(fits, "metrics")

map(fits, "cobertura") |> list_rbind(names_to = "modelo")


#############################
### combinacao de modelos ###
#############################

# usa todos os modelos de `fits`; regra de combinacao: media simples (pesos
# iguais) das previsoes e dos limites dos intervalos

fits$media <- combinar_dengue(fits,
                              dados = bind_rows(dados_treino, dados_teste),
                              level = nivel_ic)

# cobertura dos intervalos combinados

fits$media$cobertura


###############
### graficos ##
###############

# um grafico por modelo e pela combinacao, nos ultimos 3 anos

iwalk(fits, function(fit, nome) {
  print(
    fit$plot +
      labs(title = titulos[nome]) +
      scale_x_date(limits = c(data_inicial_plot, data_final_plot))
  )
})


########################
### comparar modelos ###
########################

organizar_resultados(fits)

