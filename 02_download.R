# script para download dos dados necessarios para a 
# modelagem de dados da dengue:
# 
# este script baixa na pasta dados/ os arquivos .csv 
# 
# autor: Marcus Nunes 
# site:  https://marcusnunes.me

# https://info.dengue.mat.br/services/api

###########################
### pacotes necessarios ###
###########################

library(httr)
library(jsonlite)
library(tidyverse)
library(naniar)   # vis_miss
library(zoo)      # na.approx
library(imputeTS) # na_kalman

############################
### download dengue data ###
############################

# https://info.dengue.mat.br/services/tutorial/R

url <- "https://info.dengue.mat.br/api/alertcity?"
geocode <- 2408102
disease <- "dengue"
format <- "csv"
ew_start <- 1
ew_end <- 52
ey_start <- 2010
ey_end <- 2026

# url para consulta

consulta <- paste0(url,"geocode=",geocode,"&disease=",disease,"&format=",format,"&ew_start=",ew_start,"&ew_end=",ew_end,"&ey_start=",ey_start,"&ey_end=",ey_end)

dados <- 
  read_csv(consulta, show_col_types=FALSE) |> 
  arrange(data_iniSE)

vis_miss(dados)

# limpeza e imputacao

dengue <- 
  dados |> 
  # remover colunas com apenas NA
  select(-contains("casprov"), -"casconf") |> 
  # imputar dados
  # interpolacao linear com o maximo de 3 informacoes faltantes em sequencia
  mutate(across(umidmed:tempmax,
                ~ na.approx(.x, na.rm = FALSE, maxgap = 3))) |> 
  # imputacao de dados via filtro de kalman
  na_kalman() |> 
  # converter casos para casos por 100.000 habitantes
  mutate(casos = casos/pop*100000) |> 
  # selecionar variaveis importantes
  select(data = data_iniSE, SE, casos, contains("temp"), contains("umid"))
  
vis_miss(dengue)

# salvando em disco

write_csv(dengue, file = "data/dengue.csv")


