# script para instalacao dos pacotes necessarios para a
# analise de dados dengue
#
# este script encontra os pacotes instalados na maquina
# do usuario e baixa e instala apenas aqueles que estao
# faltando.
#
# autor: Marcus Nunes
# site:  https://marcusnunes.me

# repositorio de pacotes

options(repos = c(CRAN = "https://cran.rstudio.com"))

# lista de pacotes necessarios (02_download.R, 03_eda.R, 04_fit_models.R
# e functions/)

pacotes_necessarios <- c("bonsai",
                         "corrplot",
                         "data.table",
                         "dlnm",
                         "forecast",
                         "httr",
                         "imputeTS",
                         "janitor",
                         "jsonlite",
                         "lightgbm",
                         "mgcv",
                         "modeltime",
                         "naniar",
                         "patchwork",
                         "tidymodels",
                         "tidyverse",
                         "timetk",
                         "torch",
                         "vip",
                         "viridis",
                         "zoo")

# instalacao dos pacotes que faltam na maquina

pacotes_novos <- pacotes_necessarios[!(pacotes_necessarios %in% installed.packages()[,"Package"])]

if(length(pacotes_novos)) {
  install.packages(pacotes_novos, dependencies = TRUE)
  print("##########################")
  print("### Pacotes instalados ###")
  print("##########################")
}

# o pacote torch precisa baixar as bibliotecas LibTorch na primeira vez

if (!torch::torch_is_installed()) {
  torch::install_torch()
}

# atualizacao dos pacotes jah instalados
# desligada por padrao: atualizar todos os pacotes a cada execucao muda as
# versoes usadas e prejudica a reprodutibilidade dos resultados

atualizar_pacotes <- FALSE

if (atualizar_pacotes) {
  update.packages(ask = FALSE)
  print("###########################")
  print("### Pacotes atualizados ###")
  print("###########################")
}
