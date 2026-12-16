###############
### dengue ####
###############

library(tidyverse)
theme_set(theme_minimal())
library(tidymodels)
library(patchwork)
library(data.table)
library(corrplot)
library(janitor)
library(zoo)
library(naniar)

# forcar funcoes especificas de pacotes especificos

month <- lubridate::month
week  <- lubridate::week
options(datatable.week = "legacy")

# parametros gerais

lag_order <- 12 # numero de lags
h         <- 12 # numero de passos para predicao (precisa ser o mesmo do 04_fit_models.R)

# inicio do periodo de teste (precisa ser o mesmo do 04_fit_models.R)
# - teste = h semanas a partir desta data
# - nos ultimos 10 anos (2017-2026), abril a junho (2o trimestre) foi o
#   trimestre de maior incidencia media em natal (ver functions/estudo_trimestres.R)
# - 2026-04-05 e o inicio da SE 14/2026; com h = 12, o teste vai ate a SE 25
#   (semana iniciada em 2026-06-21)
# - semanas posteriores ao teste sao descartadas

inicio_teste <- as.Date("2026-04-05")

# leitura dos dados

dengue <-
  read_csv(file = "data/dengue.csv") |>
  filter(data < inicio_teste + 7 * h)

# visualizar dados faltantes (nao ha)

vis_miss(dengue)


###########
### eda ###
###########

# ATENCAO: casos significa casos a cada 100.000 habitantes

ggplot(dengue, aes(x = data, y = casos)) + 
  geom_line() + 
  scale_x_date(minor_breaks = "1 year") + 
  labs(x = "Data", y = "Casos Estimados")

# correlacoes entre casos e lagged variables

vars_clima <- grep("temp|umid", names(dengue), value = TRUE)

# proporcao treino/teste

proportion <- (nrow(dengue) - h) / nrow(dengue)

data_split <- initial_time_split(dengue, prop = proportion)

dengue_treino <- training(data_split)

dengue_teste <- testing(data_split)

# correlacoes calculadas somente no periodo de treino

lags <- 0:lag_order

cor_um <- function(dados, var, k) {
  x <- lag(dados[[var]], k) # clima defasado k períodos
  y <- dados$casos
  ok <- complete.cases(x, y)
  if (sum(ok) < 10) return(tibble(r = NA_real_, p = NA_real_, n = sum(ok)))
  tst <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
  tibble(r = unname(tst$estimate), p = tst$p.value, n = sum(ok))
}

cors <- expand_grid(variavel = vars_clima, lag = lags) |>
  mutate(res = map2(variavel, lag, ~ cor_um(dengue_treino, .x, .y))) |>
  unnest(res) |>
  mutate(
    variavel = factor(variavel, levels = rev(vars_clima)),
    p_adj    = p.adjust(p, method = "BH"),
    signif   = !is.na(p_adj) & p_adj < 0.05,
    rotulo   = ifelse(is.na(r), "", sprintf("%.2f%s", r, ifelse(signif, "*", "")))
  )

# resumo dos dados

tabela <- cors |>
  select(variavel, lag, r) |>
  mutate(lag = paste0("lag", lag)) |>
  pivot_wider(names_from = lag, values_from = r) |>
  arrange(desc(variavel))

tabela

g1 <- 
  ggplot(cors, aes(x = factor(lag), y = variavel, fill = r)) +
  geom_tile(color = "white", linewidth = 0.4) +
  #geom_text(aes(label = rotulo), size = 3) +
  labs(
    title = "Correlação entre casos e variáveis climáticas defasadas",
    subtitle = "Somente período de treino",
    x = "Lag", y = NULL,
    fill = "Correlação"
  ) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank()) + 
  scale_fill_viridis_c()

g2 <- 
  ggplot(cors, aes(x = factor(lag), y = variavel, fill = abs(r))) +
  geom_tile(color = "white", linewidth = 0.4) +
  #geom_text(aes(label = rotulo), size = 3) +
  labs(
    title = "Correlação absoluta entre casos e variáveis climáticas defasadas",
    subtitle = "Somente período de treino",
    x = "Lag", y = NULL,
    fill = "|Correlação|"
  ) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank()) + 
  scale_fill_viridis_c()

g1 + g2

# melhor lag por variável (maior |r|)

melhores <- cors |>
  group_by(variavel) |>
  slice_max(abs(r), n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(variavel, lag, r, p_adj) |>
  arrange(desc(abs(r)))

melhores


###############################
### engenharia de variaveis ###
###############################

# variaveis atrasadas

# a dengue é uma doença infecciosa causada por um vírus transmitido ao homem
# principalmente pela picada do mosquito
# aedes aegypti, originário da africa e seu ciclo
# apresenta quatro fases: ovo, larva, pupa e adulto.

# https://www.gov.br/saude/pt-br/centrais-de-conteudo/publicacoes/cartilhas/2024/agentes-de-combate-as-endemias-e-comunitarios-de-saude-no-enfrentamento-as-arboviroses

# o tempo necessário para o vírus se reproduzir no organismo do mosquito é de 8 a
# 14 dias. Após isso, ele começa a transmitir o vírus causador da doença. Esse mesmo
# mosquito, ao picar um ser humano sadio, transmite o vírus para o sangue dessa pessoa.
# dentro de um tempo, que varia de 4 a 10 dias, a doença começa a se manifestar. a
# partir daí o ciclo pode voltar a se repetir, caso essa segunda pessoa seja picada por
# outro aedes aegypti.

vars_lag <- c("casos", vars_clima) # variaveis para criar lags

# criar variaveis atrasadas

lags_df <- lapply(vars_lag, function(v) {
  out <- sapply(0:lag_order, function(k) dplyr::lag(dengue[[v]], k))
  colnames(out) <- paste0(v, "_lag_", str_pad(0:(lag_order), 2, pad = "0"))
  as.data.frame(out)
}) |> bind_cols()

# selecao de lags para reduzir o numero de features
# - casos: lags 01 a 04, 08 e 12
# - clima: lag 00 (usado nas variaveis derivadas) + melhor lag do treino

lags_casos <- paste0("casos_lag_", c("00", "01", "02", "03", "04", "08", "12"))

lags_clima <- 
  melhores |> 
  mutate(coluna = paste0(as.character(variavel), "_lag_", str_pad(lag, 2, pad = "0"))) |> 
  pull(coluna)

lags_clima <- unique(c(paste0(vars_clima, "_lag_00"), lags_clima))

dengue_lags <- 
  bind_cols(dengue |> select(data, SE), lags_df |> select(all_of(c(lags_casos, lags_clima)))) |> 
  rename(casos = casos_lag_00) |> 
  slice(-seq_len(lag_order)) # remove as primeiras k linhas (lags incompletos)

# atualizar nomes de vars_clima

vars_clima <- paste0(vars_clima, "_lag_", str_pad(0, 2, pad = "0"))

# climatologia por semana do ano, calculada somente no treino
# SE costuma vir no formato AAAASS (ex.: 201507); SE %% 100 extrai a semana do ano
# Se SE ja for 1-53, a operacao nao muda nada.

dengue_lags <- 
  dengue_lags |> 
  mutate(semana_ano = SE %% 100)

climatologia <- 
  dengue_lags |> 
  filter(data %in% dengue_treino$data) |> 
  group_by(semana_ano) |> 
  summarise(across(all_of(vars_clima), ~ mean(.x, na.rm = TRUE), .names = "clim_{.col}"))

# limiar de epidemia: percentil 90 dos casos semanais antes da data de corte

limiar_epidemia <- quantile(dengue_lags$casos[dengue_lags$data %in% dengue_treino$data], 0.9, na.rm = TRUE)

limiar_epidemia

# numero de semanas desde a ultima vez que o evento ocorreu
# (NA ate a primeira ocorrencia; o LightGBM lida com NA)

semanas_desde <- function(evento) {
  contador <- rep(NA_real_, length(evento))
  ultimo <- NA_real_
  for (j in seq_along(evento)) {
    if (isTRUE(evento[j])) ultimo <- j
    contador[j] <- j - ultimo
  }
  contador
}

vis_miss(dengue_lags)

dengue_final <- 
  dengue_lags |> 
  # feature engineering para data
  mutate(
    #  ano = year(data),  
    #  semestre = factor(semester(data)),  
    #  trimestre = factor(quarter(data)), 
    mes = month(data),
    #  dia_do_ano = factor(yday(data)), 
    semana = week(data),
    #  indice = row_number()
  ) |> 
  # taxa de crescimento
  # OBS: usa casos do proprio t. isso so e legitimo porque o modelo preve t + i (i >= 1)
  mutate(taxa_crescimento = log1p(casos) - log1p(casos_lag_01),
         aceleracao_taxa_crescimento = taxa_crescimento - lag(taxa_crescimento, 1)) |> 
  # medias moveis de casos (mesma observacao acima)
  mutate(casos_mm_02 = rollapply(casos, width = 02, FUN = mean, partial = TRUE, align = "right"),
         casos_mm_04 = rollapply(casos, width = 04, FUN = mean, partial = TRUE, align = "right"),
         casos_mm_08 = rollapply(casos, width = 08, FUN = mean, partial = TRUE, align = "right"),
         casos_mm_12 = rollapply(casos, width = 12, FUN = mean, partial = TRUE, align = "right"),
         casos_mm_52 = rollapply(casos, width = 52, FUN = mean, partial = TRUE, align = "right")
  ) |>
  # proxies de imunidade / suscetiveis
  # depois de um ano muito epidemico, o seguinte tende a ser menor
  mutate(casos_acum_104 = rollapply(casos, width = 104, FUN = sum, partial = TRUE, align = "right"),
         casos_max_52 = rollapply(casos, width = 52, FUN = max, partial = TRUE, align = "right"),
         casos_max_ano_anterior = lag(casos_max_52, 52),
         razao_ano_atual_anterior = log1p(casos_mm_52) - log1p(lag(casos_mm_52, 52)),
         semanas_desde_epidemia = semanas_desde(casos > limiar_epidemia)
  ) |>
  # clima derivado: amplitude termica
  mutate(amplitude_termica = tempmax_lag_00 - tempmin_lag_00) |> 
  # anomalias - desvio de cada variável em relação à climatologia (treino) da mesma semana do ano
  left_join(climatologia, by = "semana_ano") |> 
  mutate(across(all_of(vars_clima),
                ~ .x - get(paste0("clim_", cur_column())),
                .names = "anom_{.col}")) |> 
  select(-starts_with("clim_")) |> 
  # seno/cosseno das semanas epidemiologicas e dos meses
  mutate(seno_semana = sin(2*pi*semana/52),
         cosseno_semana = cos(2*pi*semana/52),
         seno_mes = sin(2*pi*mes/12),
         cosseno_mes = cos(2*pi*mes/12)) |> 
  # remover variaveis que nao importam mais
  select(-semana, -semana_ano, -SE, -mes)

ncol(dengue_final) - 2 # numero de preditores (sem data e casos)

vis_miss(dengue_final)

write_csv(dengue_final, file = "data/dengue_preparado.csv")

