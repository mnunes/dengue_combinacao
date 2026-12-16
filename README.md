# Dengue Combinação

## Introdução

Código e dados utilizados para previsão semanal da incidência de dengue em Natal/RN com modelos estatísticos e de aprendizado de máquina. Há modelos estatísticos, de aprendizado de máquina e sua combinação.

- **Dados:** casos estimados (por 100 mil habitantes) e clima semanal do [InfoDengue](https://info.dengue.mat.br/services/api), de 2010 a 2026.
- **Modelos:** ARIMA, ETS, GAM com DLNM, LightGBM e LSTM.
- **Combinação:** média aritmética das previsões pontuais e dos limites dos intervalos de predição.

## Reprodução

Abra `dengue_combinacao.Rproj` no RStudio e rode os scripts na ordem:

```r
source("01_setup.R")       # instala os pacotes que faltam
source("02_download.R")    # baixa e limpa os dados para gerar o arquivo dengue.csv
source("03_eda.R")         # análise exploratória e variáveis -> data/dengue_preparado.csv
source("04_fit_models.R")  # ajusta os modelos, combina e compara-os
```

A pasta `data` contém dos dados usados na análise já baixados e a pasta `funcoes` contém funções auxiliares para a análise.

O pacote `torch` precisa que `torch::install_torch()` seja rodado na primeira execução.

## Estrutura

### Scripts principais

| Arquivo | Descrição |
|---|---|
| `01_setup.R` | Instala os pacotes do CRAN que ainda não estão instalados. |
| `02_download.R` | Baixa a série de dengue de Natal pela API do InfoDengue, imputa o clima faltante (interpolação linear e filtro de Kalman), converte os casos para incidência por 100 mil habitantes e salva `data/dengue.csv`. |
| `03_eda.R` | Análise exploratória: correlações defasadas entre clima e casos e engenharia de variáveis (lags, médias móveis, taxa de crescimento, anomalias climáticas, termos sazonais). Salva `data/dengue_preparado.csv`. |
| `04_fit_models.R` | Separa treino e teste (últimas 12 semanas), ajusta os cinco modelos, combina as previsões, gera os gráficos e a tabela de comparação. |


## Autor

Marcus Nunes. Site: [marcusnunes.me](https://marcusnunes.me)
