# estudo historico: trimestre de maior incidencia de dengue em Natal
#
# - janelas de 3 meses consecutivos (jan-mar, fev-abr, ..., dez-fev)
# - periodo: ultimos 10 anos de dados (2017 a 2026; 2026 ate a SE 46)
# - verificacao sem o ano de teste: 2016 a 2025
# - saidas: tabela por janela, janela de maior incidencia em cada ano e
#   grafico da incidencia media semanal por mes
#
# o resultado define `inicio_teste` em 03_eda.R e 04_fit_models.R
#
# autor: Marcus Nunes
# site:  https://marcusnunes.me

library(tidyverse)

meses <- c("jan", "fev", "mar", "abr", "mai", "jun",
           "jul", "ago", "set", "out", "nov", "dez")

dengue <-
  read_csv("data/dengue.csv", show_col_types = FALSE) |>
  mutate(ano = year(data), mes = month(data))

anos <- 2017:2026

dengue_10 <- dengue |> filter(ano %in% anos)

# janelas de 3 meses: inicio em cada mes, com volta ao inicio do ano

janelas <- map(1:12, \(m) ((m - 1):(m + 1)) %% 12 + 1)
names(janelas) <- map_chr(janelas, \(x) paste(meses[x[1]], meses[x[3]], sep = "-"))

# incidencia media semanal e proporcao dos casos por janela (10 anos)

tabela_janelas <-
  imap(janelas, \(ms, nome) tibble(
    janela = nome,
    media  = mean(dengue_10$casos[dengue_10$mes %in% ms]),
    pct    = 100 * sum(dengue_10$casos[dengue_10$mes %in% ms]) / sum(dengue_10$casos)
  )) |>
  list_rbind() |>
  arrange(desc(media))

tabela_janelas

# janela de maior incidencia em cada ano

por_ano <-
  map(anos, function(a) {
    x <- dengue_10 |> filter(ano == a)
    soma <- map_dbl(1:10, \(s) sum(x$casos[x$mes %in% s:(s + 2)]))
    pico <- x |> slice_max(casos, n = 1, with_ties = FALSE)
    tibble(ano         = a,
           janela_max  = paste(meses[which.max(soma)], meses[which.max(soma) + 2], sep = "-"),
           semana_pico = pico$data,
           pico        = pico$casos,
           pct_abr_jun = 100 * sum(x$casos[x$mes %in% 4:6]) / sum(x$casos))
  }) |>
  list_rbind()

por_ano

count(por_ano, janela_max, sort = TRUE)

# incidencia media semanal por mes (10 anos)

g_mes <-
  dengue_10 |>
  group_by(mes) |>
  summarise(media = mean(casos),
            q1    = quantile(casos, 0.25),
            q3    = quantile(casos, 0.75)) |>
  mutate(abr_jun = mes %in% 4:6) |>
  ggplot(aes(x = factor(mes, labels = meses), y = media, fill = abr_jun)) +
  geom_col() +
  geom_errorbar(aes(ymin = q1, ymax = q3), width = 0.3) +
  scale_fill_manual(values = c("grey70", "grey30"), guide = "none") +
  labs(x = "Mês", y = "Incidência semanal média (casos por 100 mil)") +
  theme_minimal()

g_mes
