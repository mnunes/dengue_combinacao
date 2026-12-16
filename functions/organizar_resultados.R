############################
### organizar_resultados ###
############################

# tabela de comparacao dos modelos: uma linha por metodo e uma coluna por
# metrica e conjunto (ex.: rmse_train, rmse_test)
#
# `fits`: lista de saidas das funcoes *_dengue() e de combinar_dengue(); usa
# o elemento $metrics de cada uma, com colunas no formato metrica_metodo_split

organizar_resultados <- function(fits) {
  
  map(fits, "metrics") |>
    bind_cols() |>
    pivot_longer(everything(),
                 names_to      = c("metrica", "metodo", "split"),
                 names_pattern = "^([^_]+)_(.+)_(train|test)$") |>
    pivot_wider(names_from = c(metrica, split), values_from = value)
}
