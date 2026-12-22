# Etapa 1: gera os dados simulados conforme R/config.R (m1, m2, m3 ou m4)
source("R/config.R")
source("R/funcoes.R")
source("R/simuladores.R")

pasta <- pasta_simulacao(config)
sobrescrever <- identical(Sys.getenv("SOBRESCREVER", "0"), "1")
if (dir.exists(pasta) && !sobrescrever) {
  stop("A simulacao '", basename(pasta),
       "' ja existe. Mude algum valor no config.R, apague a pasta ou use SOBRESCREVER=1.")
}

message(sprintf(
  "Simulando dados do '%s' para ajustar o '%s' (prior_delta = '%s'): N = %d, J = %d, T = %d",
  config$dados, config$modelo, config$prior_delta, config$n_ind, config$n_itens, config$n_tempos
))

sim   <- simular_cenario(config)
verd  <- sim$verdadeiros
dados <- sim$dados

# Conferencias basicas
stopifnot(
  identical(dim(dados$X), c(config$n_tempos, config$n_ind, config$n_itens)),
  dados$N_ia == sum(verd$it == 1L),
  dados$N_ia >= 1L
)

prop_acertos <- vapply(seq_len(dados$T), function(t) mean(dados$X[t, , ]), numeric(1))
names(prop_acertos) <- paste0("t", seq_len(dados$T) - 1L)
message(sprintf("Usuarios de IA: %d/%d (%.1f%%)", dados$N_ia, dados$N, 100 * mean(verd$it)))
message("Proporcao media de acertos por tempo: ",
        paste(sprintf("%s=%.3f", names(prop_acertos), prop_acertos), collapse = " | "))
message(sprintf("Correlacao escore bruto x theta_0: %.3f",
                cor(rowMeans(dados$X[1, , , drop = TRUE]), verd$theta_0)))

for (t in 2:dados$T) {
  ganhos <- tapply(verd$theta[, t] - verd$theta[, 1], verd$it, mean)
  message(sprintf("Ganho medio em t=%d (por grupo I): %s",
                  t - 1L, paste(sprintf("I=%s: %.3f", names(ganhos), ganhos), collapse = ", ")))
}

# Salvando
dir.create(pasta, recursive = TRUE, showWarnings = FALSE)
saveRDS(sim, file.path(pasta, "simulacao.rds"))
write.csv2(dados_em_tabela(sim), file.path(pasta, "dados_simulados.csv"), row.names = FALSE)
salvar_info(config, pasta)
