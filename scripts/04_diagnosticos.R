# Etapa 4: diagnosticos completos das cadeias (Gelman-Rubin R-hat, ESS, ACF, cadeias)
library(cmdstanr)
source("R/config.R")
source("R/funcoes.R")

pasta   <- pasta_simulacao(config)
arq_fit <- file.path(pasta, "fit_stan.rds")
if (!file.exists(arq_fit)) stop("Nao achei ", arq_fit, ". Rode scripts/03_recuperacao_stan.R antes.")

fit  <- readRDS(arq_fit)
verd <- readRDS(file.path(pasta, "simulacao.rds"))$verdadeiros
pars <- parametros_globais(config)

# 1. Tabela de autocorrelacao, R-hat, ESS e erro de Monte Carlo dos parametros globais
tab_acf <- tabela_autocorrelacao(fit, pars)
print(tab_acf)
options(scipen = 999)
write.csv2(tab_acf, file.path(pasta, "autocorrelacao_globais.csv"), row.names = FALSE, na = "")

# 2. Graficos dos parametros globais (lag plot, traceplot e ACF por cadeia)
salvar_lag_plot(fit, pars, file.path(pasta, "sorteio_seguinte_globais.png"))
salvar_traceplot_globais(fit, verd, pars, file.path(pasta, "traceplot_globais.png"))
salvar_acf_globais(fit, pars, file.path(pasta, "acf_globais.png"))

# 3. Distribuicao geral de R-hat e ESS de todos os parametros do modelo
conv <- resumo_convergencia(fit, config)
salvar_rhat_ess_hist(
  conv$por_parametro,
  n_draws_total = conv$geral$n_draws_total,
  arquivo       = file.path(pasta, "rhat_ess_hist.png")
)

# 4. Cadeias e ACF focados nos individuos com:
#    (1) Maior R-hat de Gelman-Rubin
#    (2) Maior divergencia |theta - theta_hat|
escolhidos <- escolher_thetas_diagnostico(fit, verd, k = 3L)
print(escolhidos[, c("criterio", "variable", "tempo", "verdadeiro", "mean", "erro_abs", "rhat", "ess_bulk")],
      digits = 3, row.names = FALSE)
write.csv2(
  escolhidos[, c("criterio", "variable", "i", "tempo", "usa_ia", "verdadeiro", "mean", "erro_abs", "rhat", "ess_bulk")],
  file.path(pasta, "individuos_criticos.csv"),
  row.names = FALSE
)

salvar_cadeias_selecionadas(fit, escolhidos, file.path(pasta, "cadeias_individuos_criticos.png"))
salvar_acf_selecionadas(fit, escolhidos, file.path(pasta, "acf_individuos_criticos.png"))

message("Diagnosticos salvos em: ", pasta)
