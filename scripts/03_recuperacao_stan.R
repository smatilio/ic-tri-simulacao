# Etapa 3: ajusta o modelo Stan correspondente (com a e b fixos) e salva metricas
library(cmdstanr)
source("R/config.R")
source("R/funcoes.R")

pasta <- pasta_simulacao(config)
sim   <- readRDS(file.path(pasta, "simulacao.rds"))
dados <- sim$dados
verd  <- sim$verdadeiros

# Define a_fixo e b_fixo (padrao: estimados pelo mirt na etapa 02)
theta0_mirt <- NULL
if (identical(config$itens_fixos, "mirt")) {
  arq_mirt <- file.path(pasta, "mirt_est.rds")
  if (!file.exists(arq_mirt)) {
    stop("Nao achei ", arq_mirt, ". Rode scripts/02_recuperacao_mirt.R antes.")
  }
  mirt_est    <- readRDS(arq_mirt)
  a_fixo      <- mirt_est$a_fixo
  b_fixo      <- mirt_est$b_fixo
  theta0_mirt <- mirt_est$theta_hat0
} else if (identical(config$itens_fixos, "verdadeiro")) {
  a_fixo <- verd$a
  b_fixo <- verd$b
} else {
  stop("config$itens_fixos invalido: use 'mirt' ou 'verdadeiro'.")
}

dados_stan <- c(dados, list(a_fixo = a_fixo, b_fixo = b_fixo))

n_threads <- threads_por_cadeia(config$stan$chains, config$stan$threads_per_chain)
message(sprintf(
  "Stan (%s): modelo = %s | N = %d (IA = %d), J = %d, T = %d | %d cadeias, %d threads/cadeia",
  basename(pasta), config$stan$modelo, dados$N, dados$N_ia, dados$J, dados$T,
  config$stan$chains, n_threads
))

mod <- compilar_modelo_stan(config$stan$modelo)

inits <- NULL
if (isTRUE(config$stan$usar_init_mirt)) {
  inits <- inits_para_modelo(
    modelo      = config$modelo,
    prior_delta = config$prior_delta,
    n_ind       = dados$N,
    n_ia        = dados$N_ia,
    theta0_mirt = theta0_mirt
  )
}

args_sample <- list(
  data              = dados_stan,
  chains            = config$stan$chains,
  parallel_chains   = config$stan$chains,
  threads_per_chain = n_threads,
  iter_warmup       = config$stan$iter_warmup,
  iter_sampling     = config$stan$iter_sampling,
  adapt_delta       = config$stan$adapt_delta,
  seed              = config$seed,
  refresh           = 200,
  sig_figs          = 6
)
if (!is.null(inits)) args_sample$init <- inits

t0 <- proc.time()
fit <- do.call(mod$sample, args_sample)
tempo_seg <- as.numeric((proc.time() - t0)["elapsed"])
message(sprintf("Tempo do sample(): %.1f s (%.2f min)", tempo_seg, tempo_seg / 60))

if (isTRUE(config$stan$salvar_fit)) {
  fit$save_object(file.path(pasta, "fit_stan.rds"))
}

# 1. Convergencia (R-hat de Gelman-Rubin e ESS)
conv <- resumo_convergencia(fit, config)
conv$geral$tempo_seg <- round(tempo_seg, 2)
print(conv$geral)
write.csv2(conv$geral, file.path(pasta, "convergencia_geral.csv"), row.names = FALSE)
write.csv2(conv$por_parametro, file.path(pasta, "convergencia_parametros.csv"), row.names = FALSE)

# 2. Recuperacao dos parametros globais
pars_glob <- parametros_globais(config)
res_glob  <- as.data.frame(fit$summary(pars_glob))
res_glob$verdadeiro <- verdadeiros_globais(verd, pars_glob)
res_glob$coberto_90 <- ifelse(
  is.na(res_glob$verdadeiro), NA,
  res_glob$verdadeiro >= res_glob$q5 & res_glob$verdadeiro <= res_glob$q95
)
print(res_glob[, c("variable", "verdadeiro", "mean", "sd", "q5", "q95", "rhat", "ess_bulk", "coberto_90")])
write.csv2(res_glob, file.path(pasta, "recuperacao_globais.csv"), row.names = FALSE)

# 3. Recuperacao de theta (por tempo), phi_ia e d_hm_ia (no m2)
res_theta <- extrair_resumo_theta(fit, verd)
linhas_rec <- lapply(sort(unique(res_theta$tempo)), function(tp) {
  sub <- res_theta[res_theta$tempo == tp, ]
  m   <- avaliar_recuperacao(sub$verdadeiro, sub$mean)
  data.frame(
    parametro  = sprintf("theta_t%d", tp),
    correlacao = m[["correlacao"]],
    vies       = m[["vies"]],
    RMSE       = m[["RMSE"]],
    cobertura  = cobertura(sub$verdadeiro, sub),
    rhat_max   = max(sub$rhat, na.rm = TRUE),
    ess_min    = min(sub$ess_bulk, na.rm = TRUE)
  )
})

idx_ia  <- verd$idx_ia
res_phi <- as.data.frame(fit$summary("phi_ia"))
m_phi   <- avaliar_recuperacao(verd$phi[idx_ia], res_phi$mean)
linhas_rec[[length(linhas_rec) + 1L]] <- data.frame(
  parametro  = "phi_ia",
  correlacao = m_phi[["correlacao"]],
  vies       = m_phi[["vies"]],
  RMSE       = m_phi[["RMSE"]],
  cobertura  = cobertura(verd$phi[idx_ia], res_phi),
  rhat_max   = max(res_phi$rhat, na.rm = TRUE),
  ess_min    = min(res_phi$ess_bulk, na.rm = TRUE)
)

if (config$modelo == "m2") {
  res_d <- as.data.frame(fit$summary("d_hm_ia"))
  m_d   <- avaliar_recuperacao(verd$delta_hm[idx_ia], res_d$mean)
  linhas_rec[[length(linhas_rec) + 1L]] <- data.frame(
    parametro  = "d_hm_ia",
    correlacao = m_d[["correlacao"]],
    vies       = m_d[["vies"]],
    RMSE       = m_d[["RMSE"]],
    cobertura  = cobertura(verd$delta_hm[idx_ia], res_d),
    rhat_max   = max(res_d$rhat, na.rm = TRUE),
    ess_min    = min(res_d$ess_bulk, na.rm = TRUE)
  )
}

resultado_stan <- do.call(rbind, linhas_rec)
print(resultado_stan, digits = 3, row.names = FALSE)
saveRDS(resultado_stan, file.path(pasta, "resultado_stan.rds"))
write.csv2(resultado_stan, file.path(pasta, "resultado_stan.csv"), row.names = FALSE)

# 4. Graficos de dispersao (theta estimado x real, e efeitos individuais)
salvar_dispersao_thetas(fit, verd, file.path(pasta, "dispersao_thetas.png"))
salvar_dispersao_efeitos(fit, verd, config, file.path(pasta, "dispersao_efeitos.png"))
