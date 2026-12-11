# Executa em lote a grade solicitada na reuniao (03/12/2026) para os Modelos 1 e 2:
#   - 50 respondentes
#   - 5, 10 e 15 itens
#   - 3 e 4 tempos
#   - Modelos: m1 (global positivo), m2 normal (sem hierarquia), m2 hierarquica
#
# Gera uma tabela consolidada em output/resumo_grade_m1_m2.csv para levar a reuniao.
# Uso no RStudio: source("scripts/06_rodar_grade.R")
# Uso no terminal: Rscript scripts/06_rodar_grade.R

source("R/funcoes.R")

grade <- expand.grid(
  espec    = c("m1", "m2_normal", "m2_hierarquica"),
  n_itens  = c(5L, 10L, 15L),
  n_tempos = c(3L, 4L),
  stringsAsFactors = FALSE
)
grade$n_ind <- 50L
grade$seed  <- 15L

rodar_script_isolado <- function(arquivo) {
  env <- new.env(parent = globalenv())
  sys.source(arquivo, envir = env)
  invisible(env)
}

resumos <- list()

for (k in seq_len(nrow(grade))) {
  row <- grade[k, ]
  modelo      <- if (row$espec == "m1") "m1" else "m2"
  prior_delta <- if (row$espec == "m1") "global" else sub("^m2_", "", row$espec)

  Sys.setenv(
    MODELO       = modelo,
    PRIOR_DELTA  = prior_delta,
    N_IND        = as.character(row$n_ind),
    N_ITENS      = as.character(row$n_itens),
    N_TEMPOS     = as.character(row$n_tempos),
    SEED         = as.character(row$seed),
    SOBRESCREVER = "1"
  )

  message(sprintf("\n================ [%d/%d] %s | N=%d | J=%d | T=%d ================",
                  k, nrow(grade), row$espec, row$n_ind, row$n_itens, row$n_tempos))

  status <- tryCatch({
    rodar_script_isolado("scripts/01_simulacao.R")
    rodar_script_isolado("scripts/02_recuperacao_mirt.R")
    rodar_script_isolado("scripts/03_recuperacao_stan.R")
    rodar_script_isolado("scripts/04_diagnosticos.R")
    "ok"
  }, error = function(e) {
    warning(sprintf("Falha no cenario %s (J=%d, T=%d): %s",
                    row$espec, row$n_itens, row$n_tempos, conditionMessage(e)))
    paste("erro:", conditionMessage(e))
  })

  env_cfg <- rodar_script_isolado("R/config.R")
  pasta   <- pasta_simulacao(env_cfg$config)

  if (identical(status, "ok")) {
    conv <- read.csv2(file.path(pasta, "convergencia_geral.csv"))
    rec  <- read.csv2(file.path(pasta, "resultado_stan.csv"))
    mirt <- readRDS(file.path(pasta, "mirt_est.rds"))

    cor_t0   <- rec$correlacao[rec$parametro == "theta_t0"]
    cor_t1   <- rec$correlacao[rec$parametro == "theta_t1"]
    cor_t2   <- rec$correlacao[rec$parametro == "theta_t2"]
    cor_t3   <- if (any(rec$parametro == "theta_t3")) rec$correlacao[rec$parametro == "theta_t3"] else NA_real_
    cor_phi  <- rec$correlacao[rec$parametro == "phi_ia"]
    cor_dhm  <- if (any(rec$parametro == "d_hm_ia")) rec$correlacao[rec$parametro == "d_hm_ia"] else NA_real_

    resumos[[k]] <- data.frame(
      cenario          = basename(pasta),
      modelo           = modelo,
      prior_delta      = prior_delta,
      N                = row$n_ind,
      J                = row$n_itens,
      T                = row$n_tempos,
      mirt_convergiu   = mirt$convergiu,
      rhat_max         = round(conv$rhat_max, 4),
      ess_bulk_min     = round(conv$ess_bulk_min, 0),
      ess_bulk_mediana = round(conv$ess_bulk_mediana, 0),
      pct_ess_lt_50pct = round(conv$pct_ess_lt_50pct, 1),
      divergencias     = conv$divergencias,
      cor_theta_t0     = round(cor_t0, 3),
      cor_theta_t1     = round(cor_t1, 3),
      cor_theta_t2     = round(cor_t2, 3),
      cor_theta_t3     = round(cor_t3, 3),
      cor_phi_ia       = round(cor_phi, 3),
      cor_d_hm_ia      = round(cor_dhm, 3),
      tempo_seg        = conv$tempo_seg,
      status           = status
    )
  } else {
    resumos[[k]] <- data.frame(
      cenario          = basename(pasta),
      modelo           = modelo,
      prior_delta      = prior_delta,
      N                = row$n_ind,
      J                = row$n_itens,
      T                = row$n_tempos,
      mirt_convergiu   = NA,
      rhat_max         = NA_real_,
      ess_bulk_min     = NA_real_,
      ess_bulk_mediana = NA_real_,
      pct_ess_lt_50pct = NA_real_,
      divergencias     = NA_integer_,
      cor_theta_t0     = NA_real_,
      cor_theta_t1     = NA_real_,
      cor_theta_t2     = NA_real_,
      cor_theta_t3     = NA_real_,
      cor_phi_ia       = NA_real_,
      cor_d_hm_ia      = NA_real_,
      tempo_seg        = NA_real_,
      status           = status
    )
  }
}

tab_final <- do.call(rbind, resumos)
dir.create("output", showWarnings = FALSE)
write.csv2(tab_final, "output/resumo_grade_m1_m2.csv", row.names = FALSE, na = "")
message("\nResumo consolidado salvo em output/resumo_grade_m1_m2.csv:")
print(tab_final[, c("cenario", "rhat_max", "ess_bulk_min", "divergencias", "cor_theta_t0", "cor_theta_t1", "cor_phi_ia", "status")])

# Gera automaticamente o relatorio consolidado 100% PDF de todos os cenarios
if (file.exists("scripts/07_gerar_relatorio.R")) {
  message("\nGerando relatorio consolidado 100% PDF...")
  tryCatch(
    rodar_script_isolado("scripts/07_gerar_relatorio.R"),
    error = function(e) warning("Nao foi possivel gerar o relatorio automatico: ", conditionMessage(e))
  )
}
