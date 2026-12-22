# Executa em lote a grade solicitada na reuniao (03/12/2026):
#   - 50 respondentes
#   - 5, 10 e 15 itens
#   - 3 e 4 tempos
#   - Modelos (padrao): m1 (global positivo), m2 normal (sem hierarquia), m2 hierarquica
#
# Gera uma tabela consolidada em output/resumo_grade_m1_m2.csv para levar a reuniao.
# Uso no RStudio: source("scripts/06_rodar_grade.R")
# Uso no terminal: Rscript scripts/06_rodar_grade.R
#
# Para a grade do Modelo 3 (gera output/resumo_grade_m3.csv e o PDF *_m3.pdf):
#   Sys.setenv(GRADE = "m3_normal,m3_hierarquica,m3_sigma_t"); source("scripts/06_rodar_grade.R")
#
# Para os dados do Modelo 4, ajustados pelos Modelos 1, 2 e 3 (gera output/resumo_grade_m4.csv):
#   Sys.setenv(DADOS = "m4"); source("scripts/06_rodar_grade.R")
#
# Para aproveitar os cenarios que ja estao prontos em output/ e rodar so os que faltam:
#   Sys.setenv(REAPROVEITAR = "1")

source("R/funcoes.R")

grade <- expand.grid(
  espec    = especs_grade(),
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
  modelo      <- sub("_.*$", "", row$espec)             # "m2_normal" -> "m2"
  prior_delta <- if (modelo == "m1") "global" else sub("^m[0-9]+_", "", row$espec)

  Sys.setenv(
    MODELO       = modelo,
    PRIOR_DELTA  = prior_delta,
    N_IND        = as.character(row$n_ind),
    N_ITENS      = as.character(row$n_itens),
    N_TEMPOS     = as.character(row$n_tempos),
    SEED         = as.character(row$seed),
    SOBRESCREVER = "1"
  )

  env_cfg <- rodar_script_isolado("R/config.R")
  pasta   <- pasta_simulacao(env_cfg$config)
  # Pronto = tem o ajuste do Stan e a tabela final dos diagnosticos (etapas 03 e 04)
  pronto  <- identical(Sys.getenv("REAPROVEITAR"), "1") &&
    all(file.exists(file.path(pasta, c("fit_stan.rds", "resultado_stan.csv", "individuos_criticos.csv"))))

  message(sprintf("\n================ [%d/%d] %s | N=%d | J=%d | T=%d%s ================",
                  k, nrow(grade), row$espec, row$n_ind, row$n_itens, row$n_tempos,
                  if (pronto) " | ja pronto" else ""))

  status <- if (pronto) "ok" else tryCatch({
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

  if (identical(status, "ok")) {
    conv <- read.csv2(file.path(pasta, "convergencia_geral.csv"))
    rec  <- read.csv2(file.path(pasta, "resultado_stan.csv"))
    mirt <- readRDS(file.path(pasta, "mirt_est.rds"))

    cor_t0   <- rec$correlacao[rec$parametro == "theta_t0"]
    cor_t1   <- rec$correlacao[rec$parametro == "theta_t1"]
    cor_t2   <- rec$correlacao[rec$parametro == "theta_t2"]
    cor_t3   <- if (any(rec$parametro == "theta_t3")) rec$correlacao[rec$parametro == "theta_t3"] else NA_real_
    cor_phi  <- if (any(rec$parametro == "phi_ia")) rec$correlacao[rec$parametro == "phi_ia"] else NA_real_
    # No m3 ha uma linha por tempo (d_hm_ia_t1, d_hm_ia_t2, ...): usa a media das correlacoes
    linhas_d <- grepl("^d_hm_ia", rec$parametro)
    cor_dhm  <- if (any(linhas_d)) mean(rec$correlacao[linhas_d]) else NA_real_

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

tab_final  <- do.call(rbind, resumos)
arq_resumo <- sprintf("output/resumo_grade_%s.csv", sufixo_grade())
dir.create("output", showWarnings = FALSE)
write.csv2(tab_final, arq_resumo, row.names = FALSE, na = "")
message("\nResumo consolidado salvo em ", arq_resumo, ":")
print(tab_final[, c("cenario", "rhat_max", "ess_bulk_min", "divergencias", "cor_theta_t0", "cor_theta_t1", "cor_phi_ia", "status")])

# Gera automaticamente o relatorio em PDF de todos os cenarios (um script por grade)
relatorio <- switch(sufixo_grade(), m1_m2 = "scripts/07_gerar_relatorio.R", m3 = "scripts/08_relatorio_m3.R")
if (!is.null(relatorio)) {
  message("\nGerando o relatorio em PDF...")
  tryCatch(
    rodar_script_isolado(relatorio),
    error = function(e) warning("Nao foi possivel gerar o relatorio automatico: ", conditionMessage(e))
  )
}
