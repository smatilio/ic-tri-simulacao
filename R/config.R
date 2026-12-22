# Parametros da simulacao (modelos modulares - reuniao 03/12/2026)
#
# Escolha o modelo, a prior de delta (para m2 e m3) e o tamanho da grade:
#   - modelo:      "m1" (base homogeneo positivo), "m2" (delta individual em R)
#                  ou "m3" (delta livre por pessoa e por tempo, sem phi)
#   - prior_delta: "normal" (N(0,1), sem hierarquia), "hierarquica" (N(mu, sigma))
#                  ou "sigma_t" (so no m3: N(mu_t, sigma_t), um sigma por tempo)
#                  [ignorado em m1, onde delta_hm e escalar positivo]
#   - dados:       modelo que gera os dados. Por padrao, o mesmo que vai ser ajustado.
#                  Com "m4", o efeito da IA depende do grupo de theta_0. O m4 so gera
#                  dados (nao tem .stan proprio): quem ajusta e o m1, o m2 ou o m3
#   - n_ind:       50 (padrao da reuniao)
#   - n_itens:     5, 10 ou 15
#   - n_tempos:    3 (t = 0, 1, 2) ou 4 (t = 0, 1, 2, 3)
#
# Tambem e possivel sobrescrever via variaveis de ambiente (usado no 06_rodar_grade.R):
#   MODELO, PRIOR_DELTA, DADOS, N_IND, N_ITENS, N_TEMPOS, SEED, ITER_WARMUP, ITER_SAMPLING

env_chr <- function(nome, padrao) {
  v <- Sys.getenv(nome, unset = "")
  if (nzchar(v)) v else padrao
}
env_int <- function(nome, padrao) as.integer(env_chr(nome, as.character(padrao)))

modelo      <- env_chr("MODELO", "m1")
prior_delta <- env_chr("PRIOR_DELTA", if (modelo == "m1") "global" else "normal")

arquivo_stan_para <- function(modelo, prior_delta) {
  if (modelo == "m1") return("stan/m1_base.stan")
  if (modelo == "m2" && prior_delta == "normal")      return("stan/m2_normal.stan")
  if (modelo == "m2" && prior_delta == "hierarquica") return("stan/m2_hierarquico.stan")
  if (modelo == "m3" && prior_delta == "normal")      return("stan/m3_normal.stan")
  if (modelo == "m3" && prior_delta == "hierarquica") return("stan/m3_hierarquico.stan")
  if (modelo == "m3" && prior_delta == "sigma_t")     return("stan/m3_sigma_t.stan")
  stop("Combinacao invalida: modelo = '", modelo, "', prior_delta = '", prior_delta, "'.")
}

config <- list(
  seed        = env_int("SEED", 15L),
  modelo      = modelo,
  prior_delta = prior_delta,
  dados       = env_chr("DADOS", modelo),

  # Grade da reuniao: 50 respondentes x (5, 10, 15 itens) x (3 ou 4 tempos)
  n_ind    = env_int("N_IND", 50L),
  n_itens  = env_int("N_ITENS", 10L),
  n_tempos = env_int("N_TEMPOS", 3L),
  p_uso    = 0.9,    # proporcao de individuos que usam a IA

  # Parametros verdadeiros da geracao de dados
  delta_hm    = 0.5, # usado em m1 (ganho inicial homogeneo positivo)
  mu_delta    = 0.5, # usado em m2 (media populacional de delta_i^{hm})
  mu_delta_t  = c(0.5, 0.25, 0.15), # usado em m3 (media de delta_{i,t}^{hm} em t = 1, 2, 3)
  sigma_delta = 0.5, # usado em m2 e m3 (desvio padrao populacional do efeito da IA)
  # Usados em m4: um valor por grupo de theta_0 (abaixo de -1, entre -1 e 1, acima de 1)
  cortes_theta      = c(-1, 1),
  mu_delta_grupo    = rbind(c(0.80, 0.40, 0.24), # media do efeito da IA em t = 1, 2, 3
                            c(0.50, 0.25, 0.15), # grupo do meio = mu_delta_t do m3
                            c(0.20, 0.10, 0.06)),
  sigma_delta_grupo = c(0.6, 0.5, 0.4),          # desvio padrao do efeito da IA
  delta_h     = 0.1, # efeito humano comum por passo de tempo (acumulado: t * delta_h)
  phi_alpha   = 2,   # prior e geracao de phi ~ Beta(phi_alpha, phi_beta) em (0, 1)
  phi_beta    = 2,

  # Como passar a e b fixos para o Stan:
  # "mirt" (padrao pedido pelo prof: estimados no t=0) ou "verdadeiro" (diagnostico)
  itens_fixos = env_chr("ITENS_FIXOS", "mirt"),

  # Sufixo opcional no nome da pasta de saida
  rotulo = env_chr("ROTULO", ""),

  # Relatorio 100% PDF: sempre salva no mesmo caminho (substitui o anterior)
  relatorio = list(
    arquivo      = env_chr("RELATORIO_PDF", "output/relatorio_simulacoes.pdf"),
    modo         = env_chr("MODO_RELATORIO", "completo"), # "completo" (todos) ou "executivo"
    incluir_acf  = identical(env_chr("INCLUIR_ACF", "0"), "1")
  ),

  # Stan
  stan = list(
    modelo            = arquivo_stan_para(modelo, prior_delta),
    chains            = 4L,
    iter_warmup       = env_int("ITER_WARMUP", 1000L),
    iter_sampling     = env_int("ITER_SAMPLING", 1000L),
    adapt_delta       = 0.90,
    threads_per_chain = 1L,
    usar_init_mirt    = TRUE,
    salvar_fit        = TRUE
  )
)
