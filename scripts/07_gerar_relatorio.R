# Etapa 7: gera relatorio 100% PDF (vetorial, sem HTML) de todos os cenarios
#
# - Sempre salva no mesmo arquivo configurado em config$relatorio$arquivo
#   (padrao: output/relatorio_simulacoes.pdf), substituindo o anterior.
# - Usa apenas R nativo (grDevices::cairo_pdf/pdf + grid + gridExtra + ggplot2),
#   sem gerar HTML e sem depender de navegador ou LaTeX.
# - Modo "completo" (padrao): resumo + tabela dos 18 cenarios + parametros
#   globais + 1 pagina de graficos e metricas para CADA cenario.
# - Modo "executivo": tabelas consolidadas + paginas dos cenarios de destaque.
#
# Uso no RStudio:
#   source("scripts/07_gerar_relatorio.R")
#   Sys.setenv(MODO_RELATORIO = "executivo"); source("scripts/07_gerar_relatorio.R")

library(grid)
library(gridExtra)
library(ggplot2)
source("R/config.R")
source("R/funcoes.R")

# A grade vem de GRADE (ver 06_rodar_grade.R); o padrao sao os Modelos 1 e 2
sufixo     <- sufixo_grade()
arq_resumo <- sprintf("output/resumo_grade_%s.csv", sufixo)
if (!file.exists(arq_resumo)) {
  stop("Nao encontrei ", arq_resumo, ". Rode scripts/06_rodar_grade.R antes.")
}

tab <- read.csv2(arq_resumo, stringsAsFactors = FALSE)
if (nrow(tab) == 0L) stop("O arquivo ", arq_resumo, " esta vazio.")

arq_pdf        <- config$relatorio$arquivo
# O PDF dos Modelos 1 e 2 mantem o nome padrao; outras grades ganham o sufixo (ex.: _m3)
if (!nzchar(Sys.getenv("RELATORIO_PDF")) && sufixo != "m1_m2") {
  arq_pdf <- sub("\\.pdf$", sprintf("_%s.pdf", sufixo), arq_pdf)
}
modo_relatorio <- tolower(config$relatorio$modo)
incluir_acf    <- isTRUE(config$relatorio$incluir_acf)
if (!modo_relatorio %in% c("completo", "executivo")) {
  stop("config$relatorio$modo invalido: use 'completo' ou 'executivo'.")
}

# Utilitarios de formatacao --------------------------------------------------

fmt_num <- function(x, dig = 3, na_txt = "-") {
  vapply(x, function(v) {
    if (is.na(v) || !is.finite(v)) return(na_txt)
    formatC(v, format = "f", digits = dig, decimal.mark = ",")
  }, character(1))
}

fmt_int <- function(x, na_txt = "-") {
  vapply(x, function(v) {
    if (is.na(v) || !is.finite(v)) return(na_txt)
    formatC(round(v), format = "f", digits = 0, big.mark = ".", decimal.mark = ",")
  }, character(1))
}

nome_modelo_legivel <- function(modelo, prior_delta) {
  mapply(function(m, p) {
    if (m == "m1") return("M1 (Base)")
    if (m == "m2" && p == "normal") return("M2 Normal")
    if (m == "m2" && p == "hierarquica") return("M2 Hierarquico")
    if (m == "m3" && p == "normal") return("M3 Normal")
    if (m == "m3" && p == "hierarquica") return("M3 Hierarquico")
    paste(m, p)
  }, modelo, prior_delta, USE.NAMES = FALSE)
}

tab$modelo_label <- nome_modelo_legivel(tab$modelo, tab$prior_delta)

# Branch atual lido direto do .git (funciona mesmo sem o git no PATH)
branch_atual <- tryCatch(sub("^ref: refs/heads/", "", readLines(".git/HEAD", n = 1L, warn = FALSE)),
                         error = function(e) "?")

# Textos da capa conforme os modelos da grade ---------------------------------

fam <- if (all(tab$modelo == "m3")) {
  list(
    titulo  = "Modelo 3",
    arquitetura = paste(
      "O Modelo 3 segue o mesmo contrato de R/simuladores.R (simular_m3) e a mesma verossimilhanca dos",
      "Modelos 1 e 2; com a mesma seed, theta_0 e o grupo que usa IA sao identicos aos dos outros modelos.",
      "Este PDF e gerado pelo script scripts/07_gerar_relatorio.R com GRADE = m3_normal,m3_hierarquica."
    ),
    titulo_efeitos = "Efeitos individuais da IA em cada tempo (delta_hm,ia)",
    efeitos = "Os efeitos individuais da IA (delta_hm,ia, um por tempo) sao estimados apenas para ",
    equacao = expression(theta[i*","*t] == theta[i*","*0] + I[i] %.% delta[i*","*t]^{hm} + t %.% delta[h] ~~~~ (para ~ t >= 1)),
    bullets = c(
      "- theta_{i,0}: habilidade inicial do individuo i antes do uso de IA (tempo t = 0).",
      "- I_i in {0, 1}: indicador de uso de IA (1 = usuario de IA; 0 = grupo controle).",
      "- delta_{i,t} (delta_hm): efeito da IA na pessoa i no tempo t, livre e de qualquer sinal (sem phi).",
      "- mu_t e sigma (versao hierarquica): efeito medio da IA em cada tempo e variacao entre pessoas.",
      "- delta_h: efeito humano comum a todos por passo de tempo (acumulado como 1*delta_h, 2*delta_h, 3*delta_h)."
    )
  )
} else {
  list(
    titulo  = "Modelos 1 e 2",
    arquitetura = "A geracao de dados foi modularizada em R/simuladores.R com contrato padronizado para permitir o desenvolvimento paralelo dos Modelos 3 e 4 em outras branches. Este PDF e gerado diretamente pelo script scripts/07_gerar_relatorio.R, sempre substituindo o mesmo arquivo configurado em R/config.R.",
    titulo_efeitos = "Efeitos individuais da IA (phi_ia / delta_hm,ia)",
    efeitos = "Os efeitos individuais da IA (phi_ia e delta_hm,ia) sao estimados apenas para ",
    equacao = expression(theta[i*","*t] == theta[i*","*0] + I[i] %.% delta %.% phi[i]^{t - 1} + t %.% delta[h] ~~~~ (para ~ t >= 1)),
    bullets = c(
      "- theta_{i,0}: habilidade inicial do individuo i antes do uso de IA (tempo t = 0).",
      "- I_i in {0, 1}: indicador de uso de IA (1 = usuario de IA; 0 = grupo controle).",
      "- delta (delta_hm): ganho imediato de habilidade ao usar a IA no tempo t = 1.",
      "- phi_i in (0, 1): taxa de retencao/esquecimento nos tempos seguintes (t = 2, 3), prior Beta(2, 2).",
      "- delta_h: efeito humano comum a todos por passo de tempo (acumulado como 1*delta_h, 2*delta_h, 3*delta_h)."
    )
  )
}

# Metadados reais da simulacao -----------------------------------------------

info_sim <- list(seed = config$seed, p_uso = config$p_uso,
                 n_ind = config$n_ind, n_ia = NA_integer_, n_ctrl = NA_integer_)
for (cen in tab$cenario) {
  arq_sim <- file.path("output", cen, "simulacao.rds")
  if (file.exists(arq_sim)) {
    s <- readRDS(arq_sim)
    info_sim$n_ind  <- s$dados$N
    info_sim$n_ia   <- s$dados$N_ia
    info_sim$n_ctrl <- s$dados$N - s$dados$N_ia
    break
  }
}
arq_cfg_ref <- file.path("output", tab$cenario[1], "config.txt")
if (file.exists(arq_cfg_ref)) {
  linhas_cfg <- readLines(arq_cfg_ref, warn = FALSE)
  pegar_cfg <- function(chave, padrao) {
    hit <- grep(paste0("^", chave, "\\s*="), linhas_cfg, value = TRUE)
    if (length(hit) == 0L) return(padrao)
    trimws(sub(paste0("^", chave, "\\s*="), "", hit[1]))
  }
  info_sim$seed  <- pegar_cfg("seed", info_sim$seed)
  info_sim$p_uso <- pegar_cfg("p_uso", info_sim$p_uso)
}

# KPIs -----------------------------------------------------------------------

n_total    <- nrow(tab)
n_ok       <- sum(tab$status == "ok", na.rm = TRUE)
div_total  <- sum(tab$divergencias, na.rm = TRUE)
rhat_max_g <- max(tab$rhat_max, na.rm = TRUE)
ess_min_g  <- min(tab$ess_bulk_min, na.rm = TRUE)
n_mirt_err <- sum(!is.na(tab$mirt_convergiu) & tab$mirt_convergiu == FALSE)
pct_ess50  <- max(tab$pct_ess_lt_50pct, na.rm = TRUE)
js_unicos  <- paste(sort(unique(tab$J)), collapse = ", ")
ts_unicos  <- paste(sort(unique(tab$T)), collapse = ", ")
ns_unicos  <- paste(sort(unique(tab$N)), collapse = ", ")

# Coleta tabela consolidada de parametros globais ----------------------------

lista_glob <- list()
for (i in seq_len(nrow(tab))) {
  r <- tab[i, ]
  if (!identical(r$status, "ok")) next
  arq_g <- file.path("output", r$cenario, "recuperacao_globais.csv")
  if (!file.exists(arq_g)) next
  g <- read.csv2(arq_g, stringsAsFactors = FALSE)
  g$cenario        <- r$cenario
  g$mirt_convergiu <- r$mirt_convergiu
  lista_glob[[length(lista_glob) + 1L]] <- g
}
tab_glob <- if (length(lista_glob) > 0L) do.call(rbind, lista_glob) else data.frame()

# Seleciona quais cenarios ganham prancha individual -------------------------

if (modo_relatorio == "completo") {
  indices_pranchas <- which(tab$status == "ok")
} else {
  destaques <- c("m2_hierarquica_N50_J15_T4", "m1_N50_J15_T4", "m3_hierarquica_N50_J15_T4")
  indices_pranchas <- which(tab$cenario %in% destaques & tab$status == "ok")
  if (length(indices_pranchas) == 0L) indices_pranchas <- head(which(tab$status == "ok"), 2L)
}

# Primitivas graficas (grid) para paginas A4 limpas --------------------------

desenhar_rodape <- function(pag_atual, total_pags) {
  grid.lines(x = unit(c(0.05, 0.95), "npc"), y = unit(c(0.032, 0.032), "npc"),
             gp = gpar(col = "#E2E8F0", lwd = 0.8))
  grid.text(
    sprintf("IC TRI - %s (branch %s)  |  Gerado em %s",
            fam$titulo, branch_atual, format(Sys.time(), "%d/%m/%Y %H:%M")),
    x = unit(0.05, "npc"), y = unit(0.02, "npc"), just = "left",
    gp = gpar(col = "#64748B", fontsize = 7)
  )
  grid.text(
    sprintf("Pagina %d de %d", pag_atual, total_pags),
    x = unit(0.95, "npc"), y = unit(0.02, "npc"), just = "right",
    gp = gpar(col = "#64748B", fontsize = 7, fontface = "bold")
  )
}

desenhar_kpi <- function(x, y, w, h, valor, rotulo, cor_val) {
  grid.roundrect(x = unit(x, "npc"), y = unit(y, "npc"),
                 width = unit(w, "npc"), height = unit(h, "npc"),
                 r = unit(2.5, "mm"),
                 gp = gpar(fill = "#FFFFFF", col = "#CBD5E1", lwd = 0.9))
  grid.text(valor, x = unit(x - w / 2 + 0.015, "npc"), y = unit(y + 0.016, "npc"),
            just = c("left", "center"),
            gp = gpar(col = cor_val, fontsize = 16, fontface = "bold"))
  grid.text(rotulo, x = unit(x - w / 2 + 0.015, "npc"), y = unit(y - 0.018, "npc"),
            just = c("left", "center"),
            gp = gpar(col = "#475569", fontsize = 7.4))
}

desenhar_caixa <- function(x, y, w, h, titulo, texto, bg, borda, cor_txt) {
  grid.roundrect(x = unit(x, "npc"), y = unit(y, "npc"),
                 width = unit(w, "npc"), height = unit(h, "npc"),
                 r = unit(2, "mm"),
                 gp = gpar(fill = bg, col = borda, lwd = 0.9))
  grid.text(titulo, x = unit(x - w / 2 + 0.014, "npc"), y = unit(y + h / 2 - 0.018, "npc"),
            just = c("left", "top"),
            gp = gpar(col = cor_txt, fontsize = 8.4, fontface = "bold"))
  linhas <- paste(strwrap(texto, width = floor(w * 118)), collapse = "\n")
  grid.text(linhas, x = unit(x - w / 2 + 0.014, "npc"), y = unit(y + h / 2 - 0.042, "npc"),
            just = c("left", "top"),
            gp = gpar(col = cor_txt, fontsize = 7.6, lineheight = 1.25))
}

desenhar_secao <- function(titulo, y) {
  grid.text(titulo, x = unit(0.05, "npc"), y = unit(y, "npc"), just = c("left", "bottom"),
            gp = gpar(col = "#0F172A", fontsize = 11.5, fontface = "bold"))
  grid.lines(x = unit(c(0.05, 0.95), "npc"), y = unit(c(y - 0.006, y - 0.006), "npc"),
             gp = gpar(col = "#CBD5E1", lwd = 1.1))
}

tema_tabela <- function(tam = 7.2, fills = c("#FFFFFF", "#F8FAFC"),
                        cor_cab = "#1E293B", bg_cab = "#E2E8F0", pad_y = 2.6) {
  gridExtra::ttheme_minimal(
    base_size = tam,
    core = list(
      fg_params = list(col = "#1F2937", fontsize = tam),
      bg_params = list(fill = fills, col = "#E2E8F0", lwd = 0.4),
      padding   = unit(c(3.5, pad_y), "mm")
    ),
    colhead = list(
      fg_params = list(col = cor_cab, fontface = "bold", fontsize = tam),
      bg_params = list(fill = bg_cab, col = "#CBD5E1", lwd = 0.6),
      padding   = unit(c(3.5, pad_y + 0.6), "mm")
    )
  )
}

estilizar_plot_pdf <- function(p, tam = 7.2) {
  p +
    ggplot2::theme(
      text             = ggplot2::element_text(size = tam),
      axis.title       = ggplot2::element_text(size = tam),
      axis.text        = ggplot2::element_text(size = tam - 0.8),
      strip.text       = ggplot2::element_text(size = tam - 0.4),
      strip.text.y.left = ggplot2::element_text(angle = 0, size = tam),
      plot.subtitle    = ggplot2::element_text(size = tam - 0.5),
      legend.text      = ggplot2::element_text(size = tam - 0.6),
      legend.title     = ggplot2::element_text(size = tam - 0.4),
      legend.key.size  = unit(3, "mm"),
      plot.margin      = unit(c(2, 3, 2, 2), "mm")
    )
}

# Calcula total de paginas para numeracao exata ------------------------------

n_pags_glob <- if (nrow(tab_glob) > 0L) ceiling(nrow(tab_glob) / 26L) else 0L
total_pags  <- 2L + n_pags_glob + length(indices_pranchas)
pag_atual   <- 0L

# Gera o arquivo PDF (sempre substituindo o anterior) ------------------------
gerar_pdf_relatorio <- function() {
  dir.create(dirname(arq_pdf), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(arq_pdf)) unlink(arq_pdf)

  if (isTRUE(capabilities("cairo"))) {
    grDevices::cairo_pdf(arq_pdf, width = 8.27, height = 11.69, onefile = TRUE)
  } else {
    grDevices::pdf(arq_pdf, width = 8.27, height = 11.69, onefile = TRUE, encoding = "ISOLatin1")
  }
  on.exit(grDevices::dev.off(), add = TRUE)

# ============================================================================
# PAGINA 1: CAPA EXECUTIVA + KPIs + ESPECIFICACAO DOS 3 MODELOS
# ============================================================================
pag_atual <- pag_atual + 1L
grid.newpage()

# Faixa de titulo
grid.rect(x = unit(0.5, "npc"), y = unit(0.945, "npc"),
          width = unit(0.90, "npc"), height = unit(0.075, "npc"),
          gp = gpar(fill = "#0F172A", col = NA))
grid.text(sprintf("IC TRI - Consolidacao dos Resultados (%s)", fam$titulo),
          x = unit(0.07, "npc"), y = unit(0.958, "npc"), just = c("left", "center"),
          gp = gpar(col = "#FFFFFF", fontsize = 15, fontface = "bold"))
grid.text("Simulacao longitudinal de habilidade sob uso de IA (2PL no mirt + inferencia Bayesiana no Stan)",
          x = unit(0.07, "npc"), y = unit(0.928, "npc"), just = c("left", "center"),
          gp = gpar(col = "#CBD5E1", fontsize = 8.6))

# Metadados
grid.roundrect(x = unit(0.5, "npc"), y = unit(0.875, "npc"),
               width = unit(0.90, "npc"), height = unit(0.046, "npc"),
               r = unit(2, "mm"),
               gp = gpar(fill = "#F8FAFC", col = "#CBD5E1", lwd = 0.8))
grid.text(
  sprintf("Branch: %s   |   Grade: N = %s  x  J in {%s}  x  T in {%s} (%d cenarios)   |   Seed: %s (p_uso = %s)",
          branch_atual, ns_unicos, js_unicos, ts_unicos, n_total, info_sim$seed, info_sim$p_uso),
  x = unit(0.5, "npc"), y = unit(0.875, "npc"),
  gp = gpar(col = "#334155", fontsize = 8.2, fontface = "bold")
)

# 4 KPI Cards
xs_kpi <- c(0.155, 0.385, 0.615, 0.845)
desenhar_kpi(xs_kpi[1], 0.795, 0.21, 0.082,
             sprintf("%d / %d", n_ok, n_total),
             "Cenarios concluidos\n(status ok)", "#15803D")
desenhar_kpi(xs_kpi[2], 0.795, 0.21, 0.082,
             fmt_int(div_total),
             "Divergencias HMC\nno Stan",
             if (div_total == 0) "#15803D" else "#B45309")
desenhar_kpi(xs_kpi[3], 0.795, 0.21, 0.082,
             fmt_num(rhat_max_g, 4),
             "Maior R-hat global\n(meta <= 1,01)",
             if (rhat_max_g <= 1.01) "#1D4ED8" else "#B45309")
desenhar_kpi(xs_kpi[4], 0.795, 0.21, 0.082,
             sprintf("%d / %d", n_mirt_err, n_total),
             "mirt sem convergencia\n(no tempo t = 0)",
             if (n_mirt_err == 0) "#15803D" else "#B45309")

# Secao 1
desenhar_secao(sprintf("1. Contexto do Experimento e Especificacao dos %d Modelos",
                       length(unique(tab$modelo_label))), 0.718)

txt_ctx <- paste(
  strwrap(
    paste0(
      "Avaliacao de convergencia MCMC (R-hat de Gelman-Rubin e ESS) e recuperacao dos parametros ",
      "verdadeiros em uma grade longitudinal de ", n_total, " cenarios (N = ", ns_unicos,
      " respondentes). Os parametros dos itens (discriminacao a e dificuldade b) sao estimados ",
      "no tempo inicial (t = 0) via modelo logistico de 2 parametros (2PL) no pacote mirt e entram ",
      "fixos no Stan. ", fam$efeitos,
      "os usuarios de IA (N_ia), mantendo a otimizacao de verossimilhanca com bernoulli_logit_glm e reduce_sum."
    ), width = 108
  ),
  collapse = "\n"
)
grid.text(txt_ctx, x = unit(0.05, "npc"), y = unit(0.698, "npc"), just = c("left", "top"),
          gp = gpar(col = "#1F2937", fontsize = 8.6, lineheight = 1.32))

# Caixa da equacao
grid.rect(x = unit(0.5, "npc"), y = unit(0.578, "npc"),
          width = unit(0.90, "npc"), height = unit(0.044, "npc"),
          gp = gpar(fill = "#F8FAFC", col = "#CBD5E1", lwd = 0.8))
grid.rect(x = unit(0.053, "npc"), y = unit(0.578, "npc"),
          width = unit(0.006, "npc"), height = unit(0.044, "npc"),
          gp = gpar(fill = "#1D4ED8", col = NA))
grid.text(
  fam$equacao,
  x = unit(0.08, "npc"), y = unit(0.578, "npc"), just = c("left", "center"),
  gp = gpar(col = "#0F172A", fontsize = 11)
)

# Legenda de simbolos
grid.text(paste(fam$bullets, collapse = "\n"),
          x = unit(0.06, "npc"), y = unit(0.538, "npc"), just = c("left", "top"),
          gp = gpar(col = "#334155", fontsize = 8.2, lineheight = 1.42))

# Tabela de especificacao (so as variantes que estao na grade)
mu_t_txt  <- paste(fmt_num(config$mu_delta_t, 2), collapse = "; ")
spec_todos <- data.frame(
  espec = c("m1", "m2_normal", "m2_hierarquica", "m3_normal", "m3_hierarquica"),
  `Modelo / Variante` = c("Modelo 1 (Base)", "Modelo 2 (Sem hierarquia)", "Modelo 2 (Com hierarquia)",
                          "Modelo 3 (Sem hierarquia)", "Modelo 3 (Com hierarquia)"),
  `Arquivo Stan`      = c("stan/m1_base.stan", "stan/m2_normal.stan", "stan/m2_hierarquico.stan",
                          "stan/m3_normal.stan", "stan/m3_hierarquico.stan"),
  `Como modela delta` = c(
    "Escalar unico positivo:\ndelta_hm ~ half-N(0, 1)",
    "Individual livre em R:\ndelta_i ~ N(0, 1) indep.",
    "Nao-centrada: delta_i = mu + sigma*z_i\nmu ~ N(0,1); sigma ~ half-N(0,1)",
    "Livre por pessoa e tempo:\ndelta_it ~ N(0, 1) indep.",
    "Nao-centrada:\ndelta_it = mu_t + sigma*z_it\nmu_t ~ N(0,1); sigma ~ half-N(0,1)"
  ),
  `Valores na simulacao` = c(
    "delta_hm = 0,5; delta_h = 0,1\nphi_i ~ Beta(2, 2)",
    "delta_i ~ N(0,5; 0,5); delta_h = 0,1\nphi_i ~ Beta(2, 2)",
    "mu = 0,5; sigma = 0,5; delta_h = 0,1\nphi_i ~ Beta(2, 2)",
    rep(sprintf("delta_it ~ N(mu_t; %s); delta_h = %s\nmu_t = %s (sem phi)",
                fmt_num(config$sigma_delta, 1), fmt_num(config$delta_h, 1), mu_t_txt), 2)
  ),
  check.names = FALSE
)
especs_tab <- unique(ifelse(tab$modelo == "m1", "m1", paste(tab$modelo, tab$prior_delta, sep = "_")))
df_spec    <- spec_todos[spec_todos$espec %in% especs_tab, -1]
tg_spec <- tableGrob(df_spec, rows = NULL, theme = tema_tabela(tam = 7.8, pad_y = 4.2))
tg_spec$widths <- unit(c(0.18, 0.20, 0.26, 0.26), "npc")
pushViewport(viewport(x = 0.5, y = 0.31, width = 0.90, height = 0.22))
grid.draw(tg_spec)
popViewport()

desenhar_caixa(
  x = 0.5, y = 0.13, w = 0.90, h = 0.095,
  titulo  = "Arquitetura Modular e Reprodutibilidade",
  texto   = fam$arquitetura,
  bg = "#EFF6FF", borda = "#BFDBFE", cor_txt = "#1E3A8A"
)

desenhar_rodape(pag_atual, total_pags)

# ============================================================================
# PAGINA 2: TABELA CONSOLIDADA DOS 18 CENARIOS + PONTOS DE ATENCAO
# ============================================================================
pag_atual <- pag_atual + 1L
grid.newpage()

desenhar_secao(sprintf("2. Tabela Consolidada da Grade (%s)", arq_resumo), 0.935)
grid.text(
  sprintf("Linhas em amarelo indicam cenarios onde o mirt nao convergiu em t = 0. Menor ESS bulk: %s  |  Max %% de parametros com ESS < 50%% dos sorteios: %s%%.",
          fmt_int(ess_min_g), fmt_num(pct_ess50, 1)),
  x = unit(0.05, "npc"), y = unit(0.918, "npc"), just = c("left", "top"),
  gp = gpar(col = "#475569", fontsize = 8)
)

df_tab18 <- data.frame(
  Cenario = tab$cenario,
  Modelo  = tab$modelo_label,
  J       = tab$J,
  T       = tab$T,
  mirt    = ifelse(is.na(tab$mirt_convergiu), "N/A",
                   ifelse(tab$mirt_convergiu, "OK", "Falhou")),
  `R-hat` = fmt_num(tab$rhat_max, 4),
  `ESS`   = fmt_int(tab$ess_bulk_min),
  `r(t0)` = fmt_num(tab$cor_theta_t0, 3),
  `r(t1)` = fmt_num(tab$cor_theta_t1, 3),
  `r(t2)` = fmt_num(tab$cor_theta_t2, 3),
  `r(t3)` = fmt_num(tab$cor_theta_t3, 3),
  `r(phi)` = fmt_num(tab$cor_phi_ia, 3),
  `r(d)`  = fmt_num(tab$cor_d_hm_ia, 3),
  `t(s)`  = fmt_num(tab$tempo_seg, 1),
  check.names = FALSE
)
larguras <- c(0.220, 0.110, 0.032, 0.030, 0.056, 0.064, 0.056,
              0.056, 0.056, 0.056, 0.056, 0.056, 0.056, 0.048)

# Sem phi (Modelo 3): tira a coluna vazia e explica r(d), que vira media entre os tempos
if (all(is.na(tab$cor_phi_ia))) {
  larguras <- larguras[names(df_tab18) != "r(phi)"]
  df_tab18$`r(phi)` <- NULL
  grid.text("r(d): media das correlacoes de delta_hm,ia entre os tempos (um efeito por tempo).",
            x = unit(0.05, "npc"), y = unit(0.903, "npc"), just = c("left", "top"),
            gp = gpar(col = "#475569", fontsize = 8))
}

fills_18 <- ifelse(!is.na(tab$mirt_convergiu) & tab$mirt_convergiu == FALSE,
                   "#FEF3C7",
                   ifelse(seq_len(nrow(tab)) %% 2L == 1L, "#FFFFFF", "#F8FAFC"))

tg_18 <- tableGrob(df_tab18, rows = NULL, theme = tema_tabela(tam = 6.5, fills = fills_18, pad_y = 2.4))
tg_18$widths <- unit(larguras, "npc")
pushViewport(viewport(x = 0.5, y = 0.57, width = 0.90, height = 0.65))
grid.draw(tg_18)
popViewport()

falhos_j <- sort(unique(tab$J[!is.na(tab$mirt_convergiu) & tab$mirt_convergiu == FALSE]))
txt_mirt <- if (n_mirt_err > 0L) {
  sprintf("Com N = %s respondentes, o mirt nao convergiu em %d de %d cenarios (J in {%s}). Nos demais cenarios, a convergencia do mirt foi de 100%%, elevando a recuperacao das habilidades theta.",
          ns_unicos, n_mirt_err, n_total, paste(falhos_j, collapse = ", "))
} else {
  "O ajuste 2PL do mirt no tempo 0 convergiu em 100% dos cenarios da grade."
}
txt_ctrl <- if (!is.na(info_sim$n_ctrl)) {
  sprintf("Com N = %d e p_uso = %s (seed = %s), foram sorteados %d usuarios de IA e apenas %d individuos no grupo controle. Grupos controle muito pequenos aumentam a incerteza na separacao entre delta_h e delta_hm / mu_delta.",
          info_sim$n_ind, info_sim$p_uso, info_sim$seed, info_sim$n_ia, info_sim$n_ctrl)
} else {
  sprintf("Configuracao de geracao: p_uso = %s, seed = %s.", info_sim$p_uso, info_sim$seed)
}

desenhar_caixa(0.27, 0.145, 0.435, 0.14,
               "Ponto de atencao 1 - Convergencia do mirt",
               txt_mirt, "#FFFBEB", "#FDE68A", "#78350F")
desenhar_caixa(0.73, 0.145, 0.435, 0.14,
               "Ponto de atencao 2 - Tamanho do grupo controle",
               txt_ctrl, "#EFF6FF", "#BFDBFE", "#1E3A8A")

desenhar_rodape(pag_atual, total_pags)

# ============================================================================
# PAGINA(S) 3+: RECUPERACAO DOS PARAMETROS GLOBAIS (IC 90%)
# ============================================================================
if (nrow(tab_glob) > 0L) {
  blocos <- split(seq_len(nrow(tab_glob)), ceiling(seq_len(nrow(tab_glob)) / 26L))
  for (b_idx in seq_along(blocos)) {
    pag_atual <- pag_atual + 1L
    grid.newpage()
    sub_g <- tab_glob[blocos[[b_idx]], , drop = FALSE]
    suf   <- if (length(blocos) > 1L) sprintf(" (parte %d/%d)", b_idx, length(blocos)) else ""
    desenhar_secao(paste0("3. Recuperacao dos Parametros Globais (IC 90%)", suf), 0.935)
    grid.text(
      "Comparacao entre valor verdadeiro, media a posteriori, DP e intervalo de credibilidade de 90% [q5 ; q95].",
      x = unit(0.05, "npc"), y = unit(0.918, "npc"), just = c("left", "top"),
      gp = gpar(col = "#475569", fontsize = 8)
    )

    df_g <- data.frame(
      Cenario    = sub_g$cenario,
      Parametro  = sub_g$variable,
      Verdadeiro = fmt_num(sub_g$verdadeiro, 2),
      `Media`    = fmt_num(sub_g$mean, 3),
      DP         = fmt_num(sub_g$sd, 3),
      `IC 90%`   = sprintf("[%s ; %s]", fmt_num(sub_g$q5, 3), fmt_num(sub_g$q95, 3)),
      `R-hat`    = fmt_num(sub_g$rhat, 4),
      ESS        = fmt_int(sub_g$ess_bulk),
      `Coberto?` = ifelse(is.na(sub_g$coberto_90), "-", ifelse(sub_g$coberto_90, "Sim", "Nao")),
      check.names = FALSE
    )

    fills_g <- ifelse(!is.na(sub_g$mirt_convergiu) & sub_g$mirt_convergiu == FALSE,
                      "#FEF3C7",
                      ifelse(seq_len(nrow(sub_g)) %% 2L == 1L, "#FFFFFF", "#F8FAFC"))
    tg_g <- tableGrob(df_g, rows = NULL, theme = tema_tabela(tam = 6.8, fills = fills_g, pad_y = 2.2))
    tg_g$widths <- unit(c(0.24, 0.11, 0.085, 0.085, 0.065, 0.165, 0.075, 0.065, 0.06), "npc")
    pushViewport(viewport(x = 0.5, y = 0.49, width = 0.90, height = 0.78))
    grid.draw(tg_g)
    popViewport()

    desenhar_rodape(pag_atual, total_pags)
  }
}

# ============================================================================
# PAGINAS SEGUINTES: 1 PRANCHA VETORIAL PARA CADA CENARIO
# ============================================================================
for (idx in indices_pranchas) {
  r     <- tab[idx, ]
  cen   <- r$cenario
  pasta <- file.path("output", cen)

  pag_atual <- pag_atual + 1L
  grid.newpage()

  # Cabecalho do cenario
  grid.rect(x = unit(0.5, "npc"), y = unit(0.945, "npc"),
            width = unit(0.90, "npc"), height = unit(0.056, "npc"),
            gp = gpar(fill = "#F8FAFC", col = "#CBD5E1", lwd = 0.8))
  grid.rect(x = unit(0.053, "npc"), y = unit(0.945, "npc"),
            width = unit(0.006, "npc"), height = unit(0.056, "npc"),
            gp = gpar(fill = "#1D4ED8", col = NA))
  grid.text(
    sprintf("Cenario: %s   (%s)", cen, r$modelo_label),
    x = unit(0.07, "npc"), y = unit(0.958, "npc"), just = c("left", "center"),
    gp = gpar(col = "#0F172A", fontsize = 11, fontface = "bold")
  )
  grid.text(
    sprintf("N = %d  |  J = %d itens  |  T = %d tempos  |  mirt: %s  |  R-hat max = %s  |  ESS min = %s  |  Div = %d  |  Tempo = %s s",
            r$N, r$J, r$T,
            if (identical(r$mirt_convergiu, TRUE)) "OK" else "Falhou",
            fmt_num(r$rhat_max, 4), fmt_int(r$ess_bulk_min), r$divergencias, fmt_num(r$tempo_seg, 1)),
    x = unit(0.07, "npc"), y = unit(0.931, "npc"), just = c("left", "center"),
    gp = gpar(col = "#475569", fontsize = 7.6)
  )

  # Mini-tabela de recuperacao (resultado_stan.csv)
  arq_rec <- file.path(pasta, "resultado_stan.csv")
  if (file.exists(arq_rec)) {
    rec <- read.csv2(arq_rec, stringsAsFactors = FALSE)
    df_rec <- data.frame(
      Parametro  = rec$parametro,
      Correlacao = fmt_num(rec$correlacao, 3),
      Vies       = fmt_num(rec$vies, 3),
      RMSE       = fmt_num(rec$RMSE, 3),
      `Cob. 90%` = fmt_num(rec$cobertura, 3),
      `R-hat max` = fmt_num(rec$rhat_max, 4),
      `ESS min`  = fmt_int(rec$ess_min),
      check.names = FALSE
    )
    tg_rec <- tableGrob(df_rec, rows = NULL, theme = tema_tabela(tam = 6.8, pad_y = 1.9))
    tg_rec$widths <- unit(c(0.16, 0.12, 0.11, 0.11, 0.12, 0.14, 0.14), "npc")
    pushViewport(viewport(x = 0.5, y = 0.835, width = 0.90, height = 0.14))
    grid.draw(tg_rec)
    popViewport()
  }

  # Graficos vetoriais reconstruidos direto de fit_stan.rds + simulacao.rds
  arq_fit <- file.path(pasta, "fit_stan.rds")
  arq_sim <- file.path(pasta, "simulacao.rds")
  if (file.exists(arq_fit) && file.exists(arq_sim)) {
    fit  <- readRDS(arq_fit)
    verd <- readRDS(arq_sim)$verdadeiros
    cfg_cen <- list(modelo = r$modelo, prior_delta = r$prior_delta, n_tempos = r$T)
    pars    <- parametros_globais(cfg_cen)
    conv    <- resumo_convergencia(fit, cfg_cen)
    esc <- escolher_thetas_diagnostico(fit, verd, k = 3L)
    # Rotulos compactos para nao cortar nos 3 mini-paineis da pagina A4
    esc$painel <- sprintf(
      "%s: %s\nR=%s | r=%s e=%s",
      ifelse(esc$criterio == "Maior R-hat", "Max R", "Max erro"),
      esc$variable, virgula(esc$rhat, 3),
      virgula(esc$verdadeiro, 2), virgula(esc$mean, 2)
    )

    p_th  <- estilizar_plot_pdf(salvar_dispersao_thetas(fit, verd, arquivo = NULL), 7.0) +
      ggplot2::ggtitle("Dispersao: theta estimado vs. verdadeiro por tempo")
    p_ef  <- estilizar_plot_pdf(salvar_dispersao_efeitos(fit, verd, cfg_cen, arquivo = NULL), 6.2) +
      ggplot2::theme(strip.text = ggplot2::element_text(size = 5.4)) +
      ggplot2::ggtitle(fam$titulo_efeitos)
    p_hs  <- estilizar_plot_pdf(
      salvar_rhat_ess_hist(conv$por_parametro, conv$geral$n_draws_total, arquivo = NULL), 6.4
    ) + ggplot2::ggtitle("Distribuicao de R-hat e ESS bulk")
    p_gl  <- estilizar_plot_pdf(salvar_traceplot_globais(fit, verd, pars, arquivo = NULL), 6.4) +
      ggplot2::scale_x_continuous(breaks = c(0, 500, 1000)) +
      ggplot2::ggtitle("Traceplots dos parametros globais (4 cadeias)")
    p_cr  <- estilizar_plot_pdf(salvar_cadeias_selecionadas(fit, esc, arquivo = NULL), 5.8) +
      ggplot2::scale_x_continuous(breaks = c(0, 500, 1000)) +
      ggplot2::theme(strip.text = ggplot2::element_text(size = 5.1)) +
      ggplot2::ggtitle("Cadeias criticas: maior R-hat e maior |theta - theta_hat|")

    # Layout em 3 faixas limpas na pagina A4
    pushViewport(viewport(x = 0.5, y = 0.64, width = 0.90, height = 0.21))
    print(p_th, newpage = FALSE)
    popViewport()

    pushViewport(viewport(x = 0.275, y = 0.415, width = 0.44, height = 0.21))
    print(p_ef, newpage = FALSE)
    popViewport()

    pushViewport(viewport(x = 0.725, y = 0.415, width = 0.44, height = 0.21))
    print(p_hs, newpage = FALSE)
    popViewport()

    pushViewport(viewport(x = 0.275, y = 0.175, width = 0.44, height = 0.24))
    print(p_gl, newpage = FALSE)
    popViewport()

    pushViewport(viewport(x = 0.725, y = 0.175, width = 0.44, height = 0.24))
    print(p_cr, newpage = FALSE)
    popViewport()

    rm(fit); gc(FALSE)
  } else {
    desenhar_caixa(
      x = 0.5, y = 0.45, w = 0.80, h = 0.12,
      titulo = "Graficos indisponiveis nesta pasta",
      texto  = paste0("Nao encontrei fit_stan.rds em ", pasta, ". Rode scripts/03_recuperacao_stan.R (ou 06_rodar_grade.R) nesta maquina para incluir os graficos vetoriais neste PDF."),
      bg = "#FFFBEB", borda = "#FDE68A", cor_txt = "#78350F"
    )
  }

  desenhar_rodape(pag_atual, total_pags)
}

} # fim gerar_pdf_relatorio()

gerar_pdf_relatorio()
message("Relatorio 100% PDF salvo em: ", arq_pdf,
        " (", total_pags, " paginas; substitui automaticamente a versao anterior).")
