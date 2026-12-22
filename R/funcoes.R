# Funcoes compartilhadas de simulacao, Stan, recuperacao e diagnosticos


# Stan -----------------------------------------------------------------------

# Quantas threads por cadeia, sem passar do numero de nucleos fisicos
threads_por_cadeia <- function(n_cadeias, n_threads = NA) {
  if (!is.na(n_threads) && n_threads >= 1) return(as.integer(n_threads))
  cores <- parallel::detectCores(logical = FALSE)
  if (is.na(cores) || cores < 1) cores <- parallel::detectCores()
  max(1L, as.integer(cores %/% n_cadeias))
}

# Compila o modelo com suporte a threads (reduce_sum)
compilar_modelo_stan <- function(arquivo) {
  cmdstanr::cmdstan_model(
    arquivo,
    cpp_options = list(stan_threads = TRUE)
  )
}

# Chutes iniciais compativeis com cada modelo (a e b agora entram fixos).
# Adiciona pequena perturbacao por cadeia para nao mascarar o R-hat.
# n_tempos so e usado no m3, que tem um efeito por tempo.
inits_para_modelo <- function(modelo, prior_delta, n_ind, n_ia, theta0_mirt = NULL,
                              n_tempos = 3L) {
  base_theta0 <- if (!is.null(theta0_mirt)) as.numeric(theta0_mirt) else rep(0, n_ind)
  n_passos    <- n_tempos - 1L
  function(chain_id) {
    ini <- list(
      theta0 = base_theta0 + rnorm(n_ind, 0, 0.25),
      d_h    = rnorm(1, 0.1, 0.1)
    )
    if (modelo != "m3") ini$phi_ia <- runif(n_ia, 0.25, 0.75)
    if (modelo == "m3" && prior_delta == "normal") {
      ini$d_hm_ia <- matrix(rnorm(n_ia * n_passos, 0.2, 0.3), n_ia, n_passos)
    } else if (modelo == "m3" && prior_delta %in% c("hierarquica", "sigma_t")) {
      ini$mu_delta    <- as.array(rnorm(n_passos, 0.3, 0.2))
      ini$sigma_delta <- if (prior_delta == "sigma_t") {
        as.array(runif(n_passos, 0.2, 0.8))   # um sigma por tempo
      } else {
        runif(1, 0.2, 0.8)
      }
      ini$z_delta     <- matrix(rnorm(n_ia * n_passos, 0, 0.3), n_ia, n_passos)
    } else if (modelo == "m1") {
      ini$d_hm <- runif(1, 0.2, 0.8)
    } else if (modelo == "m2" && prior_delta == "normal") {
      ini$d_hm_ia <- rnorm(n_ia, 0.2, 0.3)
    } else if (modelo == "m2" && prior_delta == "hierarquica") {
      ini$mu_delta    <- rnorm(1, 0.3, 0.2)
      ini$sigma_delta <- runif(1, 0.2, 0.8)
      ini$z_delta     <- rnorm(n_ia, 0, 0.3)
    }
    ini
  }
}


# Simulacao (utilitarios base) -----------------------------------------------

# Probabilidade de acerto no 2PL (retorna matriz itens x individuos)
calcular_p <- function(theta, a, b) {
  eta <- sweep(outer(a, theta, "*"), MARGIN = 1, STATS = a * b, FUN = "-")
  plogis(eta)
}

# Sorteia respostas 0/1 (retorna matriz individuos x itens)
simular_x <- function(p) {
  t(matrix(rbinom(length(p), 1L, as.vector(p)),
           nrow = nrow(p), ncol = ncol(p)))
}

# Dados em tabela longa (uma linha por individuo e tempo, para qualquer T)
dados_em_tabela <- function(sim) {
  d <- sim$dados
  tab <- do.call(rbind, lapply(seq_len(d$T), function(t) {
    x <- d$X[t, , , drop = TRUE]
    if (is.null(dim(x))) x <- matrix(x, nrow = d$N, ncol = d$J)
    colnames(x) <- paste0("item", seq_len(ncol(x)))
    data.frame(individuo = seq_len(d$N), I = d$I, tempo = t - 1L, x)
  }))
  tab <- tab[order(tab$individuo, tab$tempo), ]
  rownames(tab) <- NULL
  tab
}


# Pasta e metadados da simulacao ---------------------------------------------

# Nome claro e padronizado da pasta em output/
# Exemplos: m1_N50_J10_T3, m2_normal_N50_J5_T4, m2_hierarquica_N50_J15_T3
# Quando os dados vem de outro modelo, ele aparece antes: m4_m1_N50_J10_T3
nome_simulacao <- function(config) {
  partes <- c(
    if (config$dados != config$modelo) config$dados else NULL,
    config$modelo,
    if (config$modelo != "m1") config$prior_delta else NULL,
    sprintf("N%d", config$n_ind),
    sprintf("J%d", config$n_itens),
    sprintf("T%d", config$n_tempos)
  )
  if (!identical(config$itens_fixos, "mirt")) {
    partes <- c(partes, paste0("itens_", config$itens_fixos))
  }
  if (!is.null(config$seed) && config$seed != 15L) {
    partes <- c(partes, sprintf("seed%d", config$seed))
  }
  if (!is.null(config$stan$iter_sampling) && config$stan$iter_sampling != 1000L) {
    partes <- c(partes, sprintf("iter%d", config$stan$iter_sampling))
  }
  if (length(config$rotulo) && nzchar(config$rotulo)) {
    partes <- c(partes, config$rotulo)
  }
  paste(partes, collapse = "_")
}

pasta_simulacao <- function(config) file.path("output", nome_simulacao(config))

# Especificacoes da grade (06 e 07). Padrao: Modelos 1 e 2. Para o Modelo 3:
#   Sys.setenv(GRADE = "m3_normal,m3_hierarquica,m3_sigma_t")
# Com DADOS = "m4", o padrao passa a ser todas as versoes dos Modelos 1, 2 e 3.
especs_grade <- function() {
  padrao <- "m1,m2_normal,m2_hierarquica"
  if (Sys.getenv("DADOS") == "m4") padrao <- paste0(padrao, ",m3_normal,m3_hierarquica,m3_sigma_t")
  trimws(strsplit(Sys.getenv("GRADE", padrao), ",")[[1]])
}

# Sufixo dos arquivos consolidados da grade: "m1_m2", "m3", ... ("m4" com DADOS = "m4")
sufixo_grade <- function(especs = especs_grade()) {
  if (nzchar(Sys.getenv("DADOS"))) return(Sys.getenv("DADOS"))
  paste(unique(sub("_.*$", "", especs)), collapse = "_")
}

# Salva os valores usados, a data e o commit do codigo
salvar_info <- function(config, pasta) {
  git <- function(...) tryCatch(system2("git", c(...), stdout = TRUE, stderr = FALSE),
                                error = function(e) character(0),
                                warning = function(w) character(0))
  commit <- git("rev-parse", "--short", "HEAD")
  if (length(commit) == 0) commit <- "?"
  if (length(git("status", "--porcelain", "R/funcoes.R", "R/simuladores.R", "scripts", "stan")) > 0)
    commit <- paste(commit, "(com alteracoes sem commit)")
  valores <- unlist(config)
  writeLines(c(paste("simulacao:", basename(pasta)),
               paste("data:", format(Sys.time(), "%Y-%m-%d %H:%M")),
               paste("commit:", commit),
               "",
               paste(names(valores), "=", valores)),
             file.path(pasta, "config.txt"))
}


# Recuperacao ----------------------------------------------------------------

# Correlacao, vies e RMSE entre verdadeiro e estimado
avaliar_recuperacao <- function(verdadeiro, estimado) {
  c(correlacao = suppressWarnings(cor(verdadeiro, estimado)),
    vies       = mean(estimado - verdadeiro),
    RMSE       = sqrt(mean((estimado - verdadeiro)^2)))
}

# Cobertura do IC de 90%
cobertura <- function(verdadeiro, resumo) {
  mean(verdadeiro >= resumo$q5 & verdadeiro <= resumo$q95)
}

# Extrai o resumo de theta[i,t] alinhado com verd$theta (N x T)
extrair_resumo_theta <- function(fit, verd) {
  res <- as.data.frame(fit$summary("theta"))
  m   <- regmatches(res$variable, regexec("^theta\\[([0-9]+),([0-9]+)\\]$", res$variable))
  res$i <- as.integer(vapply(m, `[`, character(1), 2))
  res$t <- as.integer(vapply(m, `[`, character(1), 3))
  res$tempo <- res$t - 1L
  res$verdadeiro <- verd$theta[cbind(res$i, res$t)]
  res$erro_abs   <- abs(res$mean - res$verdadeiro)
  res$usa_ia     <- verd$it[res$i]
  res[order(res$t, res$i), ]
}

# Resumo de d_hm_ia[k, t] do m3, alinhado com o efeito verdadeiro de cada usuario
resumo_efeitos_m3 <- function(fit, verd) {
  alinhar_efeitos_m3(as.data.frame(fit$summary("d_hm_ia")), verd)
}

alinhar_efeitos_m3 <- function(res, verd) {
  ind <- do.call(rbind, regmatches(res$variable, regexec("\\[([0-9]+),([0-9]+)\\]", res$variable)))
  res$k     <- as.integer(ind[, 2])
  res$tempo <- as.integer(ind[, 3])
  res$verdadeiro <- verd$delta_hm[cbind(verd$idx_ia[res$k], res$tempo)]
  res
}

# IC 90% dos efeitos individuais do m3, para os mapas de calor. Uma linha por cenario e
# tempo: quantos usuarios de IA tem o efeito verdadeiro dentro do proprio intervalo e a
# largura media dos intervalos. `tab` e o resumo da grade (output/resumo_grade_m3.csv).
intervalos_m3 <- function(tab) {
  do.call(rbind, lapply(seq_len(nrow(tab)), function(i) {
    pasta <- file.path("output", tab$cenario[i])
    verd  <- readRDS(file.path(pasta, "simulacao.rds"))$verdadeiros
    res   <- read.csv2(file.path(pasta, "convergencia_parametros.csv"))
    res   <- alinhar_efeitos_m3(res[grepl("^d_hm_ia\\[", res$variable), ], verd)
    por_t <- lapply(split(res, res$tempo), function(s) {
      data.frame(tempo = s$tempo[1], n = nrow(s), cobertura = cobertura(s$verdadeiro, s),
                 largura = mean(s$q95 - s$q5))
    })
    cbind(tab[i, c("prior_delta", "J", "T", "mirt_convergiu")], do.call(rbind, por_t),
          row.names = NULL)
  }))
}

# Todos os theta estimados nos dados do m4, com o valor verdadeiro e o grupo de cada
# pessoa. `tab` e o resumo da grade (output/resumo_grade_m4.csv).
thetas_m4 <- function(tab) {
  do.call(rbind, lapply(seq_len(nrow(tab)), function(i) {
    pasta <- file.path("output", tab$cenario[i])
    verd  <- readRDS(file.path(pasta, "simulacao.rds"))$verdadeiros
    res   <- read.csv2(file.path(pasta, "convergencia_parametros.csv"))
    res   <- res[grepl("^theta\\[", res$variable), ]
    ind   <- do.call(rbind, regmatches(res$variable, regexec("\\[([0-9]+),([0-9]+)\\]", res$variable)))
    pessoa <- as.integer(ind[, 2])
    tempo  <- as.integer(ind[, 3])
    data.frame(tab[i, c("modelo", "prior_delta", "J", "T", "mirt_convergiu")],
               pessoa = pessoa, tempo = tempo - 1L, grupo = verd$grupo[pessoa], usa_ia = verd$it[pessoa],
               verdadeiro = verd$theta[cbind(pessoa, tempo)], res[c("mean", "q5", "q95")],
               row.names = NULL)
  }))
}

# Uma linha da tabela de recuperacao (resultado_stan.csv)
linha_recuperacao <- function(parametro, verdadeiro, res) {
  m <- avaliar_recuperacao(verdadeiro, res$mean)
  data.frame(
    parametro  = parametro,
    correlacao = m[["correlacao"]],
    vies       = m[["vies"]],
    RMSE       = m[["RMSE"]],
    cobertura  = cobertura(verdadeiro, res),
    rhat_max   = max(res$rhat, na.rm = TRUE),
    ess_min    = min(res$ess_bulk, na.rm = TRUE)
  )
}

# Parametros globais de cada modelo (para tabelas e traceplots).
# No m3 ha um valor por tempo: mu_delta[t] nas versoes com hierarquia (e tambem
# sigma_delta[t] no sigma_t) e, no sem hierarquia, a media dos efeitos dos usuarios
# (media_delta[t], calculada no Stan).
parametros_globais <- function(config) {
  if (config$modelo == "m3") {
    k <- seq_len(config$n_tempos - 1L)
    if (config$prior_delta == "hierarquica") {
      c(sprintf("mu_delta[%d]", k), "sigma_delta", "d_h")
    } else if (config$prior_delta == "sigma_t") {
      c(sprintf("mu_delta[%d]", k), sprintf("sigma_delta[%d]", k), "d_h")
    } else {
      c(sprintf("media_delta[%d]", k), "d_h")
    }
  } else if (config$modelo == "m1") {
    c("d_hm", "d_h")
  } else if (config$modelo == "m2" && config$prior_delta == "hierarquica") {
    c("mu_delta", "sigma_delta", "d_h")
  } else {
    c("d_h")
  }
}

# Separa "mu_delta[2]" em nome ("mu_delta") e indice (2; NA se nao tiver indice)
nome_e_indice <- function(pars) {
  list(nome   = sub("\\[.*$", "", pars),
       indice = suppressWarnings(as.integer(sub("^.*\\[([0-9]+)\\]$", "\\1", pars))))
}

# Rotulos em plotmath (label_parsed) para os graficos
rotulos_globais <- function(pars) {
  mapa <- c(
    d_hm        = "delta[hm]",
    d_h         = "delta[h]",
    mu_delta    = "mu[delta]",
    sigma_delta = "sigma[delta]",
    media_delta = "bar(delta)"
  )
  p   <- nome_e_indice(pars)
  rot <- ifelse(p$nome %in% names(mapa), mapa[p$nome], pars)
  com_tempo <- !is.na(p$indice) & p$nome %in% c("mu_delta", "sigma_delta")
  rot[com_tempo] <- sprintf("%s[delta*','*%d]", sub("_delta$", "", p$nome[com_tempo]),
                            p$indice[com_tempo])
  com_tempo <- !is.na(p$indice) & p$nome == "media_delta"
  rot[com_tempo] <- sprintf("bar(delta)[%d]", p$indice[com_tempo])
  unname(rot)
}

# Valor verdadeiro de cada parametro global (NA quando nao existe na simulacao)
verdadeiros_globais <- function(verd, pars) {
  p <- nome_e_indice(pars)
  unname(mapply(function(nome, k) {
    v <- switch(nome,
      d_hm        = if (length(verd$delta_hm) == 1L) verd$delta_hm else NA_real_,
      d_h         = verd$delta_h,
      mu_delta    = verd$mu_delta,
      sigma_delta = verd$sigma_delta,
      media_delta = colMeans(as.matrix(verd$delta_hm)[verd$idx_ia, , drop = FALSE]),
      NA_real_
    )
    if (is.null(v)) return(NA_real_)
    # Valor unico na simulacao (ex.: sigma_delta do m3) vale para todos os tempos
    if (is.na(k) || length(v) == 1L) v[1] else v[k]
  }, p$nome, p$indice))
}


# Diagnosticos (Gelman-Rubin R-hat, ESS, ACF, cadeias e dispersao) -----------

tema_diag <- function() {
  ggplot2::theme_classic(base_family = "sans") +
    ggplot2::theme(strip.placement = "outside", strip.background = ggplot2::element_blank(),
                   strip.text.y.left = ggplot2::element_text(angle = 0, size = 12))
}

virgula <- function(x, d = 2) formatC(x, format = "f", digits = d, decimal.mark = ",")

# Uma cadeia de um parametro, como vetor
cadeia <- function(fit, par, ch) as.vector(fit$draws(par)[, ch, 1])

# Autocorrelacao "na mao": correlacao da cadeia com ela mesma deslocada k passos
autocor_na_mao <- function(x, k) {
  n <- length(x)
  cor(x[1:(n - k)], x[(k + 1):n])
}

# ACF de cada cadeia separada (emendar cadeias cria saltos artificiais)
acf_por_cadeia <- function(fit, pars, lag_max = 30) {
  d <- fit$draws(pars)
  do.call(rbind, lapply(pars, function(p) do.call(rbind, lapply(seq_len(dim(d)[2]), function(ch) {
    r <- acf(as.vector(d[, ch, p]), lag.max = lag_max, plot = FALSE)$acf[, 1, 1]
    data.frame(par = p, cadeia = ch, lag = 0:lag_max, acf = r)
  }))))
}

# Resumo geral de convergencia (R-hat de Gelman-Rubin e ESS)
resumo_convergencia <- function(fit, config) {
  vars <- unique(c(
    parametros_globais(config),
    if (config$modelo != "m3") "phi_ia",
    if (config$modelo %in% c("m2", "m3")) "d_hm_ia",
    "theta"
  ))
  res <- as.data.frame(fit$summary(vars))
  diag_sum <- fit$diagnostic_summary(quiet = TRUE)
  n_draws  <- fit$metadata()$iter_sampling * fit$num_chains()

  visao_geral <- data.frame(
    n_parametros     = nrow(res),
    n_draws_total    = n_draws,
    rhat_max         = max(res$rhat, na.rm = TRUE),
    rhat_mediana     = median(res$rhat, na.rm = TRUE),
    pct_rhat_gt_1_01 = 100 * mean(res$rhat > 1.01, na.rm = TRUE),
    pct_rhat_gt_1_05 = 100 * mean(res$rhat > 1.05, na.rm = TRUE),
    ess_bulk_min     = min(res$ess_bulk, na.rm = TRUE),
    ess_bulk_mediana = median(res$ess_bulk, na.rm = TRUE),
    pct_ess_lt_400   = 100 * mean(res$ess_bulk < 400, na.rm = TRUE),
    pct_ess_lt_50pct = 100 * mean(res$ess_bulk < 0.5 * n_draws, na.rm = TRUE),
    ess_tail_min     = min(res$ess_tail, na.rm = TRUE),
    divergencias     = sum(diag_sum$num_divergent),
    max_treedepth    = sum(diag_sum$num_max_treedepth)
  )
  list(por_parametro = res, geral = visao_geral)
}

# Autocorrelacao (lags 1, 5, 10), R-hat, ESS e erro de Monte Carlo para pars globais
tabela_autocorrelacao <- function(fit, pars) {
  d <- fit$draws(pars)
  erro <- function(x) {
    ess <- posterior::ess_mean(x)
    s   <- sd(as.vector(x))
    c(sd = s, ess = ess, erro_ingenuo = s / sqrt(length(x)), erro_real = s / sqrt(ess))
  }
  rhats <- setNames(fit$summary(pars)$rhat, pars)
  tab <- do.call(rbind, lapply(pars, function(p) {
    linhas <- lapply(seq_len(dim(d)[2]), function(ch) {
      x <- as.vector(d[, ch, p])
      r <- acf(x, lag.max = 10, plot = FALSE)$acf[c(2, 6, 11)]
      data.frame(par = p, cadeia = as.character(ch), rhat = NA_real_,
                 lag1 = r[1], lag5 = r[2], lag10 = r[3], t(erro(x)))
    })
    todas <- data.frame(par = p, cadeia = "todas", rhat = rhats[[p]],
                        lag1 = NA_real_, lag5 = NA_real_, lag10 = NA_real_,
                        t(erro(matrix(d[, , p], ncol = dim(d)[2]))))
    do.call(rbind, c(linhas, list(todas)))
  }))
  tab$vezes <- tab$erro_real / tab$erro_ingenuo
  arred <- c(rhat = 4, lag1 = 3, lag5 = 3, lag10 = 3, sd = 4, ess = 0,
             erro_ingenuo = 4, erro_real = 4, vezes = 1)
  for (k in names(arred)) tab[[k]] <- round(tab[[k]], arred[[k]])
  rownames(tab) <- NULL
  tab
}

# Scatterplot de theta estimado x theta real por tempo (t = 0, 1, ..., T-1)
salvar_dispersao_thetas <- function(fit, verd, arquivo) {
  res <- extrair_resumo_theta(fit, verd)
  metricas <- do.call(rbind, lapply(sort(unique(res$tempo)), function(tp) {
    sub <- res[res$tempo == tp, ]
    m   <- avaliar_recuperacao(sub$verdadeiro, sub$mean)
    data.frame(
      tempo = tp,
      painel = sprintf("t = %d | r = %s | RMSE = %s",
                       tp, virgula(m[["correlacao"]], 3), virgula(m[["RMSE"]], 3))
    )
  }))
  res <- merge(res, metricas, by = "tempo", sort = FALSE)
  res$painel <- factor(res$painel, levels = metricas$painel)
  res$grupo  <- factor(ifelse(res$usa_ia == 1L, "IA", "Controle"), levels = c("IA", "Controle"))

  p <- ggplot2::ggplot(res, ggplot2::aes(verdadeiro, mean, colour = grupo)) +
    ggplot2::geom_abline(linetype = "dashed", colour = "grey40") +
    ggplot2::geom_point(size = 2, alpha = 0.8) +
    ggplot2::facet_wrap(~ painel, nrow = 1) +
    ggplot2::scale_colour_manual(values = c(IA = "#1B9E77", Controle = "#D95F02")) +
    ggplot2::labs(x = expression(theta[real]), y = expression(hat(theta)~"(EAP Stan)"),
                  colour = "Grupo") +
    tema_diag()
  if (!is.null(arquivo)) {
    ggplot2::ggsave(arquivo, p, width = 3.8 * nrow(metricas), height = 4.2, dpi = 150, bg = "white")
  }
  p
}

# Scatterplot dos efeitos individuais (phi_ia; d_hm_ia no m2; d_hm_ia por tempo no m3)
salvar_dispersao_efeitos <- function(fit, verd, config, arquivo) {
  idx <- verd$idx_ia
  # No m3 ha ate 3 paineis lado a lado: o titulo quebra em 2 linhas para caber
  sep <- if (config$modelo == "m3") "\n" else " | "
  painel <- function(nome, verdadeiro, estimado) {
    m <- avaliar_recuperacao(verdadeiro, estimado)
    data.frame(
      painel     = sprintf("%s%sr = %s | RMSE = %s", nome, sep,
                           virgula(m[["correlacao"]], 3), virgula(m[["RMSE"]], 3)),
      verdadeiro = verdadeiro,
      estimado   = estimado
    )
  }

  dfs <- list()
  if (config$modelo != "m3") {
    dfs[[1]] <- painel("phi (IA)", verd$phi[idx], fit$summary("phi_ia")$mean)
  }
  if (config$modelo == "m2") {
    dfs[[2]] <- painel("delta_hm (IA)", verd$delta_hm[idx], fit$summary("d_hm_ia")$mean)
  }
  if (config$modelo == "m3") {
    res <- resumo_efeitos_m3(fit, verd)
    dfs <- lapply(split(res, res$tempo), function(s) {
      painel(sprintf("delta_hm t=%d (IA)", s$tempo[1]), s$verdadeiro, s$mean)
    })
  }

  df <- do.call(rbind, dfs)
  df$painel <- factor(df$painel, levels = unique(df$painel))
  p <- ggplot2::ggplot(df, ggplot2::aes(verdadeiro, estimado)) +
    ggplot2::geom_abline(linetype = "dashed", colour = "grey40") +
    ggplot2::geom_point(size = 2, alpha = 0.8, colour = "#1B9E77") +
    ggplot2::facet_wrap(~ painel, scales = "free") +
    ggplot2::labs(x = "Verdadeiro", y = "Estimado (EAP Stan)") +
    tema_diag()
  if (!is.null(arquivo)) {
    ggplot2::ggsave(arquivo, p, width = 4.8 * length(dfs), height = 4.5, dpi = 150, bg = "white")
  }
  p
}

# Mapa de calor dos IC 90% dos efeitos individuais do m3 (df vem de intervalos_m3()).
# Linhas = itens (J), colunas = tempo (t), um painel por versao do modelo e por T.
#   valor = "cobertura": cinza no nivel nominal (90%), vermelho abaixo e azul acima
#   valor = "largura":   quanto mais escuro, mais largo o intervalo
# O * depois do J marca os cenarios em que o mirt nao convergiu.
# Com suave = TRUE, as cores sao mais claras e vao do branco ao vermelho (cobertura abaixo
# de 90%) ou ao azul (largura). `minimo` e onde comeca a escala de cobertura, e `paineis`
# da o titulo do painel de cada df$prior_delta.
salvar_mapa_calor_m3 <- function(df, valor = c("cobertura", "largura"), arquivo, familia = "sans",
                                 suave = FALSE, minimo = 0.5,
                                 paineis = c(normal = "'Sem hierarquia'",
                                             hierarquica = "'Com hierarquia ('*sigma*')'",
                                             sigma_t = "'Com hierarquia ('*sigma[t]*')'")) {
  valor     <- match.arg(valor)
  df$painel <- factor(paineis[df$prior_delta], levels = paineis)
  df$linha  <- paste0(df$J, ifelse(df$mirt_convergiu, "", "*"))
  df$linha  <- factor(df$linha, levels = rev(unique(df$linha[order(df$J)])))
  df$grupo  <- factor(sprintf("T == %d", df$T))
  df$tempo  <- factor(df$tempo)

  if (valor == "cobertura") {
    # Limites simetricos em torno de 0,9: desvios iguais recebem a mesma intensidade
    paleta  <- scales::gradient_n_pal(c("#ec4647", "#efefef", "#257de0"), c(minimo, 0.9, 1.8 - minimo))
    limites <- c(minimo, 1)
    marcas  <- seq(minimo, 1, if (minimo < 0.5) 0.2 else 0.1)
    rotulo  <- function(x) sprintf("%.0f%%", floor(100 * x + 0.5))
    legenda <- function(x) paste0(ifelse(x == limites[1], "\u2264 ", ""), rotulo(x))
    titulo  <- "Cobertura do IC 90%"
  } else {
    limites <- range(df$largura)
    paleta  <- scales::gradient_n_pal(c("#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac"),
                                      seq(limites[1], limites[2], length.out = 6))
    marcas  <- ggplot2::waiver()
    rotulo  <- function(x) virgula(x, 2)
    legenda <- function(x) virgula(x, 1)
    titulo  <- "Largura do IC 90%"
  }
  if (suave) {
    paleta <- if (valor == "cobertura") scales::gradient_n_pal(c("indianred", "white", "white"), c(minimo, 0.9, 1))
              else scales::gradient_n_pal(c("white", "steelblue"), limites)
  }
  df$valor <- df[[valor]]
  # Texto claro so nas celulas escuras (luminancia relativa do fundo)
  rgb_lin  <- (grDevices::col2rgb(paleta(scales::squish(df$valor, limites))) / 255)^2.2
  df$tinta <- ifelse(colSums(rgb_lin * c(0.2126, 0.7152, 0.0722)) > 0.23, "#191919", "#ffffff")

  p <- ggplot2::ggplot(df, ggplot2::aes(tempo, linha)) +
    ggplot2::geom_tile(ggplot2::aes(fill = valor), colour = if (suave) "grey60" else "white",
                       linewidth = if (suave) 0.25 else 0.8) +
    ggplot2::geom_text(ggplot2::aes(label = rotulo(valor), colour = tinta), size = 3, family = familia) +
    ggplot2::facet_grid(grupo ~ painel, scales = "free_y", space = "free_y",
                        labeller = ggplot2::label_parsed) +
    ggplot2::scale_fill_gradientn(
      colours = paleta(seq(limites[1], limites[2], length.out = 64)), limits = limites,
      breaks = marcas, labels = legenda, oob = scales::squish
    ) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::labs(x = "Tempo (t)", y = "Itens (J)", fill = titulo) +
    ggplot2::theme_minimal(base_size = 10, base_family = familia) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      panel.spacing = ggplot2::unit(10, "pt"), strip.text.y = ggplot2::element_text(angle = 0),
      legend.position = "bottom", legend.title = ggplot2::element_text(vjust = 0.85),
      legend.key.width = ggplot2::unit(34, "pt"), legend.key.height = ggplot2::unit(7, "pt")
    )
  if (!is.null(arquivo)) {
    ggplot2::ggsave(arquivo, p, width = 6.3, height = 3.6, dpi = 400, bg = "white")
  }
  p
}

# Lag plot (sorteio t vs t+1) dos parametros globais
salvar_lag_plot <- function(fit, pars, arquivo) {
  nomes <- rotulos_globais(pars)
  d <- fit$draws(pars)
  n <- dim(d)[1]
  pares <- do.call(rbind, lapply(seq_along(pars), function(k) do.call(rbind, lapply(seq_len(dim(d)[2]), function(ch) {
    x <- as.vector(d[, ch, pars[k]])
    data.frame(par = nomes[k], agora = x[-n], seguinte = x[-1])
  }))))
  pares$par <- factor(pares$par, levels = nomes)
  r <- sapply(nomes, function(nm) with(pares[pares$par == nm, ], cor(agora, seguinte)))
  rot <- data.frame(par = factor(nomes, levels = nomes), x = -Inf, y = Inf,
                    texto = paste("correlacao =", virgula(r)))
  p <- ggplot2::ggplot(pares, ggplot2::aes(agora, seguinte)) +
    ggplot2::geom_point(size = 0.5, alpha = 0.25, colour = "grey25") +
    ggplot2::geom_abline(linetype = "dashed", colour = "#D95F02") +
    ggplot2::geom_text(data = rot, ggplot2::aes(x, y, label = texto),
                       hjust = -0.1, vjust = 1.5, inherit.aes = FALSE) +
    ggplot2::facet_wrap(~ par, scales = "free", labeller = ggplot2::label_parsed) +
    ggplot2::labs(x = "Sorteio t", y = "Sorteio t + 1") +
    tema_diag()
  if (!is.null(arquivo)) {
    ggplot2::ggsave(arquivo, p, width = max(5, 4.2 * length(pars)), height = 4.2, dpi = 150, bg = "white")
  }
  p
}

# Traceplot dos parametros globais com um painel por cadeia
salvar_traceplot_globais <- function(fit, verd, pars, arquivo) {
  d     <- posterior::as_draws_df(fit$draws(pars))
  nomes <- rotulos_globais(pars)
  vals  <- verdadeiros_globais(verd, pars)
  cadeias <- do.call(rbind, lapply(seq_along(pars), function(k) {
    data.frame(
      cadeia   = factor(paste("Cadeia", d$.chain)),
      iteracao = d$.iteration,
      valor    = d[[pars[k]]],
      par      = factor(nomes[k], levels = nomes)
    )
  }))
  verd_df <- data.frame(par = factor(nomes, levels = nomes), valor = vals)
  verd_df <- verd_df[!is.na(verd_df$valor), , drop = FALSE]

  p <- ggplot2::ggplot(cadeias, ggplot2::aes(iteracao, valor, colour = cadeia)) +
    ggplot2::geom_line(linewidth = 0.3) +
    ggplot2::facet_grid(par ~ cadeia, scales = "free_y", switch = "y",
                        labeller = ggplot2::labeller(par = ggplot2::label_parsed)) +
    ggplot2::scale_colour_brewer(palette = "Dark2", guide = "none") +
    ggplot2::labs(x = "Iteracao", y = NULL) +
    tema_diag()
  if (nrow(verd_df) > 0) {
    p <- p + ggplot2::geom_hline(data = verd_df, ggplot2::aes(yintercept = valor),
                                 linetype = "dashed", inherit.aes = FALSE)
  }
  if (!is.null(arquivo)) {
    ggplot2::ggsave(arquivo, p, width = 11, height = max(3.5, 2.4 * length(pars)), dpi = 150, bg = "white")
  }
  p
}

# ACF dos parametros globais por cadeia
salvar_acf_globais <- function(fit, pars, arquivo, lag_max = 30) {
  a <- acf_por_cadeia(fit, pars, lag_max)
  n <- dim(fit$draws(pars[1]))[1]
  a$par    <- factor(a$par, levels = pars, labels = rotulos_globais(pars))
  a$cadeia <- factor(paste("Cadeia", a$cadeia))
  p <- ggplot2::ggplot(a, ggplot2::aes(lag, acf)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_hline(yintercept = c(-1, 1) * 1.96 / sqrt(n), linetype = "dashed", colour = "#1F78B4") +
    ggplot2::geom_segment(ggplot2::aes(xend = lag, yend = 0), linewidth = 0.6) +
    ggplot2::facet_grid(par ~ cadeia, switch = "y",
                        labeller = ggplot2::labeller(par = ggplot2::label_parsed)) +
    ggplot2::labs(x = "Lag", y = NULL) +
    tema_diag()
  if (!is.null(arquivo)) {
    ggplot2::ggsave(arquivo, p, width = 11, height = max(3.5, 2.4 * length(pars)), dpi = 150, bg = "white")
  }
  p
}

# Histogramas de R-hat e ESS para todos os parametros do modelo
salvar_rhat_ess_hist <- function(conv_df, n_draws_total, arquivo) {
  df <- rbind(
    data.frame(metrica = "R-hat (Gelman-Rubin)", valor = conv_df$rhat),
    data.frame(metrica = "ESS bulk", valor = conv_df$ess_bulk)
  )
  refs <- data.frame(
    metrica = c("R-hat (Gelman-Rubin)", "ESS bulk", "ESS bulk"),
    xint    = c(1.01, 400, 0.5 * n_draws_total),
    cor     = c("#D95F02", "#D95F02", "#1F78B4")
  )
  p <- ggplot2::ggplot(df, ggplot2::aes(valor)) +
    ggplot2::geom_histogram(bins = 30, fill = "grey60", colour = "white") +
    ggplot2::geom_vline(data = refs, ggplot2::aes(xintercept = xint),
                        linetype = "dashed", colour = refs$cor) +
    ggplot2::facet_wrap(~ metrica, scales = "free") +
    ggplot2::labs(
      x = NULL, y = "Parametros",
      subtitle = sprintf("R-hat max = %s | ESS bulk min = %s (ref. laranja: 1,01 e 400; azul: 50%% de %d sorteios)",
                         virgula(max(conv_df$rhat, na.rm = TRUE), 4),
                         virgula(min(conv_df$ess_bulk, na.rm = TRUE), 0),
                         n_draws_total)
    ) +
    tema_diag()
  if (!is.null(arquivo)) {
    ggplot2::ggsave(arquivo, p, width = 10, height = 4.5, dpi = 150, bg = "white")
  }
  p
}

# Seleciona os k individuos/tempos com MAIOR R-hat e os k com MAIOR |theta - theta_hat|
escolher_thetas_diagnostico <- function(fit, verd, k = 3L) {
  res <- extrair_resumo_theta(fit, verd)
  top_rhat <- head(res[order(-res$rhat), ], k)
  top_rhat$criterio <- "Maior R-hat"

  top_diff <- head(res[order(-res$erro_abs), ], k)
  top_diff$criterio <- "Maior |theta - theta_hat|"

  esc <- rbind(top_rhat, top_diff)
  esc$painel <- sprintf(
    "%s: %s (t=%d)\nR-hat %s | ESS %s | real %s vs est %s",
    esc$criterio, esc$variable, esc$tempo,
    virgula(esc$rhat, 3), virgula(esc$ess_bulk, 0),
    virgula(esc$verdadeiro, 2), virgula(esc$mean, 2)
  )
  rownames(esc) <- NULL
  esc
}

# Traceplots dos individuos selecionados (maior R-hat e maior |theta - theta_hat|)
salvar_cadeias_selecionadas <- function(fit, esc, arquivo) {
  vars_uniq <- unique(esc$variable)
  d <- posterior::as_draws_df(fit$draws(vars_uniq))
  long <- do.call(rbind, lapply(seq_len(nrow(esc)), function(idx) {
    v <- esc$variable[idx]
    data.frame(
      painel   = esc$painel[idx],
      cadeia   = factor(d$.chain),
      iteracao = d$.iteration,
      valor    = d[[v]]
    )
  }))
  long$painel <- factor(long$painel, levels = esc$painel)
  verd_df <- data.frame(painel = factor(esc$painel, levels = esc$painel),
                        valor  = esc$verdadeiro)

  p <- ggplot2::ggplot(long, ggplot2::aes(iteracao, valor, colour = cadeia)) +
    ggplot2::geom_line(linewidth = 0.25, alpha = 0.7) +
    ggplot2::geom_hline(data = verd_df, ggplot2::aes(yintercept = valor),
                        linetype = "dashed", inherit.aes = FALSE) +
    ggplot2::facet_wrap(~ painel, ncol = 3, scales = "free_y") +
    ggplot2::scale_colour_brewer(palette = "Dark2") +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(linewidth = 1.5, alpha = 1))) +
    ggplot2::labs(x = "Iteracao", y = NULL, colour = "Cadeia") +
    tema_diag() +
    ggplot2::theme(strip.text = ggplot2::element_text(size = 8.5))
  if (!is.null(arquivo)) {
    ggplot2::ggsave(arquivo, p, width = 12, height = 6.5, dpi = 150, bg = "white")
  }
  p
}

# ACF dos individuos selecionados (media das cadeias ou por cadeia)
salvar_acf_selecionadas <- function(fit, esc, arquivo, lag_max = 30) {
  vars_uniq <- unique(esc$variable)
  a_raw <- acf_por_cadeia(fit, vars_uniq, lag_max)
  n <- dim(fit$draws(vars_uniq[1]))[1]
  a <- do.call(rbind, lapply(seq_len(nrow(esc)), function(idx) {
    sub <- a_raw[a_raw$par == esc$variable[idx], ]
    sub$painel <- esc$painel[idx]
    sub
  }))
  a$painel <- factor(a$painel, levels = esc$painel)
  a$cadeia <- factor(a$cadeia)

  p <- ggplot2::ggplot(a, ggplot2::aes(lag, acf, colour = cadeia)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_hline(yintercept = c(-1, 1) * 1.96 / sqrt(n), linetype = "dashed", colour = "#1F78B4") +
    ggplot2::geom_line(linewidth = 0.5, alpha = 0.8) +
    ggplot2::facet_wrap(~ painel, ncol = 3) +
    ggplot2::scale_colour_brewer(palette = "Dark2") +
    ggplot2::labs(x = "Lag", y = "ACF", colour = "Cadeia") +
    tema_diag() +
    ggplot2::theme(strip.text = ggplot2::element_text(size = 8.5))
  if (!is.null(arquivo)) {
    ggplot2::ggsave(arquivo, p, width = 12, height = 6.5, dpi = 150, bg = "white")
  }
  p
}
