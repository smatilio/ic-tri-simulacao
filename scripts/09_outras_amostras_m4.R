# Repete o teste do Modelo 4 com outras amostras. A grade (06) usa uma amostra so, com 6
# usuarios de IA no grupo de theta_0 mais baixo: com tao poucas pessoas, o que aparece em
# cada grupo pode ser acaso.
#
# Um cenario (15 itens, 3 tempos) e uma versao de cada modelo (m2 e m3 com hierarquia).
# Cada amostra e ajustada com os dados do m4 e, para comparar, com os do m3, que tem as
# mesmas pessoas, os mesmos itens e as mesmas respostas em t = 0.
#
# Uso: Sys.setenv(SEEDS = "101,102,103"); source("scripts/09_outras_amostras_m4.R")
# Cada seed gera, em output/m4_outras_amostras, um seed<k>.csv com o theta de cada pessoa e um
# ganho_seed<k>.csv com o ganho medio de cada grupo nos dados do m4. Sem SEEDS, nao ajusta
# nada: so mostra o ganho medio de cada grupo com as amostras que ja estao prontas.
source("R/config.R")
source("R/funcoes.R")
source("R/simuladores.R")

seeds <- as.integer(strsplit(Sys.getenv("SEEDS"), ",")[[1]])
pasta <- "output/m4_outras_amostras"
dir.create(pasta, recursive = TRUE, showWarnings = FALSE)

config$n_itens  <- 15L
config$n_tempos <- 3L
ajustes <- list(c("m1", "global"), c("m2", "hierarquica"), c("m3", "hierarquica"))

if (length(seeds) > 0L) {
  library(cmdstanr)
  library(mirt)
  mods <- lapply(ajustes, function(v) compilar_modelo_stan(arquivo_stan_para(v[1], v[2])))
}

# Ganho medio dos usuarios de IA desde t = 0 em cada grupo de theta_0 e diferenca entre o grupo
# de baixo e o de cima ("1-3"): valor verdadeiro, media a posteriori e IC 90%
resumir_ganho <- function(fit, verd) {
  draws <- unclass(fit$draws("theta", format = "draws_matrix"))
  grupo_ia <- split(verd$idx_ia, verd$grupo[verd$idx_ia])
  do.call(rbind, lapply(seq_len(ncol(verd$theta) - 1L), function(t) {
    real <- sapply(grupo_ia, function(i) mean(verd$theta[i, t + 1L] - verd$theta[i, 1L]))
    post <- sapply(grupo_ia, function(i) {
      rowMeans(draws[, sprintf("theta[%d,%d]", i, t + 1L), drop = FALSE] -
                 draws[, sprintf("theta[%d,1]", i), drop = FALSE])
    })
    real <- c(real, "1-3" = real[["1"]] - real[["3"]])
    post <- cbind(post, "1-3" = post[, "1"] - post[, "3"])
    data.frame(tempo = t, grupo = names(real), verdadeiro = real, mean = colMeans(post),
               q5 = apply(post, 2, quantile, 0.05), q95 = apply(post, 2, quantile, 0.95), row.names = NULL)
  }))
}

for (seed in seeds) {
  config$seed <- seed
  sims <- lapply(c(m4 = "m4", m3 = "m3"), function(dados) {
    config$dados <- dados
    simular_cenario(config)
  })

  # a e b estimados em t = 0, com a mesma salvaguarda da etapa 02
  x_0 <- sims$m4$dados$X[1, , ]
  colnames(x_0) <- paste0("item", seq_len(ncol(x_0)))
  mod0   <- mirt(x_0, 1, itemtype = "2PL", verbose = FALSE, technical = list(NCYCLES = 2000))
  pars   <- coef(mod0, IRTpars = TRUE, simplify = TRUE)$items
  a_hat  <- as.numeric(pars[, "a"])
  b_hat  <- as.numeric(pars[, "b"])
  a_fixo <- ifelse(is.finite(a_hat) & a_hat > 0.05, a_hat, 0.05)
  b_fixo <- ifelse(is.finite(b_hat), pmin(pmax(b_hat, -6), 6), 0)
  theta0_mirt <- as.numeric(fscores(mod0, method = "EAP")[, 1])

  linhas <- list()
  ganhos <- list()
  for (dados in names(sims)) for (k in seq_along(ajustes)) {
    v     <- ajustes[[k]]
    verd  <- sims[[dados]]$verdadeiros
    d     <- sims[[dados]]$dados
    d$phi_alpha <- config$phi_alpha   # os dados do m3 nao levam phi, mas o m1 e o m2 pedem
    d$phi_beta  <- config$phi_beta
    set.seed(seed)
    # Metade das iteracoes da grade, para caber mais amostras no mesmo tempo
    fit <- mods[[k]]$sample(
      data = c(d, list(a_fixo = a_fixo, b_fixo = b_fixo)),
      chains = 4, parallel_chains = 4, threads_per_chain = 1,
      iter_warmup = 500, iter_sampling = 500, adapt_delta = config$stan$adapt_delta, seed = seed,
      init = inits_para_modelo(v[1], v[2], d$N, d$N_ia, theta0_mirt, d$T),
      refresh = 0, show_messages = FALSE, sig_figs = 6
    )
    res <- extrair_resumo_theta(fit, verd)
    linhas[[length(linhas) + 1L]] <- data.frame(
      seed = seed, dados = dados, modelo = v[1], prior_delta = v[2],
      mirt_convergiu = isTRUE(extract.mirt(mod0, "converged")),
      pessoa = res$i, tempo = res$tempo, usa_ia = res$usa_ia,
      grupo = sims$m4$verdadeiros$grupo[res$i],
      res[c("verdadeiro", "mean", "q5", "q95", "rhat", "ess_bulk")],
      divergencias = sum(fit$diagnostic_summary(quiet = TRUE)$num_divergent), row.names = NULL
    )
    if (dados == "m4") {
      ganhos[[k]] <- data.frame(seed = seed, modelo = v[1], mirt_convergiu = isTRUE(extract.mirt(mod0, "converged")),
                                resumir_ganho(fit, verd))
    }
  }
  write.csv2(do.call(rbind, linhas), file.path(pasta, sprintf("seed%d.csv", seed)), row.names = FALSE)
  write.csv2(do.call(rbind, ganhos), file.path(pasta, sprintf("ganho_seed%d.csv", seed)), row.names = FALSE)
  message("Amostra ", seed, " pronta.")
}

# Ganho medio dos usuarios de IA de t = 0 a t = 1, por grupo de theta_0, nos dados do m4:
# media das amostras em que o mirt convergiu
arquivos <- list.files(pasta, "^seed[0-9]+\\.csv$", full.names = TRUE)
if (length(arquivos) > 0L) {
  d <- do.call(rbind, lapply(arquivos, read.csv2))
  d <- d[d$dados == "m4" & d$usa_ia == 1L & d$mirt_convergiu, ]
  g <- merge(d[d$tempo == 0L, ], d[d$tempo == 1L, ], by = c("seed", "modelo", "pessoa", "grupo"))
  g$real     <- g$verdadeiro.y - g$verdadeiro.x
  g$estimado <- g$mean.y - g$mean.x
  g <- aggregate(cbind(real, estimado) ~ seed + modelo + grupo, g, mean)   # media de cada amostra
  ganho <- cbind(real = tapply(g$real, g$grupo, mean), tapply(g$estimado, list(g$grupo, g$modelo), mean))
  rownames(ganho) <- c("abaixo de -1", "entre -1 e 1", "acima de 1")
  message(sprintf("Ganho medio em t = 1 (%d de %d amostras, com mirt convergido):",
                  length(unique(g$seed)), length(arquivos)))
  print(round(ganho, 2))
}
