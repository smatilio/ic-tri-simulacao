# Funcoes modulares de geracao de dados (um simulador por arquitetura)
#
# Contrato de retorno padronizado para permitir desenvolvimento em paralelo:
# Toda funcao simular_m*() deve retornar uma lista com:
#   - modelo:      string identificando o modelo ("m1", "m2", "m3", "m4")
#   - verdadeiros: lista com theta (matriz N x T), theta_0, it, idx_ia,
#                  phi, delta_hm, mu_delta, sigma_delta, delta_h, a, b
#   - dados:       lista pronta para o Stan (N, J, T, X [T, N, J], I,
#                  N_ia, idx_ia, phi_alpha, phi_beta)
#
# O m3 nao tem phi: nele phi fica NA, delta_hm vira matriz N x (T - 1),
# mu_delta tem um valor por tempo e os dados nao levam phi_alpha e phi_beta.
#
# O m4 e so um gerador de dados: quem ajusta e o m1, o m2 ou o m3. Por isso os dados
# dele levam phi_alpha e phi_beta, e os verdadeiros trazem tambem o grupo de cada pessoa.


# Helper interno: gera matrizes de resposta X[T, N, J] a partir de theta (N x T)
gerar_respostas_tempos <- function(theta_mat, a, b) {
  n_ind    <- nrow(theta_mat)
  n_tempos <- ncol(theta_mat)
  n_itens  <- length(a)
  X <- array(0L, dim = c(n_tempos, n_ind, n_itens))
  for (t in seq_len(n_tempos)) {
    X[t, , ] <- simular_x(calcular_p(theta_mat[, t], a, b))
  }
  X
}


# Modelo 1 (Base - aprendizado homogeneo inicial positivo) ---------------------
# t = 0:     theta_{i0}
# t = 1:     theta_{i0} + I_i * delta_hm + delta_h
# t = 2:     theta_{i0} + I_i * delta_hm * phi_i + 2 * delta_h
# t = 3:     theta_{i0} + I_i * delta_hm * phi_i^2 + 3 * delta_h
# Geral t>=1: theta_{it} = theta_{i0} + I_i * delta_hm * phi_i^(t-1) + t * delta_h
simular_m1 <- function(n_ind, n_itens, n_tempos = 3L, p_uso = 0.9,
                       delta_hm = 0.5, delta_h = 0.1,
                       phi_alpha = 2, phi_beta = 2, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  stopifnot(n_tempos >= 2L, delta_hm > 0)

  theta_0 <- rnorm(n_ind, 0, 1)
  it      <- rbinom(n_ind, 1, p_uso)
  if (sum(it) == 0L) stop("Nenhum usuario de IA sorteado (sum(it) == 0). Ajuste seed ou p_uso.")
  phi     <- rbeta(n_ind, phi_alpha, phi_beta)
  a       <- rlnorm(n_itens, 0, 0.18)
  b       <- rnorm(n_itens, 0, 1)

  theta_mat <- matrix(0, nrow = n_ind, ncol = n_tempos)
  colnames(theta_mat) <- paste0("t", seq_len(n_tempos) - 1L)
  theta_mat[, 1] <- theta_0
  for (t in 2:n_tempos) {
    passo <- t - 1L
    fator <- if (passo == 1L) rep(1, n_ind) else phi^(passo - 1L)
    theta_mat[, t] <- theta_0 + it * delta_hm * fator + passo * delta_h
  }

  X      <- gerar_respostas_tempos(theta_mat, a, b)
  idx_ia <- which(it == 1L)

  verdadeiros <- list(
    theta       = theta_mat,
    theta_0     = theta_0,
    it          = it,
    idx_ia      = idx_ia,
    phi         = phi,
    delta_hm    = delta_hm,
    mu_delta    = NA_real_,
    sigma_delta = NA_real_,
    delta_h     = delta_h,
    a           = a,
    b           = b
  )
  dados <- list(
    N         = as.integer(n_ind),
    J         = as.integer(n_itens),
    T         = as.integer(n_tempos),
    X         = X,
    I         = as.integer(it),
    N_ia      = as.integer(length(idx_ia)),
    idx_ia    = as.array(as.integer(idx_ia)),
    phi_alpha = phi_alpha,
    phi_beta  = phi_beta
  )
  list(modelo = "m1", verdadeiros = verdadeiros, dados = dados)
}


# Modelo 2 (Ganho variavel por pessoa com sinal fixo controlado por delta_i) ---
# t = 0:     theta_{i0}
# t = 1:     theta_{i0} + I_i * delta_i^{hm} + delta_h
# t = 2:     theta_{i0} + I_i * delta_i^{hm} * phi_i + 2 * delta_h
# t = 3:     theta_{i0} + I_i * delta_i^{hm} * phi_i^2 + 3 * delta_h
# Geral t>=1: theta_{it} = theta_{i0} + I_i * delta_i^{hm} * phi_i^(t-1) + t * delta_h
# delta_i^{hm} ~ N(mu_delta, sigma_delta) em R; phi_i ~ Beta(phi_alpha, phi_beta) em (0, 1)
simular_m2 <- function(n_ind, n_itens, n_tempos = 3L, p_uso = 0.9,
                       mu_delta = 0.5, sigma_delta = 0.5, delta_h = 0.1,
                       phi_alpha = 2, phi_beta = 2, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  stopifnot(n_tempos >= 2L, sigma_delta > 0)

  theta_0  <- rnorm(n_ind, 0, 1)
  it       <- rbinom(n_ind, 1, p_uso)
  if (sum(it) == 0L) stop("Nenhum usuario de IA sorteado (sum(it) == 0). Ajuste seed ou p_uso.")
  delta_hm <- rnorm(n_ind, mu_delta, sigma_delta)
  phi      <- rbeta(n_ind, phi_alpha, phi_beta)
  a        <- rlnorm(n_itens, 0, 0.18)
  b        <- rnorm(n_itens, 0, 1)

  theta_mat <- matrix(0, nrow = n_ind, ncol = n_tempos)
  colnames(theta_mat) <- paste0("t", seq_len(n_tempos) - 1L)
  theta_mat[, 1] <- theta_0
  for (t in 2:n_tempos) {
    passo <- t - 1L
    fator <- if (passo == 1L) rep(1, n_ind) else phi^(passo - 1L)
    theta_mat[, t] <- theta_0 + it * delta_hm * fator + passo * delta_h
  }

  X      <- gerar_respostas_tempos(theta_mat, a, b)
  idx_ia <- which(it == 1L)

  verdadeiros <- list(
    theta       = theta_mat,
    theta_0     = theta_0,
    it          = it,
    idx_ia      = idx_ia,
    phi         = phi,
    delta_hm    = delta_hm,
    mu_delta    = mu_delta,
    sigma_delta = sigma_delta,
    delta_h     = delta_h,
    a           = a,
    b           = b
  )
  dados <- list(
    N         = as.integer(n_ind),
    J         = as.integer(n_itens),
    T         = as.integer(n_tempos),
    X         = X,
    I         = as.integer(it),
    N_ia      = as.integer(length(idx_ia)),
    idx_ia    = as.array(as.integer(idx_ia)),
    phi_alpha = phi_alpha,
    phi_beta  = phi_beta
  )
  list(modelo = "m2", verdadeiros = verdadeiros, dados = dados)
}


# Modelo 3 (efeito livre por pessoa e por tempo) ------------------------------
# t = 0:      theta_{i0}
# t >= 1:     theta_{it} = theta_{i0} + I_i * delta_{i,t}^{hm} + t * delta_h
# Sem phi: o efeito de cada tempo e um parametro proprio, de qualquer sinal,
# entao aparecem os padroes + -, + + e - - entre os tempos.
# delta_{i,t}^{hm} ~ N(mu_delta_t[t], sigma_delta), independente entre tempos.
# O padrao mu_delta_t = (0,5; 0,25; 0,15) repete a trajetoria media do M1 com
# phi ~ Beta(2, 2), ja que E[phi] = 0,5 e E[phi^2] = 0,3.
simular_m3 <- function(n_ind, n_itens, n_tempos = 3L, p_uso = 0.9,
                       mu_delta_t = c(0.5, 0.25, 0.15), sigma_delta = 0.5,
                       delta_h = 0.1, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n_passos <- n_tempos - 1L
  stopifnot(n_tempos >= 2L, sigma_delta > 0, length(mu_delta_t) >= n_passos)
  mu_delta_t <- mu_delta_t[seq_len(n_passos)]

  # Mesma ordem de sorteio do M1 e do M2: com a mesma seed, theta_0 e quem usa IA coincidem
  theta_0 <- rnorm(n_ind, 0, 1)
  it      <- rbinom(n_ind, 1, p_uso)
  if (sum(it) == 0L) stop("Nenhum usuario de IA sorteado (sum(it) == 0). Ajuste seed ou p_uso.")
  # Coluna t = efeito no tempo t; sorteado para todos, mas so conta para quem usa IA
  delta_hm <- matrix(rnorm(n_ind * n_passos, rep(mu_delta_t, each = n_ind), sigma_delta),
                     nrow = n_ind, dimnames = list(NULL, paste0("t", seq_len(n_passos))))
  a <- rlnorm(n_itens, 0, 0.18)
  b <- rnorm(n_itens, 0, 1)

  # Vetores de tamanho N reciclam por coluna: `it` zera o efeito de quem nao usa IA
  passos    <- rep(seq_len(n_passos) * delta_h, each = n_ind)
  theta_mat <- cbind(theta_0, theta_0 + it * delta_hm + passos, deparse.level = 0)
  colnames(theta_mat) <- paste0("t", seq_len(n_tempos) - 1L)

  X      <- gerar_respostas_tempos(theta_mat, a, b)
  idx_ia <- which(it == 1L)

  verdadeiros <- list(
    theta       = theta_mat,
    theta_0     = theta_0,
    it          = it,
    idx_ia      = idx_ia,
    phi         = NA_real_,
    delta_hm    = delta_hm,
    mu_delta    = mu_delta_t,
    sigma_delta = sigma_delta,
    delta_h     = delta_h,
    a           = a,
    b           = b
  )
  dados <- list(
    N      = as.integer(n_ind),
    J      = as.integer(n_itens),
    T      = as.integer(n_tempos),
    X      = X,
    I      = as.integer(it),
    N_ia   = as.integer(length(idx_ia)),
    idx_ia = as.array(as.integer(idx_ia))
  )
  list(modelo = "m3", verdadeiros = verdadeiros, dados = dados)
}


# Modelo 4 (o efeito da IA depende da habilidade inicial; so gera dados) ------
# Mesma equacao do M3: theta_{it} = theta_{i0} + I_i * delta_{i,t}^{hm} + t * delta_h
# Mas cada grupo de theta_{i0} tem a sua normal (g = 1: abaixo de -1; g = 2: entre
# -1 e 1; g = 3: acima de 1):
#   delta_{i,t}^{hm} ~ N(mu_delta_grupo[g_i, t], sigma_delta_grupo[g_i])
# Com os tres grupos iguais, os dados sao exatamente os do M3.
simular_m4 <- function(n_ind, n_itens, n_tempos = 3L, p_uso = 0.9,
                       cortes_theta = c(-1, 1),
                       mu_delta_grupo = rbind(c(0.80, 0.40, 0.24),
                                              c(0.50, 0.25, 0.15),
                                              c(0.20, 0.10, 0.06)),
                       sigma_delta_grupo = c(0.6, 0.5, 0.4), delta_h = 0.1,
                       phi_alpha = 2, phi_beta = 2, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n_passos <- n_tempos - 1L
  n_grupos <- length(cortes_theta) + 1L
  stopifnot(n_tempos >= 2L, !is.unsorted(cortes_theta, strictly = TRUE),
            nrow(mu_delta_grupo) == n_grupos, ncol(mu_delta_grupo) >= n_passos,
            length(sigma_delta_grupo) == n_grupos, all(sigma_delta_grupo > 0))
  mu_delta_grupo <- mu_delta_grupo[, seq_len(n_passos), drop = FALSE]

  # Mesma ordem de sorteio do M3: com a mesma seed, as pessoas, os itens e as respostas
  # em t = 0 coincidem, e a unica diferenca entre os dois e o efeito da IA
  theta_0 <- rnorm(n_ind, 0, 1)
  it      <- rbinom(n_ind, 1, p_uso)
  if (sum(it) == 0L) stop("Nenhum usuario de IA sorteado (sum(it) == 0). Ajuste seed ou p_uso.")
  grupo    <- findInterval(theta_0, cortes_theta) + 1L
  # Media de cada pessoa em cada tempo (N x passos); o desvio padrao recicla por coluna
  delta_hm <- matrix(rnorm(n_ind * n_passos, mu_delta_grupo[grupo, ], sigma_delta_grupo[grupo]),
                     nrow = n_ind, dimnames = list(NULL, paste0("t", seq_len(n_passos))))
  a <- rlnorm(n_itens, 0, 0.18)
  b <- rnorm(n_itens, 0, 1)

  passos    <- rep(seq_len(n_passos) * delta_h, each = n_ind)
  theta_mat <- cbind(theta_0, theta_0 + it * delta_hm + passos, deparse.level = 0)
  colnames(theta_mat) <- paste0("t", seq_len(n_tempos) - 1L)

  X      <- gerar_respostas_tempos(theta_mat, a, b)
  idx_ia <- which(it == 1L)

  # Media e desvio padrao do efeito na populacao toda, juntando os grupos: e o que
  # mu_delta e sigma_delta dos modelos ajustados tentam estimar
  peso        <- diff(c(0, pnorm(cortes_theta), 1))
  mu_delta    <- colSums(peso * mu_delta_grupo)
  sigma_delta <- sqrt(colSums(peso * (sigma_delta_grupo^2 + mu_delta_grupo^2)) - mu_delta^2)

  verdadeiros <- list(
    theta       = theta_mat,
    theta_0     = theta_0,
    it          = it,
    idx_ia      = idx_ia,
    phi         = NA_real_,
    delta_hm    = delta_hm,
    mu_delta    = mu_delta,
    sigma_delta = sigma_delta,
    delta_h     = delta_h,
    a           = a,
    b           = b,
    grupo             = grupo,
    mu_delta_grupo    = mu_delta_grupo,
    sigma_delta_grupo = sigma_delta_grupo
  )
  dados <- list(
    N         = as.integer(n_ind),
    J         = as.integer(n_itens),
    T         = as.integer(n_tempos),
    X         = X,
    I         = as.integer(it),
    N_ia      = as.integer(length(idx_ia)),
    idx_ia    = as.array(as.integer(idx_ia)),
    phi_alpha = phi_alpha,
    phi_beta  = phi_beta
  )
  list(modelo = "m4", verdadeiros = verdadeiros, dados = dados)
}


# Despachante: seleciona a funcao de simulacao conforme config$dados -----------
simular_cenario <- function(config) {
  switch(
    config$dados,
    m1 = simular_m1(
      n_ind     = config$n_ind,
      n_itens   = config$n_itens,
      n_tempos  = config$n_tempos,
      p_uso     = config$p_uso,
      delta_hm  = config$delta_hm,
      delta_h   = config$delta_h,
      phi_alpha = config$phi_alpha,
      phi_beta  = config$phi_beta,
      seed      = config$seed
    ),
    m2 = simular_m2(
      n_ind       = config$n_ind,
      n_itens     = config$n_itens,
      n_tempos    = config$n_tempos,
      p_uso       = config$p_uso,
      mu_delta    = config$mu_delta,
      sigma_delta = config$sigma_delta,
      delta_h     = config$delta_h,
      phi_alpha   = config$phi_alpha,
      phi_beta    = config$phi_beta,
      seed        = config$seed
    ),
    m3 = simular_m3(
      n_ind       = config$n_ind,
      n_itens     = config$n_itens,
      n_tempos    = config$n_tempos,
      p_uso       = config$p_uso,
      mu_delta_t  = config$mu_delta_t,
      sigma_delta = config$sigma_delta,
      delta_h     = config$delta_h,
      seed        = config$seed
    ),
    m4 = simular_m4(
      n_ind             = config$n_ind,
      n_itens           = config$n_itens,
      n_tempos          = config$n_tempos,
      p_uso             = config$p_uso,
      cortes_theta      = config$cortes_theta,
      mu_delta_grupo    = config$mu_delta_grupo,
      sigma_delta_grupo = config$sigma_delta_grupo,
      delta_h           = config$delta_h,
      phi_alpha         = config$phi_alpha,
      phi_beta          = config$phi_beta,
      seed              = config$seed
    ),
    stop("Modelo desconhecido em config$dados: '", config$dados,
         "'. Implementados nesta branch: m1, m2, m3, m4.")
  )
}
