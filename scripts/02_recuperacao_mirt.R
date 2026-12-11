# Etapa 2: estima a e b pelo 2PL (mirt) no tempo 0 para entrar como FIXOS no Stan
library(mirt)
source("R/config.R")
source("R/funcoes.R")

pasta <- pasta_simulacao(config)
sim   <- readRDS(file.path(pasta, "simulacao.rds"))

x_0     <- sim$dados$X[1, , , drop = TRUE]
if (is.null(dim(x_0))) x_0 <- matrix(x_0, nrow = sim$dados$N, ncol = sim$dados$J)
theta_0 <- sim$verdadeiros$theta_0
a_verd  <- sim$verdadeiros$a
b_verd  <- sim$verdadeiros$b

# Checagem de variancia zero (pode ocorrer com amostras pequenas como N = 50)
var_zero <- which(apply(x_0, 2, function(col) length(unique(col)) < 2L))
if (length(var_zero) > 0L) {
  warning("Itens com variancia zero no tempo 0 (N pequeno): ",
          paste(var_zero, collapse = ", "),
          ". O ajuste 2PL do mirt pode falhar ou precisar de outra seed.")
}

colnames(x_0) <- paste0("item", seq_len(ncol(x_0)))
mod0 <- mirt(x_0, 1, itemtype = "2PL", verbose = FALSE,
             technical = list(NCYCLES = 2000))
convergiu <- isTRUE(extract.mirt(mod0, "converged"))
if (!convergiu) {
  warning("mirt nao atingiu convergencia padrao em ", basename(pasta), ".")
}

theta_hat0 <- as.numeric(fscores(mod0, method = "EAP")[, 1])
pars       <- coef(mod0, IRTpars = TRUE, simplify = TRUE)$items
a_hat_raw  <- as.numeric(pars[, "a"])
b_hat_raw  <- as.numeric(pars[, "b"])

# Salvaguarda numerica caso N = 50 gere discriminacao <= 0 ou dificuldade extrema
a_fixo <- ifelse(is.finite(a_hat_raw) & a_hat_raw > 0.05, a_hat_raw, 0.05)
b_fixo <- ifelse(is.finite(b_hat_raw), pmin(pmax(b_hat_raw, -6), 6), 0)
if (any(a_fixo != a_hat_raw) || any(b_fixo != b_hat_raw)) {
  warning("Algum parametro do mirt foi ajustado para evitar valores extremos/negativos no Stan.")
}

resultado <- rbind(
  theta_0 = avaliar_recuperacao(theta_0, theta_hat0),
  a       = avaliar_recuperacao(a_verd, a_fixo),
  b       = avaliar_recuperacao(b_verd, b_fixo)
)
message(sprintf("MIRT (%s) | convergiu = %s", basename(pasta), convergiu))
print(round(resultado, 3))

mirt_est <- list(
  convergiu  = convergiu,
  a_fixo     = a_fixo,
  b_fixo     = b_fixo,
  a_hat_raw  = a_hat_raw,
  b_hat_raw  = b_hat_raw,
  theta_hat0 = theta_hat0
)

saveRDS(mirt_est, file.path(pasta, "mirt_est.rds"))
saveRDS(resultado, file.path(pasta, "resultado_mirt.rds"))
write.csv2(round(resultado, 4), file.path(pasta, "resultado_mirt.csv"))
