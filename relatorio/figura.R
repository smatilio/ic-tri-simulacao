# Figuras e numeros do relatorio do Modelo 3
# Precisa dos ajustes em output/m3_* e de output/resumo_grade_m3.csv (scripts/06_rodar_grade.R).
# Rode da raiz do projeto: source("relatorio/figura.R")
source("R/funcoes.R")

tab     <- read.csv2("output/resumo_grade_m3.csv")
versoes <- c(normal = "sem hierarquia", hierarquica = "com sigma", sigma_t = "com sigma_t")
ler     <- function(cen, arq) read.csv2(file.path("output", cen, arq))

# Figuras: cobertura e largura dos IC 90% dos efeitos individuais, em cada (J, t)
ic <- intervalos_m3(tab)
invisible(salvar_mapa_calor_m3(ic, "cobertura", "relatorio/mapa_cobertura.png", "serif"))
invisible(salvar_mapa_calor_m3(ic, "largura", "relatorio/mapa_largura.png", "serif"))

# Efeito medio da IA entre os usuarios, por tempo, e a largura da soma dele com t * delta_h
medio <- do.call(rbind, Map(function(cen, v) {
  verd <- readRDS(file.path("output", cen, "simulacao.rds"))$verdadeiros
  s    <- as.matrix(readRDS(file.path("output", cen, "fit_stan.rds"))$draws(c("media_delta", "d_h"), format = "matrix"))
  real <- colMeans(verd$delta_hm[verd$idx_ia, , drop = FALSE])
  do.call(rbind, lapply(seq_along(real), function(t) {
    q <- quantile(s[, t], c(0.05, 0.95))
    data.frame(prior_delta = v, cobre = q[[1]] <= real[t] & real[t] <= q[[2]], largura = q[[2]] - q[[1]],
               largura_soma = diff(quantile(s[, t] + t * s[, "d_h"], c(0.05, 0.95)))[[1]],
               erro = abs(mean(s[, t]) - real[t]))
  }))
}, tab$cenario, tab$prior_delta))

# Desvio padrao dos efeitos (sigma ou sigma_t); o valor verdadeiro e 0,5 em todos os tempos
sigma <- do.call(rbind, lapply(tab$cenario[tab$prior_delta != "normal"], function(cen) {
  g <- ler(cen, "recuperacao_globais.csv")
  cbind(cenario = cen, g[grepl("^sigma_delta", g$variable), c("variable", "mean", "q5", "q95", "coberto_90")])
}))

# Diagnostico: cenarios com T = 4 refeitos com a_j e b_j verdadeiros (ITENS_FIXOS = "verdadeiro")
extra <- tab[tab$T == 4, ]
extra$pasta <- paste0(extra$cenario, "_itens_verdadeiro")
extra <- extra[dir.exists(file.path("output", extra$pasta)), ]
itens_ok <- do.call(rbind, Map(function(cen, v, J) {
  r <- ler(cen, "resultado_stan.csv")
  g <- ler(cen, "recuperacao_globais.csv")
  s <- g$coberto_90[grepl("^sigma_delta", g$variable)]
  data.frame(versao = versoes[[v]], J, cobertura = mean(r$cobertura[grepl("^d_hm_ia", r$parametro)]),
             sigma_cobertos = sum(s), sigma_total = length(s))
}, extra$pasta, extra$prior_delta, extra$J))

# Efeitos individuais: correlacao e REQM, media dos tempos
indiv <- do.call(rbind, Map(function(cen, v, J, T) {
  r <- ler(cen, "resultado_stan.csv")
  r <- r[grepl("^d_hm_ia", r$parametro), ]
  data.frame(versao = versoes[[v]], J, T, r = mean(r$correlacao), reqm = mean(r$RMSE))
}, tab$cenario, tab$prior_delta, tab$J, tab$T))

# Habilidades: correlacao e cobertura, media dos tempos
hab <- function(cen) {
  r <- ler(cen, "resultado_stan.csv")
  colMeans(r[grepl("^theta", r$parametro), c("correlacao", "cobertura")])
}
habil  <- cbind(tab[, c("prior_delta", "J", "T", "mirt_convergiu")], t(sapply(tab$cenario, hab)))
theta0 <- readRDS(file.path("output", tab$cenario[1], "simulacao.rds"))$verdadeiros$theta[, 1]

por_versao <-function(x) factor(versoes[x], versoes)
cat("Convergencia: R-hat maximo", round(max(tab$rhat_max), 3), "| ESS minimo", round(min(tab$ess_bulk_min)),
    "| divergencias", sum(tab$divergencias), "\n\nCobertura e largura dos intervalos individuais\n")
print(aggregate(cbind(cobertura, largura) ~ por_versao(prior_delta), ic, mean), digits = 3)
print(aggregate(cobertura ~ por_versao(prior_delta) + mirt_convergiu, ic, mean), digits = 3)
cat("\nEfeito medio (15 casos por versao)\n")
print(aggregate(cobre ~ por_versao(prior_delta), medio, sum))
print(aggregate(cbind(largura, largura_soma, erro) ~ por_versao(prior_delta), medio, mean), digits = 3)
cat("\nDesvio padrao dos efeitos\n")
print(sigma, digits = 3, row.names = FALSE)
cat("\nT = 4 com os itens verdadeiros\n")
print(itens_ok, digits = 3, row.names = FALSE)
cat("\nEfeitos individuais\n")
print(reshape(indiv, idvar = c("J", "T"), timevar = "versao", direction = "wide"), digits = 3, row.names = FALSE)
cat("\nHabilidades (media verdadeira no tempo 0:", round(mean(theta0), 3), ")\n")
print(habil, digits = 3, row.names = FALSE)
if (nrow(extra) > 0) cat("Cobertura media com T = 4:", round(mean(habil$cobertura[habil$T == 4]), 3),
                         "| com os itens verdadeiros:", round(mean(sapply(extra$pasta, hab)["cobertura", ]), 3), "\n")
