# Figuras e numeros do relatorio do Modelo 4
# Precisa dos ajustes em output/m4_* e de output/resumo_grade_m4.csv (scripts/06_rodar_grade.R
# com DADOS = "m4") e das amostras em output/m4_outras_amostras (scripts/09_outras_amostras_m4.R).
# Rode da raiz do projeto: source("relatorio/figura_modelo4.R")
source("R/funcoes.R")

tab     <- read.csv2("output/resumo_grade_m4.csv")
grupos  <- c("abaixo de -1", "entre -1 e 1", "acima de 1")
modelos <- c(m1 = "Modelo 1", m2 = "Modelo 2", m3 = "Modelo 3")

# Habilidades: correlacao, REQM, cobertura e largura do IC 90% em cada ajuste e tempo
medidas <- function(s) {
  data.frame(r = cor(s$verdadeiro, s$mean), reqm = sqrt(mean((s$mean - s$verdadeiro)^2)),
             cobertura = cobertura(s$verdadeiro, s), largura = mean(s$q95 - s$q5))
}
chaves <- c("modelo", "prior_delta", "J", "T", "mirt_convergiu", "tempo")
thetas <- thetas_m4(tab)
hab    <- do.call(rbind, lapply(split(thetas, thetas[chaves], drop = TRUE),
                                function(s) cbind(s[1, chaves], medidas(s), row.names = NULL)))

# Figura 1: cobertura em cada (J, t), nas versoes com hierarquia (o Modelo 1 so tem uma)
principal <- hab[hab$prior_delta %in% c("global", "hierarquica"), ]
invisible(salvar_mapa_calor_m3(transform(principal, prior_delta = modelo), "cobertura",
                               "relatorio/mapa_cobertura_m4.png", "serif", minimo = 0.2,
                               paineis = c(m1 = "'Modelo 1'", m2 = "'Modelo 2'", m3 = "'Modelo 3'")))

# Amostras extras (15 itens, T = 3), com os dados do m4 e do m3: medidas de cada amostra em que o
# mirt convergiu
extra <- do.call(rbind, lapply(list.files("output/m4_outras_amostras", "^seed", full.names = TRUE), read.csv2))
bom   <- extra[extra$mirt_convergiu, ]
geral <- bom[bom$tempo > 0, ]
geral <- do.call(rbind, lapply(split(geral, geral[c("seed", "dados", "modelo")]),
                               function(s) cbind(s[1, c("seed", "dados", "modelo")], medidas(s), row.names = NULL)))

# Ganho dos usuarios de IA desde t = 0, por grupo de theta_0
ganho <- merge(bom[bom$tempo > 0, ], bom[bom$tempo == 0, c("seed", "dados", "modelo", "pessoa", "verdadeiro", "mean")],
               by = c("seed", "dados", "modelo", "pessoa"), suffixes = c("", "_0"))
ganho <- ganho[ganho$dados == "m4" & ganho$usa_ia == 1, ]
ganho$verd <- ganho$verdadeiro - ganho$verdadeiro_0
ganho$est  <- ganho$mean - ganho$mean_0
por_amostra <- aggregate(cbind(verd, est) ~ seed + modelo + grupo + tempo, ganho, mean)

# Figura 2: ganho de cada pessoa em t = 1, verdadeiro e estimado em cada modelo
t1 <- ganho[ganho$tempo == 1, ]
um <- t1[t1$modelo == "m1", ]   # o valor verdadeiro e o mesmo nos tres modelos
caixas <- rbind(data.frame(quadro = "Verdadeiro", grupo = um$grupo, ganho = um$verd),
                data.frame(quadro = modelos[t1$modelo], grupo = t1$grupo, ganho = t1$est))
caixas$quadro <- factor(caixas$quadro, c("Verdadeiro", modelos))
caixas$grupo  <- factor(caixas$grupo, 1:3, c("baixa", "m\u00e9dia", "alta"))
fig <- ggplot2::ggplot(caixas, ggplot2::aes(grupo, ganho, fill = quadro == "Verdadeiro")) +
  ggplot2::geom_boxplot(width = 0.6, linewidth = 0.35, outlier.size = 0.6) +
  ggplot2::facet_wrap(~ quadro, nrow = 1) +
  ggplot2::scale_fill_manual(values = c("lightsteelblue", "grey85"), guide = "none") +
  ggplot2::labs(x = "Habilidade inicial", y = "Ganho em t = 1") +
  ggplot2::theme_classic(base_size = 10, base_family = "serif") +
  ggplot2::theme(strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 10),
                 axis.text = ggplot2::element_text(colour = "black"))
ggplot2::ggsave("relatorio/ganho_grupos_m4.png", fig, width = 6.3, height = 2.6, dpi = 400, bg = "white")

# Numeros do texto
cat("Convergencia: R-hat maximo", round(max(tab$rhat_max), 3), "| ESS minimo", round(min(tab$ess_bulk_min)),
    "| divergencias", sum(tab$divergencias), "| R-hat > 1,01:", tab$cenario[tab$rhat_max > 1.01], "\n")
verd <- readRDS(file.path("output", tab$cenario[1], "simulacao.rds"))$verdadeiros
cat("Usuarios de IA por grupo:", table(verd$grupo[verd$idx_ia]), "| media de theta_0:", round(mean(verd$theta_0), 3),
    "\n\nHabilidades (media dos tempos com t >= 1)\n")
com_ia <- hab[hab$tempo > 0, ]
tabela2 <- aggregate(cbind(r, reqm, cobertura, largura) ~ modelo + J + T + mirt_convergiu, principal[principal$tempo > 0, ], mean)
print(cbind(tabela2[1:4], round(tabela2[5:8], 2)))
cat("\nMedia dos cenarios com 10 ou 15 itens e mirt convergido, em todas as versoes\n")
print(aggregate(cbind(r, reqm, cobertura, largura) ~ prior_delta + modelo, com_ia[com_ia$J >= 10 & com_ia$mirt_convergiu, ], mean), digits = 3)
cat("\nAmostras extras:", length(unique(extra$seed)), "| com mirt convergido:", length(unique(bom$seed)),
    "| R-hat maximo", round(max(extra$rhat), 3), "| ESS minimo", round(min(extra$ess_bulk)), "\n")
print(aggregate(cbind(r, reqm, cobertura) ~ dados + modelo, geral, mean), digits = 3)
cat("\nGanho medio em cada grupo (media das amostras)\n")
print(aggregate(cbind(verd, est) ~ grupo + modelo + tempo, por_amostra, mean), digits = 3)
cat("\nDiferenca de ganho entre o grupo de baixo e o de cima: media das amostras e numero de IC 90%\n",
    "que contem o zero e o valor verdadeiro (no m1 ela e zero em t = 1, por construcao)\n", sep = "")
dif <- do.call(rbind, lapply(list.files("output/m4_outras_amostras", "^ganho", full.names = TRUE), read.csv2))
dif <- dif[dif$mirt_convergiu & dif$grupo == "1-3" & dif$modelo != "m1", ]
dif$tem_zero <- dif$q5 <= 0 & dif$q95 >= 0
dif$tem_verd <- dif$q5 <= dif$verdadeiro & dif$q95 >= dif$verdadeiro
print(merge(aggregate(cbind(verdadeiro, mean) ~ modelo + tempo, dif, mean),
            aggregate(cbind(tem_zero, tem_verd, amostras = 1) ~ modelo + tempo, dif, sum)), digits = 2)
cat("\nErro medio e cobertura de theta por grupo, dados do m4, usuarios de IA\n")
ia <- bom[bom$dados == "m4" & bom$usa_ia == 1, ]
ia$erro   <- ia$mean - ia$verdadeiro
ia$dentro <- ia$verdadeiro >= ia$q5 & ia$verdadeiro <= ia$q95
erro <- aggregate(erro ~ seed + modelo + grupo + tempo, ia, mean)
print(round(with(erro, tapply(erro, list(paste(modelo, "t =", tempo), grupos[grupo]), mean)), 3)[, grupos])
dentro <- aggregate(dentro ~ seed + modelo + grupo, ia[ia$tempo > 0, ], mean)
print(round(with(dentro, tapply(dentro, list(modelo, grupos[grupo]), mean)), 3)[, grupos])
cat("Usuarios de IA por grupo, somando as amostras:", table(ia$grupo[ia$modelo == "m1" & ia$tempo == 0]), "\n")
cat("\nDesvio padrao das habilidades verdadeiras, por dados e tempo\n")
dp <- aggregate(verdadeiro ~ seed + dados + tempo, bom[bom$modelo == "m1", ], sd)
print(round(with(dp, tapply(verdadeiro, list(dados, tempo), mean)), 3))
