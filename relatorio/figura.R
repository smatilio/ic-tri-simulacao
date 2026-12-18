# Figura e numeros do relatorio do Modelo 3
# Precisa dos ajustes em output/m3_*. Rode da raiz do projeto: source("relatorio/figura.R")
library(ggplot2)

versoes <- c(normal = "Sem hierarquia", hierarquica = "Com hierarquia")
grade   <- expand.grid(v = names(versoes), J = c(5, 10, 15), T = 3:4, stringsAsFactors = FALSE)

# Efeito medio da IA entre os usuarios, por tempo: o mesmo alvo nas duas versoes
medios <- do.call(rbind, Map(function(v, J, T) {
  pasta <- sprintf("output/m3_%s_N50_J%d_T%d", v, J, T)
  verd  <- readRDS(file.path(pasta, "simulacao.rds"))$verdadeiros
  s     <- readRDS(file.path(pasta, "fit_stan.rds"))$summary("media_delta")
  data.frame(versao = versoes[[v]], J, T, t = seq_len(T - 1), media = s$mean, q5 = s$q5, q95 = s$q95,
             real = unname(colMeans(verd$delta_hm[verd$idx_ia, , drop = FALSE])))
}, grade$v, grade$J, grade$T))

# Efeitos individuais: media dos tempos em cada cenario
indiv <- do.call(rbind, Map(function(v, J, T) {
  r <- read.csv2(sprintf("output/m3_%s_N50_J%d_T%d/resultado_stan.csv", v, J, T))
  r <- r[grepl("^d_hm_ia", r$parametro), ]
  data.frame(versao = versoes[[v]], J, T, r = mean(r$correlacao), rmse = mean(r$RMSE))
}, grade$v, grade$J, grade$T))

medios$cobre <- medios$q5 <= medios$real & medios$real <= medios$q95
resumo <- do.call(rbind, lapply(split(medios, medios$versao), function(d) {
  data.frame(versao = d$versao[1], cobertos = sum(d$cobre), total = nrow(d),
             largura = mean(d$q95 - d$q5), erro = mean(abs(d$media - d$real)))
}))
print(resumo, digits = 3, row.names = FALSE)
print(indiv, digits = 2, row.names = FALSE)

# Figura: intervalos de 90% por cenario
virgula <- function(x) sub(".", ",", format(x, trim = TRUE), fixed = TRUE)
medios$cenario <- factor(sprintf("J = %d, T = %d", medios$J, medios$T),
                         levels = rev(unique(sprintf("J = %d, T = %d", medios$J, medios$T))))
medios$tempo <- paste("t =", medios$t)
posicao <- position_dodge(width = 0.55)

p <- ggplot(medios, aes(media, cenario, colour = versao, shape = versao)) +
  geom_vline(aes(xintercept = real), linetype = "dashed", colour = "grey45", linewidth = 0.35) +
  geom_linerange(aes(xmin = q5, xmax = q95), position = posicao, linewidth = 0.5) +
  geom_point(position = posicao, size = 1.7, fill = "white") +
  facet_wrap(~ tempo, nrow = 1) +
  scale_colour_manual(values = c("Com hierarquia" = "black", "Sem hierarquia" = "grey55")) +
  scale_shape_manual(values = c("Com hierarquia" = 16, "Sem hierarquia" = 21)) +
  scale_x_continuous(labels = virgula) +
  labs(x = "Efeito médio da IA", y = NULL, colour = NULL, shape = NULL) +
  theme_classic(base_size = 10, base_family = "serif") +
  theme(strip.background = element_blank(), legend.position = "bottom",
        axis.ticks.y = element_blank(), panel.spacing = unit(12, "pt"))

ggsave("relatorio/efeito_medio.png", p, width = 6.3, height = 3.3, dpi = 400)
