# Etapa 8: relatorio em PDF das simulacoes do Modelo 3
#
# Reune as tabelas e os graficos de todos os ajustes da grade do Modelo 3. Usa os
# resultados de output/ (scripts/06_rodar_grade.R) e salva o PDF em
# output/relatorio_simulacoes_m3.pdf, no lugar do anterior. O texto fica no fim deste
# arquivo, em Typst, e e compilado com o Quarto, que ja vem com o RStudio.
#
# Uso: source("scripts/08_relatorio_m3.R")
# Para testar mais rapido, so com os graficos de J = 15 e T = 4:
#   Sys.setenv(MODO_RELATORIO = "executivo")

library(ggplot2)
source("R/config.R")
source("R/funcoes.R")

arq_pdf <- Sys.getenv("RELATORIO_PDF", "output/relatorio_simulacoes_m3.pdf")
pasta   <- file.path(tempdir(), "relatorio_m3")   # figuras e texto, so para montar o PDF
dir.create(pasta, showWarnings = FALSE)

tab <- read.csv2("output/resumo_grade_m3.csv")
if (any(tab$status != "ok")) {
  warning("Ajustes com erro ficaram fora do relatorio: ", paste(tab$cenario[tab$status != "ok"], collapse = ", "))
  tab <- tab[tab$status == "ok", ]
}

# Resultados de cada ajuste, sem arredondar (a tabela da grade ja vem arredondada)
ler        <- function(cen, arquivo) read.csv2(file.path("output", cen, arquivo))
geral      <- do.call(rbind, lapply(tab$cenario, ler, arquivo = "convergencia_geral.csv"))
recup      <- lapply(tab$cenario, ler, arquivo = "resultado_stan.csv")
correlacao <- function(parametro) {
  vapply(recup, function(r) mean(r$correlacao[grepl(parametro, r$parametro)]), numeric(1))
}
n_sorteios <- geral$n_draws_total[1]

# Numeros com virgula e sinal de menos tipografico
num <- function(x, d = 2) sub("-", "\u2212", virgula(round(x, d) + 0, d))
int <- function(x) formatC(x, format = "f", digits = 0, big.mark = ".", decimal.mark = ",")

# Nome dos parametros nos arquivos, no texto (Typst) e nos graficos (plotmath)
k <- 1:3
nomes <- rbind(
  data.frame(arquivo = sprintf("media_delta[%d]", k), texto = sprintf("$macron(delta)_%d$", k), grafico = sprintf("bar(delta)[%d]", k)),
  data.frame(arquivo = sprintf("mu_delta[%d]", k),    texto = sprintf("$mu_%d$", k),            grafico = sprintf("mu[%d]", k)),
  data.frame(arquivo = sprintf("sigma_delta[%d]", k), texto = sprintf("$sigma_%d$", k),         grafico = sprintf("sigma[%d]", k)),
  data.frame(arquivo = "sigma_delta",                 texto = "$sigma$",                        grafico = "sigma"),
  data.frame(arquivo = "d_h",                         texto = "$delta_h$",                      grafico = "delta[h]"),
  data.frame(arquivo = sprintf("d_hm_ia_t%d", k),     texto = sprintf("$delta_(i %d)$", k),     grafico = NA),
  data.frame(arquivo = sprintf("theta_t%d", 0:3),     texto = sprintf("$theta_(i %d)$", 0:3),   grafico = NA)
)
nomear  <- function(x, onde) nomes[[onde]][match(x, nomes$arquivo)]
versoes <- c(normal = "sem hierarquia", hierarquica = "com $sigma$", sigma_t = "com $sigma_t$")


# Graficos -------------------------------------------------------------------

# Azul para as estimativas e vermelho para o valor verdadeiro e os limites de referencia
azul       <- "steelblue"
azul_claro <- "lightskyblue3"   # areas cheias: cadeias e histogramas
vermelho   <- "firebrick"

tema <- theme_bw(base_size = 8, base_family = "serif") +
  theme(
    panel.grid          = element_blank(),
    panel.border        = element_rect(fill = NA, colour = "grey40", linewidth = 0.3),
    axis.ticks          = element_line(colour = "grey40", linewidth = 0.2),
    axis.text           = element_text(colour = "black", size = 7),
    strip.background    = element_blank(),
    strip.text          = element_text(size = 8, margin = margin(2, 2, 2, 2)),
    strip.placement     = "outside",
    plot.title          = element_text(size = 9.5),
    plot.title.position = "plot",
    plot.margin         = margin(2, 4, 6, 2)
  )
rotulos    <- function(x) sub("-", "\u2212", format(x, decimal.mark = ",", trim = TRUE))
eixos      <- list(scale_x_continuous(labels = rotulos), scale_y_continuous(labels = rotulos))
identidade <- geom_abline(linetype = "dashed", colour = vermelho, linewidth = 0.35)

# Duas marcas por eixo, longe das bordas para nao encostar nos numeros do painel vizinho
marcas <- function(lim) {
  for (n in 2:8) {
    b <- scales::breaks_extended(n)(lim)
    b <- b[b > lim[1] + 0.12 * diff(lim) & b < lim[2] - 0.12 * diff(lim)]
    if (length(b) >= 2L) return(range(b))
  }
  b
}

# Iguala o espaco entre a borda e os paineis, para os graficos ficarem alinhados na pagina.
# O que falta entra depois do titulo (coluna ou linha 4 do ggplot, vazias aqui) ou no fim.
alinhar <- function(gs, lado) {
  tam <- vapply(gs, function(g) {
    p <- g$layout[grepl("^panel-", g$layout$name), ]
    switch(lado,
      esquerda = grid::convertWidth(sum(g$widths[seq_len(min(p$l) - 1L)]), "mm", TRUE),
      cima     = grid::convertHeight(sum(g$heights[seq_len(min(p$t) - 1L)]), "mm", TRUE),
      baixo    = grid::convertHeight(sum(g$heights[-seq_len(max(p$b))]), "mm", TRUE))
  }, numeric(1))
  Map(function(g, falta) {
    medida <- if (lado == "esquerda") "widths" else "heights"
    onde   <- if (lado == "baixo") length(g$heights) else 4L
    g[[medida]][onde] <- g[[medida]][onde] + unit(falta, "mm")
    g
  }, gs, max(tam) - tam)
}

# Graficos de um ajuste (r = linha de tab), numa figura so
figura_ajuste <- function(r, arquivo) {
  verd <- readRDS(file.path("output", r$cenario, "simulacao.rds"))$verdadeiros
  conv <- ler(r$cenario, "convergencia_parametros.csv")
  glob <- ler(r$cenario, "recuperacao_globais.csv")
  crit <- ler(r$cenario, "individuos_criticos.csv")
  fit  <- readRDS(file.path("output", r$cenario, "fit_stan.rds"))
  d    <- fit$draws(unique(c(glob$variable, crit$variable)), format = "draws_df")
  cadeias <- function(vars) {   # uma linha por sorteio; j = posicao do parametro em vars
    do.call(rbind, lapply(seq_along(vars), function(j) {
      data.frame(j = j, cadeia = d$.chain, iteracao = d$.iteration, valor = d[[vars[j]]])
    }))
  }

  # (a) habilidades: theta[i, t], em que t = 1 e o tempo 0
  th  <- conv[grepl("^theta\\[", conv$variable), ]
  ind <- do.call(rbind, lapply(strsplit(gsub("[^0-9,]", "", th$variable), ","), as.integer))
  th$verdadeiro <- verd$theta[ind]
  th$painel     <- sprintf("italic(t) == %d", ind[, 2] - 1L)
  th$grupo      <- factor(ifelse(verd$it[ind[, 1]] == 1, "usa IA", "não usa IA"), c("usa IA", "não usa IA"))
  p_a <- ggplot(th[order(th$grupo), ], aes(verdadeiro, mean, shape = grupo, colour = grupo)) +
    identidade + geom_point(size = 1.1, stroke = 0.4) +
    facet_wrap(~ painel, nrow = 1, labeller = label_parsed) +
    scale_shape_manual(values = c(16, 2)) + scale_colour_manual(values = c(azul, "black")) + eixos +
    labs(title = "(a) Habilidades", x = "Verdadeira", y = "Estimada", shape = NULL, colour = NULL) +
    tema + theme(legend.position = "top", legend.justification = "right",
                 legend.margin = margin(-15, 0, -4, 0), legend.key.size = unit(3, "mm"))

  # (b) efeitos individuais da IA
  ef <- alinhar_efeitos_m3(conv[grepl("^d_hm_ia\\[", conv$variable), ], verd)
  ef$painel <- sprintf("italic(t) == %d", ef$tempo)
  p_b <- ggplot(ef, aes(verdadeiro, mean)) +
    identidade + geom_point(size = 1.1, colour = azul) +
    facet_wrap(~ painel, nrow = 1, labeller = label_parsed) + eixos +
    labs(title = "(b) Efeitos da IA", x = "Verdadeiro", y = "Estimado") + tema

  # (c) R-hat e ESS de todos os parametros
  medidas <- c("hat(R)", "ESS")
  diag <- data.frame(painel = factor(rep(medidas, each = nrow(conv)), medidas), valor = c(conv$rhat, conv$ess_bulk))
  refs <- data.frame(painel = factor(medidas[c(1, 2, 2)], medidas), valor = c(1.01, 400, n_sorteios / 2),
                     traco = c("dashed", "dashed", "dotted"))
  p_c <- ggplot(diag, aes(valor)) +
    geom_histogram(bins = 25, fill = azul_claro, colour = azul, linewidth = 0.2) +
    geom_vline(data = refs, aes(xintercept = valor, linetype = traco), colour = vermelho, linewidth = 0.4) +
    facet_wrap(~ painel, scales = "free", labeller = label_parsed) + scale_linetype_identity() +
    scale_x_continuous(
      breaks = function(lim) {   # no ESS, sem o numero que seria cortado na borda direita
        b <- scales::breaks_extended(3)(lim)
        b[lim[2] < 10 | b < lim[2] - 0.1 * diff(lim)]
      },
      labels = function(x) if (max(x, na.rm = TRUE) < 10) num(x, 3) else int(x)) +
    labs(title = "(c) Convergência", x = NULL, y = "Parâmetros") +
    tema + theme(strip.text = element_text(vjust = 0))

  # (d) cadeias dos parametros globais
  eixo_iteracoes <- scale_x_continuous(breaks = NULL, expand = c(0, 0))
  glob$painel <- factor(nomear(glob$variable, "grafico"), nomear(glob$variable, "grafico"))
  cg <- cadeias(glob$variable)
  cg$painel <- glob$painel[cg$j]
  cg$cadeia <- paste("cadeia", cg$cadeia)
  p_d <- ggplot(cg, aes(iteracao, valor)) +
    geom_line(colour = azul_claro, linewidth = 0.12) +
    geom_hline(data = glob, aes(yintercept = verdadeiro), linetype = "dashed", colour = vermelho, linewidth = 0.4) +
    facet_grid(painel ~ cadeia, scales = "free_y", switch = "y", labeller = labeller(painel = label_parsed)) +
    eixo_iteracoes + scale_y_continuous(breaks = marcas, labels = rotulos) +
    labs(title = "(d) Cadeias dos parâmetros globais", x = "Iterações", y = NULL) +
    tema + theme(strip.text.y.left = element_text(angle = 0, size = 9), strip.text.x = element_text(size = 7.5),
                 panel.spacing.x = unit(0, "pt"), panel.spacing.y = unit(4, "pt"))

  # (e) cadeias das habilidades com maior R-hat (em cima) e com maior erro (embaixo). As
  # aspas vazias diferenciam os rotulos se a mesma pessoa aparecer nas duas linhas
  por_rhat    <- crit$criterio == "Maior R-hat"
  crit$pessoa <- sprintf("%s'pessoa %d, '*italic(t)*' = %d'", ifelse(por_rhat, "", "''*"), crit$i, crit$tempo)
  crit$pessoa <- factor(crit$pessoa, crit$pessoa)
  crit$medida <- ifelse(por_rhat, sprintf("hat(R)*' = %s'", num(crit$rhat, 3)), sprintf("'erro = %s'", num(crit$erro_abs)))
  cc <- cadeias(crit$variable)
  cc[c("pessoa", "medida")] <- crit[cc$j, c("pessoa", "medida")]
  n_iter <- max(cc$iteracao)
  p_e <- ggplot(cc, aes(iteracao + n_iter * (cadeia - 1), valor, group = cadeia)) +
    geom_line(colour = azul_claro, linewidth = 0.12) +
    geom_vline(xintercept = n_iter * seq_len(max(cc$cadeia) - 1), colour = "grey40", linewidth = 0.3) +
    geom_hline(data = crit, aes(yintercept = verdadeiro), linetype = "dashed", colour = vermelho, linewidth = 0.4) +
    facet_wrap(~ pessoa + medida, ncol = 3, scales = "free_y", labeller = label_parsed) +
    eixo_iteracoes + scale_y_continuous(breaks = marcas, labels = rotulos) +
    labs(title = "(e) Cadeias de algumas habilidades", x = "Iterações", y = NULL) +
    tema + theme(strip.text = element_text(size = 7.5, margin = margin(0, 0, 0.5, 0)))

  cairo_pdf(arquivo, width = 15.4 / 2.54, height = 18 / 2.54)
  on.exit(dev.off())
  g <- lapply(list(a = p_a, b = p_b, c = p_c, d = p_d, e = p_e), ggplotGrob)
  g[c("a", "b", "d")] <- alinhar(g[c("a", "b", "d")], "esquerda")
  g[c("c", "e")]      <- alinhar(g[c("c", "e")], "esquerda")
  for (lado in c("cima", "baixo")) {
    g[c("b", "c")] <- alinhar(g[c("b", "c")], lado)
    g[c("d", "e")] <- alinhar(g[c("d", "e")], lado)
  }
  grid::grid.draw(gridExtra::arrangeGrob(
    g$a, gridExtra::arrangeGrob(g$b, g$c, ncol = 2), gridExtra::arrangeGrob(g$d, g$e, ncol = 2),
    heights = c(4.6, 4.6, 8.8)
  ))
}


# Tabelas --------------------------------------------------------------------

# Tabela em Typst, com linhas so em cima, embaixo e sob o cabecalho. `acima` e uma linha
# extra de cabecalho. `bloco` agrupa as linhas (ex.: por cenario): os grupos ficam separados
# por um pequeno espaco e nao quebram entre paginas.
tabela <- function(df, cabecalho, alinhamento = "center", acima = NULL, bloco = NULL) {
  df[] <- lapply(df, function(x) sprintf("[%s]", x))
  if (!is.null(bloco)) {
    inicio <- which(!duplicated(bloco))
    linhas <- diff(c(inicio, nrow(df) + 1L))
    espaco <- sprintf("table.cell(colspan: %d, inset: (y: 1.5pt))[], ", ncol(df))
    df[-inicio, 1] <- NA   # a primeira celula do grupo ocupa todas as linhas dele
    df[inicio, 1]  <- sprintf("%stable.cell(rowspan: %d, breakable: false)%s",
                              c("", rep(espaco, length(inicio) - 1L)), linhas, df[inicio, 1])
  }
  c(sprintf("table(columns: %d, align: (%s),", ncol(df), paste(rep_len(alinhamento, ncol(df)), collapse = ", ")),
    "table.header(table.hline(stroke: 0.7pt),", acima,
    paste0("[", cabecalho, "]", collapse = ", "), ", table.hline(stroke: 0.4pt)),",
    apply(df, 1, function(l) paste0(paste(l[!is.na(l)], collapse = ", "), ",")),
    "table.hline(stroke: 0.7pt))")
}

# So mostra o valor na primeira linha de cada grupo
primeiro <- function(x, grupo) ifelse(duplicated(grupo), "", x)

cenario     <- paste(tab$J, tab$T)
tab_versoes <- tabela(
  data.frame(versoes,
             sprintf("$delta_(i t) tilde %s$", c("N(0, 1)", "N(mu_t, sigma)", "N(mu_t, sigma_t)")),
             c("–", sprintf("$mu_t tilde N(0, 1)$, $%s tilde N^+(0, 1)$", c("sigma", "sigma_t"))),
             c("m3\\_normal.stan", "m3\\_hierarquico.stan", "m3\\_sigma\\_t.stan")),
  c("Versão", "Efeitos", "Prioris", "Arquivo"), "left")

tab_ajustes <- tabela(
  data.frame(tab$J, primeiro(tab$T, cenario), versoes[tab$prior_delta],
             primeiro(ifelse(tab$mirt_convergiu, "sim", "não"), cenario), num(geral$rhat_max, 3), int(geral$ess_bulk_min),
             num(correlacao("theta_t0")), num(correlacao("theta_t1")), num(correlacao("theta_t2")),
             ifelse(tab$T == 4, num(correlacao("theta_t3")), "–"), num(correlacao("d_hm_ia")), int(geral$tempo_seg)),
  c("$J$", "$T$", "Versão", "convergiu", "$hat(R)$ máx.", "ESS mín.", "$theta_(i 0)$", "$theta_(i 1)$",
    "$theta_(i 2)$", "$theta_(i 3)$", "$delta_(i t)$", "(s)"),
  c("center", "center", "left", rep("center", 9)), bloco = cenario,
  acima = "[], [], [], [mirt], [], [], table.cell(colspan: 5)[Correlação], [Tempo], table.hline(start: 6, end: 11, stroke: 0.3pt),")

glob <- do.call(rbind, lapply(seq_len(nrow(tab)), function(i) {
  cbind(tab[i, c("J", "T", "prior_delta", "mirt_convergiu")], ler(tab$cenario[i], "recuperacao_globais.csv"), row.names = NULL)
}))
tab_globais <- with(glob, tabela(
  data.frame(paste0(J, ifelse(mirt_convergiu, "", "\\*")), primeiro(T, paste(J, T)),
             primeiro(versoes[prior_delta], paste(J, T, prior_delta)), nomear(variable, "texto"), num(verdadeiro),
             num(mean), num(sd), sprintf("[%s; %s]", num(q5), num(q95)), ifelse(coberto_90, "sim", "não"),
             num(rhat, 3), int(ess_bulk)),
  c("$J$", "$T$", "Versão", "Parâmetro", "Verdadeiro", "Média", "DP", "Intervalo", "Contém", "$hat(R)$", "ESS"),
  c("center", "center", "left", rep("center", 8)), bloco = paste(J, T)))


# Figuras e uma pagina por ajuste ----------------------------------------------

ic <- intervalos_m3(tab)
for (v in c("cobertura", "largura")) {
  mapa <- salvar_mapa_calor_m3(ic, v, arquivo = NULL, familia = "serif", suave = TRUE) +
    theme(legend.position = "none", axis.text = element_text(colour = "black"), strip.text = element_text(size = 10))
  ggsave(file.path(pasta, paste0(v, ".pdf")), mapa, device = cairo_pdf, width = 15.4, height = 7, units = "cm")
}

detalhar <- seq_len(nrow(tab))
if (identical(config$relatorio$modo, "executivo")) detalhar <- which(tab$J == 15 & tab$T == 4)
paginas <- unlist(lapply(detalhar, function(i) {
  r <- tab[i, ]
  message("Graficos de ", r$cenario)
  figura <- sprintf("ajuste_%02d.pdf", i)
  figura_ajuste(r, file.path(pasta, figura))
  rec <- recup[[i]]
  c("#pagebreak()",
    sprintf("#heading(level: 2, numbering: none)[%d itens, %d tempos, %s]", r$J, r$T, versoes[[r$prior_delta]]),
    if (!r$mirt_convergiu) "Neste cenário o mirt não convergiu.",
    "#align(center,",
    tabela(data.frame(nomear(rec$parametro, "texto"), num(rec$correlacao), num(rec$vies), num(rec$RMSE),
                      paste0(int(100 * rec$cobertura), "%"), num(rec$rhat_max, 3), int(rec$ess_min)),
           c("Parâmetro", "Correlação", "Viés", "REQM", "Cobertura", "$hat(R)$ máx.", "ESS mín.")),
    ")",
    sprintf('#image("%s", width: 100%%)', figura))
}))


# Texto ----------------------------------------------------------------------

lista    <- function(x, fim = " e ") paste(paste(head(x, -1), collapse = ", "), tail(x, 1), sep = fim)
sim      <- readRDS(file.path("output", tab$cenario[which.max(tab$T)], "simulacao.rds"))
sem_mirt <- unique(tab[!tab$mirt_convergiu, c("J", "T")])
medias   <- aggregate(cbind(cobertura, largura) ~ factor(prior_delta, names(versoes)), ic, mean)
faixa    <- qbinom(c(0.025, 0.975), ic$n[1], 0.9) / ic$n[1]
hoje     <- as.POSIXlt(Sys.Date())
meses    <- c("janeiro", "fevereiro", "março", "abril", "maio", "junho", "julho", "agosto", "setembro",
              "outubro", "novembro", "dezembro")

# Valores que entram no texto no lugar de {nome}
valores <- list(
  data         = sprintf("%d de %s de %d", hoje$mday, meses[hoje$mon + 1], hoje$year + 1900),
  pessoas      = sim$dados$N,
  usam_ia      = sim$dados$N_ia,
  nao_usam_ia  = sim$dados$N - sim$dados$N_ia,
  semente      = config$seed,
  itens        = lista(unique(tab$J), " ou "),
  tempos       = lista(unique(tab$T), " ou "),
  mu           = paste(num(sim$verdadeiros$mu_delta), collapse = "; "),
  sigma        = num(sim$verdadeiros$sigma_delta, 1),
  delta_h      = num(sim$verdadeiros$delta_h, 1),
  ajustes      = nrow(tab),
  divergencias = if (sum(geral$divergencias) == 0) sprintf("Nenhum dos %d ajustes teve divergências.", nrow(tab))
                 else sprintf("Os %d ajustes somaram %d divergências.", nrow(tab), sum(geral$divergencias)),
  rhat_max     = num(max(geral$rhat_max), 3),
  ess_min      = int(min(geral$ess_bulk_min)),
  ess_baixo    = int(max(geral$pct_ess_lt_50pct)),
  sorteios     = int(n_sorteios),
  iteracoes    = int(n_sorteios / config$stan$chains),
  mirt         = if (nrow(sem_mirt) == 0) "O mirt convergiu em todos os cenários."
                 else sprintf("O mirt não convergiu em %d dos %d cenários: %s.", nrow(sem_mirt), length(unique(cenario)),
                              paste(sprintf("%d itens com $T$~=~%d", sem_mirt$J, sem_mirt$T), collapse = " e ")),
  faixa_min    = int(100 * faixa[1]),
  faixa_max    = int(100 * faixa[2]),
  coberturas   = lista(paste0(num(100 * medias$cobertura, 1), "% ", versoes)),
  larguras     = lista(num(medias$largura)),
  intervalos   = nrow(glob),
  contem       = sum(glob$coberto_90),
  tab_versoes  = tab_versoes,
  tab_ajustes  = tab_ajustes,
  tab_globais  = tab_globais,
  paginas      = paginas
)

texto <- '
#set document(title: "Modelo 3: resultados das simulações", author: "Atilio Souza Mantovani")
#set page(paper: "a4", margin: (x: 2.8cm, y: 2.6cm), numbering: "1")
#set text(font: "New Computer Modern", size: 11pt, lang: "pt", region: "BR")
#set par(justify: true)
#set heading(numbering: "1.1")
#show heading.where(level: 1): set text(size: 13pt)
#show heading.where(level: 2): set text(size: 11pt)
#show heading: set block(above: 1.5em, below: 0.8em)
#set table(stroke: none, inset: (x: 4.5pt, y: 3pt))
#show table: set text(size: 9pt)
#show table: set par(justify: false)
#show figure: set block(breakable: true)
#show figure.where(kind: table): set figure.caption(position: top)

#align(center, block(inset: 2em)[
  #set text(weight: "bold")
  #text(size: 1.5em)[Modelo 3: resultados das simulações]

  #text(size: 1.25em)[Convergência e recuperação dos parâmetros]
])
#align(center)[Atilio Souza Mantovani]
#align(center, block(inset: 1em)[{data}])

= Simulação

Este documento reúne as tabelas e os gráficos das simulações do Modelo 3. A discussão dos resultados está no relatório do modelo.

A habilidade da pessoa $i$ no tempo $t >= 1$ é

$ theta_(i t) = theta_(i 0) + I_i thin delta_(i t) + t thin delta_h $

em que $theta_(i 0)$ é a habilidade inicial, $I_i$ indica se a pessoa usa IA, $delta_(i t)$ é o efeito da IA na pessoa $i$ no tempo $t$, que pode ser positivo ou negativo, e $delta_h$ é o ganho por tempo, comum a todos.

Simulamos {pessoas} pessoas (semente {semente}), das quais {usam_ia} usam IA, com {itens} itens ($J$) e {tempos} tempos ($T$, contando o tempo~0). Os efeitos verdadeiros seguem uma normal com médias $mu_t$ de {mu} e desvio padrão {sigma}, e $delta_h$ é {delta_h}. Como só {nao_usam_ia} pessoas não usam IA, é mais difícil separar $delta_h$ do efeito da IA.

Cada conjunto de dados foi ajustado com as três versões da @tab-versoes, num total de {ajustes} ajustes. Os parâmetros dos itens foram estimados no tempo~0 com o mirt (modelo logístico de dois parâmetros) e entraram como fixos no Stan. Com a mesma semente, $theta_(i 0)$ e o grupo que usa IA são iguais aos dos Modelos 1 e 2.

#figure(caption: [Versões do modelo.],
{tab_versoes}) <tab-versoes>

= Convergência

{divergencias} O maior $hat(R)$ foi {rhat_max} e o menor tamanho efetivo de amostra (ESS) foi {ess_min}, para {sorteios} sorteios por ajuste. No pior caso, {ess_baixo}% dos parâmetros ficaram com ESS menor que a metade dos sorteios. {mirt} A @tab-ajustes traz os valores de cada ajuste.

#figure(placement: auto, caption: [Convergência e correlação entre os valores estimados e os verdadeiros. Em $delta_(i t)$, a correlação é a média dos tempos.],
{tab_ajustes}) <tab-ajustes>

= Intervalos dos efeitos individuais

As figuras desta seção resumem os intervalos de credibilidade de 90% dos efeitos $delta_(i t)$. A @fig-cobertura mostra a porcentagem dos {usam_ia} usuários de IA cujo intervalo contém o efeito verdadeiro, e a @fig-largura, a largura média dos intervalos. Espera-se uma cobertura próxima de 90%. Com {usam_ia} pessoas, valores entre {faixa_min}% e {faixa_max}% ainda podem ocorrer por acaso.

Em média, a cobertura foi de {coberturas}, e a largura, de {larguras}, na mesma ordem.

#figure(image("cobertura.pdf", width: 100%), caption: [Porcentagem dos intervalos de 90% que contêm o efeito verdadeiro, por número de itens e tempo. Quanto mais escura a célula, menor a cobertura. O asterisco marca os cenários em que o mirt não convergiu.]) <fig-cobertura>

#figure(image("largura.pdf", width: 100%), caption: [Largura média dos intervalos de 90%, por número de itens e tempo. Quanto mais escura a célula, mais largo o intervalo.]) <fig-largura>

= Parâmetros globais

A @tab-globais compara o valor verdadeiro dos parâmetros globais com a média, o desvio padrão (DP) e o intervalo de 90% da posteriori. Na versão sem hierarquia não há $mu_t$; no lugar dele usamos $macron(delta)_t$, a média dos efeitos dos usuários de IA no tempo $t$. Dos {intervalos} intervalos, {contem} contêm o valor verdadeiro. O asterisco marca os cenários em que o mirt não convergiu.

#figure(caption: [Recuperação dos parâmetros globais.],
{tab_globais}) <tab-globais>

= Resultados de cada ajuste

As próximas páginas mostram um ajuste cada. A tabela traz a correlação entre os valores estimados e os verdadeiros, o viés, a raiz do erro quadrático médio (REQM), a porcentagem dos intervalos de 90% que contêm o valor verdadeiro (cobertura), o maior $hat(R)$ e o menor ESS.

Nos gráficos (a) e (b), a linha tracejada indica estimativa igual ao valor verdadeiro. Em (c), as linhas tracejadas marcam $hat(R)$ = 1,01 e ESS = 400, e a pontilhada, a metade dos {sorteios} sorteios. Em (d) e (e), a linha tracejada é o valor verdadeiro, e cada cadeia tem {iteracoes} iterações. O quadro (e) mostra as três habilidades com maior $hat(R)$, em cima, e as três com maior erro de estimação, embaixo.

{paginas}
'
for (nome in names(valores)) {
  texto <- gsub(sprintf("{%s}", nome), paste(valores[[nome]], collapse = "\n"), texto, fixed = TRUE)
}


# PDF ------------------------------------------------------------------------

# Quarto instalado no computador ou o que vem com o RStudio
quarto <- c(Sys.getenv("QUARTO_PATH"), Sys.which("quarto"),
            "C:/Program Files/RStudio/resources/app/bin/quarto/bin/quarto.exe",
            "/Applications/RStudio.app/Contents/Resources/app/quarto/bin/quarto",
            "/usr/lib/rstudio/resources/app/bin/quarto/bin/quarto")
quarto <- quarto[nzchar(quarto) & file.exists(quarto)]
if (length(quarto) == 0L) stop("Nao encontrei o Quarto. Instale o RStudio ou o Quarto (quarto.org).")

arq_typ <- file.path(pasta, "relatorio.typ")
writeLines(enc2utf8(texto), arq_typ, useBytes = TRUE)
if (system2(quarto[1], c("typst", "compile", shQuote(arq_typ))) != 0) stop("O Typst nao conseguiu gerar o PDF.")
if (!file.copy(sub("typ$", "pdf", arq_typ), arq_pdf, overwrite = TRUE)) {
  stop("Nao consegui salvar ", arq_pdf, ". Se ele estiver aberto, feche e rode de novo.")
}
message("Relatorio salvo em ", arq_pdf)
