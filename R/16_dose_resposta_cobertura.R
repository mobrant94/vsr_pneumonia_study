# Dose-resposta entre a cobertura da vacina materna contra o VSR e o efeito nas internações, por UF. Versão nova.
#  (a) Metarregressão (metafor, REML): efeito de 2026 em cada UF no modelo controlado sem tendência
#      (13_modelos_sem_2022.R) contra a cobertura acumulada da UF (14_cobertura_vacinal_uf.R), por 10 pontos percentuais;
#      sem e com ajuste por região; sensibilidade sem as UFs com cobertura acima de 100%.
#  (b) Diferenças em diferenças com exposição contínua, painel UF x mês (jan/2023 a end_date), Poisson com efeitos fixos (fixest):
#      - DiD:  < 6 meses; efeitos fixos de UF x mês do ano (nível e sazonalidade de cada UF) e de mês-calendário (tendência
#              e temporada nacionais); exposição = % de < 6 meses protegidos no mês; população como offset; EP por UF
#      - DiD com UF x tendência linear (sensibilidade)
#      - Tripla diferença: < 6 meses e 6 a 11 meses empilhados; efeitos fixos de UF x mês-calendário (temporada, testagem
#              e registro comuns aos dois grupos em cada UF e mês), grupo x mês-calendário e UF x grupo x mês do ano
#  Controles negativos: SRAG por influenza (desfecho) e grupo de 6 a 11 meses com a exposição dos < 6 meses (população).
#  Resultado: variação % da taxa (ou do efeito) por 10 pontos percentuais de cobertura.
# Entradas: data/controle_6a11m/series_uf_lt6_6a11m.csv, data/cobertura/*.csv, output/relatorio_sem2022/resultados_modelos_sem2022.csv
# Saídas em output/relatorio_sem2022: dose_resposta_metarregressao.csv, dose_resposta_did.csv, figuras/dose_resposta_uf.png

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
source("R/00_setup.R")
for (p in c("metafor", "fixest")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(metafor)
library(fixest)
library(ggplot2)

dir_out <- "output/relatorio_sem2022"
dir.create(file.path(dir_out, "figuras"), recursive = TRUE, showWarnings = FALSE)
regiao <- c(AC = "Norte", AM = "Norte", AP = "Norte", PA = "Norte", RO = "Norte", RR = "Norte", TO = "Norte",
            AL = "Nordeste", BA = "Nordeste", CE = "Nordeste", MA = "Nordeste", PB = "Nordeste", PE = "Nordeste",
            PI = "Nordeste", RN = "Nordeste", SE = "Nordeste",
            ES = "Sudeste", MG = "Sudeste", RJ = "Sudeste", SP = "Sudeste",
            PR = "Sul", RS = "Sul", SC = "Sul",
            DF = "Centro-Oeste", GO = "Centro-Oeste", MS = "Centro-Oeste", MT = "Centro-Oeste")
outcomes <- c(bronchiolitis = "Bronquiolite", pneumonia = "Pneumonia", sari_rsv = "SRAG por VSR",
              icu_rsv = "UTI por VSR", sari_flu = "SRAG por influenza (controle negativo)")
sih <- c("bronchiolitis", "pneumonia")
pct <- function(b) 100 * (exp(b) - 1)

# (a) Metarregressão --------------------------------------------------------------------------------------------
cob <- fread("data/cobertura/cobertura_uf.csv")
r <- fread(file.path(dir_out, "resultados_modelos_sem2022.csv"))
r <- r[level == "UF" & model == "ctl_no_trend" & outcome %in% names(outcomes) & is.finite(rr) & is.finite(rr_hi) & rr_hi > rr]
r <- merge(r, cob[, .(unit = uf, cobertura)], by = "unit")
r[, `:=`(yi = log(rr), sei = (log(rr_hi) - log(rr)) / 1.96, cob10 = cobertura / 10, region = regiao[unit])]

meta <- list(); linhas <- list()
for (o in names(outcomes)) {
  for (cen in c("todas as UF", "ajustada por região", "sem UF com cobertura > 100%")) {
    d <- r[outcome == o]
    if (cen == "sem UF com cobertura > 100%") d <- d[cobertura <= 100]
    if (nrow(d) < 10) next
    f <- if (cen == "ajustada por região") ~ cob10 + region else ~ cob10
    fit <- tryCatch(rma(yi, sei = sei, mods = f, data = d, method = "REML"), error = function(e) NULL)
    if (is.null(fit)) next
    b <- coef(fit)["cob10"]; se <- fit$se[which(names(coef(fit)) == "cob10")]
    meta[[length(meta) + 1]] <- data.table(outcome = o, cenario = cen, k = fit$k,
      pct_por_10pp = pct(b), lo = pct(b - 1.96 * se), hi = pct(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)), r2 = fit$R2)
    if (cen == "todas as UF") {
      g <- seq(min(d$cob10), max(d$cob10), length.out = 50)
      pr <- predict(fit, newmods = g)
      linhas[[o]] <- data.table(outcome = o, cobertura = 10 * g, pct = pct(pr$pred), lo = pct(pr$ci.lb), hi = pct(pr$ci.ub))
    }
  }
}
meta <- rbindlist(meta)[, desfecho := outcomes[outcome]]
fwrite(meta, file.path(dir_out, "dose_resposta_metarregressao.csv"), bom = TRUE)

# figura: efeito em cada UF x cobertura, com a reta da metarregressão
pts <- r[, .(outcome, unit, cobertura, pct = pct(yi), w = 1 / sei^2)]
fig_o <- c("bronchiolitis", "sari_rsv", "sari_flu")
pts <- pts[outcome %in% fig_o][, outcome := factor(outcomes[outcome], levels = outcomes[fig_o])]
ln <- rbindlist(linhas)[outcome %in% fig_o][, outcome := factor(outcomes[outcome], levels = outcomes[fig_o])]
p <- ggplot(pts, aes(cobertura, pct)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_ribbon(data = ln, aes(ymin = lo, ymax = hi), fill = "#0B4F6C", alpha = 0.15) +
  geom_line(data = ln, colour = "#0B4F6C", linewidth = 1) +
  geom_point(aes(size = w), colour = "#0B4F6C", alpha = 0.6, show.legend = FALSE) +
  geom_text(aes(label = unit), size = 3, vjust = -1) +
  facet_wrap(~ outcome, nrow = 1) + coord_cartesian(ylim = c(-90, 90)) +
  labs(x = "Cobertura acumulada da vacina materna (%)", y = "Diferença em relação ao esperado em 2026 (%)",
       caption = "Pontos: estimativa de cada UF (modelo controlado sem tendência, referência 2023-2025); tamanho proporcional à precisão. Linha e faixa: metarregressão (IC 95%).") +
  theme_bw(base_size = 12) + theme(strip.background = element_blank(), plot.caption = element_text(size = 8, hjust = 0))
ggsave(file.path(dir_out, "figuras", "dose_resposta_uf.png"), p, width = 13, height = 5.5, dpi = 300, bg = "white")

# (b) DiD com exposição contínua ---------------------------------------------------------------------------------
s <- fread("data/controle_6a11m/series_uf_lt6_6a11m.csv")[, month := as.Date(month)]
s <- s[month >= as.Date("2023-01-01") & month <= end_date]
ex <- fread("data/cobertura/cobertura_uf_mes.csv")[, month := as.Date(month)]
s <- merge(s, ex[, .(uf, month, prop = prop_protegidos_lt6)], by = c("uf", "month"), all.x = TRUE)
s[month < vaccine_date & is.na(prop), prop := 0]
s <- s[!is.na(prop)]                                              # meses de 2026 sem doses disponíveis ficam de fora
s[, `:=`(cob10 = prop / 10, month_num = month(month), t = months_between(as.Date("2023-01-01"), month) / 12,
         lt6 = as.integer(group == "lt6"), mes = factor(format(month, "%Y-%m")))]
message("DiD: meses de ", format(min(s$month), "%m/%Y"), " a ", format(max(s$month), "%m/%Y"))

did <- list()
add <- function(o, modelo, fit, termo) {
  if (is.null(fit)) return(NULL)
  ct <- tryCatch(coeftable(fit), error = function(e) NULL)
  if (is.null(ct) || !termo %in% rownames(ct)) return(NULL)
  b <- ct[termo, 1]; se <- ct[termo, 2]
  did[[length(did) + 1]] <<- data.table(outcome = o, modelo = modelo, n_obs = nobs(fit),
    pct_por_10pp = pct(b), lo = pct(b - 1.96 * se), hi = pct(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)))
}
for (o in names(outcomes)) {
  s[, y := round(get(o))]
  s[, pop := if (o %in% sih) infants_sus else infants]
  a <- s[lt6 == 1]; c6 <- s[lt6 == 0]
  # DiD: < 6 meses
  add(o, "DiD, < 6 meses", tryCatch(fepois(y ~ cob10 | uf^month_num + mes, offset = ~ log(pop), data = a, cluster = ~ uf),
      error = function(e) NULL), "cob10")
  # DiD com tendência linear própria de cada UF
  add(o, "DiD + tendência por UF", tryCatch(fepois(y ~ cob10 | uf^month_num + mes + uf[t], offset = ~ log(pop), data = a, cluster = ~ uf),
      error = function(e) NULL), "cob10")
  # tripla diferença: < 6 meses x 6 a 11 meses
  add(o, "Tripla diferença (< 6 m x 6-11 m)", tryCatch(fepois(y ~ cob10:lt6 | uf^mes + lt6^mes + uf^lt6^month_num,
      offset = ~ log(pop), data = s, cluster = ~ uf), error = function(e) NULL), "cob10:lt6")
  # controle negativo de população: 6 a 11 meses com a exposição dos < 6 meses (esperado: sem efeito)
  add(o, "Controle: 6 a 11 meses", tryCatch(fepois(y ~ cob10 | uf^month_num + mes, offset = ~ log(pop), data = c6, cluster = ~ uf),
      error = function(e) NULL), "cob10")
}
did <- rbindlist(did)[, desfecho := outcomes[outcome]]
fwrite(did, file.path(dir_out, "dose_resposta_did.csv"), bom = TRUE)

# Resumo ------------------------------------------------------------------------------------------------------
fmt <- function(x, lo, hi, p) sprintf("%.0f%% (%.0f; %.0f)%s", x, lo, hi, ifelse(p < 0.05, "*", ""))
cat("\nMetarregressão (variação % do efeito por +10 pontos de cobertura):\n")
print(dcast(meta[, .(desfecho, cenario, v = fmt(pct_por_10pp, lo, hi, p))], desfecho ~ cenario, value.var = "v"))
cat("\nDiD com exposição contínua (variação % da taxa por +10 pontos de < 6 meses protegidos):\n")
print(dcast(did[, .(desfecho, modelo, v = fmt(pct_por_10pp, lo, hi, p))], desfecho ~ modelo, value.var = "v"))
message("Concluído. Resultados em ", dir_out)
