# Dose-resposta por QUARTIS de cobertura acumulada da UF (versão nova; não altera 16, 17 nem 19).
# Pergunta: a redução de 2026 em < 6 meses cresce do quartil de menor para o de maior cobertura?
# Exposição: cobertura acumulada (doses dez/2025-jul/2026 / nascidos; do 17) em quartis de UF (Q1 = referência) x 2026.
# Tendência: escore 0-3 (Q1 a Q4) x 2026, variação % por quartil.
# Obs.: faixas da proporção MENSAL de protegidos não são estimáveis com EF de mês-calendário (as faixas acompanham o
# calendário e o EF absorve a referência), por isso a dose usada é a cobertura acumulada de cada UF.
# Modelos: Poisson (fixest), EF de UF x mês do ano + mês-calendário (como no 17) ou + região x mês-calendário;
# offset população; EP agrupado por UF. Controles: grupo de 6 a 11 meses e SRAG por influenza.
# Referência: jan/2023 a dez/2025; pós: jan a set/2026. Não baixa nada.
# Saídas em V2512_DOSE_RESPOSTA/: dose_resposta_quartis.csv, figuras/dose_resposta_quartis.png

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
source("R/00_setup.R")
library(fixest)
library(ggplot2)

dir_out <- "V2512_DOSE_RESPOSTA"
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

# 1. Dados ---------------------------------------------------------------------------------------------------
cob <- fread("data/cobertura/cobertura_uf.csv")[, .(uf, cobertura)]
cob[, quartil := cut(cobertura, quantile(cobertura, 0:4 / 4), include.lowest = TRUE, labels = c("Q1", "Q2", "Q3", "Q4"))]
s <- fread("data/controle_6a11m/series_uf_lt6_6a11m.csv")[, month := as.Date(month)]
s <- s[month >= as.Date("2023-01-01") & month <= end_date]
s <- merge(s, cob, by = "uf")
s[, `:=`(regiao = regiao[uf], month_num = month(month), mes = format(month, "%Y-%m"),
         post = as.integer(month >= vaccine_date), lt6 = as.integer(group == "lt6"))]
s[, `:=`(q2 = post * (quartil == "Q2"), q3 = post * (quartil == "Q3"), q4 = post * (quartil == "Q4"),
         escore = post * (as.integer(quartil) - 1))]
qt <- cob[, .(n = .N, min = round(min(cobertura), 1), max = round(max(cobertura), 1),
              ufs = paste(sort(uf), collapse = " ")), by = quartil][order(quartil)]
cat("\nQuartis de cobertura acumulada:\n"); print(qt)

# 2. Modelos -------------------------------------------------------------------------------------------------
fe <- c(antigo = "uf^month_num + mes", regiao = "uf^month_num + regiao^mes")
fe_lab <- c(antigo = "EF de mês-calendário", regiao = "EF de região x mês-calendário")
ajusta <- function(rhs, fe_txt, d) tryCatch(
  fepois(as.formula(paste("y ~", rhs, "|", fe_txt)), offset = ~ log(pop), data = d, cluster = ~ uf),
  error = function(e) { message("  falhou: ", conditionMessage(e)); NULL })
tira <- function(fit, termos, rotulos) {
  if (is.null(fit)) return(NULL)
  ct <- coeftable(fit); ok <- termos %in% rownames(ct)
  data.table(termo = rotulos[ok], pct = pct(ct[termos[ok], 1]), lo = pct(ct[termos[ok], 1] - 1.96 * ct[termos[ok], 2]),
             hi = pct(ct[termos[ok], 1] + 1.96 * ct[termos[ok], 2]), p = 2 * pnorm(-abs(ct[termos[ok], 3])), n_obs = nobs(fit))
}

rb <- list()
for (o in names(outcomes)) {
  message("Desfecho: ", outcomes[[o]])
  s[, y := round(get(o))]
  s[, pop := if (o %in% sih) infants_sus else infants]
  for (k in names(fe)) for (g in c(1, 0)) {
    d <- s[lt6 == g]
    tb <- rbind(tira(ajusta("q2 + q3 + q4", fe[[k]], d), c("q2", "q3", "q4"), c("Q2", "Q3", "Q4")),
                tira(ajusta("escore", fe[[k]], d), "escore", "Tendência (por quartil)"))
    if (!is.null(tb) && nrow(tb)) rb[[length(rb) + 1]] <- tb[, `:=`(outcome = o,
      grupo = if (g == 1) "< 6 meses" else "6 a 11 meses (controle)", efeitos_fixos = fe_lab[[k]])]
  }
}
rb <- rbindlist(rb)[, desfecho := outcomes[outcome]]
fwrite(rb, file.path(dir_out, "dose_resposta_quartis.csv"), bom = TRUE)

# 3. Figura: variação por quartil (Q1 = 0), EF de região x mês, < 6 meses e 6 a 11 meses -------------------------
x <- rb[efeitos_fixos == fe_lab[["regiao"]] & termo %in% c("Q2", "Q3", "Q4")]
x <- rbind(unique(x[, .(outcome, grupo, desfecho)])[, `:=`(termo = "Q1", pct = 0, lo = NA_real_, hi = NA_real_)],
           x[, .(outcome, grupo, desfecho, termo, pct, lo, hi)])
lab_q <- setNames(sprintf("%s\n%.0f-%.0f%%", qt$quartil, qt$min, qt$max), qt$quartil)
x[, `:=`(termo = factor(lab_q[termo], levels = lab_q), desfecho = factor(desfecho, levels = outcomes),
         grupo = factor(grupo, levels = c("< 6 meses", "6 a 11 meses (controle)")))]
# Shows: Dose-response by state coverage quartile: points with 95% CI, quartile across, % change in 2026 vs Q1 up, five outcomes, <6 m vs 6-11 m.
# Methods:
# 1. State cumulative maternal RSV vaccine coverage (doses Dec/2025-Jul/2026 / live births), split into quartiles of the 27 states.
# 2. Poisson model, monthly counts Jan/2023-Sep/2026, state x month-of-year and region x calendar-month fixed effects, population offset.
# 3. Quartile x 2026 terms; Q1 (lowest coverage) is the reference and drawn at 0; bars are 95% CI clustered by state.
# 4. The same model fitted separately to infants aged 6-11 months as a control group.
p <- ggplot(x, aes(termo, pct, colour = grupo, shape = grupo, group = grupo)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_line(position = position_dodge(0.4), linewidth = 0.4, alpha = 0.6) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(0.4), size = 0.4, na.rm = TRUE) +
  facet_wrap(~ desfecho, nrow = 1) + coord_cartesian(ylim = c(-75, 100)) +
  scale_colour_manual(values = c("#0B4F6C", "#9A9A9A"), name = NULL) + scale_shape_manual(values = c(16, 1), name = NULL) +
  labs(x = "Quartil de cobertura vacinal materna da UF", y = "Variação em 2026 em relação ao Q1 (%)",
       caption = "Poisson com EF de UF x mês do ano e de região x mês-calendário; IC 95% agrupado por UF. Referência: jan/2023 a dez/2025; Q1 = UFs de menor cobertura.") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom", strip.background = element_blank(),
                                   plot.caption = element_text(size = 8, hjust = 0))
ggsave(file.path(dir_out, "figuras", "dose_resposta_quartis.png"), p, width = 15, height = 5.5, dpi = 300, bg = "white")

# 4. Resumo -------------------------------------------------------------------------------------------------
cat("\nVariação % em 2026 por quartil de cobertura (Q1 = referência); IC 95%; * p < 0,05:\n")
print(dcast(rb[, .(grupo, efeitos_fixos, termo, desfecho, v = sprintf("%.0f (%.0f; %.0f)%s", pct, lo, hi, ifelse(p < 0.05, "*", "")))],
            grupo + efeitos_fixos + termo ~ desfecho, value.var = "v"))
message("Concluído. Resultados em ", dir_out)
