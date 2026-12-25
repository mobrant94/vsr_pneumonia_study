# Análise por TERCIS de cobertura vacinal materna (versão nova; base do documento clínico; não altera 17 a 21).
# Tercis balanceados das 27 UFs (9/9/9) pela cobertura acumulada (doses dez/2025-jul/2026 / nascidos; do 17).
# Referência jan/2023 a dez/2025; pós jan a set/2026. Poisson (fixest), offset população, EP agrupado por UF.
# EF de UF x mês do ano + mês-calendário (comparação nacional) ou + região x mês-calendário (dentro da região).
#  A) DiD por tercil: T2 x T1, T3 x T1 e tendência por tercil (escore 0-2), em < 6 meses e em 6 a 11 meses (controle)
#  B) Tripla diferença por tercil: o mesmo, descontando o grupo de 6 a 11 meses da mesma UF e mês
#  C) Estudo de eventos T3 x T1 (jul/2025 a set/2026) e teste conjunto de pré-tendência (jul-dez/2025)
#  D) DiD contínuo (por 10 pontos de < 6 meses protegidos), para referência
# Saídas em V2512_TERCIS/: efeitos_tercis.csv, estudo_eventos_tercis.csv, pretendencia_tercis.csv, grupos_tercis.csv,
#   figuras/estudo_eventos_tercis.png, figuras/dose_resposta_tercis.png

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
source("R/00_setup.R")
library(fixest)
library(ggplot2)

dir_out <- "V2512_TERCIS"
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

# 1. Dados e tercis -------------------------------------------------------------------------------------------
cob <- fread("data/cobertura/cobertura_uf.csv")[, .(uf, cobertura)]
setorder(cob, cobertura, uf)
cob[, `:=`(tercil = rep(c("T1", "T2", "T3"), each = 9L), regiao = regiao[uf])]
gt <- cob[, .(n = .N, min = round(min(cobertura), 1), max = round(max(cobertura), 1), ufs = paste(uf, collapse = ", ")), by = tercil]
fwrite(cob, file.path(dir_out, "grupos_tercis.csv"), bom = TRUE)
cat("\nTercis:\n"); print(gt)
ex <- fread("data/cobertura/cobertura_uf_mes.csv")[, .(uf, month = as.Date(month), prop = prop_protegidos_lt6)]
s <- fread("data/controle_6a11m/series_uf_lt6_6a11m.csv")[, month := as.Date(month)]
s <- s[month >= as.Date("2023-01-01") & month <= end_date]
s <- merge(s, cob[, .(uf, tercil)], by = "uf")
s <- merge(s, ex, by = c("uf", "month"), all.x = TRUE)
s[, `:=`(regiao = regiao[uf], month_num = month(month), mes = format(month, "%Y-%m"),
         post = as.integer(month >= vaccine_date), lt6 = as.integer(group == "lt6"), cob10 = prop / 10)]
s[, `:=`(t2 = post * (tercil == "T2"), t3 = post * (tercil == "T3"), esc = post * (as.integer(factor(tercil)) - 1),
         alta = fifelse(tercil == "T3", 1L, fifelse(tercil == "T1", 0L, NA_integer_)))]
s[, `:=`(t2l = t2 * lt6, t3l = t3 * lt6, escl = esc * lt6, cobl = fifelse(lt6 == 1, cob10, 0))]
s[, periodo := fifelse(month < as.Date("2025-07-01"), "ref", mes)]

# 2. Modelos -------------------------------------------------------------------------------------------------
fe <- list(nacional = c(dd = "uf^month_num + mes", tri = "uf^mes + lt6^mes + uf^lt6^month_num"),
           regiao = c(dd = "uf^month_num + regiao^mes", tri = "uf^mes + lt6^regiao^mes + uf^lt6^month_num"))
fe_lab <- c(nacional = "Comparação nacional", regiao = "Dentro da região")
ajusta <- function(rhs, fe_txt, d) tryCatch(
  fepois(as.formula(paste("y ~", rhs, "|", fe_txt)), offset = ~ log(pop), data = d, cluster = ~ uf),
  error = function(e) { message("  falhou: ", conditionMessage(e)); NULL })
tira <- function(fit, termos, rotulos) {
  if (is.null(fit)) return(NULL)
  ct <- coeftable(fit); ok <- termos %in% rownames(ct)
  if (!any(ok)) return(NULL)
  data.table(termo = rotulos[ok], pct = pct(ct[termos[ok], 1]), lo = pct(ct[termos[ok], 1] - 1.96 * ct[termos[ok], 2]),
             hi = pct(ct[termos[ok], 1] + 1.96 * ct[termos[ok], 2]), p = 2 * pnorm(-abs(ct[termos[ok], 3])), n_obs = nobs(fit))
}
lab <- c("T2 x T1", "T3 x T1")
res <- list(); ev <- list(); pre <- list()
add <- function(tb, o, analise, k) if (!is.null(tb) && nrow(tb))
  res[[length(res) + 1]] <<- tb[, `:=`(outcome = o, analise = analise, comparacao = fe_lab[[k]])]

for (o in names(outcomes)) {
  message("Desfecho: ", outcomes[[o]])
  s[, y := round(get(o))]
  s[, pop := if (o %in% sih) infants_sus else infants]
  a <- s[lt6 == 1]; c6 <- s[lt6 == 0]
  for (k in names(fe)) {
    dd <- fe[[k]][["dd"]]; tri <- fe[[k]][["tri"]]
    add(rbind(tira(ajusta("t2 + t3", dd, a), c("t2", "t3"), lab), tira(ajusta("esc", dd, a), "esc", "Tendência por tercil")),
        o, "DiD por tercil, < 6 meses", k)
    add(rbind(tira(ajusta("t2 + t3", dd, c6), c("t2", "t3"), lab), tira(ajusta("esc", dd, c6), "esc", "Tendência por tercil")),
        o, "DiD por tercil, 6 a 11 meses (controle)", k)
    add(rbind(tira(ajusta("t2l + t3l", tri, s), c("t2l", "t3l"), lab), tira(ajusta("escl", tri, s), "escl", "Tendência por tercil")),
        o, "Tripla diferença por tercil", k)
    add(tira(ajusta("cob10", dd, a[!is.na(cob10)]), "cob10", "Por 10 pontos de protegidos"), o, "DiD contínuo, < 6 meses", k)
    add(tira(ajusta("cob10", dd, c6[!is.na(cob10)]), "cob10", "Por 10 pontos de protegidos"), o, "DiD contínuo, 6 a 11 meses (controle)", k)
    f <- ajusta('i(periodo, alta, ref = "ref")', dd, a[!is.na(alta)])
    if (!is.null(f)) {
      ct <- as.data.table(coeftable(f), keep.rownames = "termo")
      ct[, mes := sub("^periodo::([0-9-]+):alta$", "\\1", termo)]
      ev[[length(ev) + 1]] <- ct[, .(outcome = o, comparacao = fe_lab[[k]], mes, pct = pct(Estimate),
                                     lo = pct(Estimate - 1.96 * `Std. Error`), hi = pct(Estimate + 1.96 * `Std. Error`))]
      w <- tryCatch(wald(f, keep = "^periodo::2025-(07|08|09|10|11|12):alta$", print = FALSE), error = function(e) NULL)
      pre[[length(pre) + 1]] <- data.table(outcome = o, comparacao = fe_lab[[k]], p = if (is.null(w)) NA_real_ else unname(w$p))
    }
  }
}
res <- rbindlist(res)[, desfecho := outcomes[outcome]]
ev  <- rbindlist(ev)[, desfecho := outcomes[outcome]]
pre <- rbindlist(pre)[, desfecho := outcomes[outcome]]
fwrite(res, file.path(dir_out, "efeitos_tercis.csv"), bom = TRUE)
fwrite(ev,  file.path(dir_out, "estudo_eventos_tercis.csv"), bom = TRUE)
fwrite(pre, file.path(dir_out, "pretendencia_tercis.csv"), bom = TRUE)

# 3. Figuras -------------------------------------------------------------------------------------------------
# Shows: estudo_eventos_tercis.png: Event study: points with 95% CI, month across, % difference T3 vs T1 up, four outcomes, national vs within-region comparison.
# Methods: estudo_eventos_tercis.png
# 1. States split into balanced terciles of cumulative maternal RSV vaccine coverage; T3 (highest) compared with T1 (lowest), T2 left out.
# 2. Poisson model of monthly admissions in infants <6 months, Jan/2023-Sep/2026, with a T3 term for each month from Jul/2025.
# 3. Fixed effects of state x month-of-year plus calendar month (national) or region x calendar month (within region); population offset.
# 4. Reference: Jan/2023-Jun/2025; bars are 95% CI clustered by state.
fo <- c("bronchiolitis", "pneumonia", "sari_rsv", "sari_flu")
x <- ev[outcome %in% fo][, `:=`(m = as.Date(paste0(mes, "-01")) + ifelse(comparacao == fe_lab[["regiao"]], 8, -8),
                                desfecho = factor(desfecho, levels = outcomes[fo]))]
p1 <- ggplot(x, aes(m, pct, colour = comparacao, shape = comparacao)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_vline(xintercept = vaccine_date - 15, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.3) +
  facet_wrap(~ desfecho, nrow = 2) + coord_cartesian(ylim = c(-80, 150)) +
  scale_colour_manual(values = c("#9A9A9A", "#0B4F6C"), name = NULL) + scale_shape_manual(values = c(1, 16), name = NULL) +
  scale_x_date(date_labels = "%m/%y", date_breaks = "2 months") +
  labs(x = NULL, y = "Diferença tercil de maior x menor cobertura (%)",
       caption = "Estudo de eventos (Poisson; IC 95% agrupado por UF). Referência: jan/2023 a jun/2025. Linha tracejada: início de 2026.") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom", strip.background = element_blank(),
                                   plot.caption = element_text(size = 8, hjust = 0))
ggsave(file.path(dir_out, "figuras", "estudo_eventos_tercis.png"), p1, width = 12, height = 8, dpi = 300, bg = "white")

# Shows: dose_resposta_tercis.png: Dose-response by coverage tercile: points with 95% CI, tercile across, % change in 2026 vs T1 up, five outcomes, <6 m vs 6-11 m, within region.
# Methods: dose_resposta_tercis.png
# 1. States split into balanced terciles of cumulative maternal RSV vaccine coverage (9 states each).
# 2. Poisson model of monthly admissions Jan/2023-Sep/2026, state x month-of-year and region x calendar-month fixed effects, population offset.
# 3. Tercile x 2026 terms; T1 (lowest coverage) is the reference and drawn at 0; bars are 95% CI clustered by state.
# 4. The same model fitted separately to infants aged 6-11 months as a control group.
lab_t <- setNames(sprintf("%s\n%.0f-%.0f%%", gt$tercil, gt$min, gt$max), gt$tercil)
y2 <- res[comparacao == fe_lab[["regiao"]] & termo %in% lab & analise %in% c("DiD por tercil, < 6 meses", "DiD por tercil, 6 a 11 meses (controle)")]
y2[, `:=`(tercil = sub(" x T1", "", termo), grupo = fifelse(grepl("< 6", analise), "< 6 meses", "6 a 11 meses (controle)"))]
y2 <- rbind(unique(y2[, .(outcome, desfecho, grupo)])[, `:=`(tercil = "T1", pct = 0, lo = NA_real_, hi = NA_real_)],
            y2[, .(outcome, desfecho, grupo, tercil, pct, lo, hi)])
y2[, `:=`(tercil = factor(lab_t[tercil], levels = lab_t), desfecho = factor(desfecho, levels = outcomes),
          grupo = factor(grupo, levels = c("< 6 meses", "6 a 11 meses (controle)")))]
p2 <- ggplot(y2, aes(tercil, pct, colour = grupo, shape = grupo, group = grupo)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_line(position = position_dodge(0.4), linewidth = 0.4, alpha = 0.6) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(0.4), size = 0.4, na.rm = TRUE) +
  facet_wrap(~ desfecho, nrow = 1) + coord_cartesian(ylim = c(-60, 60)) +
  scale_colour_manual(values = c("#0B4F6C", "#9A9A9A"), name = NULL) + scale_shape_manual(values = c(16, 1), name = NULL) +
  labs(x = "Tercil de cobertura vacinal materna da UF", y = "Variação em 2026 em relação ao T1 (%)",
       caption = "Poisson com EF de UF x mês do ano e de região x mês-calendário; IC 95% agrupado por UF. Referência: jan/2023 a dez/2025; T1 = UFs de menor cobertura.") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom", strip.background = element_blank(),
                                   plot.caption = element_text(size = 8, hjust = 0))
ggsave(file.path(dir_out, "figuras", "dose_resposta_tercis.png"), p2, width = 15, height = 5.5, dpi = 300, bg = "white")
graphics.off()

# 4. Resumo -------------------------------------------------------------------------------------------------
cat("\nVariação % em 2026 (IC 95%; * p < 0,05):\n")
print(dcast(res[, .(analise, comparacao, termo, desfecho, v = sprintf("%.0f (%.0f; %.0f)%s", pct, lo, hi, ifelse(p < 0.05, "*", "")))],
            comparacao + analise + termo ~ desfecho, value.var = "v"), nrows = 200)
cat("\nPré-tendência T3 x T1 (p do teste conjunto jul-dez/2025):\n")
print(pre[, .(desfecho, comparacao, p = signif(p, 3))])
message("Concluído. Resultados em ", dir_out)
