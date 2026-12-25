# DiD por UF com efeitos fixos de REGIÃO x MÊS-CALENDÁRIO (versão nova; não altera o 17).
# Motivo: no 17, a comparação "cobertura alta x baixa" mistura cobertura com a sazonalidade do Norte
# (as UFs de cobertura baixa são quase todas do Norte) e o estudo de eventos mostrou diferenças antes da vacina.
# Com região x mês-calendário, cada mês é comparado só entre UFs da mesma região.
# Referência: jan/2023 a dez/2025 (análise principal sem 2022); pós: jan a set/2026. Não baixa nada.
# Entradas: data/controle_6a11m/series_uf_lt6_6a11m.csv; data/cobertura/cobertura_uf.csv e cobertura_uf_mes.csv (do 17).
# Modelos (Poisson, fixest, população como offset, EP agrupado por UF), cada um com os EF antigos e com região x mês:
#   a) DiD binário: cobertura alta (>= mediana) x baixa, < 6 meses; controle em 6 a 11 meses
#   b) Estudo de eventos (jul/2025 a set/2026) + teste conjunto dos meses jul-dez/2025 (pré-tendência)
#   c) DiD contínuo: por 10 pontos de < 6 meses protegidos (até ago/2026); controle em 6 a 11 meses
#   d) Tripla diferença binária e contínua (< 6 m x 6-11 m)
# Saídas em V2512_DID_REGIAO/: did_regiao.csv, estudo_eventos_regiao.csv, pretendencia_regiao.csv,
#   variacao_cobertura_por_regiao.csv, figuras/estudo_eventos_regiao.png

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
source("R/00_setup.R")
library(fixest)
library(ggplot2)

dir_out <- "V2512_DID_REGIAO"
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
cob <- fread("data/cobertura/cobertura_uf.csv")[, .(uf, cobertura, alta)]
ex  <- fread("data/cobertura/cobertura_uf_mes.csv")[, .(uf, month = as.Date(month), prop = prop_protegidos_lt6)]
s <- fread("data/controle_6a11m/series_uf_lt6_6a11m.csv")[, month := as.Date(month)]
s <- s[month >= as.Date("2023-01-01") & month <= end_date]
s <- merge(s, cob, by = "uf")
s <- merge(s, ex, by = c("uf", "month"), all.x = TRUE)
s[, `:=`(regiao = regiao[uf], month_num = month(month), mes = format(month, "%Y-%m"),
         post = as.integer(month >= vaccine_date), lt6 = as.integer(group == "lt6"), cob10 = prop / 10)]
s[, periodo := fifelse(month < as.Date("2025-07-01"), "ref", mes)]

# Quanto a cobertura varia DENTRO de cada região (é essa variação que o modelo com região x mês usa)
vr <- cob[, .(regiao = regiao[uf], uf, cobertura, alta)][, .(n_uf = .N, n_alta = sum(alta), min = min(cobertura),
         max = max(cobertura), amplitude = max(cobertura) - min(cobertura)), by = regiao]
fwrite(vr, file.path(dir_out, "variacao_cobertura_por_regiao.csv"), bom = TRUE)
cat("\nVariação da cobertura dentro de cada região:\n"); print(vr)

# 2. Modelos -------------------------------------------------------------------------------------------------
fe <- list(antigo = list(dd = "uf^month_num + mes", tri = "uf^mes + lt6^mes + uf^lt6^month_num"),
           regiao = list(dd = "uf^month_num + regiao^mes", tri = "uf^mes + lt6^regiao^mes + uf^lt6^month_num"))
fe_lab <- c(antigo = "EF de mês-calendário (como no 17)", regiao = "EF de região x mês-calendário")
ajusta <- function(rhs, fe_txt, d) tryCatch(
  fepois(as.formula(paste("y ~", rhs, "|", fe_txt)), offset = ~ log(pop), data = d, cluster = ~ uf),
  error = function(e) { message("  falhou: ", conditionMessage(e)); NULL })

res <- list(); ev <- list(); pre <- list()
guarda <- function(o, k, modelo, fit, termo) {
  if (is.null(fit)) return(invisible())
  ct <- tryCatch(coeftable(fit), error = function(e) NULL)
  if (is.null(ct) || !termo %in% rownames(ct)) return(invisible())
  b <- ct[termo, 1]; se <- ct[termo, 2]
  res[[length(res) + 1]] <<- data.table(outcome = o, efeitos_fixos = fe_lab[[k]], modelo = modelo, n_obs = nobs(fit),
    pct = pct(b), lo = pct(b - 1.96 * se), hi = pct(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)))
}

for (o in names(outcomes)) {
  message("Desfecho: ", outcomes[[o]])
  s[, y := round(get(o))]
  s[, pop := if (o %in% sih) infants_sus else infants]
  a <- copy(s[lt6 == 1])[, trat := post * alta]
  c6 <- copy(s[lt6 == 0])[, trat := post * alta]
  st <- copy(s)[, `:=`(trat3 = post * alta * lt6, cob3 = fifelse(lt6 == 1, cob10, 0))]
  for (k in names(fe)) {
    guarda(o, k, "a) DiD binário (alta x baixa), < 6 m", ajusta("trat", fe[[k]]$dd, a), "trat")
    guarda(o, k, "a) Controle: DiD binário, 6 a 11 m", ajusta("trat", fe[[k]]$dd, c6), "trat")
    guarda(o, k, "c) DiD contínuo (por 10 pontos), < 6 m", ajusta("cob10", fe[[k]]$dd, a[!is.na(cob10)]), "cob10")
    guarda(o, k, "c) Controle: DiD contínuo, 6 a 11 m", ajusta("cob10", fe[[k]]$dd, c6[!is.na(cob10)]), "cob10")
    guarda(o, k, "d) Tripla diferença binária", ajusta("trat3", fe[[k]]$tri, st), "trat3")
    guarda(o, k, "d) Tripla diferença contínua (por 10 pontos)", ajusta("cob3", fe[[k]]$tri, st[!is.na(cob10)]), "cob3")
    # b) estudo de eventos e teste conjunto de pré-tendência (jul-dez/2025)
    f <- ajusta('i(periodo, alta, ref = "ref")', fe[[k]]$dd, a)
    if (!is.null(f)) {
      ct <- as.data.table(coeftable(f), keep.rownames = "termo")
      ct[, mes := sub("^periodo::([0-9-]+):alta$", "\\1", termo)]
      ev[[length(ev) + 1]] <- ct[, .(outcome = o, efeitos_fixos = fe_lab[[k]], mes, pct = pct(Estimate),
                                     lo = pct(Estimate - 1.96 * `Std. Error`), hi = pct(Estimate + 1.96 * `Std. Error`))]
      w <- tryCatch(wald(f, keep = "^periodo::2025-(07|08|09|10|11|12):alta$", print = FALSE), error = function(e) NULL)
      if (!is.null(w)) pre[[length(pre) + 1]] <- data.table(outcome = o, efeitos_fixos = fe_lab[[k]],
        estatistica = unname(w$stat), p = unname(w$p), gl1 = unname(w$df1), gl2 = unname(w$df2))
    }
  }
}
res <- rbindlist(res)[, desfecho := outcomes[outcome]]
ev  <- rbindlist(ev)[, desfecho := outcomes[outcome]]
pre <- rbindlist(pre)[, desfecho := outcomes[outcome]]
fwrite(res, file.path(dir_out, "did_regiao.csv"), bom = TRUE)
fwrite(ev,  file.path(dir_out, "estudo_eventos_regiao.csv"), bom = TRUE)
fwrite(pre, file.path(dir_out, "pretendencia_regiao.csv"), bom = TRUE)

# 3. Figura: estudo de eventos, EF antigos x região x mês ---------------------------------------------------
fo <- c("bronchiolitis", "pneumonia", "sari_rsv", "sari_flu")
x <- ev[outcome %in% fo][, `:=`(m = as.Date(paste0(mes, "-01")) + ifelse(efeitos_fixos == fe_lab[["regiao"]], 8, -8),
                                desfecho = factor(desfecho, levels = outcomes[fo]))]
p <- ggplot(x, aes(m, pct, colour = efeitos_fixos, shape = efeitos_fixos)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_vline(xintercept = vaccine_date - 15, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.3) +
  facet_wrap(~ desfecho, nrow = 2) + coord_cartesian(ylim = c(-80, 150)) +
  scale_colour_manual(values = c("#9A9A9A", "#0B4F6C"), name = NULL) + scale_shape_manual(values = c(1, 16), name = NULL) +
  scale_x_date(date_labels = "%m/%y", date_breaks = "2 months") +
  labs(x = NULL, y = "Diferença UFs de cobertura alta x baixa (%)",
       caption = "Estudo de eventos (Poisson; IC 95% agrupado por UF). Referência: jan/2023 a jun/2025. Linha tracejada: início de 2026.") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom", strip.background = element_blank(),
                                   plot.caption = element_text(size = 8, hjust = 0))
ggsave(file.path(dir_out, "figuras", "estudo_eventos_regiao.png"), p, width = 12, height = 8, dpi = 300, bg = "white")

# 4. Resumo no console --------------------------------------------------------------------------------------
cat("\nDiD (variação %; IC 95%; * p < 0,05):\n")
print(dcast(res[, .(desfecho, efeitos_fixos, modelo, v = sprintf("%.0f (%.0f; %.0f)%s", pct, lo, hi, ifelse(p < 0.05, "*", "")))],
            modelo + efeitos_fixos ~ desfecho, value.var = "v"))
cat("\nTeste conjunto de pré-tendência (jul-dez/2025):\n")
print(pre[, .(desfecho, efeitos_fixos, p = round(p, 4))])
message("Concluído. Resultados em ", dir_out)
