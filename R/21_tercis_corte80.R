# Sensibilidade da exposição: TERCIS balanceados (9/9/9 UFs) e BINÁRIA com corte em 80% (versão nova; não altera 17, 19 e 20).
# Mesmo desenho da análise principal: referência jan/2023 a dez/2025; pós jan a set/2026; Poisson (fixest), offset população,
# EP agrupado por UF; EF de UF x mês do ano + mês-calendário (nacional) ou + região x mês-calendário (dentro da região).
#  A) Tercis da cobertura acumulada: T2 x T1 e T3 x T1 (27 UFs) + tendência por tercil (escore 0-2)
#  B) Binária: cobertura >= 80% x < 80% (27 UFs)
#  C) Estudo de eventos e teste conjunto de pré-tendência (jul-dez/2025): T3 x T1 (sem T2) e >= 80% x < 80%
# Controles: grupo de 6 a 11 meses e SRAG por influenza. Não baixa nada.
# Saídas em V2512_TERCIS_CORTE80/: efeitos.csv, pretendencia.csv, grupos_uf.csv

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
source("R/00_setup.R")
library(fixest)

dir_out <- "V2512_TERCIS_CORTE80"
dir.create(dir_out, showWarnings = FALSE)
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

# 1. Grupos -------------------------------------------------------------------------------------------------
cob <- fread("data/cobertura/cobertura_uf.csv")[, .(uf, cobertura)]
setorder(cob, cobertura, uf)
cob[, tercil := rep(c("T1", "T2", "T3"), each = 9L)]
cob[, c80 := as.integer(cobertura >= 80)]
cob[, regiao := regiao[uf]]
fwrite(cob, file.path(dir_out, "grupos_uf.csv"), bom = TRUE)
cat("\nTercis:\n"); print(cob[, .(n = .N, min = round(min(cobertura), 1), max = round(max(cobertura), 1),
                                 ufs = paste(uf, collapse = " ")), by = tercil])
cat("\nCorte 80%:\n"); print(cob[, .(n = .N, ufs = paste(uf, collapse = " ")), by = .(c80)])
cat("\nUFs por região em cada grupo:\n"); print(dcast(cob, regiao ~ tercil, fun.aggregate = length))
print(dcast(cob, regiao ~ c80, fun.aggregate = length))

s <- fread("data/controle_6a11m/series_uf_lt6_6a11m.csv")[, month := as.Date(month)]
s <- s[month >= as.Date("2023-01-01") & month <= end_date]
s <- merge(s, cob[, .(uf, tercil, c80)], by = "uf")
s[, `:=`(regiao = regiao[uf], month_num = month(month), mes = format(month, "%Y-%m"),
         post = as.integer(month >= vaccine_date), lt6 = as.integer(group == "lt6"))]
s[, `:=`(t2 = post * (tercil == "T2"), t3 = post * (tercil == "T3"), escore = post * (as.integer(factor(tercil)) - 1),
         trat80 = post * c80, alta_t = fifelse(tercil == "T3", 1L, fifelse(tercil == "T1", 0L, NA_integer_)))]
s[, periodo := fifelse(month < as.Date("2025-07-01"), "ref", mes)]

# 2. Modelos -------------------------------------------------------------------------------------------------
fe <- c(nacional = "uf^month_num + mes", regiao = "uf^month_num + regiao^mes")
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
pretest <- function(fit, var) {
  if (is.null(fit)) return(NA_real_)
  w <- tryCatch(wald(fit, keep = paste0("^periodo::2025-(07|08|09|10|11|12):", var, "$"), print = FALSE), error = function(e) NULL)
  if (is.null(w)) NA_real_ else unname(w$p)
}

res <- list(); pre <- list()
for (o in names(outcomes)) {
  message("Desfecho: ", outcomes[[o]])
  s[, y := round(get(o))]
  s[, pop := if (o %in% sih) infants_sus else infants]
  for (k in names(fe)) {
    for (g in c(1, 0)) {
      d <- s[lt6 == g]
      grupo <- if (g == 1) "< 6 meses" else "6 a 11 meses (controle)"
      tb <- rbind(tira(ajusta("t2 + t3", fe[[k]], d), c("t2", "t3"), c("Tercis: T2 x T1", "Tercis: T3 x T1")),
                  tira(ajusta("escore", fe[[k]], d), "escore", "Tercis: tendência por tercil"),
                  tira(ajusta("trat80", fe[[k]], d), "trat80", "Corte 80%: >= 80% x < 80%"))
      if (!is.null(tb) && nrow(tb)) res[[length(res) + 1]] <- tb[, `:=`(outcome = o, grupo = grupo, comparacao = fe_lab[[k]])]
    }
    a <- s[lt6 == 1]
    pre[[length(pre) + 1]] <- data.table(outcome = o, comparacao = fe_lab[[k]],
      p_T3xT1 = pretest(ajusta('i(periodo, alta_t, ref = "ref")', fe[[k]], a[!is.na(alta_t)]), "alta_t"),
      p_corte80 = pretest(ajusta('i(periodo, c80, ref = "ref")', fe[[k]], a), "c80"))
  }
}
res <- rbindlist(res)[, desfecho := outcomes[outcome]]
pre <- rbindlist(pre)[, desfecho := outcomes[outcome]]
fwrite(res, file.path(dir_out, "efeitos.csv"), bom = TRUE)
fwrite(pre, file.path(dir_out, "pretendencia.csv"), bom = TRUE)

cat("\nVariação % em 2026 (IC 95%; * p < 0,05):\n")
print(dcast(res[, .(grupo, comparacao, termo, desfecho, v = sprintf("%.0f (%.0f; %.0f)%s", pct, lo, hi, ifelse(p < 0.05, "*", "")))],
            grupo + comparacao + termo ~ desfecho, value.var = "v"))
cat("\nPré-tendência (p do teste conjunto jul-dez/2025):\n")
print(pre[, .(desfecho, comparacao, p_T3xT1 = round(p_T3xT1, 4), p_corte80 = round(p_corte80, 4))])
message("Concluído. Resultados em ", dir_out)
