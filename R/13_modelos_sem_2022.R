# Modelos de série temporal interrompida SEM 2022 no período de referência (jan/2023 a dez/2025), menores de 6 meses
# Brasil, cinco regiões e 27 UFs. Versão nova; não altera o 10_modelos_brasil_regiao_uf.R.
#  - ITS sem grupo controle (binomial negativa, população como offset, sazonalidade por mês, indicador de 2026,
#    IC de Newey-West com lag de 12 meses): spline com nó em jan/2024 (análise principal), linear 2023-2025, sem tendência
#  - ITS controlada (6 a 11 meses como grupo controle): quasi-binomial da proporção de eventos em < 6 meses, com
#    log(população < 6 m / população 6-11 m) como offset; mesmas três formas de tendência aplicadas à razão entre os grupos
#  - tabelas separadas por fonte: SIH-SUS (bronquiolite, pneumonia) e SIVEP-Gripe/OpenDataSUS (SRAG, UTI, VMI, óbito, influenza)
# Entrada: data/controle_6a11m/series_uf_lt6_6a11m.csv (09_series_uf_lt6_6a11m.R). Não baixa nada.
# Saídas em output/relatorio_sem2022: resultados_modelos_sem2022.csv, tabela_SIH_sem2022.csv, tabela_SIVEP_sem2022.csv

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
source("R/00_setup.R")
library(MASS)
library(sandwich)

ref_start <- as.Date("2023-01-01")   # novo início do período de referência
dir_out <- "output/relatorio_sem2022"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

regiao <- c(AC = "Norte", AM = "Norte", AP = "Norte", PA = "Norte", RO = "Norte", RR = "Norte", TO = "Norte",
            AL = "Nordeste", BA = "Nordeste", CE = "Nordeste", MA = "Nordeste", PB = "Nordeste", PE = "Nordeste",
            PI = "Nordeste", RN = "Nordeste", SE = "Nordeste",
            ES = "Sudeste", MG = "Sudeste", RJ = "Sudeste", SP = "Sudeste",
            PR = "Sul", RS = "Sul", SC = "Sul",
            DF = "Centro-Oeste", GO = "Centro-Oeste", MS = "Centro-Oeste", MT = "Centro-Oeste")

vars <- c("infants", "infants_sus", "bronchiolitis", "pneumonia", "sari_all", "sari_rsv", "sari_flu",
          "icu_all", "icu_rsv", "imv_all", "imv_rsv", "death_corr_all", "death_corr_rsv")
sih <- c(bronchiolitis = "Bronquiolite", pneumonia = "Pneumonia")
sivep <- c(sari_rsv = "SRAG por VSR", icu_rsv = "UTI por VSR", imv_rsv = "VMI por VSR", death_corr_rsv = "Óbito por VSR",
           sari_all = "SRAG geral", icu_all = "UTI por SRAG geral", imv_all = "VMI por SRAG geral",
           death_corr_all = "Óbito por SRAG geral", sari_flu = "SRAG por influenza (controle negativo)")
outcomes <- c(sih, sivep)

# 1. Séries do Brasil, das regiões e das UFs, de jan/2023 a end_date ---------------------------------------
s <- fread("data/controle_6a11m/series_uf_lt6_6a11m.csv")[, month := as.Date(month)]
s <- s[month >= ref_start & month <= end_date]
s[, region := regiao[uf]]
u <- rbind(s[, lapply(.SD, sum), by = .(month, group), .SDcols = vars][, `:=`(level = "Brasil", unit = "Brasil")],
           s[, lapply(.SD, sum), by = .(region, month, group), .SDcols = vars][, `:=`(level = "Região", unit = region)][, region := NULL],
           s[, c(.(level = "UF", unit = uf), .SD), .SDcols = c("month", "group", vars)], use.names = TRUE)
d0 <- merge(u[group == "lt6", !"group"], u[group == "6to11", !"group"], by = c("level", "unit", "month"), suffixes = c("_t", "_c"))
d0[, time := months_between(ref_start, month)]                       # 0 = jan/2023
d0[, `:=`(month_num = month(month), post = as.integer(month >= vaccine_date),
          t = time / 12, k24 = pmax(0, time - 12) / 12,             # nó em jan/2024
          time_c = (time - mean(time)) / 12)]
setorder(d0, level, unit, month)
units <- unique(d0[, .(level, unit)])

# 2. Modelos -------------------------------------------------------------------------------------------------
uncontrolled <- c(spline_24 = "t + k24", linear = "time_c", no_trend = "1")
controlled   <- c(ctl_spline_24 = "t + k24", ctl_linear = "time_c", ctl_no_trend = "1")
labels <- c(spline_24 = "Spline, nó em jan/2024 (principal)", linear = "Linear 2023-2025", no_trend = "Sem tendência",
            ctl_spline_24 = "Controlada, spline jan/2024", ctl_linear = "Controlada, linear", ctl_no_trend = "Controlada, sem tendência")

newey <- function(fit) {
  V <- tryCatch(NeweyWest(fit, lag = nw_lag, prewhite = FALSE, adjust = TRUE), error = function(e) NULL)
  if (is.null(V) || !"post" %in% rownames(V) || !is.finite(V["post", "post"])) return(NA_real_)
  sqrt(V["post", "post"])
}

results <- list()
for (i in seq_len(nrow(units))) {
  message("Modelos sem 2022: ", units$unit[i], " (", i, " de ", nrow(units), ")")
  du <- d0[level == units$level[i] & unit == units$unit[i]]
  for (out in names(outcomes)) {
    sus <- out %in% names(sih)                       # SIH-SUS: população sem plano de saúde
    du[, yt := round(get(paste0(out, "_t")))]
    du[, yc := round(get(paste0(out, "_c")))]
    du[, pop_t := if (sus) infants_sus_t else infants_t]
    du[, pop_c := if (sus) infants_sus_c else infants_c]
    du[, off := log(pop_t / pop_c)]
    obs <- du[post == 1, sum(yt)]
    enough <- du[post == 0, sum(yt)] >= 30 & obs >= 5

    row <- function(m, family, b, se) data.table(
      level = units$level[i], unit = units$unit[i], source = if (sus) "SIH-SUS" else "SIVEP-Gripe",
      outcome = out, model = m, family = family, events_2026 = obs,
      rr = exp(b), rr_lo = exp(b - 1.96 * se), rr_hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)),
      expected = obs / exp(b))

    for (m in names(uncontrolled)) {
      if (!enough) { results[[length(results) + 1]] <- row(m, "dados insuficientes", NA, NA); next }
      f <- as.formula(paste("yt ~", uncontrolled[[m]], "+ factor(month_num) + post + offset(log(pop_t))"))
      fit <- tryCatch(suppressWarnings(glm.nb(f, data = du, control = glm.control(maxit = 100))), error = function(e) NULL)
      family <- "binomial negativa"
      if (is.null(fit) || !is.finite(fit$theta) || fit$theta > 1e6) {
        fit <- tryCatch(glm(f, family = quasipoisson(), data = du), error = function(e) NULL)
        family <- "quasi-Poisson"
      }
      if (is.null(fit)) { results[[length(results) + 1]] <- row(m, "não convergiu", NA, NA); next }
      results[[length(results) + 1]] <- row(m, family, coef(fit)["post"], newey(fit))
    }
    for (m in names(controlled)) {
      if (!enough || du[, sum(yc)] < 30) { results[[length(results) + 1]] <- row(m, "dados insuficientes", NA, NA); next }
      f <- as.formula(paste("cbind(yt, yc) ~", controlled[[m]], "+ factor(month_num) + post + offset(off)"))
      fit <- tryCatch(glm(f, family = quasibinomial(), data = du), error = function(e) NULL)
      if (is.null(fit)) { results[[length(results) + 1]] <- row(m, "não convergiu", NA, NA); next }
      results[[length(results) + 1]] <- row(m, "quasi-binomial", coef(fit)["post"], newey(fit))
    }
  }
}
results <- rbindlist(results)
results[, `:=`(pct = 100 * (rr - 1), pct_lo = 100 * (rr_lo - 1), pct_hi = 100 * (rr_hi - 1), model_label = labels[model])]
fwrite(results, file.path(dir_out, "resultados_modelos_sem2022.csv"))

# 3. Tabelas por fonte: em cada célula "observado / esperado" e "diferença % (IC 95%)"; * p < 0,05 ---------
num <- function(x) formatC(round(x), big.mark = ".", decimal.mark = ",", format = "d")
pc  <- function(x) sub("-", "−", formatC(x, format = "f", digits = 0, decimal.mark = ","), fixed = TRUE)
results[, cell := fifelse(is.na(rr), "DI",
  sprintf("%s / %s | %s (%s; %s)%s", num(events_2026), num(expected), pc(pct), pc(pct_lo), pc(pct_hi), fifelse(p < 0.05, "*", "")))]
results[, unit := factor(unit, levels = c("Brasil", "Norte", "Nordeste", "Centro-Oeste", "Sudeste", "Sul", sort(names(regiao))))]
results[, model_label := factor(model_label, levels = labels)]
for (fonte in c("SIH-SUS", "SIVEP-Gripe")) {
  oo <- if (fonte == "SIH-SUS") sih else sivep
  tb <- dcast(results[source == fonte], level + unit + model_label ~ outcome, value.var = "cell")
  setcolorder(tb, c("level", "unit", "model_label", names(oo)))
  setnames(tb, names(oo), unname(oo))
  setorder(tb, unit, model_label)
  arq <- if (fonte == "SIH-SUS") "tabela_SIH_sem2022.csv" else "tabela_SIVEP_sem2022.csv"
  fwrite(tb, file.path(dir_out, arq), bom = TRUE)     # bom = TRUE: acentos corretos ao abrir no Excel
}

# 4. Resumo no console --------------------------------------------------------------------------------------
print(dcast(results[level == "Brasil"], model_label ~ outcome, value.var = "pct",
            fun.aggregate = function(x) round(x))[, c("model_label", "bronchiolitis", "pneumonia", "sari_rsv", "icu_rsv", "sari_flu"), with = FALSE])
message("Concluído. Tabelas em ", dir_out)
