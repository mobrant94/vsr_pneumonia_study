# Todos os modelos de série temporal interrompida para o Brasil, as cinco regiões e as 27 UFs (menores de 6 meses)
#  - ITS sem grupo controle (binomial negativa, população como offset, sazonalidade por mês, indicador de 2026,
#    IC de Newey-West com lag de 12 meses): spline com nós em 2023+2025, 2023+2024 e só 2023; linear (2022-2025,
#    a partir de 2023 e a partir de 2024); quadrática; sem tendência
#  - ITS controlada (6 a 11 meses como grupo controle): regressão quasi-binomial da proporção de eventos em < 6 meses,
#    com log(população < 6 m / população 6-11 m) como offset, sazonalidade, indicador de 2026 e Newey-West;
#    mesmas formas de tendência (aplicadas à razão entre os grupos)
#  - desfecho controle negativo: SRAG por influenza em < 6 meses, com os mesmos modelos
# Entrada: data/controle_6a11m/series_uf_lt6_6a11m.csv (09_series_uf_lt6_6a11m.R)
# Saídas em output/relatorio_modelos: tabelas (.csv) e figuras (.png)

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
source("R/00_setup.R")
library(MASS)
library(sandwich)
library(ggplot2)

dir_out <- "output/relatorio_modelos"
dir.create(file.path(dir_out, "figuras"), recursive = TRUE, showWarnings = FALSE)

regiao <- c(AC = "Norte", AM = "Norte", AP = "Norte", PA = "Norte", RO = "Norte", RR = "Norte", TO = "Norte",
            AL = "Nordeste", BA = "Nordeste", CE = "Nordeste", MA = "Nordeste", PB = "Nordeste", PE = "Nordeste",
            PI = "Nordeste", RN = "Nordeste", SE = "Nordeste",
            ES = "Sudeste", MG = "Sudeste", RJ = "Sudeste", SP = "Sudeste",
            PR = "Sul", RS = "Sul", SC = "Sul",
            DF = "Centro-Oeste", GO = "Centro-Oeste", MS = "Centro-Oeste", MT = "Centro-Oeste")
ordem_uf <- names(regiao)[order(match(regiao, c("Norte", "Nordeste", "Centro-Oeste", "Sudeste", "Sul")))]

vars <- c("infants", "infants_sus", "bronchiolitis", "pneumonia", "sari_all", "sari_rsv", "sari_flu",
          "icu_all", "icu_rsv", "imv_all", "imv_rsv", "death_corr_all", "death_corr_rsv")
outcomes <- c(bronchiolitis = "Bronquiolite", pneumonia = "Pneumonia", sari_rsv = "SRAG por VSR",
              icu_rsv = "UTI por VSR", imv_rsv = "VMI por VSR", death_corr_rsv = "Óbito por VSR",
              sari_all = "SRAG geral", icu_all = "UTI por SRAG geral", imv_all = "VMI por SRAG geral",
              death_corr_all = "Óbito por SRAG geral", sari_flu = "SRAG por influenza (controle negativo)")

# 1. Séries do Brasil, das regiões e das UFs -----------------------------------------------------------------
s <- fread("data/controle_6a11m/series_uf_lt6_6a11m.csv")[, month := as.Date(month)]
s <- s[month >= start_date & month <= end_date]
s[, region := regiao[uf]]
u <- rbind(s[, lapply(.SD, sum), by = .(month, group), .SDcols = vars][, `:=`(level = "Brasil", unit = "Brasil")],
           s[, lapply(.SD, sum), by = .(region, month, group), .SDcols = vars][, `:=`(level = "Região", unit = region)][, region := NULL],
           s[, c(.(level = "UF", unit = uf), .SD), .SDcols = c("month", "group", vars)], use.names = TRUE)
d0 <- merge(u[group == "lt6", !"group"], u[group == "6to11", !"group"], by = c("level", "unit", "month"), suffixes = c("_t", "_c"))
d0[, time := months_between(start_date, month)]
d0[, `:=`(month_num = month(month), post = as.integer(month >= vaccine_date), t = time / 12,
          k23 = pmax(0, time - 12) / 12, k24 = pmax(0, time - 24) / 12, k25 = pmax(0, time - 36) / 12,
          time_c = (time - mean(time)) / 12)]
setorder(d0, level, unit, month)
units <- unique(d0[, .(level, unit)])

# 2. Modelos -------------------------------------------------------------------------------------------------
# tendência (lado direito da fórmula) e início da série de referência
uncontrolled <- list(
  spline_23_25 = c("t + k23 + k25", "2022-01-01"), spline_23_24 = c("t + k23 + k24", "2022-01-01"),
  spline_23    = c("t + k23", "2022-01-01"),       linear       = c("time_c", "2022-01-01"),
  linear_2023  = c("time_c", "2023-01-01"),        linear_2024  = c("time_c", "2024-01-01"),
  quadratic    = c("time_c + I(time_c^2)", "2022-01-01"), no_trend = c("1", "2022-01-01"))
controlled <- list(
  ctl_spline_23_25 = "t + k23 + k25", ctl_spline_23_24 = "t + k23 + k24", ctl_spline_23 = "t + k23",
  ctl_linear = "time_c", ctl_no_trend = "1")
labels <- c(spline_23_25 = "Spline, nós em jan/2023 e jan/2025", spline_23_24 = "Spline, nós em jan/2023 e jan/2024",
            spline_23 = "Spline, nó em jan/2023", linear = "Linear 2022-2025", linear_2023 = "Linear a partir de 2023",
            linear_2024 = "Linear a partir de 2024", quadratic = "Quadrática", no_trend = "Sem tendência",
            ctl_spline_23_25 = "Controlada, spline 2023+2025", ctl_spline_23_24 = "Controlada, spline 2023+2024",
            ctl_spline_23 = "Controlada, spline 2023", ctl_linear = "Controlada, linear", ctl_no_trend = "Controlada, sem tendência")

newey <- function(fit) {
  V <- tryCatch(NeweyWest(fit, lag = nw_lag, prewhite = FALSE, adjust = TRUE), error = function(e) NULL)
  if (is.null(V) || !"post" %in% rownames(V) || !is.finite(V["post", "post"])) return(NA_real_)
  sqrt(V["post", "post"])
}

results <- list(); expected <- list()
for (i in seq_len(nrow(units))) {
  message("Modelos: ", units$unit[i], " (", i, " de ", nrow(units), ")")
  du <- d0[level == units$level[i] & unit == units$unit[i]]

  for (out in names(outcomes)) {
    sus <- out %in% c("bronchiolitis", "pneumonia")   # SIH-SUS: população sem plano de saúde
    du[, yt := round(get(paste0(out, "_t")))]
    du[, yc := round(get(paste0(out, "_c")))]
    du[, pop_t := if (sus) infants_sus_t else infants_t]
    du[, pop_c := if (sus) infants_sus_c else infants_c]
    du[, off := log(pop_t / pop_c)]
    obs <- du[post == 1, sum(yt)]
    ref <- du[post == 0 & month_num <= month(end_date), .(n = sum(yt)), by = year(month)]
    enough <- du[post == 0, sum(yt)] >= 30 & obs >= 5     # poucos eventos: modelo não ajustado

    row <- function(m, family, b, se) data.table(
      level = units$level[i], unit = units$unit[i], outcome = out, model = m, family = family,
      events_2026 = obs, max_ref_year = max(ref$n),
      rr = exp(b), rr_lo = exp(b - 1.96 * se), rr_hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)),
      expected = obs / exp(b))

    # ITS sem grupo controle
    for (m in names(uncontrolled)) {
      if (!enough) { results[[length(results) + 1]] <- row(m, "dados insuficientes", NA, NA); next }
      d <- du[month >= as.Date(uncontrolled[[m]][2])]
      f <- as.formula(paste("yt ~", uncontrolled[[m]][1], "+ factor(month_num) + post + offset(log(pop_t))"))
      fit <- tryCatch(suppressWarnings(glm.nb(f, data = d, control = glm.control(maxit = 100))), error = function(e) NULL)
      family <- "binomial negativa"
      if (is.null(fit) || !is.finite(fit$theta) || fit$theta > 1e6) {
        fit <- tryCatch(glm(f, family = quasipoisson(), data = d), error = function(e) NULL)
        family <- "quasi-Poisson"
      }
      if (is.null(fit)) { results[[length(results) + 1]] <- row(m, "não convergiu", NA, NA); next }
      results[[length(results) + 1]] <- row(m, family, coef(fit)["post"], newey(fit))
      if (units$level[i] != "UF" || m %in% c("spline_23_25", "spline_23", "linear")) {
        cf <- copy(d)[, post := 0]
        expected[[length(expected) + 1]] <- data.table(
          level = units$level[i], unit = units$unit[i], outcome = out, model = m, month = d$month,
          observed = 1000 * d$yt / d$pop_t, expected = 1000 * predict(fit, newdata = cf, type = "response") / d$pop_t)
      }
    }

    # ITS controlada (< 6 meses x 6 a 11 meses)
    for (m in names(controlled)) {
      if (!enough || du[, sum(yc)] < 30) { results[[length(results) + 1]] <- row(m, "dados insuficientes", NA, NA); next }
      f <- as.formula(paste("cbind(yt, yc) ~", controlled[[m]], "+ factor(month_num) + post + offset(off)"))
      fit <- tryCatch(glm(f, family = quasibinomial(), data = du), error = function(e) NULL)
      if (is.null(fit)) { results[[length(results) + 1]] <- row(m, "não convergiu", NA, NA); next }
      results[[length(results) + 1]] <- row(m, "quasi-binomial", coef(fit)["post"], newey(fit))
      if (units$level[i] != "UF" || m == "ctl_no_trend") {
        cf <- copy(du)[, post := 0]
        expected[[length(expected) + 1]] <- data.table(
          level = units$level[i], unit = units$unit[i], outcome = out, model = m, month = du$month,
          observed = (du$yt / du$pop_t) / (du$yc / du$pop_c),
          expected = exp(predict(fit, newdata = cf, type = "link") - du$off))
      }
    }
  }
}
results <- rbindlist(results)
results[, `:=`(pct = 100 * (rr - 1), pct_lo = 100 * (rr_lo - 1), pct_hi = 100 * (rr_hi - 1))]
results[, model_label := labels[model]]
expected <- rbindlist(expected)
fwrite(results, file.path(dir_out, "resultados_modelos.csv"))
fwrite(expected, file.path(dir_out, "esperado_mensal.csv"))

# sazonalidade da SRAG por VSR e da bronquiolite em < 6 meses (2022-2025): mês de pico e % dos casos nos 3 meses consecutivos de maior volume
saz <- list()
for (out in c("sari_rsv", "bronchiolitis")) {
  x <- d0[year(month) <= 2025, .(n = sum(get(paste0(out, "_t")))), by = .(level, unit, m = month_num)]
  setorder(x, level, unit, m)
  saz[[out]] <- x[, .(outcome = out, peak_month = m[which.max(n)],
                      share_3_months = 100 * max(sapply(1:12, function(k) sum(n[((k - 1 + 0:2) %% 12) + 1]))) / sum(n)),
                  by = .(level, unit)]
}
fwrite(rbindlist(saz), file.path(dir_out, "sazonalidade.csv"))

# 3. Figuras -------------------------------------------------------------------------------------------------
main <- c("bronchiolitis", "pneumonia", "sari_rsv", "icu_rsv", "sari_all", "sari_flu")
grp <- function(x) factor(x, levels = c("lt6", "6to11"), labels = c("< 6 meses", "6 a 11 meses"))
tema <- theme_bw(base_size = 10) + theme(legend.position = "bottom", strip.background = element_blank())
vline <- geom_vline(xintercept = vaccine_date, linetype = 2, colour = "grey40")
salvar <- function(p, nome, w = 10, h = 7) ggsave(file.path(dir_out, "figuras", nome), p, width = w, height = h, dpi = 200)

counts <- melt(u, id.vars = c("level", "unit", "month", "group"), measure.vars = setdiff(vars, c("infants", "infants_sus")),
               variable.name = "outcome", value.name = "n")
pops <- melt(u, id.vars = c("level", "unit", "month", "group"), measure.vars = c("infants", "infants_sus"),
             variable.name = "pop", value.name = "n")
pops[, pop := factor(pop, levels = c("infants", "infants_sus"), labels = c("Todos", "Sem plano de saúde (SIH-SUS)"))]

for (lv in c("Brasil", "Região", "UF")) {
  sufixo <- c(Brasil = "brasil", `Região` = "regioes", UF = "ufs")[[lv]]
  w <- if (lv == "UF") 16 else 11; h <- if (lv == "UF") 12 else 7

  # numerador: eventos por mês nos dois grupos
  for (out in main) {
    x <- counts[level == lv & outcome == out]
    if (lv == "UF") x[, unit := factor(unit, levels = ordem_uf)]
    p <- ggplot(x, aes(month, n, colour = grp(group))) + geom_line() + vline +
      facet_wrap(~ unit, scales = "free_y") + labs(x = NULL, y = "Eventos por mês", colour = NULL,
      title = paste0("Numerador: ", outcomes[[out]])) + tema
    salvar(p, sprintf("numerador_%s_%s.png", out, sufixo), w, h)
  }

  # denominador: população média de cada grupo por mês
  x <- pops[level == lv]
  if (lv == "UF") x[, unit := factor(unit, levels = ordem_uf)]
  p <- ggplot(x, aes(month, n / 1000, colour = grp(group), linetype = pop)) + geom_line() + vline +
    facet_wrap(~ unit, scales = "free_y") + labs(x = NULL, y = "População (mil)", colour = NULL, linetype = NULL,
    title = "Denominador: população média por mês") + tema
  salvar(p, sprintf("denominador_%s.png", sufixo), w, h)

  # tendências: taxa observada e esperada sem a intervenção (modelos sem controle)
  for (out in main) {
    x <- expected[level == lv & outcome == out & !grepl("^ctl_", model)]
    if (nrow(x) == 0) next
    if (lv == "UF") x[, unit := factor(unit, levels = ordem_uf)]
    obs <- unique(x[, .(unit, month, observed)])
    p <- ggplot(x, aes(month, expected, colour = labels[model])) + geom_line() +
      geom_point(data = obs, aes(month, observed), inherit.aes = FALSE, size = 0.6) + vline +
      facet_wrap(~ unit, scales = "free_y") + labs(x = NULL, y = "Taxa por 1.000 por mês", colour = NULL,
      title = paste0("Tendências (observado = pontos; esperado sem a intervenção = linhas): ", outcomes[[out]])) + tema
    salvar(p, sprintf("tendencias_%s_%s.png", out, sufixo), w, h)
  }

  # ITS controlada: razão entre as taxas de < 6 meses e de 6 a 11 meses, observada e esperada
  for (out in main) {
    x <- expected[level == lv & outcome == out & grepl("^ctl_", model)]
    if (nrow(x) == 0) next
    if (lv == "UF") x[, unit := factor(unit, levels = ordem_uf)]
    obs <- unique(x[, .(unit, month, observed)])
    p <- ggplot(x, aes(month, expected, colour = labels[model])) + geom_line() +
      geom_point(data = obs, aes(month, observed), inherit.aes = FALSE, size = 0.6) + vline +
      facet_wrap(~ unit, scales = "free_y") + labs(x = NULL, y = "Razão de taxas (< 6 m / 6-11 m)", colour = NULL,
      title = paste0("ITS controlada: ", outcomes[[out]])) + tema
    salvar(p, sprintf("controlada_%s_%s.png", out, sufixo), w, h)
  }
}

# gráfico de floresta: Brasil, regiões e UFs, modelos principais
fp <- results[outcome %in% c("bronchiolitis", "pneumonia", "sari_rsv", "sari_flu") &
              model %in% c("spline_23_25", "spline_23", "linear", "ctl_no_trend") & !is.na(rr)]
fp[, unit := factor(unit, levels = rev(c("Brasil", "Norte", "Nordeste", "Centro-Oeste", "Sudeste", "Sul", ordem_uf)))]
fp[, outcome := factor(outcomes[outcome], levels = outcomes)]
p <- ggplot(fp, aes(pct, unit, colour = model_label)) + geom_vline(xintercept = 0, colour = "grey50") +
  geom_pointrange(aes(xmin = pct_lo, xmax = pmin(pct_hi, 200)), position = position_dodge(width = 0.7), size = 0.2) +
  facet_wrap(~ outcome, nrow = 1) + coord_cartesian(xlim = c(-100, 200)) +
  labs(x = "Diferença em relação ao esperado (%)", y = NULL, colour = NULL) + tema
salvar(p, "floresta_modelos_principais.png", 16, 12)

# floresta do Brasil com todos os modelos
fb <- results[level == "Brasil" & !is.na(rr)]
fb[, model_label := factor(model_label, levels = rev(labels))]
fb[, outcome := factor(outcomes[outcome], levels = outcomes)]
p <- ggplot(fb, aes(pct, model_label)) + geom_vline(xintercept = 0, colour = "grey50") +
  geom_pointrange(aes(xmin = pct_lo, xmax = pmin(pct_hi, 200)), size = 0.2) + facet_wrap(~ outcome, ncol = 4) +
  coord_cartesian(xlim = c(-100, 200)) + labs(x = "Diferença em relação ao esperado (%)", y = NULL) + tema
salvar(p, "floresta_brasil_todos_modelos.png", 16, 10)

# 4. Resumo no console --------------------------------------------------------------------------------------
print(dcast(results[level == "Brasil" & outcome %in% c("bronchiolitis", "pneumonia", "sari_rsv", "sari_flu")],
            model_label ~ outcome, value.var = "pct", fun.aggregate = function(x) round(x)))
message("Concluído. Tabelas e figuras em ", dir_out)
