# Série temporal interrompida do manuscrito SEM 2022 no período de referência
# Referência: jan/2023 a dez/2025; pós-introdução: jan a set/2026; Brasil, < 6 meses, < 3 meses e 3 a < 6 meses.
# Modelo principal: binomial negativa, spline linear por partes com nó em jan/2025, mês do calendário,
# indicador de 2026, log da população como offset (SIH-SUS: lactentes sem plano de saúde), IC de Newey-West (lag 12).
# Quando a dispersão da binomial negativa não é estimável, o modelo é ajustado por Poisson.
# Sensibilidade: spline com correção de atraso (colunas _nc), spline com nó em jan/2024, linear 2023-2025,
# linear 2024-2025, quadrática e sem tendência.
# Entrada: data/brazil_monthly_series.csv (03_monthly_series.R). Não baixa nada.
# Saídas em output/manuscrito_sem2022: rr_todas_especificacoes_sem2022.csv e contrafactual_mensal_sem2022.csv

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
source("R/00_setup.R")
library(MASS)
library(sandwich)

dir_out <- "output/manuscrito_sem2022"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

b <- fread("data/brazil_monthly_series.csv")
b[, month := as.Date(month)]
b <- b[month >= as.Date("2023-01-01") & month <= end_date]
b[, time := months_between(as.Date("2023-01-01"), month)]           # 0 = jan/2023
b[, `:=`(mes = factor(month(month)), pos = as.integer(month >= vaccine_date),
         t = time / 12, k24 = pmax(0, time - 12) / 12, k25 = pmax(0, time - 24) / 12,
         time_c = (time - mean(time)) / 12)]

EV <- c(bronchiolitis = "Acute bronchiolitis admission", pneumonia = "Pneumonia admission",
        sari_rsv = "RSV-associated SARI", icu_rsv = "ICU admission, RSV-associated SARI",
        imv_rsv = "IMV, RSV-associated SARI", death_corr_rsv = "Death, RSV-associated SARI",
        sari_all = "All-cause SARI", icu_all = "ICU admission, all-cause SARI",
        imv_all = "IMV, all-cause SARI", death_corr_all = "Death, all-cause SARI")
SP <- list(spline    = list(f = "t + k25",              start = "2023-01-01", nc = FALSE),  # principal
           spline_nc = list(f = "t + k25",              start = "2023-01-01", nc = TRUE),
           spline24  = list(f = "t + k24",              start = "2023-01-01", nc = FALSE),
           linear    = list(f = "time_c",               start = "2023-01-01", nc = FALSE),
           lin2425   = list(f = "time_c",               start = "2024-01-01", nc = FALSE),
           quad      = list(f = "time_c + I(time_c^2)", start = "2023-01-01", nc = FALSE),
           notrend   = list(f = "1",                    start = "2023-01-01", nc = FALSE))

fit_nb <- function(f, d) {
  m <- tryCatch(suppressWarnings(glm.nb(f, data = d, control = glm.control(maxit = 200))), error = function(e) NULL)
  if (is.null(m) || !is.finite(m$theta) || m$theta > 1e5) {
    m <- glm(f, family = poisson(), data = d); attr(m, "fam") <- "Poisson"
  } else attr(m, "fam") <- "NB"
  m
}

res <- list(); cf <- list()
for (sp in names(SP)) for (ag in c("lt6", "lt3", "3to5")) for (ev in names(EV)) {
  s <- SP[[sp]]
  d <- copy(b[age_group == ag & month >= as.Date(s$start)]); setorder(d, month)
  col <- if (s$nc) paste0(ev, "_nc") else ev
  sus <- ev %in% c("bronchiolitis", "pneumonia")
  d[, y := round(get(col))]
  d[, pop := if (sus) infants_sus else infants]
  f <- as.formula(paste("y ~", s$f, "+ mes + pos + offset(log(pop))"))
  m <- fit_nb(f, d)
  V <- NeweyWest(m, lag = nw_lag, prewhite = FALSE, adjust = TRUE)
  bpos <- coef(m)["pos"]; se <- sqrt(V["pos", "pos"])
  O <- d[pos == 1, sum(y)]; rr <- exp(bpos); lo <- exp(bpos - 1.96 * se); hi <- exp(bpos + 1.96 * se)
  pop26 <- d[pos == 1, mean(pop)]
  O0 <- b[age_group == ag & month < vaccine_date & month(month) <= month(end_date),
          .(n = sum(round(get(col))), p = mean(if (sus) infants_sus else infants)), by = .(yr = year(month))]
  crude <- (O / pop26) / (sum(O0$n) / sum(O0$p)); cse <- sqrt(1 / O + 1 / sum(O0$n))
  res[[length(res) + 1]] <- data.table(
    spec = sp, age = ag, outcome = ev, family = attr(m, "fam"),
    ref_mean_n = mean(O0$n), ref_rate = 1000 * mean(O0$n / O0$p),
    obs = O, obs_rate = 1000 * O / pop26, rr = rr, rr_lo = lo, rr_hi = hi, p = 2 * pnorm(-abs(bpos / se)),
    exp = O / rr, exp_lo = O / hi, exp_hi = O / lo, dif = O - O / rr, dif_lo = O - O / hi, dif_hi = O - O / lo,
    pct = 100 * (rr - 1), pct_lo = 100 * (lo - 1), pct_hi = 100 * (hi - 1),
    crude_rr = crude, crude_lo = crude * exp(-1.96 * cse), crude_hi = crude * exp(1.96 * cse),
    pearson = sum(residuals(m, "pearson")^2) / df.residual(m),
    acf1 = acf(residuals(m, "pearson"), plot = FALSE)$acf[2],
    theta = if (attr(m, "fam") == "NB") m$theta else NA_real_)
  if (sp %in% c("spline", "linear")) {                       # séries mensais esperadas para as figuras
    nd <- copy(d); nd[, pos := 0]
    X <- model.matrix(delete.response(terms(m)), nd)
    eta <- drop(X %*% coef(m)) + log(nd$pop); sef <- sqrt(rowSums((X %*% V) * X))
    cf[[length(cf) + 1]] <- data.table(spec = sp, age = ag, outcome = ev, month = d$month, obs = d$y,
      obs_rate = 1000 * d$y / d$pop, exp_rate = 1000 * exp(eta) / d$pop,
      exp_lo = 1000 * exp(eta - 1.96 * sef) / d$pop, exp_hi = 1000 * exp(eta + 1.96 * sef) / d$pop)
  }
}
res <- rbindlist(res); cf <- rbindlist(cf)
fwrite(res, file.path(dir_out, "rr_todas_especificacoes_sem2022.csv"))
fwrite(cf, file.path(dir_out, "contrafactual_mensal_sem2022.csv"))

# Resumo: diferença relativa (%) em < 6 meses por especificação
print(dcast(res[age == "lt6" & outcome %in% names(EV)[1:6]], outcome ~ spec, value.var = "pct",
            fun.aggregate = function(x) round(x)))
message("Concluído. Resultados em ", dir_out)
