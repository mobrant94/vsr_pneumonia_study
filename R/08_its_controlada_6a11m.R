# ITS controlada: menores de 6 meses (tratados) x 6 a 11 meses (controle), janeiro a end_date de 2026
# Regressão binomial (quasi) da proporção de eventos em < 6 meses, com log(população < 6 m / população 6-11 m) como offset,
# sazonalidade por mês e Newey-West (lag de 12 meses). exp(post) = razão entre as razões de taxas (tratados/controle)
# de 2026 e do período 2022-2025. Especificação principal sem tendência; tendência linear e spline com nó em jan/2023
# como sensibilidade. Saída: output/tables/its_controlada_6a11m.csv

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
source("R/00_setup.R")
library(sandwich)

trt <- fread("data/brazil_monthly_series.csv")[age_group == "lt6"][, month := as.Date(month)]
ctl <- fread("data/controle_6a11m/serie_controle_6a11m.csv")[, month := as.Date(month)]
d0 <- merge(trt, ctl, by = "month", suffixes = c("_t", "_c"))
d0 <- d0[month >= start_date & month <= end_date]
d0[, time := months_between(start_date, month)]
d0[, `:=`(month_num = month(month), post = as.integer(month >= vaccine_date), t = time / 12, k23 = pmax(0, time - 12) / 12)]

outcomes <- c("bronchiolitis", "pneumonia", "sari_rsv", "icu_rsv", "imv_rsv", "death_corr_rsv",
              "sari_all", "icu_all", "imv_all", "death_corr_all")
specs <- list(no_trend  = ~ factor(month_num) + post,
              linear    = ~ t + factor(month_num) + post,
              knot_2023 = ~ t + k23 + factor(month_num) + post)

results <- list()
for (s in names(specs)) for (out in outcomes) {
  d <- copy(d0)
  d[, yt := round(get(paste0(out, "_t")))]
  d[, yc := round(get(paste0(out, "_c")))]
  # SIH-SUS: população sem plano de saúde
  if (out %in% c("bronchiolitis", "pneumonia")) d[, off := log(infants_sus_t / infants_sus_c)] else d[, off := log(infants_t / infants_c)]

  f <- update(specs[[s]], cbind(yt, yc) ~ . + offset(off))
  fit <- glm(f, family = quasibinomial(), data = d)
  V <- NeweyWest(fit, lag = nw_lag, prewhite = FALSE, adjust = TRUE)
  b <- coef(fit)["post"]; se <- sqrt(V["post", "post"])
  rr <- exp(b); rr_lo <- exp(b - 1.96 * se); rr_hi <- exp(b + 1.96 * se)

  obs <- d[post == 1, sum(yt)]
  results[[length(results) + 1]] <- data.table(
    model = s, outcome = out, events_2026_lt6 = obs, events_2026_control = d[post == 1, sum(yc)],
    rr = rr, rr_lo = rr_lo, rr_hi = rr_hi, p = 2 * pnorm(-abs(b / se)),
    expected = obs / rr, expected_lo = obs / rr_hi, expected_hi = obs / rr_lo,
    pct_difference = 100 * (rr - 1), pct_lo = 100 * (rr_lo - 1), pct_hi = 100 * (rr_hi - 1))
}
results <- rbindlist(results)
fwrite(results, "output/tables/its_controlada_6a11m.csv")

print(results[, .(model, outcome, observed = events_2026_lt6, expected = round(expected),
                  difference = sprintf("%.0f%% (%.0f to %.0f)", pct_difference, pct_lo, pct_hi))])
