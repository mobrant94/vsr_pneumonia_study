# Metanálise de efeitos aleatórios das estimativas por UF (segundo estágio)
#  - primeiro estágio: log da razão de taxas de 2026 em cada UF e seu erro padrão (Newey-West), do 10_modelos_brasil_regiao_uf.R
#  - segundo estágio: modelo de efeitos aleatórios (REML, pacote metafor) para cada desfecho e modelo:
#    estimativa combinada, intervalo de predição, tau2, I2 e teste Q de heterogeneidade
#  - estimativas suavizadas por UF (BLUP), que puxam em direção à média as estimativas imprecisas
#  - metarregressão: região; pico da SRAG por VSR até maio x junho ou depois; % dos casos nos 3 meses de maior volume
# Óbitos não entram (poucos eventos por UF). UFs com dados insuficientes ficam de fora.
# Entradas: output/relatorio_modelos/resultados_modelos.csv e sazonalidade.csv
# Saídas em output/relatorio_modelos: metanalise_combinada.csv, metanalise_blup_uf.csv, metarregressao.csv e figuras

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
if (!requireNamespace("metafor", quietly = TRUE)) install.packages("metafor")
library(data.table)
library(metafor)
library(ggplot2)

dir_out <- "output/relatorio_modelos"
regiao <- c(AC = "Norte", AM = "Norte", AP = "Norte", PA = "Norte", RO = "Norte", RR = "Norte", TO = "Norte",
            AL = "Nordeste", BA = "Nordeste", CE = "Nordeste", MA = "Nordeste", PB = "Nordeste", PE = "Nordeste",
            PI = "Nordeste", RN = "Nordeste", SE = "Nordeste",
            ES = "Sudeste", MG = "Sudeste", RJ = "Sudeste", SP = "Sudeste",
            PR = "Sul", RS = "Sul", SC = "Sul",
            DF = "Centro-Oeste", GO = "Centro-Oeste", MS = "Centro-Oeste", MT = "Centro-Oeste")
outcomes <- c(bronchiolitis = "Bronquiolite", pneumonia = "Pneumonia", sari_rsv = "SRAG por VSR",
              icu_rsv = "UTI por VSR", imv_rsv = "VMI por VSR", sari_all = "SRAG geral", icu_all = "UTI por SRAG geral",
              sari_flu = "SRAG por influenza (controle negativo)")
models <- c(ctl_no_trend = "Controlada, sem tendência", ctl_spline_23 = "Controlada, spline 2023",
            spline_23 = "Spline, nó em jan/2023", linear = "Linear 2022-2025", spline_23_25 = "Spline, nós em jan/2023 e jan/2025")

r <- fread(file.path(dir_out, "resultados_modelos.csv"))
r <- r[level == "UF" & outcome %in% names(outcomes) & model %in% names(models) & is.finite(rr) & is.finite(rr_hi) & rr_hi > rr]
r[, `:=`(yi = log(rr), sei = (log(rr_hi) - log(rr)) / 1.96, region = regiao[unit])]

saz <- fread(file.path(dir_out, "sazonalidade.csv"))[level == "UF" & outcome == "sari_rsv", .(unit, peak_month, share_3_months)]
r <- merge(r, saz, by = "unit", all.x = TRUE)
r[, peak_early := factor(peak_month <= 5, levels = c(FALSE, TRUE), labels = c("junho ou depois", "até maio"))]

pct <- function(x) 100 * (exp(x) - 1)
pooled <- list(); blups <- list(); metareg <- list()
for (m in names(models)) for (o in names(outcomes)) {
  d <- r[model == m & outcome == o]
  if (nrow(d) < 10) next
  fit <- tryCatch(rma(yi, sei = sei, data = d, method = "REML"), error = function(e) NULL)
  if (is.null(fit)) next
  pr <- predict(fit)
  pooled[[length(pooled) + 1]] <- data.table(
    model = m, outcome = o, k = fit$k, pct = pct(pr$pred), pct_lo = pct(pr$ci.lb), pct_hi = pct(pr$ci.ub),
    pi_lo = pct(pr$pi.lb), pi_hi = pct(pr$pi.ub), tau2 = fit$tau2, i2 = fit$I2, q = fit$QE, q_p = fit$QEp)

  b <- blup(fit)
  blups[[length(blups) + 1]] <- data.table(
    model = m, outcome = o, unit = d$unit, region = d$region, events_2026 = d$events_2026,
    pct_raw = pct(d$yi), pct_raw_lo = pct(d$yi - 1.96 * d$sei), pct_raw_hi = pct(d$yi + 1.96 * d$sei),
    pct_blup = pct(b$pred), pct_blup_lo = pct(b$pi.lb), pct_blup_hi = pct(b$pi.ub))

  for (mod in c("region", "peak_early", "share_3_months")) {
    f <- tryCatch(rma(yi, sei = sei, mods = as.formula(paste("~", mod)), data = d, method = "REML"), error = function(e) NULL)
    if (is.null(f)) next
    metareg[[length(metareg) + 1]] <- data.table(
      model = m, outcome = o, moderator = mod, k = f$k, qm = f$QM, qm_p = f$QMp,
      r2 = f$R2, tau2_residual = f$tau2,
      coefficients = paste(sprintf("%s: %.0f%%", rownames(f$beta)[-1], pct(f$beta[-1])), collapse = "; "))
  }
}
pooled <- rbindlist(pooled); blups <- rbindlist(blups); metareg <- rbindlist(metareg)
pooled[, model_label := models[model]]; blups[, model_label := models[model]]
fwrite(pooled, file.path(dir_out, "metanalise_combinada.csv"))
fwrite(blups, file.path(dir_out, "metanalise_blup_uf.csv"))
fwrite(metareg, file.path(dir_out, "metarregressao.csv"))

# Figuras ------------------------------------------------------------------------------------------------
tema <- theme_bw(base_size = 10) + theme(legend.position = "bottom", strip.background = element_blank())
principais <- c("bronchiolitis", "pneumonia", "sari_rsv", "sari_flu")

# mapa em grade: cada UF um quadrado de mesmo tamanho, na posição aproximada do mapa; cor = estimativa suavizada (BLUP)
grade <- data.table(
  unit = c("RR", "AP", "AM", "PA", "MA", "CE", "RN", "AC", "RO", "MT", "TO", "PI", "PE", "PB",
           "MS", "GO", "DF", "BA", "AL", "SP", "MG", "ES", "SE", "PR", "RJ", "SC", "RS"),
  col  = c(3, 5, 2, 4, 5, 6, 7, 1, 2, 3, 4, 5, 6, 7, 3, 4, 5, 6, 7, 4, 5, 6, 7, 3, 5, 3, 3),
  row  = c(1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 4, 4, 4, 4, 4, 5, 5, 5, 5, 6, 6, 7, 8))
mp <- merge(blups[model == "ctl_no_trend" & outcome %in% principais], grade, by = "unit")
mp[, sig := pct_blup_hi < 0 | pct_blup_lo > 0]
mp[, outcome := factor(outcomes[outcome], levels = outcomes)]
p <- ggplot(mp, aes(col, -row)) +
  geom_tile(aes(fill = pct_blup, alpha = sig), colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%s\n%.0f%%", unit, pct_blup)), size = 2.6) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, limits = c(-80, 40),
                       oob = scales::squish, name = "Diferença em relação ao esperado (%)") +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.35), guide = "none") +
  facet_wrap(~ outcome, nrow = 1) + coord_equal() + theme_void(base_size = 10) +
  theme(legend.position = "bottom", strip.text = element_text(size = 10)) +
  labs(caption = "ITS controlada (6 a 11 meses), sem tendência; estimativas suavizadas por modelo de efeitos aleatórios. Cores claras: intervalo inclui zero.")
ggsave(file.path(dir_out, "figuras", "mapa_grade_uf_blup.png"), p, width = 14, height = 5.5, dpi = 200)

# estimativa bruta x suavizada por UF
fp <- blups[model == "ctl_no_trend" & outcome %in% principais]
fp[, unit := factor(unit, levels = rev(names(regiao)[order(match(regiao, c("Norte", "Nordeste", "Centro-Oeste", "Sudeste", "Sul")))]))]
fp[, outcome := factor(outcomes[outcome], levels = outcomes)]
fl <- rbind(fp[, .(unit, outcome, tipo = "Estimativa da UF", est = pct_raw, lo = pct_raw_lo, hi = pct_raw_hi)],
            fp[, .(unit, outcome, tipo = "Suavizada (efeitos aleatórios)", est = pct_blup, lo = pct_blup_lo, hi = pct_blup_hi)])
pc <- pooled[model == "ctl_no_trend" & outcome %in% principais][, outcome := factor(outcomes[outcome], levels = outcomes)]
p <- ggplot(fl, aes(est, unit, colour = tipo)) + geom_vline(xintercept = 0, colour = "grey50") +
  geom_rect(data = pc, aes(xmin = pct_lo, xmax = pct_hi, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, alpha = 0.15) +
  geom_pointrange(aes(xmin = lo, xmax = pmin(hi, 200)), position = position_dodge(width = 0.6), size = 0.2) +
  facet_wrap(~ outcome, nrow = 1) + coord_cartesian(xlim = c(-100, 200)) +
  labs(x = "Diferença em relação ao esperado (%)", y = NULL, colour = NULL,
       caption = "Faixa cinza: estimativa combinada (IC 95%).") + tema
ggsave(file.path(dir_out, "figuras", "floresta_uf_bruta_suavizada.png"), p, width = 14, height = 9, dpi = 200)

print(pooled[outcome %in% principais, .(model_label, outcome, k, pct = sprintf("%.0f (%.0f a %.0f)", pct, pct_lo, pct_hi),
                                        i2 = round(i2), q_p = signif(q_p, 2))])
print(metareg[model == "ctl_no_trend" & outcome %in% principais, .(outcome, moderator, qm_p = signif(qm_p, 2), coefficients)])
message("Concluído. Resultados em ", dir_out)
