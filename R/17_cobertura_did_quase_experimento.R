# Quase-experimento: cobertura da vacina materna contra o VSR por UF e diferenças em diferenças (DiD). Versão nova.
# NÃO baixa nada: usa as doses já salvas no estudo econômico (dez/2025 a jul/2026) e os nascidos do SINASC.
#  1. Cobertura por UF: acumulada (doses dez/2025-jul/2026 / nascidos no mesmo período) e mensal; proporção de
#     menores de 6 meses protegidos por mês (nascidos de b protegidos = doses de b-1, limitado aos nascidos).
#     Grava data/cobertura/ (mesmos arquivos do 14_cobertura_vacinal_uf.R, então o 15 e o 16 rodam em seguida).
#  2. Quase-experimento (Poisson com efeitos fixos, fixest; EP agrupado por UF; jan/2023 a end_date):
#     a) DiD binário: UFs de cobertura alta (>= mediana) x baixa, antes x 2026, em < 6 meses
#        efeitos fixos de UF x mês do ano e de mês-calendário; população como offset
#     b) Estudo de eventos: diferença alta x baixa em cada mês de jul/2025 a set/2026, referência jan/2023-jun/2025
#        (os meses de jul a dez/2025 testam tendências paralelas antes da vacina)
#     c) Tripla diferença binária: < 6 meses x 6 a 11 meses x cobertura alta x 2026
#     d) DiD contínuo: % de < 6 meses protegidos no mês (por 10 pontos), até ago/2026
#     Controles negativos: SRAG por influenza e o grupo de 6 a 11 meses.
# Saídas: data/cobertura/*.csv; output/relatorio_sem2022/did_quase_experimento.csv, did_estudo_eventos.csv,
#         figuras/did_estudo_eventos.png

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
source("R/00_setup.R")
if (!requireNamespace("fixest", quietly = TRUE)) install.packages("fixest")
library(fixest)
library(ggplot2)

dir_cob <- "data/cobertura"; dir_out <- "output/relatorio_sem2022"
dir.create(dir_cob, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(dir_out, "figuras"), recursive = TRUE, showWarnings = FALSE)
outcomes <- c(bronchiolitis = "Bronquiolite", pneumonia = "Pneumonia", sari_rsv = "SRAG por VSR",
              icu_rsv = "UTI por VSR", sari_flu = "SRAG por influenza (controle negativo)")
sih <- c("bronchiolitis", "pneumonia")
pct <- function(b) 100 * (exp(b) - 1)

# 1. Cobertura ---------------------------------------------------------------------------------------------
doses <- fread("../estudo_economico_VSR_2026/02_dados/doses_vsr_gestantes.csv")[, .(uf, month = as.Date(mes), doses)]
births <- fread("data/sinasc_births_uf_month.csv")[, month := as.Date(month)]
meses_doses <- sort(unique(doses$month))
message("Doses de ", format(min(meses_doses), "%m/%Y"), " a ", format(max(meses_doses), "%m/%Y"), ": ", sum(doses$doses))

cm <- merge(doses, births[month %in% meses_doses, .(uf, month, births)], by = c("uf", "month"))
cm[, cobertura_mes := 100 * doses / births]
cob <- cm[, .(doses = sum(doses), nascidos = sum(births)), by = uf]
cob[, `:=`(cobertura = 100 * doses / nascidos,
           periodo = sprintf("%s a %s", format(min(meses_doses), "%m/%Y"), format(max(meses_doses), "%m/%Y")))]
cob[, alta := as.integer(cobertura >= median(cobertura))]
fwrite(cob, file.path(dir_cob, "cobertura_uf.csv"))

nb <- merge(CJ(uf = ufs, month = seq(start_date %m-% months(7), end_date, by = "month")),
            births[, .(uf, month, births)], by = c("uf", "month"), all.x = TRUE)
key_ant <- nb[, .(uf, month = month %m-% months(1))]
nb[, doses_ant := doses[key_ant, on = .(uf, month), doses]]
nb[month < as.Date("2026-01-01"), doses_ant := 0]
nb[, protegidos := pmin(doses_ant, births)]                    # NA a partir de set/2026 (faltam as doses de ago)
w <- c(0.5, rep(1, 5), 0.5)
ex <- CJ(uf = ufs, month = seq(start_date, end_date, by = "month"))
num_p <- 0; den_p <- 0
for (k in 0:6) {
  key <- ex[, .(uf, month = month %m-% months(k))]
  num_p <- num_p + w[k + 1] * nb[key, on = .(uf, month), protegidos]
  den_p <- den_p + w[k + 1] * nb[key, on = .(uf, month), births]
}
ex[, prop_protegidos_lt6 := 100 * num_p / den_p]
fwrite(merge(ex, cm[, .(uf, month, doses, nascidos = births, cobertura_mes)], by = c("uf", "month"), all.x = TRUE),
       file.path(dir_cob, "cobertura_uf_mes.csv"))

cat("\nCobertura acumulada por UF (", cob$periodo[1], "); mediana = ", round(median(cob$cobertura), 1), "%:\n", sep = "")
print(cob[order(-cobertura), .(uf, cobertura = round(cobertura, 1), grupo = fifelse(alta == 1, "alta", "baixa"))])

# 2. Painel UF x mês ----------------------------------------------------------------------------------------
s <- fread("data/controle_6a11m/series_uf_lt6_6a11m.csv")[, month := as.Date(month)]
s <- s[month >= as.Date("2023-01-01") & month <= end_date]
s <- merge(s, cob[, .(uf, alta)], by = "uf")
s <- merge(s, ex[, .(uf, month, prop = prop_protegidos_lt6)], by = c("uf", "month"), all.x = TRUE)
s[, `:=`(month_num = month(month), mes = format(month, "%Y-%m"), post = as.integer(month >= vaccine_date),
         lt6 = as.integer(group == "lt6"), cob10 = prop / 10)]
s[, periodo := fifelse(month < as.Date("2025-07-01"), "ref", mes)]          # estudo de eventos: jul/2025 em diante

res <- list(); ev <- list()
guarda <- function(o, modelo, fit, termo) {
  if (is.null(fit)) return(invisible())
  ct <- tryCatch(coeftable(fit), error = function(e) NULL)
  if (is.null(ct) || !termo %in% rownames(ct)) return(invisible())
  b <- ct[termo, 1]; se <- ct[termo, 2]
  res[[length(res) + 1]] <<- data.table(outcome = o, modelo = modelo, n_obs = nobs(fit),
    pct = pct(b), lo = pct(b - 1.96 * se), hi = pct(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)))
}
ajusta <- function(f, d) tryCatch(fepois(f, offset = ~ log(pop), data = d, cluster = ~ uf), error = function(e) NULL)

for (o in names(outcomes)) {
  s[, y := round(get(o))]
  s[, pop := if (o %in% sih) infants_sus else infants]
  a <- s[lt6 == 1]; c6 <- s[lt6 == 0]
  # a) DiD binário
  s_a <- copy(a)[, trat := post * alta]
  guarda(o, "a) DiD binário: cobertura alta x baixa, < 6 m", ajusta(y ~ trat | uf^month_num + mes, s_a), "trat")
  s_c <- copy(c6)[, trat := post * alta]
  guarda(o, "Controle: DiD binário em 6 a 11 m", ajusta(y ~ trat | uf^month_num + mes, s_c), "trat")
  # b) estudo de eventos
  fe <- ajusta(y ~ i(periodo, alta, ref = "ref") | uf^month_num + mes, a)
  if (!is.null(fe)) {
    ct <- as.data.table(coeftable(fe), keep.rownames = "termo")
    ct[, mes := sub("^periodo::([0-9-]+):alta$", "\\1", termo)]
    ev[[o]] <- ct[, .(outcome = o, mes, pct = pct(Estimate), lo = pct(Estimate - 1.96 * `Std. Error`),
                      hi = pct(Estimate + 1.96 * `Std. Error`))]
  }
  # c) tripla diferença binária
  s_t <- copy(s)[, trat3 := post * alta * lt6]
  guarda(o, "c) Tripla diferença: alta x 2026 x < 6 m", ajusta(y ~ trat3 | uf^mes + lt6^mes + uf^lt6^month_num, s_t), "trat3")
  # d) DiD contínuo (meses com exposição disponível)
  guarda(o, "d) DiD contínuo: por 10 pontos de protegidos, < 6 m", ajusta(y ~ cob10 | uf^month_num + mes, a[!is.na(cob10)]), "cob10")
  guarda(o, "Controle: DiD contínuo em 6 a 11 m", ajusta(y ~ cob10 | uf^month_num + mes, c6[!is.na(cob10)]), "cob10")
}
res <- rbindlist(res)[, desfecho := outcomes[outcome]]
ev <- rbindlist(ev)[, desfecho := outcomes[outcome]]
fwrite(res, file.path(dir_out, "did_quase_experimento.csv"), bom = TRUE)
fwrite(ev, file.path(dir_out, "did_estudo_eventos.csv"), bom = TRUE)

# figura do estudo de eventos
fo <- c("bronchiolitis", "sari_rsv", "sari_flu")
x <- ev[outcome %in% fo][, `:=`(m = as.Date(paste0(mes, "-01")), desfecho = factor(desfecho, levels = outcomes[fo]))]
p <- ggplot(x, aes(m, pct)) + geom_hline(yintercept = 0, colour = "grey50") +
  geom_vline(xintercept = vaccine_date - 15, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(ymin = lo, ymax = hi), colour = "#0B4F6C", size = 0.3) +
  facet_wrap(~ desfecho, nrow = 1) + coord_cartesian(ylim = c(-80, 80)) +
  scale_x_date(date_labels = "%m/%y", date_breaks = "3 months") +
  labs(x = NULL, y = "Diferença UFs de cobertura alta x baixa (%)",
       caption = "Estudo de eventos (Poisson, efeitos fixos de UF x mês do ano e de mês-calendário; IC 95% agrupado por UF). Referência: jan/2023 a jun/2025. Linha tracejada: início de 2026.") +
  theme_bw(base_size = 12) + theme(strip.background = element_blank(), plot.caption = element_text(size = 8, hjust = 0))
ggsave(file.path(dir_out, "figuras", "did_estudo_eventos.png"), p, width = 13, height = 5, dpi = 300, bg = "white")

# Resumo -------------------------------------------------------------------------------------------------
cat("\nQuase-experimento (variação % ; IC 95%):\n")
print(dcast(res[, .(desfecho, modelo, v = sprintf("%.0f%% (%.0f; %.0f)%s", pct, lo, hi, ifelse(p < 0.05, "*", "")))],
            modelo ~ desfecho, value.var = "v"))
message("Concluído. Resultados em ", dir_out, " e cobertura em ", dir_cob)
