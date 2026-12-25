# Verificação dos pressupostos e robustez do Poisson com efeitos fixos (DiD por tercil, < 6 meses). Versão nova.
# Mesmo desenho do 22_tercis_completo.R: referência jan/2023-dez/2025, pós jan-set/2026; offset população;
# EF de UF x mês do ano + mês-calendário (nacional) ou + região x mês-calendário (dentro da região); EP agrupado por UF.
#  1) Razão de dispersão de Pearson (sobredispersão)
#  2) Teste RESET: inclui o quadrado do preditor linear (padronizado) e testa seu coeficiente (EP por UF)
#  3) Binomial negativa (fenegbin) x Poisson: T2 x T1, T3 x T1 e tendência por tercil
#  4) Retirar uma UF por vez (27 reajustes): faixa das estimativas e UF mais influente
#  5) Poucos grupos: IC com t de 26 graus de liberdade e bootstrap por UF estratificado por tercil (B = 499), tendência por tercil
# Saídas em V2512_TESTES_POISSON/: dispersao_reset.csv, poisson_x_binomial_negativa.csv, retirar_uma_uf.csv, bootstrap_uf.csv

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
source("R/00_setup.R")
library(fixest)
set.seed(20261225)

dir_out <- "V2512_TESTES_POISSON"
dir.create(dir_out, showWarnings = FALSE)
B <- 499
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
fe <- c(nacional = "uf^month_num + mes", regiao = "uf^month_num + regiao^mes")
fe_lab <- c(nacional = "Comparação nacional", regiao = "Dentro da região")

# Dados (< 6 meses) ------------------------------------------------------------------------------------------
cob <- fread("data/cobertura/cobertura_uf.csv")[, .(uf, cobertura)]
setorder(cob, cobertura, uf)
cob[, tercil := rep(c("T1", "T2", "T3"), each = 9L)]
s <- fread("data/controle_6a11m/series_uf_lt6_6a11m.csv")[, month := as.Date(month)]
s <- s[month >= as.Date("2023-01-01") & month <= end_date & group == "lt6"]
s <- merge(s, cob[, .(uf, tercil)], by = "uf")
s[, `:=`(regiao = regiao[uf], month_num = month(month), mes = format(month, "%Y-%m"),
         post = as.integer(month >= vaccine_date))]
s[, `:=`(t2 = post * (tercil == "T2"), t3 = post * (tercil == "T3"), esc = post * (as.integer(factor(tercil)) - 1))]

fit_p <- function(rhs, fe_txt, d, cl = "uf") tryCatch(
  fepois(as.formula(paste("y ~", rhs, "|", fe_txt)), offset = ~ log(pop), data = d, cluster = cl, notes = FALSE, warn = FALSE),
  error = function(e) NULL)
fit_nb <- function(rhs, fe_txt, d) tryCatch(
  fenegbin(as.formula(paste("y ~", rhs, "|", fe_txt)), offset = ~ log(pop), data = d, cluster = ~ uf, notes = FALSE, warn = FALSE),
  error = function(e) NULL)
est <- function(fit, termo) {
  if (is.null(fit)) return(c(b = NA, se = NA))
  ct <- coeftable(fit); if (!termo %in% rownames(ct)) return(c(b = NA, se = NA))
  c(b = ct[termo, 1], se = ct[termo, 2])
}

disp <- list(); nb <- list(); loo <- list(); bs <- list()
for (o in names(outcomes)) {
  message("Desfecho: ", outcomes[[o]])
  d0 <- copy(s)[, y := round(get(o))]
  d0[, pop := if (o %in% sih) infants_sus else infants]
  for (k in names(fe)) {
    f_t <- fit_p("t2 + t3", fe[[k]], d0)
    f_e <- fit_p("esc", fe[[k]], d0)

    # 1) dispersão de Pearson e 2) RESET
    r <- resid(f_e, type = "pearson")
    disp_ratio <- sum(r^2) / (nobs(f_e) - f_e$nparams)
    dd <- d0[obs(f_e)]
    idx <- predict(f_e, type = "link") - log(dd$pop)
    dd[, idx2 := as.numeric(scale(idx^2))]
    f_r <- fit_p("esc + idx2", fe[[k]], dd)
    er <- est(f_r, "idx2")
    disp[[length(disp) + 1]] <- data.table(outcome = o, comparacao = fe_lab[[k]], n_obs = nobs(f_e),
      razao_dispersao = disp_ratio, p_reset = 2 * pnorm(-abs(er[["b"]] / er[["se"]])))

    # 3) binomial negativa
    g_t <- fit_nb("t2 + t3", fe[[k]], d0); g_e <- fit_nb("esc", fe[[k]], d0)
    for (m in list(list("Poisson", f_t, f_e), list("Binomial negativa", g_t, g_e))) {
      for (tt in list(c("t2", "T2 x T1", "t"), c("t3", "T3 x T1", "t"), c("esc", "Por tercil", "e"))) {
        e <- est(if (tt[3] == "t") m[[2]] else m[[3]], tt[1])
        nb[[length(nb) + 1]] <- data.table(outcome = o, comparacao = fe_lab[[k]], modelo = m[[1]], termo = tt[2],
          pct = pct(e[["b"]]), lo = pct(e[["b"]] - 1.96 * e[["se"]]), hi = pct(e[["b"]] + 1.96 * e[["se"]]),
          p = 2 * pnorm(-abs(e[["b"]] / e[["se"]])))
      }
    }

    # 4) retirar uma UF por vez
    full <- c(T3 = est(f_t, "t3")[["b"]], esc = est(f_e, "esc")[["b"]])
    lr <- rbindlist(lapply(unique(d0$uf), function(u) {
      d1 <- d0[uf != u]
      a <- est(fit_p("t2 + t3", fe[[k]], d1), "t3"); b <- est(fit_p("esc", fe[[k]], d1), "esc")
      data.table(uf_retirada = u, b_T3 = a[["b"]], se_T3 = a[["se"]], b_esc = b[["b"]], se_esc = b[["se"]])
    }))
    for (tt in list(c("T3 x T1", "b_T3", "se_T3", "T3"), c("Por tercil", "b_esc", "se_esc", "esc"))) {
      bb <- lr[[tt[2]]]; ss <- lr[[tt[3]]]; sig <- abs(bb / ss) > 1.96
      loo[[length(loo) + 1]] <- data.table(outcome = o, comparacao = fe_lab[[k]], termo = tt[1],
        pct_completo = pct(full[[tt[4]]]), pct_min = pct(min(bb, na.rm = TRUE)), uf_min = lr$uf_retirada[which.min(bb)],
        pct_max = pct(max(bb, na.rm = TRUE)), uf_max = lr$uf_retirada[which.max(bb)],
        n_significativos_de_27 = sum(sig & sign(bb) == sign(full[[tt[4]]]), na.rm = TRUE))
    }

    # 5) poucos grupos: t(26) e bootstrap por UF estratificado por tercil
    e <- est(f_e, "esc"); tq <- qt(0.975, df = 26)
    ufs_t <- split(cob$uf, cob$tercil)
    bb <- vapply(seq_len(B), function(i) {
      pick <- unlist(lapply(ufs_t, function(v) sample(v, length(v), replace = TRUE)))
      db <- rbindlist(lapply(seq_along(pick), function(j) d0[uf == pick[j]][, uf_b := paste0(pick[j], "_", j)]))
      db[, uf := uf_b]
      f <- fit_p("esc", fe[[k]], db, cl = "uf")
      est(f, "esc")[["b"]]
    }, numeric(1))
    bs[[length(bs) + 1]] <- data.table(outcome = o, comparacao = fe_lab[[k]], termo = "Por tercil",
      pct = pct(e[["b"]]), lo_normal = pct(e[["b"]] - 1.96 * e[["se"]]), hi_normal = pct(e[["b"]] + 1.96 * e[["se"]]),
      lo_t26 = pct(e[["b"]] - tq * e[["se"]]), hi_t26 = pct(e[["b"]] + tq * e[["se"]]),
      lo_boot = pct(quantile(bb, 0.025, na.rm = TRUE)), hi_boot = pct(quantile(bb, 0.975, na.rm = TRUE)),
      p_boot = min(1, 2 * min(mean(bb >= 0, na.rm = TRUE), mean(bb <= 0, na.rm = TRUE))), reps_validas = sum(!is.na(bb)))
  }
}
disp <- rbindlist(disp)[, desfecho := outcomes[outcome]]
nb   <- rbindlist(nb)[, desfecho := outcomes[outcome]]
loo  <- rbindlist(loo)[, desfecho := outcomes[outcome]]
bs   <- rbindlist(bs)[, desfecho := outcomes[outcome]]
fwrite(disp, file.path(dir_out, "dispersao_reset.csv"), bom = TRUE)
fwrite(nb,   file.path(dir_out, "poisson_x_binomial_negativa.csv"), bom = TRUE)
fwrite(loo,  file.path(dir_out, "retirar_uma_uf.csv"), bom = TRUE)
fwrite(bs,   file.path(dir_out, "bootstrap_uf.csv"), bom = TRUE)

f1 <- function(x) sprintf("%.0f", x)
cat("\n1-2) Dispersão e RESET:\n"); print(disp[, .(desfecho, comparacao, razao_dispersao = round(razao_dispersao, 2), p_reset = round(p_reset, 3))])
cat("\n3) Poisson x binomial negativa:\n")
print(dcast(nb[, .(desfecho, comparacao, termo, modelo, v = sprintf("%s (%s; %s)%s", f1(pct), f1(lo), f1(hi), ifelse(p < 0.05, "*", "")))],
            desfecho + comparacao + termo ~ modelo, value.var = "v"))
cat("\n4) Retirar uma UF por vez:\n"); print(loo[, .(desfecho, comparacao, termo, completo = f1(pct_completo), faixa = paste0(f1(pct_min), " (", uf_min, ") a ", f1(pct_max), " (", uf_max, ")"), n_significativos_de_27)])
cat("\n5) Tendência por tercil: IC normal, t(26) e bootstrap por UF:\n")
print(bs[, .(desfecho, comparacao, pct = f1(pct), normal = paste0(f1(lo_normal), "; ", f1(hi_normal)), t26 = paste0(f1(lo_t26), "; ", f1(hi_t26)),
             bootstrap = paste0(f1(lo_boot), "; ", f1(hi_boot)), p_boot = round(p_boot, 3), reps_validas)])
message("Concluído. Resultados em ", dir_out)
