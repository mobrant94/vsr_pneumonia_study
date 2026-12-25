# Séries mensais por UF para a análise por estado e região do estudo VSR
#  - menores de 6 meses (tratados): casos dos arquivos já processados do estudo (sih_cases.rds e sivep_cases.rds)
#    e população como no 03_monthly_series.R
#  - 6 a 11 meses (controle): casos lidos dos RD*.rds de data/raw/sih e dos INFLUD (mesmas definições do
#    07_serie_controle_6a11m.R) e população como no 07
#  - SRAG por influenza (desfecho controle negativo) nos dois grupos, lida dos INFLUD
# Não baixa nada. Saída: data/controle_6a11m/series_uf_lt6_6a11m.csv

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
source("R/00_setup.R")

out <- "data/controle_6a11m"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
months <- seq(start_date, end_date, by = "month")
age_6to11 <- function(birth, date) !is.na(birth) & birth <= date & !younger_than(birth, date, 6) & younger_than(birth, date, 12)

# 1. População por UF -------------------------------------------------------------------------------------
births <- fread("data/sinasc_births_uf_month.csv")[, month := as.Date(month)]
deaths <- fread("data/sim_infant_deaths_uf_month.csv")[, month := as.Date(month)]
pop <- CJ(uf = ufs, month = months)

# < 6 meses: nascidos nos 6 meses anteriores menos óbitos < 6 meses, com metade do peso no 1.º e no último mês (03_monthly_series.R)
w <- c(0.5, rep(1, 5), 0.5)
x <- 0
for (k in 0:6) {
  key <- pop[, .(uf, month = month %m-% months(k))]
  x <- x + w[k + 1] * (births[key, on = .(uf, month), births] - deaths[key, on = .(uf, month), deaths_lt6])
}
pop[, lt6 := x]

# 6 a 11 meses: nascidos 6 a 12 meses antes, com metade do peso no 6.º e no 12.º mês, vezes a sobrevivência aos 6 meses (07)
surv6 <- 1 - deaths[year(month) %in% 2022:2025, sum(deaths_lt6)] / births[year(month) %in% 2022:2025, sum(births)]
x <- 0
for (k in 6:12) {
  key <- pop[, .(uf, month = month %m-% months(k))]
  x <- x + w[k - 5] * births[key, on = .(uf, month), births]
}
pop[, c6to11 := x * surv6]
stopifnot(!anyNA(pop))

# sem plano de saúde: cobertura ANS de < 1 ano por UF (interpolada por mês)
ans <- fread("data/ans_coverage_lt1_uf.csv")[, month := as.Date(month)]
for (u in ufs) pop[uf == u, coverage := approx(ans[uf == u, month], ans[uf == u, coverage_lt1], xout = month, rule = 2)$y]
pop <- rbind(pop[, .(uf, month, group = "lt6", infants = lt6, infants_sus = lt6 * (1 - coverage / 100))],
             pop[, .(uf, month, group = "6to11", infants = c6to11, infants_sus = c6to11 * (1 - coverage / 100))])

count_sivep <- function(x) x[, .(sari_all = .N, sari_rsv = sum(rsv),
                                 icu_all = sum(icu %in% TRUE), icu_rsv = sum(icu %in% TRUE & rsv),
                                 imv_all = sum(imv %in% TRUE), imv_rsv = sum(imv %in% TRUE & rsv),
                                 death_all = sum(death %in% TRUE), death_rsv = sum(death %in% TRUE & rsv),
                                 known_all = sum(!is.na(death)), known_rsv = sum(!is.na(death) & rsv)), by = .(uf, month)]

# 2. Menores de 6 meses: arquivos processados do estudo ----------------------------------------------------
sih_t <- as.data.table(readRDS("data/processed/sih_cases.rds"))
sih_t <- sih_t[lt6 == TRUE & month >= start_date & month <= end_date,
               .(bronchiolitis = sum(diagnosis == "bronchiolitis"), pneumonia = sum(diagnosis == "pneumonia")), by = .(uf, month)]
sivep_t <- as.data.table(readRDS("data/processed/sivep_cases.rds"))
sivep_t <- count_sivep(sivep_t[lt6 == TRUE & month >= start_date & month <= end_date])
tr <- merge(sih_t, sivep_t, by = c("uf", "month"), all = TRUE)[, group := "lt6"]

# 3. 6 a 11 meses: SIH-RD (filtra o diagnóstico antes de converter as datas) ------------------------------
files <- list.files("data/raw/sih", pattern = "^RD[A-Z]{2}[0-9]{4}[.]rds$", full.names = TRUE)
sih <- list()
for (i in seq_along(files)) {
  if (i %% 100 == 0) message("SIH: ", i, " de ", length(files), " arquivos (", format(Sys.time(), "%H:%M"), ")")
  a <- as.data.table(readRDS(files[i]))
  a[, icd := toupper(gsub("[^A-Za-z0-9]", "", DIAG_PRINC))]
  a <- a[IDENT == "1" & grepl("^J1[2-8]|^J21", icd)]
  if (nrow(a) == 0) next
  a[, processing := as.Date(sprintf("%s-%02d-01", ANO_CMPT, as.integer(MES_CMPT)))]
  a[, admission := as.Date(DT_INTER, format = "%Y%m%d")]
  a[, birth := as.Date(NASC, format = "%Y%m%d")]
  a[, age := suppressWarnings(as.integer(IDADE))]
  a[, uf := uf_from_mun(MUNIC_RES)]
  a <- a[!is.na(admission) & admission >= start_date & admission < end_date %m+% months(1) & uf %in% ufs]
  a[, c6to11 := age_6to11(birth, admission)]
  a[is.na(birth), c6to11 := (COD_IDADE == "2" & age >= 183 & age < 365) | (COD_IDADE == "3" & age >= 6 & age <= 11)]
  a <- a[c6to11 == TRUE]
  a[, diagnosis := fifelse(grepl("^J21", icd), "bronchiolitis", "pneumonia")]
  a[, month := floor_date(admission, "month")]
  sih[[i]] <- a[, .(N_AIH, uf, month, diagnosis, processing)]
}
sih <- rbindlist(sih)
setorder(sih, N_AIH, processing)
sih <- sih[is.na(N_AIH) | N_AIH == "" | !duplicated(N_AIH)]
sih_c <- sih[, .(bronchiolitis = sum(diagnosis == "bronchiolitis"), pneumonia = sum(diagnosis == "pneumonia")), by = .(uf, month)]

# 4. 6 a 11 meses: SIVEP-Gripe -------------------------------------------------------------------------------
files <- c(`2022` = "INFLUD22-23-03-2026.csv", `2023` = "INFLUD23-23-03-2026.csv",
           `2024` = "INFLUD24-23-03-2026.csv", `2025` = "INFLUD25-19-10-2026.csv", `2026` = sivep_2026)
extraction <- dmy(sub("INFLUD26-(.*)[.]csv", "\\1", sivep_2026))
last_month <- floor_date(extraction, "month") %m-% months(1)
read_date <- function(x) {
  d <- as.Date(substr(x, 1, 10), format = "%Y-%m-%d")
  d[is.na(d)] <- as.Date(substr(x[is.na(d)], 1, 10), format = "%d/%m/%Y")
  d
}
vars_sivep <- c("DT_SIN_PRI", "DT_NASC", "NU_IDADE_N", "TP_IDADE", "SG_UF", "CO_MUN_RES", "HOSPITAL", "EVOLUCAO",
                "PCR_VSR", "AN_VSR", "POS_PCRFLU", "POS_AN_FLU", "UTI", "SUPORT_VEN")
sivep <- list()
for (y in names(files)) {
  message("SIVEP: ", y, " (", format(Sys.time(), "%H:%M"), ")")
  s <- fread(file.path(sivep_dir, files[[y]]), sep = ";", select = vars_sivep, colClasses = "character")
  s <- s[HOSPITAL == "1"]
  s[, onset := read_date(DT_SIN_PRI)]
  s[, birth := read_date(DT_NASC)]
  s[, month := floor_date(onset, "month")]
  s[, uf := uf_from_mun(CO_MUN_RES)]
  s[is.na(uf) & SG_UF %in% ufs, uf := SG_UF]
  s <- s[year(onset) == as.integer(y) & month >= start_date & month <= min(last_month, end_date) & uf %in% ufs]
  # idade no início dos sintomas; sem data de nascimento, a idade registrada (TP_IDADE 1 = dias, 2 = meses)
  s[, age := suppressWarnings(as.integer(NU_IDADE_N))]
  s[, `:=`(lt6 = younger_than(birth, onset, 6), c6to11 = age_6to11(birth, onset))]
  s[is.na(birth), lt6 := (TP_IDADE == "1" & age >= 0 & age < 183) | (TP_IDADE == "2" & age >= 0 & age < 6)]
  s[is.na(birth), c6to11 := (TP_IDADE == "1" & age >= 183 & age < 365) | (TP_IDADE == "2" & age >= 6 & age <= 11)]
  s <- s[lt6 == TRUE | c6to11 == TRUE]
  s[, `:=`(rsv = PCR_VSR %in% "1" | AN_VSR %in% "1", flu = POS_PCRFLU %in% "1" | POS_AN_FLU %in% "1",
           icu = fifelse(UTI %in% c("1", "2"), UTI == "1", NA),
           imv = fifelse(SUPORT_VEN %in% c("1", "2", "3"), SUPORT_VEN == "1", NA),
           death = fifelse(EVOLUCAO %in% c("1", "2", "3"), EVOLUCAO %in% c("2", "3"), NA))]
  sivep[[y]] <- s[, .(uf, month, lt6, c6to11, rsv, flu, icu, imv, death)]
  rm(s); gc()
}
sivep <- rbindlist(sivep)
sivep_c <- count_sivep(sivep[c6to11 == TRUE])
# SRAG por influenza (desfecho controle negativo) nos dois grupos
flu <- sivep[, .(sari_flu = sum(flu)), by = .(uf, month, group = fifelse(lt6 == TRUE, "lt6", "6to11"))]
ct <- merge(sih_c, sivep_c, by = c("uf", "month"), all = TRUE)[, group := "6to11"]

# 5. Série por UF -------------------------------------------------------------------------------------------
series <- merge(pop, rbind(tr, ct, use.names = TRUE), by = c("uf", "month", "group"), all.x = TRUE)
series <- merge(series, flu, by = c("uf", "month", "group"), all.x = TRUE)
setnafill(series, fill = 0, cols = setdiff(names(series), c("uf", "month", "group")))
series[, death_corr_all := death_all * sari_all / pmax(1, known_all)]
series[, death_corr_rsv := death_rsv * sari_rsv / pmax(1, known_rsv)]
setorder(series, group, uf, month)
fwrite(series, file.path(out, "series_uf_lt6_6a11m.csv"))

# conferência: a soma das UFs deve reproduzir as séries nacionais (brazil_monthly_series.csv e serie_controle_6a11m.csv)
br <- fread("data/brazil_monthly_series.csv")[age_group == "lt6", .(month = as.Date(month), group = "lt6", bronchiolitis, sari_rsv)]
cn <- fread(file.path(out, "serie_controle_6a11m.csv"))[, .(month = as.Date(month), group = "6to11", bronchiolitis, sari_rsv)]
nac <- rbind(br, cn)[month(month) <= month(end_date), .(bronq_nacional = sum(bronchiolitis), vsr_nacional = sum(sari_rsv)), by = .(group, ano = year(month))]
soma <- series[month(month) <= month(end_date), .(bronq_soma_uf = sum(bronchiolitis), vsr_soma_uf = sum(sari_rsv)), by = .(group, ano = year(month))]
print(merge(nac, soma, by = c("group", "ano")))
