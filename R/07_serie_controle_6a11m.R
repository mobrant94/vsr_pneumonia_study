# Série controle de 6 a 11 meses para a ITS controlada do estudo VSR
#  1. SIH-RD: usa os RD*.rds de data/raw/sih (todas as idades); baixa só os arquivos que faltam até o último
#     processamento já incluído no estudo (sih_last_processing.csv)
#  2. SIVEP-Gripe: mesmos INFLUD e mesmas definições do estudo
#  3. População de 6 a 11 meses: nascidos (data/sinasc_births_uf_month.csv, desde 2021), com o mesmo esquema de pesos
#     do estudo, vezes a sobrevivência aos 6 meses; sem plano de saúde pela cobertura ANS de < 1 ano
# Saída: data/controle_6a11m/serie_controle_6a11m.csv

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
source("R/00_setup.R")
library(microdatasus)

out <- "data/controle_6a11m"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
months <- seq(start_date, end_date, by = "month")

# idade de 6 a 11 meses completos na data do evento
age_6to11 <- function(birth, date) !is.na(birth) & birth <= date & !younger_than(birth, date, 6) & younger_than(birth, date, 12)

# 1. SIH-RD -----------------------------------------------------------------------------------------------
vars_sih <- c("N_AIH", "IDENT", "MUNIC_RES", "DT_INTER", "NASC", "DIAG_PRINC", "COD_IDADE", "IDADE", "ANO_CMPT", "MES_CMPT")
done <- fread("data/processed/sih_last_processing.csv")
for (i in seq_len(nrow(done))) {
  uf <- done$uf_file[i]
  for (m in seq(start_date, as.Date(done$last_processing[i]), by = "month")) {
    m <- as.Date(m, origin = "1970-01-01")
    f <- sprintf("data/raw/sih/RD%s%s.rds", uf, format(m, "%y%m"))
    if (file.exists(f)) next
    d <- try(fetch_datasus(year_start = year(m), month_start = month(m), year_end = year(m), month_end = month(m),
                           uf = uf, information_system = "SIH-RD", vars = vars_sih), silent = TRUE)
    if (inherits(d, "try-error") || is.null(d) || nrow(d) == 0) { message("not available: ", uf, " ", format(m, "%m/%Y")); next }
    saveRDS(d, f)
  }
}

sih <- list()
for (f in list.files("data/raw/sih", pattern = "^RD[A-Z]{2}[0-9]{4}[.]rds$", full.names = TRUE)) {
  a <- as.data.table(readRDS(f))
  a[, processing := as.Date(sprintf("%s-%02d-01", ANO_CMPT, as.integer(MES_CMPT)))]
  a[, admission := as.Date(DT_INTER, format = "%Y%m%d")]
  a[, birth := as.Date(NASC, format = "%Y%m%d")]
  a[, age := suppressWarnings(as.integer(IDADE))]
  a[, icd := toupper(gsub("[^A-Za-z0-9]", "", DIAG_PRINC))]
  a[, uf := uf_from_mun(MUNIC_RES)]
  a <- a[IDENT == "1" & !is.na(admission) & admission >= start_date & admission < end_date %m+% months(1) &
           uf %in% ufs & grepl("^J1[2-8]|^J21", icd)]
  # idade na internação; sem data de nascimento, a idade registrada (COD_IDADE 2 = dias, 3 = meses)
  a[, c6to11 := age_6to11(birth, admission)]
  a[is.na(birth), c6to11 := (COD_IDADE == "2" & age >= 183 & age < 365) | (COD_IDADE == "3" & age >= 6 & age <= 11)]
  a <- a[c6to11 == TRUE]
  a[, diagnosis := fifelse(grepl("^J21", icd), "bronchiolitis", "pneumonia")]
  a[, month := floor_date(admission, "month")]
  sih[[f]] <- a[, .(N_AIH, month, diagnosis, processing)]
}
sih <- rbindlist(sih)
# a mesma AIH pode ser apresentada em mais de um processamento: fica a primeira
setorder(sih, N_AIH, processing)
sih <- sih[is.na(N_AIH) | N_AIH == "" | !duplicated(N_AIH)]
sih <- sih[, .(bronchiolitis = sum(diagnosis == "bronchiolitis"), pneumonia = sum(diagnosis == "pneumonia")), by = month]

# 2. SIVEP-Gripe ------------------------------------------------------------------------------------------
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
                "PCR_VSR", "AN_VSR", "UTI", "SUPORT_VEN")
sivep <- list()
for (y in names(files)) {
  s <- fread(file.path(sivep_dir, files[[y]]), sep = ";", select = vars_sivep, colClasses = "character")
  s[, onset := read_date(DT_SIN_PRI)]
  s[, birth := read_date(DT_NASC)]
  s[, month := floor_date(onset, "month")]
  s[, uf := uf_from_mun(CO_MUN_RES)]
  s[is.na(uf) & SG_UF %in% ufs, uf := SG_UF]
  s <- s[HOSPITAL == "1" & year(onset) == as.integer(y) & month >= start_date & month <= min(last_month, end_date) & uf %in% ufs]
  # idade no início dos sintomas; sem data de nascimento, a idade registrada (TP_IDADE 1 = dias, 2 = meses)
  s[, age := suppressWarnings(as.integer(NU_IDADE_N))]
  s[, c6to11 := age_6to11(birth, onset)]
  s[is.na(birth), c6to11 := (TP_IDADE == "1" & age >= 183 & age < 365) | (TP_IDADE == "2" & age >= 6 & age <= 11)]
  s <- s[c6to11 == TRUE]
  s[, `:=`(rsv = PCR_VSR %in% "1" | AN_VSR %in% "1",
           icu = fifelse(UTI %in% c("1", "2"), UTI == "1", NA),
           imv = fifelse(SUPORT_VEN %in% c("1", "2", "3"), SUPORT_VEN == "1", NA),
           death = fifelse(EVOLUCAO %in% c("1", "2", "3"), EVOLUCAO %in% c("2", "3"), NA))]
  sivep[[y]] <- s[, .(month, rsv, icu, imv, death)]
  rm(s); gc()
}
sivep <- rbindlist(sivep)
sivep <- sivep[, .(sari_all = .N, sari_rsv = sum(rsv),
                   icu_all = sum(icu %in% TRUE), icu_rsv = sum(icu %in% TRUE & rsv),
                   imv_all = sum(imv %in% TRUE), imv_rsv = sum(imv %in% TRUE & rsv),
                   death_all = sum(death %in% TRUE), death_rsv = sum(death %in% TRUE & rsv),
                   known_all = sum(!is.na(death)), known_rsv = sum(!is.na(death) & rsv)), by = month]

# 3. População de 6 a 11 meses ----------------------------------------------------------------------------
births <- fread("data/sinasc_births_uf_month.csv")[, month := as.Date(month)]
deaths <- fread("data/sim_infant_deaths_uf_month.csv")[, month := as.Date(month)]
# sobrevivência aos 6 meses (óbitos < 6 meses / nascidos, 2022-2025); óbitos entre 6 e 11 meses não são descontados
surv6 <- 1 - deaths[year(month) %in% 2022:2025, sum(deaths_lt6)] / births[year(month) %in% 2022:2025, sum(births)]
message("sobrevivência aos 6 meses: ", round(surv6, 4))

# média de crianças de 6 a 11 meses no mês: nascidos 6 a 12 meses antes, com metade do peso no 6.º e no 12.º mês
pop <- CJ(uf = ufs, month = months)
w <- c(0.5, rep(1, 5), 0.5)   # k = 6, 7, ..., 12
pop[, c6to11 := 0]
for (i in seq_along(w)) {
  k <- 5 + i
  key <- pop[, .(uf, month = month %m-% months(k))]
  pop[, c6to11 := c6to11 + w[i] * births[key, on = .(uf, month), births]]
}
pop[, c6to11 := c6to11 * surv6]
stopifnot(!anyNA(pop))

# sem plano de saúde: mesma cobertura ANS de < 1 ano por UF usada no estudo (interpolada por mês)
ans <- fread("data/ans_coverage_lt1_uf.csv")[, month := as.Date(month)]
for (u in ufs) pop[uf == u, coverage := approx(ans[uf == u, month], ans[uf == u, coverage_lt1], xout = month, rule = 2)$y]
pop <- pop[, .(infants = sum(c6to11), infants_sus = sum(c6to11 * (1 - coverage / 100))), by = month]

# 4. Série controle ---------------------------------------------------------------------------------------
ctl <- merge(pop, sih, by = "month", all.x = TRUE)
ctl <- merge(ctl, sivep, by = "month", all.x = TRUE)
setnafill(ctl, fill = 0, cols = setdiff(names(ctl), "month"))
ctl[, death_corr_all := death_all * sari_all / pmax(1, known_all)]
ctl[, death_corr_rsv := death_rsv * sari_rsv / pmax(1, known_rsv)]
fwrite(ctl[order(month)], file.path(out, "serie_controle_6a11m.csv"))
print(ctl[month(month) <= month(end_date), .(bronchiolitis = sum(bronchiolitis), pneumonia = sum(pneumonia),
              sari_rsv = sum(sari_rsv), infants = round(mean(infants))), by = .(ano_jan_set = year(month))])
