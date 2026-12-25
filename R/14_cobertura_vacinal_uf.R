# Cobertura da vacina materna contra o VSR por UF e mês (dez/2025 a set/2026). Versão nova; não altera nenhum script.
#  - Doses: SI-PNI (OpenDataSUS), vacina VSR em gestantes (código 108), por UF do estabelecimento e mês de vacinação.
#    Reaproveita o cache do estudo econômico (estudo_economico_VSR_2026/02_dados/sipni_cache: dez/2025 a jul/2026)
#    e baixa só os meses que faltam (ago e set/2026, cerca de 1,4 GB cada; o ZIP é apagado após a agregação).
#    Não sobrescreve o doses_vsr_gestantes.csv do estudo econômico.
#  - Nascidos: data/sinasc_births_uf_month.csv (ago e set/2026 estimados pelo 00b_nascidos_obitos_2026.R).
#  - Cobertura acumulada (%) = doses de dez/2025 a set/2026 / nascidos no mesmo período x 100.
#  - Cobertura mensal entre os < 6 meses (exposição da dose-resposta): nascidos protegidos no mês b = doses do mês b-1
#    (limitado aos nascidos de b); proporção protegida entre os < 6 meses no mês t com os mesmos pesos da população
#    (nascidos de t-6 a t, metade do peso no 1.º e no último mês). Antes de jan/2026 a proporção é zero.
# Saídas em data/cobertura: doses_vsr_uf_mes.csv, cobertura_uf.csv, cobertura_uf_mes.csv

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
source("R/00_setup.R")
options(timeout = 7200)

dir_cob <- "data/cobertura"
dir.create(dir_cob, recursive = TRUE, showWarnings = FALSE)
cache <- "../estudo_economico_VSR_2026/02_dados/sipni_cache"           # cache existente (dez/2025 a jul/2026)
tmp <- file.path(Sys.getenv("TEMP", tempdir()), "sipni_vsr")           # fora do OneDrive
dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
meses_doses <- seq(as.Date("2025-12-01"), end_date, by = "month")

# 1. Doses por UF e mês (mesma rotina do A01_doses_vsr_sipni.R do estudo econômico) --------------------------
abrev <- c("jan","fev","mar","abr","mai","jun","jul","ago","set","out","nov","dez")
url_mes <- function(m) sprintf("https://s3.sa-east-1.amazonaws.com/ckan.saude.gov.br/PNI/csv/vacinacao_%s_%s_csv.zip",
                               abrev[as.integer(format(m, "%m"))], format(m, "%Y"))
acha <- function(nm, padroes) { for (p in padroes) { k <- grep(p, nm, ignore.case = TRUE, value = TRUE); if (length(k)) return(k[1]) }; NA_character_ }

processa_mes <- function(m) {
  saida <- file.path(cache, sprintf("vsr_%s.csv", format(m, "%Y%m")))
  if (file.exists(saida)) return(fread(saida))                          # já processado: não baixa de novo
  zip <- file.path(tmp, basename(url_mes(m)))
  if (!file.exists(zip)) {
    message("Baixando ", basename(zip), " ...")
    ok <- tryCatch({ download.file(url_mes(m), zip, mode = "wb", quiet = FALSE); TRUE },
                   error = function(e) { message("  falhou: ", conditionMessage(e)); FALSE })
    if (!ok) { unlink(zip); return(NULL) }
  }
  arq <- unzip(zip, list = TRUE)$Name; arq <- arq[grepl("\\.csv$", arq, ignore.case = TRUE)][1]
  unzip(zip, files = arq, exdir = tmp, overwrite = TRUE); csv <- file.path(tmp, arq)
  cab <- names(fread(csv, nrows = 0, sep = ";", encoding = "Latin-1"))
  col <- list(cod  = acha(cab, c("^co(digo)?_vacina$")),
              sig  = acha(cab, c("^s(ig|g)(la)?_vacina$")),
              des  = acha(cab, c("^(ds|descricao)_vacina$")),
              dose = acha(cab, c("^(ds|descricao)_dose_vacina$")),
              data = acha(cab, c("^(dt|data)_vacina$")),
              uf   = acha(cab, c("^s(ig|g)(la)?_uf_estabelecimento$", "uf_estabelecimento")))
  if (is.na(col$data) || is.na(col$uf) || (is.na(col$cod) && is.na(col$des)))
    stop("Colunas não identificadas em ", arq, ". Cabeçalho: ", paste(cab, collapse = ", "))
  x <- fread(csv, sep = ";", encoding = "Latin-1", select = unname(unlist(col[!is.na(col)])), colClasses = "character")
  setnames(x, unname(unlist(col[!is.na(col)])), names(col)[!is.na(col)])
  for (k in c("cod", "sig", "des", "dose")) if (!k %in% names(x)) x[, (k) := NA_character_]
  mono   <- grepl("nirsevim|palivizum|monoclonal", paste(x$des, x$sig), ignore.case = TRUE)
  eh_vsr <- (x$cod %in% "108" | grepl("sincicial|VSR", paste(x$des, x$sig), ignore.case = TRUE)) & !mono
  v <- x[eh_vsr]; rm(x); gc()
  v[, dt := as.Date(substr(data, 1, 10))]
  v[is.na(dt), dt := as.Date(substr(data, 1, 10), "%d/%m/%Y")]
  v[, mes := as.Date(format(dt, "%Y-%m-01"))]
  agg <- v[, .(doses = .N), by = .(uf, mes, descricao = des, dose, codigo = cod)]
  agg[, arquivo := format(m, "%Y-%m")]
  fwrite(agg, saida)
  unlink(csv); unlink(zip)
  message(format(m, "%Y-%m"), ": ", sum(agg$doses), " doses da vacina VSR")
  agg
}

partes <- rbindlist(lapply(meses_doses, processa_mes), fill = TRUE)
faltam <- setdiff(format(meses_doses, "%Y-%m"), unique(partes$arquivo))
if (length(faltam)) warning("Meses sem doses (download falhou ou arquivo ainda não publicado): ", paste(faltam, collapse = ", "),
                            ". A cobertura desses meses fica ausente e a dose-resposta usa só os meses disponíveis.")
partes[, mes := as.Date(mes)]
doses <- partes[mes %in% meses_doses & uf %in% ufs, .(doses = sum(doses)), by = .(uf, month = mes)]
doses <- merge(CJ(uf = ufs, month = meses_doses), doses, by = c("uf", "month"), all.x = TRUE)
ult <- max(as.Date(paste0(unique(partes$arquivo), "-01")))              # último mês com arquivo processado
doses[is.na(doses) & month <= ult, doses := 0]
fwrite(doses, file.path(dir_cob, "doses_vsr_uf_mes.csv"))

# 2. Cobertura acumulada por UF -------------------------------------------------------------------------------
births <- fread("data/sinasc_births_uf_month.csv")[, month := as.Date(month)]
nasc <- births[uf %in% ufs & month %in% meses_doses, .(uf, month, births)]
cm <- merge(doses, nasc, by = c("uf", "month"), all.x = TRUE)
cm[, cobertura_mes := 100 * doses / births]
meses_ok <- cm[, .(ok = all(!is.na(doses))), by = month][ok == TRUE, month]
cob <- cm[month %in% meses_ok, .(doses = sum(doses), nascidos = sum(births)), by = uf]
cob[, cobertura := 100 * doses / nascidos]
cob[, periodo := sprintf("%s a %s", format(min(meses_ok), "%m/%Y"), format(max(meses_ok), "%m/%Y"))]
fwrite(cob, file.path(dir_cob, "cobertura_uf.csv"))

# 3. Proporção de menores de 6 meses protegidos, por UF e mês (exposição da dose-resposta) ---------------------
meses <- seq(start_date, end_date, by = "month")
nb <- merge(CJ(uf = ufs, month = seq(start_date %m-% months(7), end_date, by = "month")),
            births[, .(uf, month, births)], by = c("uf", "month"), all.x = TRUE)
key_ant <- nb[, .(uf, month = month %m-% months(1))]
nb[, doses_mes_anterior := doses[key_ant, on = .(uf, month), doses]]
nb[month < as.Date("2026-01-01"), doses_mes_anterior := 0]               # antes da vacina: nenhum nascido protegido
nb[, protegidos := pmin(doses_mes_anterior, births)]
w <- c(0.5, rep(1, 5), 0.5)
ex <- CJ(uf = ufs, month = meses)
num_p <- 0; den_p <- 0
for (k in 0:6) {
  key <- ex[, .(uf, month = month %m-% months(k))]
  num_p <- num_p + w[k + 1] * nb[key, on = .(uf, month), protegidos]
  den_p <- den_p + w[k + 1] * nb[key, on = .(uf, month), births]
}
ex[, prop_protegidos_lt6 := 100 * num_p / den_p]                       # NA onde faltam doses
cm2 <- merge(ex, cm[, .(uf, month, doses, nascidos = births, cobertura_mes)], by = c("uf", "month"), all.x = TRUE)
fwrite(cm2, file.path(dir_cob, "cobertura_uf_mes.csv"))

# 4. Resumo -------------------------------------------------------------------------------------------------
cat("\nDoses por mês:\n"); print(doses[, .(doses = sum(doses)), by = month])
cat("\nCobertura acumulada por UF (", cob$periodo[1], "):\n", sep = "")
print(cob[order(-cobertura), .(uf, doses, nascidos, cobertura = round(cobertura, 1))])
if (any(cob$cobertura > 100)) message("Atenção: UF com cobertura acima de 100% (doses registradas pela UF do estabelecimento): ",
                                      paste(cob[cobertura > 100, uf], collapse = ", "))
cat("\nProporção de < 6 meses protegidos em set/2026 (%):\n")
print(ex[month == max(meses_ok), .(uf, prop = round(prop_protegidos_lt6, 1))][order(-prop)])
