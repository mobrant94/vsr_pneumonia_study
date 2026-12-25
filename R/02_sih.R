# Admissions for pneumonia (J12-J18) and acute bronchiolitis (J21) among infants <6 months (SIH-RD)
# Files are downloaded by state and processing month with the microdatasus package (>= 3.0.0)
# Outputs: data/processed/sih_cases.rds and data/processed/sih_last_processing.csv

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
source("R/00_setup.R")
library(microdatasus)

vars <- c("N_AIH", "IDENT", "MUNIC_RES", "DT_INTER", "NASC", "DIAG_PRINC", "COD_IDADE", "IDADE", "ANO_CMPT", "MES_CMPT")

dir.create("data/raw/sih", showWarnings = FALSE)

# if the case file already exists, only the processing months after the last one already included for each state are downloaded
old <- NULL
first_processing <- setNames(rep(start_date, length(ufs)), ufs)
if (file.exists("data/processed/sih_cases.rds")) {
  old <- readRDS("data/processed/sih_cases.rds")
  done <- fread("data/processed/sih_last_processing.csv")
  first_processing[done$uf_file] <- as.Date(done$last_processing) %m+% months(1)
}

new_files <- character()
for (uf in ufs) {
  if (first_processing[[uf]] > last_processing) next
  for (m in seq(first_processing[[uf]], last_processing, by = "month")) {
    m <- as.Date(m, origin = "1970-01-01")
    f <- sprintf("data/raw/sih/RD%s%s.rds", uf, format(m, "%y%m"))
    if (!file.exists(f)) {
      d <- try(fetch_datasus(year_start = year(m), month_start = month(m), year_end = year(m), month_end = month(m),
                             uf = uf, information_system = "SIH-RD", vars = vars), silent = TRUE)
      if (inherits(d, "try-error") || is.null(d) || nrow(d) == 0) {
        message("not available: ", uf, " ", format(m, "%m/%Y"))
        next
      }
      saveRDS(d, f)
    }
    new_files <- c(new_files, f)
  }
}

sih <- list()
for (f in new_files) {
  a <- as.data.table(readRDS(f))
  uf_file <- substr(basename(f), 3, 4)
  a[, processing := as.Date(sprintf("%s-%02d-01", ANO_CMPT, as.integer(MES_CMPT)))]

  a[, admission := as.Date(DT_INTER, format = "%Y%m%d")]
  a[, birth := as.Date(NASC, format = "%Y%m%d")]
  a[, age := suppressWarnings(as.integer(IDADE))]
  a[, icd := toupper(gsub("[^A-Za-z0-9]", "", DIAG_PRINC))]
  a[, uf := uf_from_mun(MUNIC_RES)]
  a <- a[IDENT == "1" & !is.na(admission) & admission >= start_date & uf %in% ufs & grepl("^J1[2-8]|^J21", icd)]

  # age at admission; without date of birth, the recorded age (COD_IDADE 2 = days, 3 = months)
  a[, lt3 := younger_than(birth, admission, 3)]
  a[, lt6 := younger_than(birth, admission, 6)]
  a[is.na(birth), lt3 := (COD_IDADE == "2" & age >= 0 & age < 90) | (COD_IDADE == "3" & age >= 0 & age <= 2)]
  a[is.na(birth), lt6 := (COD_IDADE == "2" & age >= 0 & age < 183) | (COD_IDADE == "3" & age >= 0 & age <= 5)]
  a <- a[lt6 == TRUE]

  a[, diagnosis := fifelse(grepl("^J21", icd), "bronchiolitis", "pneumonia")]
  a[, month := floor_date(admission, "month")]
  sih[[f]] <- a[, .(N_AIH, uf, month, diagnosis, lt3, lt6, processing, uf_file)]
}
sih <- rbind(old, rbindlist(sih))
# last processing month available for each state (from the names of the downloaded files)
new_files <- as.character(new_files)
processed <- data.table(uf_file = substr(basename(new_files), 3, 4),
                        last_processing = as.Date(paste0("20", substr(basename(new_files), 5, 6), "-", substr(basename(new_files), 7, 8), "-01")))
if (!is.null(old)) processed <- rbind(processed, done[, .(uf_file, last_processing = as.Date(last_processing))])
processed <- processed[, .(last_processing = max(last_processing)), by = uf_file]

# the same AIH can be submitted in more than one processing month: keep the first
setorder(sih, N_AIH, processing)
sih <- sih[is.na(N_AIH) | N_AIH == "" | !duplicated(N_AIH)]

saveRDS(sih, "data/processed/sih_cases.rds")
fwrite(processed, "data/processed/sih_last_processing.csv")
print(processed)
