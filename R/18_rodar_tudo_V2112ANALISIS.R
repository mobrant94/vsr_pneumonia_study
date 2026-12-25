# Roda a análise sem 2022 + cobertura + quase-experimento de uma vez e reúne tudo em V2112ANALISIS/.
# Ordem: 13 (modelos sem 2022) -> 17 (cobertura e DiD; substitui o 14, sem download) -> 15 (mapas) -> 16 (metarregressão).
# Não altera nenhum script: cada um roda em ambiente próprio; depois as saídas são copiadas.
# Saída: vsr_pneumonia_study/V2112ANALISIS/
#   tabelas/  (CSV dos modelos, DiD, metarregressão, cobertura)
#   figuras/  (mapas, estudo de eventos, dose-resposta)
#   scripts/  (cópia dos scripts usados)
#   log_execucao.txt (tudo o que saiu no console) e resumo_execucao.csv (status e tempo de cada script)

setwd("C:/Users/MARCOS.ANTUNES/OneDrive - PUCRS - BR/Documentações - Marcos/Área de Trabalho/PUCRS/Projetos e pastas existentes/Estudo_SRAG_SIH_SINASC/vsr_pneumonia_study")
raiz <- getwd()

pasta <- file.path(raiz, "V2112ANALISIS")
for (d in c("tabelas", "figuras", "scripts")) dir.create(file.path(pasta, d), recursive = TRUE, showWarnings = FALSE)

scripts <- c("R/13_modelos_sem_2022.R",
             "R/17_cobertura_did_quase_experimento.R",
             "R/15_mapa_cobertura_uf.R",
             "R/16_dose_resposta_cobertura.R")
stopifnot(all(file.exists(scripts)))

# log do console (saída e mensagens)
log_file <- file.path(pasta, "log_execucao.txt")
con <- file(log_file, open = "wt", encoding = "UTF-8")
sink(con, split = TRUE); sink(con, type = "message")

resumo <- data.frame(script = scripts, status = NA_character_, minutos = NA_real_, erro = NA_character_)
for (i in seq_along(scripts)) {
  cat("\n\n==================== ", scripts[i], " (", format(Sys.time(), "%H:%M:%S"), ") ====================\n", sep = "")
  t0 <- Sys.time()
  ok <- tryCatch({
    setwd(raiz)
    source(scripts[i], local = new.env(), echo = FALSE, encoding = "UTF-8")
    TRUE
  }, error = function(e) { cat("\n*** ERRO em ", scripts[i], ": ", conditionMessage(e), "\n", sep = ""); conditionMessage(e) })
  setwd(raiz)
  resumo$minutos[i] <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  resumo$status[i] <- if (isTRUE(ok)) "ok" else "ERRO"
  if (!isTRUE(ok)) resumo$erro[i] <- ok
  # 13 e 17 alimentam os seguintes: se falharem, para aqui
  if (!isTRUE(ok) && i <= 2) { cat("\nInterrompido: os scripts seguintes dependem deste.\n"); break }
}

sink(type = "message"); sink(); close(con)

# Reunir as saídas em V2112ANALISIS ------------------------------------------------------------------
copia <- function(origem, destino) {
  if (!dir.exists(origem)) return(character(0))
  arq <- list.files(origem, full.names = TRUE)
  arq <- arq[!dir.exists(arq)]
  file.copy(arq, destino, overwrite = TRUE)
  basename(arq)
}
tab <- c(copia("output/relatorio_sem2022", file.path(pasta, "tabelas")),
         copia("data/cobertura", file.path(pasta, "tabelas")))
fig <- copia("output/relatorio_sem2022/figuras", file.path(pasta, "figuras"))
file.copy(scripts, file.path(pasta, "scripts"), overwrite = TRUE)
file.copy("R/18_rodar_tudo_V2112ANALISIS.R", file.path(pasta, "scripts"), overwrite = TRUE)
write.csv(resumo, file.path(pasta, "resumo_execucao.csv"), row.names = FALSE)

cat("\nResumo:\n"); print(resumo)
cat("\nTabelas (", length(tab), "): ", paste(tab, collapse = ", "), "\n", sep = "")
cat("Figuras (", length(fig), "): ", paste(fig, collapse = ", "), "\n", sep = "")
cat("\nTudo em: ", pasta, "\n", sep = "")
